"""Phase reconstruction of the true sequences and export of the results.

Phasing principle (read-backed, bounded by the ploidy):

1. Candidate kmers per position: the kmers predicted as valid or, if none,
   the most frequent kmer of the position (no truncated sequences). At most
   ``ploidy`` candidates are kept per position (the most frequent ones).
2. Positions with a single candidate are homozygous and are simply
   concatenated.
3. Heterozygous positions are phased with the reads (table ``kmers_seq``):
   each read carries one kmer per position, i.e. the linkage between all
   positions. Haplotypes are extended from one heterozygous position to the
   next; the reads are attributed to the haplotype(s) they agree the most
   with, and the (haplotype, kmer) pairs are chosen to maximise the supporting
   reads, every haplotype being extended and every candidate kmer being used.
   The number of haplotypes never exceeds the ploidy: no combinatorial
   explosion.
"""

import os

import numpy as np
from scipy.optimize import linear_sum_assignment

from .fasta import ungap
from .progress import ProgressBar
from .utils import create_dir

#: Keys of the table ``samples`` written by the phasing (besides the ``*TS*`` ones).
PHASE_KEYS = ("n_pos_no_valid", "n_pos_multi_valid", "n_pos_over_ploidy",
              "n_pos_unlinked", "phase_conf")


# Data retrieval
def _retrieve_kmers(conf):
    """Classified kmers of the project, grouped by sample.

    Returns
    -------
    dict
        ``{id_sample: [(id_kmer, id_sample, pos_kmer, n_obs, aligned_seq,
        frequency, pred), ...]}``.
    """
    cursor = conf["conn"].execute("""
        SELECT assign_stats.id_kmer, assign_stats.id_sample, kmers.pos_kmer, kmers.n_obs,
               kmers.aligned_seq, assign_stats.frequency, assign_stats.pred
        FROM assign_stats
        INNER JOIN kmers ON assign_stats.id_kmer = kmers.id_kmer
        WHERE assign_stats.project_name=?
        ORDER BY assign_stats.id_kmer
    """, (conf["project_name"],))
    kmers = {}
    for row in cursor:
        kmers.setdefault(row[1], []).append(row)
    return kmers


def _retrieve_ploidies(conf):
    """Ploidy of each sample, from the metadata (column ``ploidy``).

    Returns
    -------
    dict
        ``{id_sample: ploidy}``; the samples without (valid) ploidy are absent.
    """
    cursor = conf["conn"].execute(
        "SELECT id_sample, item FROM samples WHERE key='ploidy' AND project_name=?",
        (conf["project_name"],))
    ploidies = {}
    for id_sample, item in cursor:
        try:
            if int(item) > 0:
                ploidies[id_sample] = int(item)
        except (TypeError, ValueError):
            pass
    return ploidies


def _retrieve_reads(conf, id_sample):
    """Kmers carried by each variant (read) of a sample.

    Returns
    -------
    list of (int, int, int, int)
        ``(id_sequence, pos_kmer, id_kmer, n_obs)``.
    """
    return conf["conn"].execute("""
        SELECT id_sequence, pos_kmer, id_kmer, n_obs FROM kmers_seq
        WHERE id_sample=? AND project_name=?
        ORDER BY rowid
    """, (id_sample, conf["project_name"])).fetchall()


# Candidate kmers
def _kmer_rank(kmer):
    """Sort key of the kmers: frequency, then n_obs, then id_kmer (determinism)."""
    return (kmer[5] or 0, kmer[3] or 0, -kmer[0])


def candidate_kmers(sample_kmers, ploidy):
    """Select the candidate kmers (alleles) of each position of a sample.

    The candidates are the kmers predicted as valid (``pred == 1``), sorted by
    decreasing frequency, or the most frequent kmer if none is valid; at most
    ``ploidy`` of them are kept if ``ploidy > 0``.

    Parameters
    ----------
    sample_kmers : list of tuple
        Kmers of the sample (see :func:`_retrieve_kmers`).
    ploidy : int
        Maximal number of candidates per position (<= 0: no limit).

    Returns
    -------
    tuple
        ``({pos: [kmers]}, positions filled by the fallback, number of
        positions with 2+ valid kmers, positions with more valid kmers than
        the ploidy)``.
    """
    by_pos = {}
    for kmer in sample_kmers:
        by_pos.setdefault(int(kmer[2]), []).append(kmer)

    alleles, fallback_pos, n_multi_valid, over_pos = {}, [], 0, []
    for pos in sorted(by_pos):
        candidates = sorted([k for k in by_pos[pos] if k[6] == 1], key=_kmer_rank, reverse=True)
        if len(candidates) >= 2:
            n_multi_valid += 1
        if not candidates:
            candidates = [max(by_pos[pos], key=_kmer_rank)]
            fallback_pos.append(pos)
        if 0 < ploidy < len(candidates):
            candidates = candidates[:ploidy]
            over_pos.append(pos)
        alleles[pos] = candidates
    return alleles, fallback_pos, n_multi_valid, over_pos


def reads_matrix(reads, alleles, het_pos):
    """Encode the reads at the heterozygous positions.

    Parameters
    ----------
    reads : list of tuple
        ``(id_sequence, pos_kmer, id_kmer, n_obs)`` (see :func:`_retrieve_reads`).
    alleles : dict
        Candidate kmers of each position (see :func:`candidate_kmers`).
    het_pos : list of int
        Heterozygous positions.

    Returns
    -------
    (numpy.ndarray, numpy.ndarray)
        ``R[read, j]``: index of the candidate kmer carried by the read at
        ``het_pos[j]`` in ``alleles[het_pos[j]]``, -1 if it carries a
        non-candidate kmer (artefact); ``w[read]``: number of observations of
        the read.
    """
    col = {p: j for j, p in enumerate(het_pos)}
    code = {(p, k[0]): i for p in het_pos for i, k in enumerate(alleles[p])}

    seq_idx, weights = {}, []
    for id_seq, _, _, n_obs in reads:
        if id_seq not in seq_idx:
            seq_idx[id_seq] = len(seq_idx)
            weights.append(n_obs or 0)

    R = np.full((len(seq_idx), len(het_pos)), -1, dtype=int)
    for id_seq, pos, id_kmer, _ in reads:
        j = col.get(int(pos))
        if j is not None:
            R[seq_idx[id_seq], j] = code.get((int(pos), id_kmer), -1)
    return R, np.array(weights, dtype=float)


# Phasing
def read_ownership(S):
    """Attribute each read to the haplotype(s) it agrees the most with.

    Parameters
    ----------
    S : numpy.ndarray, shape (n_reads, n_haplotypes)
        Agreement scores (number of agreements - number of conflicts).

    Returns
    -------
    numpy.ndarray
        ``O[read, h]`` in [0, 1]: ties are split, reads without any positive
        agreement are attributed to no haplotype (uninformative).
    """
    if S.shape[1] == 1:
        return np.ones_like(S, dtype=float)
    best = S.max(axis=1, keepdims=True)
    own = ((S == best) & (best > 0)).astype(float)
    return own / np.maximum(own.sum(axis=1, keepdims=True), 1)


def best_pairs(W, max_haps, min_extra_support):
    """Choose how to extend the haplotypes with the candidate kmers of a position.

    Every haplotype is extended and every kmer is used, with the minimal
    number of pairs (``max(n_haps, n_kmers)``) maximising the total weight:
    this maximum-weight edge cover is solved exactly as an assignment problem.
    Additional pairs are then added (up to ``max_haps``) only if they gather at
    least ``min_extra_support`` of the linking reads (only reached when the
    ploidy is larger than the number of kmers at a position, ex: tetraploids).

    Parameters
    ----------
    W : numpy.ndarray, shape (n_haps, n_kmers)
        Weight of the reads attributed to haplotype h and carrying kmer a.
    max_haps : int
        Maximal number of haplotypes (ploidy).
    min_extra_support : float
        See above.

    Returns
    -------
    list of (int, int)
        Sorted ``(haplotype, kmer)`` pairs, one new haplotype per pair.
    """
    n_haps, n_alleles = W.shape
    if n_haps >= n_alleles:
        # Each haplotype takes its best kmer, except n_alleles of them, matched
        # to distinct kmers so that every kmer is used, at the lowest loss
        best = W.max(axis=1, keepdims=True)
        rows, cols = linear_sum_assignment(best - W)
        f = W.argmax(axis=1)
        f[rows] = cols
        pairs = [(h, int(f[h])) for h in range(n_haps)]
    else:
        # Symmetric: each kmer joins its best haplotype, except n_haps of them,
        # matched to distinct haplotypes so that every haplotype is extended
        best = W.max(axis=0, keepdims=True)
        rows, cols = linear_sum_assignment(best - W)
        g = W.argmax(axis=0)
        g[cols] = rows
        pairs = [(int(g[a]), a) for a in range(n_alleles)]

    # Additional haplotypes (only possible when ploidy > max(n_haps, n_alleles))
    total = W.sum()
    while len(pairs) < max_haps and total > 0:
        extra = [(W[h, a], h, a) for h in range(n_haps) for a in range(n_alleles)
                 if (h, a) not in pairs]
        if not extra:
            break
        w, h, a = max(extra)
        if w < min_extra_support * total:
            break
        pairs.append((h, a))
    return sorted(pairs)


def phase_haplotypes(R, w, n_alleles, ploidy, min_extra_support):
    """Reconstruct at most ``ploidy`` haplotypes over the heterozygous positions.

    Parameters
    ----------
    R, w : numpy.ndarray
        Reads matrix and weights (see :func:`reads_matrix`).
    n_alleles : list of int
        Number of candidate kmers of each heterozygous position.
    ploidy : int
        Maximal number of haplotypes.
    min_extra_support : float
        See :func:`best_pairs`.

    Returns
    -------
    tuple
        ``(haps, scores, n_unlinked, phase_conf)``:

        - ``haps[h, j]``: index of the kmer of haplotype h at het position j;
        - ``scores[h]``: share of the informative reads attributed to h;
        - ``n_unlinked``: positions that no read links to the previous ones
          (arbitrary phase);
        - ``phase_conf``: lowest share, over the phased positions, of the
          linking reads consistent with the chosen phase (1: no read
          contradicts the phase).
    """
    n_reads, n_het = R.shape
    haps = np.zeros((1, 0), dtype=int)
    S = np.zeros((n_reads, 1))   # agreement score of each read with each haplotype
    n_unlinked, confs = 0, []

    for j in range(n_het):
        # Weight of the reads of each haplotype carrying each candidate kmer
        X = (R[:, j][:, None] == np.arange(n_alleles[j])[None, :]).astype(float)
        W = (read_ownership(S) * w[:, None]).T @ X

        pairs = best_pairs(W, ploidy, min_extra_support)

        # Phase quality (only meaningful when there's a phase to choose)
        if haps.shape[0] > 1:
            total = W.sum()
            if total == 0:
                n_unlinked += 1
            else:
                confs.append(sum(W[h, a] for h, a in pairs) / total)

        # Extend haplotypes and reads' agreement scores
        parents = [h for h, _ in pairs]
        kmers = np.array([a for _, a in pairs])
        haps = np.column_stack([haps[parents], kmers])
        carried = R[:, j][:, None]
        S = S[:, parents] + np.where(carried < 0, 0, np.where(carried == kmers[None, :], 1, -1))

    # Final support of each haplotype
    support = (read_ownership(S) * w[:, None]).sum(axis=0)
    if support.sum() > 0:
        scores = support / support.sum()
    else:
        scores = np.full(haps.shape[0], 1 / haps.shape[0])
    phase_conf = min(confs) if confs else 1.0
    return haps, scores, n_unlinked, phase_conf


def phase_sample(conf, sample_kmers, id_sample, ploidies):
    """Phase one sample and store its true sequences in the table ``samples``.

    The keys ``n_TS``, ``seq_TS_<n>``, ``score_TS_<n>``, ``rel_score_TS_<n>``
    (haplotypes sorted by decreasing support) and :data:`PHASE_KEYS` replace
    the previous ones.

    Parameters
    ----------
    conf : dict
        Project configuration.
    sample_kmers : list of tuple
        Kmers of the sample (see :func:`_retrieve_kmers`).
    id_sample : int
        Sample identifier.
    ploidies : dict
        Ploidies from the metadata; default: ``ploidy`` of the configuration.
    """
    logs = conf["logs"]
    ploidy = ploidies.get(id_sample, conf.get("ploidy", -1))
    alleles, fallback_pos, n_multi_valid, over_pos = candidate_kmers(sample_kmers, ploidy)
    # Unknown ploidy: the minimal number of haplotypes explaining all valid kmers
    if ploidy <= 0:
        ploidy = max(len(a) for a in alleles.values())

    positions = sorted(alleles)
    missing_pos = sorted(set(range(positions[0], positions[-1] + 1)) - set(positions))
    if missing_pos:
        logs.log("Phase", f"Sample's ID {id_sample}: no kmer at position(s) {missing_pos}, skipped")
    if fallback_pos:
        logs.log("Phase", f"Sample's ID {id_sample}: no kmer predicted as valid at position(s) "
                          f"{fallback_pos}, most frequent kmer kept")
    if over_pos:
        logs.log("Phase", f"Sample's ID {id_sample}: more valid kmers than the ploidy ({ploidy}) at "
                          f"position(s) {over_pos}, only the {ploidy} most frequent kept")

    # Phasing of the heterozygous positions
    het_pos = [p for p in positions if len(alleles[p]) > 1]
    if het_pos:
        R, w = reads_matrix(_retrieve_reads(conf, id_sample), alleles, het_pos)
        haps, scores, n_unlinked, phase_conf = phase_haplotypes(
            R, w, [len(alleles[p]) for p in het_pos], ploidy, conf.get("min_extra_support", 0.2))
        if n_unlinked:
            logs.log("Phase", f"Sample's ID {id_sample}: {n_unlinked} heterozygous position(s) "
                              "not linked by any read, phase arbitrary")
    else:
        haps, scores, n_unlinked, phase_conf = np.zeros((1, 0), dtype=int), np.ones(1), 0, 1.0

    # Nucleotides of each haplotype
    col = {p: j for j, p in enumerate(het_pos)}
    sequences = ["".join(alleles[p][hap[col[p]] if p in col else 0][4] for p in positions)
                 for hap in haps]

    # Haplotypes by decreasing support
    order = sorted(range(len(sequences)), key=lambda i: -scores[i])
    sequences = [sequences[i] for i in order]
    scores = [float(scores[i]) for i in order]
    rel_scores = [s / scores[0] if scores[0] > 0 else 1 for s in scores]

    # Database
    project = conf["project_name"]
    conf["conn"].execute(f"""
        DELETE FROM samples
        WHERE id_sample=? AND project_name=?
          AND (key LIKE '%TS%' OR key IN ({", ".join("?" * len(PHASE_KEYS))}))
    """, (id_sample, project, *PHASE_KEYS))

    phase_stats = {
        "n_pos_no_valid": len(fallback_pos),
        "n_pos_multi_valid": n_multi_valid,
        "n_pos_over_ploidy": len(over_pos),
        "n_pos_unlinked": n_unlinked,
        "phase_conf": round(phase_conf, 4),
    }
    rows = [(id_sample, project, "n_TS", str(len(sequences)))]
    rows += [(id_sample, project, key, str(phase_stats[key])) for key in PHASE_KEYS]
    for n, (seq, score, rel_score) in enumerate(zip(sequences, scores, rel_scores, strict=True), start=1):
        rows += [(id_sample, project, f"seq_TS_{n}", str(seq)),
                 (id_sample, project, f"score_TS_{n}", str(round(score, 4))),
                 (id_sample, project, f"rel_score_TS_{n}", str(round(rel_score, 4)))]
    conf["conn"].executemany("INSERT INTO samples (id_sample, project_name, key, item) VALUES (?, ?, ?, ?)",
                             rows)


def reconstruct_phase(conf):
    """Phase all the samples of the project (see :func:`phase_sample`).

    A sample whose phasing fails is reported in the logs and skipped.

    Parameters
    ----------
    conf : dict
        Project configuration.
    """
    conf["logs"].log("Phase", f"Phasing kmers for project {conf['project_name']}")
    kmers = _retrieve_kmers(conf)
    ploidies = _retrieve_ploidies(conf)

    pb = ProgressBar(len(kmers), "Phasing kmers", enabled=conf.get("verbose", False))
    for id_sample, sample_kmers in kmers.items():
        pb.update()
        try:
            phase_sample(conf, sample_kmers, id_sample, ploidies)
        except Exception as error:  # noqa: BLE001  (one sample must not stop the others)
            conf["logs"].log("Phase", f"Failed for sample's ID {id_sample}: {error!r}")
    conf["conn"].commit()
    conf["logs"].log("Phase", "Done")


# Export
class Sample:
    """Data of a sample, gathered from the rows of the table ``samples``.

    Parameters
    ----------
    row : tuple
        A row of the table ``samples`` (``SELECT *``) of this sample, the
        first one (it gives the sample name and run).
    """

    def __init__(self, row):
        self.id_sample = row[0]
        self.sample_name = row[1]
        self.id_run = row[3] if row[3] is not None else ""
        self.population = ""
        self.ploidy = -1
        self.n_ts = -1
        self.phase_stats = {key: "" for key in PHASE_KEYS}
        self.scores = {}
        self.rel_scores = {}
        self.seqs = {}

    def add(self, row):
        """Store the value of a row (``key``, ``item``) of the table ``samples``."""
        key, value = row[5:7]
        if key == "population":
            self.population = value
        elif key == "n_TS":
            self.n_ts = int(value)
        elif key == "ploidy":
            try:
                self.ploidy = int(value)
            except (TypeError, ValueError):
                pass
        elif key in PHASE_KEYS:
            self.phase_stats[key] = value
        # TS are numbered from 1
        elif key.startswith("rel_score_TS_"):
            self.rel_scores[int(key.split("_")[-1])] = value
        elif key.startswith("score_TS_"):
            self.scores[int(key.split("_")[-1])] = value
        elif key.startswith("seq_TS_"):
            self.seqs[int(key.split("_")[-1])] = value

    def to_tsv(self):
        """Lines of the summary file (one per true sequence), each preceded by a newline."""
        return "".join(
            "\n" + "\t".join([
                str(self.id_sample), str(self.sample_name), str(self.population), str(self.id_run),
                str(self.ploidy), str(self.n_ts),
                *[str(self.phase_stats[key]) for key in PHASE_KEYS],
                str(self.scores.get(i, "")), str(self.rel_scores.get(i, "")),
                ungap(self.seqs.get(i, "")),
            ]) for i in range(1, self.n_ts + 1))


def read_samples(conf):
    """Gather the data of the project's samples.

    Returns
    -------
    dict
        ``{id_sample: Sample}``.
    """
    cursor = conf["conn"].execute(
        "SELECT * FROM samples WHERE project_name=? ORDER BY rowid", (conf["project_name"],))
    samples = {}
    for row in cursor:
        if row[0] not in samples:
            samples[row[0]] = Sample(row)
        samples[row[0]].add(row)
    return samples


#: Columns of the summary file.
SUMMARY_COLUMNS = ("id_sample", "sample_name", "population", "id_run", "ploidy", "n_TS",
                   *PHASE_KEYS, "score", "rel_score", "sequence")


def export_all(conf):
    """Export the true sequences of the project.

    Writes, in the results folder:

    - ``fasta/<sample_name>_id-<id_sample>.fas``: the true sequences of each
      sample (ungapped), with their scores and phasing statistics in the
      headers;
    - ``<project>_true-sequences-results.txt``: a tab separated summary with
      one line per true sequence (columns: :data:`SUMMARY_COLUMNS`).

    Parameters
    ----------
    conf : dict
        Project configuration.
    """
    conf["logs"].log("Export", f"Exporting all data for project {conf['project_name']}")
    samples = read_samples(conf)
    fasta_dir = os.path.join(conf["folder"], "fasta")
    create_dir(fasta_dir)

    summary_path = os.path.join(conf["folder"], f"{conf['project_name']}_true-sequences-results.txt")
    pb = ProgressBar(len(samples), "Exporting", enabled=conf.get("verbose", False))
    with open(summary_path, "w") as summary:
        summary.write("\t".join(SUMMARY_COLUMNS))
        for sample in samples.values():
            pb.update()
            if sample.n_ts <= 0:
                continue
            stats = "".join(f"_[{key}={sample.phase_stats[key]}]" for key in PHASE_KEYS)
            path = os.path.join(fasta_dir, f"{sample.sample_name}_id-{sample.id_sample}.fas")
            with open(path, "w") as fas:
                for n in range(1, sample.n_ts + 1):
                    fas.write(f">SEQ-{n}_[sample_id={sample.id_sample}]_[score={sample.scores.get(n, '')}]"
                              f"_[rel_score={sample.rel_scores.get(n, '')}]{stats}\n"
                              f"{ungap(sample.seqs.get(n, ''))}\n")
            summary.write(sample.to_tsv())
    conf["logs"].log("Export", "DONE")


def phase_and_export(conf):
    """Reconstruct the phase of the true sequences, then export them.

    See :func:`reconstruct_phase` and :func:`export_all`.
    """
    reconstruct_phase(conf)
    export_all(conf)
