"""Splitting of the aligned sequences into kmers (fragments).

Long sequences are cut into fragments of about ``fragment_size`` bp, all the
fragments of a sample having the same size. The classification works on the
fragments ("kmers"), and the phasing (:mod:`madam.phase`) reassembles them.
With ``fragment_size = -1`` the whole aligned sequence is one kmer.
"""

import math

from .progress import ProgressBar


def fragment_layout(frag_size, len_seq):
    """Compute the number and size of the fragments of an aligned sequence.

    Parameters
    ----------
    frag_size : int
        Target size (``fragment_size`` of the configuration), -1: no splitting.
    len_seq : int
        Length of the aligned sequences of the sample.

    Returns
    -------
    (int, int)
        ``(n_frags, size)``: ``n_frags = ceil(len_seq / frag_size)`` fragments
        of ``ceil(len_seq / n_frags)`` bp, so that all fragments have about the
        same size (the last one may be shorter).
    """
    if frag_size == -1:
        return 1, len_seq
    n_frags = math.ceil(len_seq / frag_size)
    return n_frags, math.ceil(len_seq / n_frags)


def sample_kmers(rows, frag_size, project, id_run, kmer_id):
    """Split the aligned sequences of one sample into kmers.

    Parameters
    ----------
    rows : list of (int, int, int, str)
        ``(id_sequence, id_sample, n_obs, aligned_seq)`` of the sample, the
        first row giving the fragment layout.
    frag_size : int
        ``fragment_size`` of the configuration.
    project : str
        Project name.
    id_run : int
        Run number.
    kmer_id : int
        Last used kmer identifier.

    Returns
    -------
    tuple
        ``(last kmer id, fragment size, rows of the table kmers, rows of the
        table kmers_seq)``. A kmer's ``n_obs`` is the sum of the ``n_obs`` of
        the sequences carrying it; the ids are given in order of first
        appearance (deterministic).
    """
    n_frags, size = fragment_layout(frag_size, len(rows[0][3]))
    id_sample = rows[0][1]

    kmer_rows, link_rows = [], []
    for pos in range(n_frags):
        start, stop = size * pos, size * (pos + 1)
        kmers = {}  # kmer -> [id_kmer, n_obs]
        for id_sequence, _, n_obs, aligned_seq in rows:
            kmer = aligned_seq[start:stop]
            entry = kmers.get(kmer)
            if entry is None:
                kmer_id += 1
                entry = kmers[kmer] = [kmer_id, 0]
            entry[1] += n_obs
            link_rows.append((project, id_sample, id_run, id_sequence, entry[0], pos, n_frags, n_obs, kmer))
        kmer_rows += [(id_sample, project, id_run, id_kmer, pos, n_frags, count, kmer)
                      for kmer, (id_kmer, count) in kmers.items()]
    return kmer_id, size, kmer_rows, link_rows


def split_into_kmers(conf, id_run):
    """Split the aligned variants of a run into kmers.

    The variants passing the filters are cut into kmers, stored in the table
    ``kmers`` (unique kmers per sample and position, with their number of
    reads) and ``kmers_seq`` (kmer carried by each variant at each position,
    used for the phasing). The previous kmers of the run are replaced; the
    kmer ids continue after the current maximum (other runs or projects).

    Parameters
    ----------
    conf : dict
        Project configuration.
    id_run : int
        Run number.
    """
    conn, project, logs = conf["conn"], conf["project_name"], conf["logs"]
    logs.log("Long reads", f"Splitting long reads into {conf['frag_size']} bp fragments")

    logs.log("Long reads", f"Deleting previous data for run {id_run}")
    conn.execute("DELETE FROM kmers WHERE project_name=? AND id_run=?", (project, id_run))
    conn.execute("DELETE FROM kmers_seq WHERE project_name=? AND id_run=?", (project, id_run))

    samples = [row[0] for row in conn.execute(
        """SELECT DISTINCT id_sample FROM variants
        WHERE project_name=? AND id_run=? ORDER BY id_sample""", (project, id_run))]
    kmer_id = conn.execute("SELECT MAX(id_kmer) FROM kmers").fetchone()[0] or 0

    pb = ProgressBar(len(samples), "Cutting into Kmers", enabled=conf.get("verbose", False))
    frag_sizes = []
    for id_sample in samples:
        pb.update()
        rows = conn.execute(
            """SELECT id_sequence, id_sample, n_obs, aligned_seq FROM variants
            WHERE id_sample=? AND project_name=? AND id_run=?
              AND size_filter=1 AND blast_filter=1 AND markov_filter=1
              AND aligned_seq IS NOT NULL
            ORDER BY id_sequence""", (id_sample, project, id_run)).fetchall()
        if not rows:
            continue
        kmer_id, size, kmer_rows, link_rows = sample_kmers(
            rows, conf["frag_size"], project, id_run, kmer_id)
        conn.executemany("INSERT INTO kmers VALUES (?, ?, ?, ?, ?, ?, ?, ?)", kmer_rows)
        conn.executemany("INSERT INTO kmers_seq VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)", link_rows)
        frag_sizes.append(size)
    conn.commit()

    if frag_sizes:
        logs.log("Long reads", "Done, kmer size has been adapted to reads lengths. min/avg/max : "
                               f"{min(frag_sizes)}/{round(sum(frag_sizes) / len(frag_sizes), 0)}/{max(frag_sizes)}")
    else:
        logs.log("Long reads", "No aligned sequence passing the filters")
