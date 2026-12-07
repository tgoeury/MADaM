"""Assignment of the raw reads to the samples and trimming of tags/primers."""

import re

from .iupac import replace_iupac
from .progress import ProgressBar
from .utils import percent

_COMPLEMENT = str.maketrans("ATCG", "TAGC")

#: Regular expression of the insert (the ``read`` element of the MID_pattern).
READ_REGEX = "[ATCGN-]*"


def sample_pattern(conf, id_sample):
    """Build the regular expression matching the reads of a sample.

    The ``MID_pattern`` of the configuration (ex:
    ``tag_f-primer_f-read-*primer_r-*tag_r``) is a dash-separated list of
    metadata columns: each one is replaced by the sample's value (``*``:
    reverse complement), IUPAC codes are translated, and ``read`` matches the
    insert.

    Parameters
    ----------
    conf : dict
        Project configuration.
    id_sample : int
        Sample identifier.

    Returns
    -------
    str
        Ex: ``"ACGTAGG(A|G)...[ATCGN-]*...CGTA"``.

    Raises
    ------
    KeyError
        If a column of the pattern has no value for the sample.
    """
    regex = ""
    for elem in (e for e in conf["pattern"].split("-") if e):
        if elem == "read":
            regex += READ_REGEX
            continue

        reverse = elem.startswith("*")
        if reverse:
            elem = elem[1:]

        row = conf["conn"].execute(
            "SELECT item FROM samples WHERE id_sample=? AND key=?", (id_sample, elem)).fetchone()
        if row is None:
            raise KeyError(f"No value for '{elem}' (MID_pattern) in the metadata of sample {id_sample}")
        item = row[0]

        regex += replace_iupac(item[::-1]).translate(_COMPLEMENT) if reverse else replace_iupac(item)
    return regex


def literal_prefix(pattern):
    """Return the literal prefix of a regular expression.

    The prefix stops at the first special character; a character followed by a
    quantifier is excluded. Every string matched by the pattern (anchored at
    the start) begins with this prefix.

    Examples
    --------
    >>> literal_prefix("AACG(A|G)[ATCGN-]*TGG")
    'AACG'
    """
    for i, char in enumerate(pattern):
        if char in "*+?{":
            return pattern[:max(i - 1, 0)]
        if char in "([.\\|^$)":
            return pattern[:i]
    return pattern


def match_reads(pattern, reads):
    """Return the indexes of the reads matching a pattern (at their start).

    Parameters
    ----------
    pattern : str
        Regular expression (see :func:`sample_pattern`).
    reads : list of (int, str)
        ``(n_obs, sequence)`` pairs.

    Returns
    -------
    list of int
    """
    match = re.compile(pattern).match
    return [i for i, read in enumerate(reads) if match(read[1])]


def trim_reads(matched, pattern):
    """Remove the tags and primers of reads, and dereplicate them.

    The parts of the pattern before and after the insert (``READ_REGEX``) are
    removed from the start and the end of each read.

    Parameters
    ----------
    matched : list of (int, str)
        ``(n_obs, sequence)`` pairs of the reads of a sample.
    pattern : str
        The sample's pattern.

    Returns
    -------
    dict
        ``{trimmed sequence: n_obs}``, in order of first appearance.
    """
    split_forward = re.compile("^" + pattern.split("[")[0]).split
    split_reverse = re.compile(pattern.split("]")[-1][1:] + "$").split

    res = {}
    for n_obs, seq in matched:
        trimmed = split_reverse(split_forward(seq)[-1])[0]
        res[trimmed] = res.get(trimmed, 0) + n_obs
    return res


def assign_and_trim(conf, id_run):
    """Assign the reads of a run to the samples and store the trimmed variants.

    Each read is assigned to the first sample (by ``id_sample``) whose pattern
    it matches, then removed from the pool. The trimmed sequences of each
    sample are dereplicated and stored in the table ``variants`` (with all the
    filter flags set to 1); the previous variants of the run are replaced.

    To avoid testing every read against every pattern, the reads are indexed
    by their first ``k`` characters, ``k`` being the length of the shortest
    literal prefix (tag + primer) of the patterns: only the reads sharing a
    sample's prefix are tested with its regular expression. The result is the
    same as testing them all.

    Parameters
    ----------
    conf : dict
        Project configuration.
    id_run : int
        Run number.
    """
    conn, project, logs = conf["conn"], conf["project_name"], conf["logs"]
    logs.log("Filters", "Trimming tags and primers, assigning sequences")

    conn.execute("DELETE FROM variants WHERE project_name=? AND id_run=?", (project, id_run))

    samples = [row[0] for row in conn.execute(
        """SELECT DISTINCT id_sample FROM samples
        WHERE project_name=? AND id_run=? ORDER BY id_sample""", (project, id_run))]
    patterns = {id_sample: sample_pattern(conf, id_sample) for id_sample in samples}

    reads = conn.execute(
        """SELECT n_obs, raw_sequence FROM sequences
        WHERE project_name=? AND id_run=? ORDER BY id_sequence""", (project, id_run)).fetchall()

    # Index of the reads by prefix
    prefixes = {id_sample: literal_prefix(p) for id_sample, p in patterns.items()}
    k = min((len(p) for p in prefixes.values()), default=0)
    buckets = {}
    if k > 0:
        for i, (_, seq) in enumerate(reads):
            buckets.setdefault(seq[:k], []).append(i)
    assigned = [False] * len(reads)

    pb = ProgressBar(len(samples), "Assigning sequences", enabled=conf.get("verbose", False))
    rows = []
    for id_sample in samples:
        pb.update()
        pattern = patterns[id_sample]
        match = re.compile(pattern).match
        candidates = buckets.get(prefixes[id_sample][:k], []) if k > 0 else range(len(reads))
        pos = [i for i in candidates if not assigned[i] and match(reads[i][1])]
        if not pos:
            continue
        for i in pos:
            assigned[i] = True

        # Reads in reverse order, as in the original implementation (this sets
        # the order, hence the ids, of the variants)
        trimmed = trim_reads([reads[i] for i in reversed(pos)], pattern)
        rows += [(id_sample, project, id_run, n_obs, seq) for seq, n_obs in trimmed.items()]

    conn.executemany(
        """INSERT INTO variants (id_sample, project_name, id_run, n_obs, trimmed_seq,
                                 size_filter, blast_filter, markov_filter)
        VALUES (?, ?, ?, ?, ?, 1, 1, 1)""", rows)
    conn.commit()

    n_assigned = sum(assigned)
    logs.log("Filter", f"{n_assigned}/{len(reads)} unique sequences assigned "
                       f"({percent(n_assigned, len(reads))}%)")
