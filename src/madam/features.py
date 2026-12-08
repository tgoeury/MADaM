"""Features extraction.

For each sample and kmer position, the kmers are sorted by decreasing number
of reads; the ``max_var`` most frequent ones are added one by one to the set
of "true sequences" (TS). After each addition, the residuals of the other
reads (positions explained by none of the TS) are described by their standard
deviation and mean by column (position) and by row (read). These statistics,
their variations since the previous addition, and the frequency of the kmer
are its features.

The computation works on the unique kmers weighted by their number of reads
instead of a matrix with one row per read, but it gives exactly the values of
the original implementation (see ``tests/legacy_reference.py``), including
its particular cases.
"""

import warnings

import numpy as np

from .progress import ProgressBar
from .utils import percent

#: Columns of the features array (and of the table ``assign_stats``).
FEATURES = ("id_kmer", "frequency", "sd_byCol", "sd_byRow", "delta_sd_byCol", "delta_sd_byRow",
            "mean_byCol", "mean_byRow", "delta_mean_byCol", "delta_mean_byRow")


def _residual_stats(res_arr):
    """Statistics of a residual array, as computed by the original code.

    Returns ``(SD by column, SD by row, mean by column, mean by row)``. Note
    that the sums by column are divided by the number of columns and the sums
    by row by the number of rows.
    """
    res_col = np.sum(res_arr, axis=0) / res_arr.shape[1]
    res_row = np.sum(res_arr, axis=1) / res_arr.shape[0]
    return np.std(res_col, ddof=1), np.std(res_row, ddof=1), np.mean(res_col), np.mean(res_row)


def residual_features(explained, weights, is_ts):
    """Residual statistics of the reads that are not true sequences.

    Parameters
    ----------
    explained : numpy.ndarray of bool, shape (n_kmers, length)
        ``explained[k, c]``: position ``c`` of kmer ``k`` is identical in at
        least one true sequence.
    weights : numpy.ndarray of int, shape (n_kmers,)
        Number of reads of each kmer.
    is_ts : numpy.ndarray of bool, shape (n_kmers,)
        Whether each kmer is a true sequence.

    Returns
    -------
    tuple of float
        ``(SD by column, SD by row, mean by column, mean by row)`` of the
        residual matrix (one row per read that is not a TS, 1 where the
        position is not explained). As in the original implementation, if no
        read remains the residuals are an array of -1 (``np.invert`` of 0), and
        if a single read remains it is duplicated into a (2, 1, length) array.
        NaN when a standard deviation has less than 2 values.
    """
    keep = ~is_ts
    w = weights[keep]
    n_rows = int(w.sum())
    length = explained.shape[1]

    if n_rows == 0:
        return _residual_stats(np.invert(np.zeros((2, length), dtype=int)) * 1)
    if n_rows == 1:
        row = explained[keep][w > 0][0]
        return _residual_stats(np.invert(np.array([[row]] * 2)) * 1)

    residuals = ~explained[keep]
    # Exact integer sums, then the same divisions as the original code; the
    # rows are replicated (np.repeat) so that np.std sees the same values in
    # the same order.
    res_col = (w.astype(np.int64) @ residuals.astype(np.int64)) / length
    res_row = np.repeat(residuals.sum(axis=1) / n_rows, w)
    return np.std(res_col, ddof=1), np.std(res_row, ddof=1), np.mean(res_col), np.mean(res_row)


def _encode(seqs):
    """Encode equal-length sequences as a (n_seqs, length) uint8 array."""
    length = len(seqs[0])
    if any(len(s) != length for s in seqs):
        raise ValueError("The kmers of a position must have the same length (aligned sequences)")
    return np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(len(seqs), length)


def position_features(kmers, max_var):
    """Features of the kmers of one sample and position.

    Parameters
    ----------
    kmers : list of (str, int, int)
        ``(aligned_seq, id_kmer, n_obs)`` of the unique kmers of the position,
        in database order (it breaks the ties between equal counts).
    max_var : int
        Number of most frequent kmers to describe.

    Returns
    -------
    numpy.ndarray, shape (min(max_var, n_kmers), 10)
        One row per kmer, columns as in :data:`FEATURES`; NaN are replaced by 0.
    """
    seqs = [k[0] for k in kmers]
    weights = np.array([k[2] for k in kmers], dtype=np.int64)
    n_reads = int(weights.sum())
    chars = _encode(seqs)

    # Most frequent kmers (stable sort: ties keep the database order)
    mfv = sorted(range(len(kmers)), key=lambda i: kmers[i][2], reverse=True)[:max_var]

    explained = np.zeros(chars.shape, dtype=bool)
    ts_strings = set()
    rows, prev = [], None
    for idx in mfv:
        explained |= chars == chars[idx]
        ts_strings.add(seqs[idx])
        is_ts = np.array([s in ts_strings for s in seqs], dtype=bool)
        stats = residual_features(explained, weights, is_ts)
        deltas = (0, 0, 0, 0) if prev is None else tuple(p - s for p, s in zip(prev, stats, strict=True))
        rows.append([kmers[idx][1], kmers[idx][2] / n_reads,
                     stats[0], stats[1], deltas[0], deltas[1],
                     stats[2], stats[3], deltas[2], deltas[3]])
        prev = stats

    features = np.array(rows, dtype=float)
    np.nan_to_num(x=features, copy=False, nan=0)
    return features


def sample_features(conf, id_sample, id_run):
    """Features of all the kmers positions of a sample.

    Returns
    -------
    list of tuple
        Rows to insert in the table ``assign_stats``.
    """
    cursor = conf["conn"].execute(
        """SELECT aligned_seq, id_kmer, pos_kmer, n_obs FROM kmers
        WHERE id_sample=? ORDER BY id_kmer""", (id_sample,))

    by_position = {}
    for seq, id_kmer, pos, n_obs in cursor:
        if seq is None:
            continue
        kmers = by_position.setdefault(pos, [])
        if seq:
            kmers.append((seq, id_kmer, n_obs))

    rows = []
    for kmers in by_position.values():
        if kmers:
            for feat in position_features(kmers, min(conf["max_var"], len(kmers))):
                rows.append((id_sample, conf["project_name"], id_run, int(feat[0]), *feat[1:].tolist()))
    return rows


def reads_per_sample(conf):
    """Count the reads passing the filters of each sample of the project (SQL).

    Returns
    -------
    dict
        ``{id_sample: n_reads}``.
    """
    cursor = conf["conn"].execute(
        """SELECT id_sample, SUM(n_obs) FROM variants
        WHERE project_name=? AND size_filter=1 AND blast_filter=1 AND markov_filter=1
        GROUP BY id_sample""", (conf["project_name"],))
    return dict(cursor.fetchall())


def extract_features(conf):
    """Compute the features of the kmers of all the samples of the project.

    The samples with ``T1_Galan`` reads or less (passing the filters) are
    skipped. The previous features of the project are replaced.

    Parameters
    ----------
    conf : dict
        Project configuration.
    """
    conn, logs = conf["conn"], conf["logs"]
    logs.log("Features", f"Computing features for project {conf['project_name']}")

    conn.execute("DELETE FROM assign_stats WHERE project_name=?", (conf["project_name"],))
    samples = conn.execute(
        """SELECT DISTINCT id_sample, id_run FROM variants
        WHERE project_name=? AND id_sample IS NOT NULL ORDER BY id_sample""",
        (conf["project_name"],)).fetchall()
    n_reads = reads_per_sample(conf)

    n_success = 0
    pb = ProgressBar(len(samples), "Computing features", enabled=conf.get("verbose", False))
    columns = ", ".join(("id_sample", "project_name", "id_run") + FEATURES)
    with warnings.catch_warnings():
        # Degrees of freedom <= 0 (single column or row): NaN, replaced by 0
        warnings.simplefilter("ignore", category=RuntimeWarning)
        for id_sample, id_run in samples:
            pb.update()
            if n_reads.get(id_sample, 0) <= conf["T1_galan"]:
                continue
            rows = sample_features(conf, id_sample, id_run)
            if rows:
                n_success += 1
                conn.executemany(f"INSERT INTO assign_stats ({columns}) VALUES ({', '.join('?' * 13)})", rows)
    conn.commit()

    logs.log("Features", f"Computed features for {n_success}/{len(samples)} samples "
                         f"({percent(n_success, len(samples))}%), based on config's T1 Galan ({conf['T1_galan']})")
