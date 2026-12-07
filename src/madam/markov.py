"""Markov filter.

Keep the variants whose nucleotide transitions are the closest to those of the
project's mask sequences.
"""

import numpy as np

from .fasta import ungap
from .progress import ProgressBar
from .utils import percent

# Order of the rows/columns of the transition matrices: A, T, C, G
_NT_CODES = str.maketrans("ATCG", "\x00\x01\x02\x03")


def transition_matrix(seqs):
    """First order transition matrix of ungapped DNA sequences.

    Parameters
    ----------
    seqs : iterable of str
        Sequences made of ``ATCGatcg`` only.

    Returns
    -------
    numpy.ndarray
        4x4 matrix (rows and columns in the order A, T, C, G) of the
        transition frequencies from a nucleotide (row) to the next one
        (column). Rows of nucleotides without any transition are NaN.
    """
    counts = np.zeros(16)
    for seq in seqs:
        codes = np.frombuffer(seq.upper().translate(_NT_CODES).encode("ascii"), dtype=np.uint8)
        if codes.size > 1:
            counts += np.bincount(codes[:-1] * 4 + codes[1:], minlength=16)
    counts = counts.reshape(4, 4)
    with np.errstate(divide="ignore", invalid="ignore"):
        return (counts.T / counts.sum(axis=1)).T


def read_masks(path):
    """Read a mask file and compute the transition matrix of each label.

    Parameters
    ----------
    path : str
        Tab separated file with a header; first column: label, second column:
        sequence (gaps allowed).

    Returns
    -------
    dict
        ``{label: transition matrix}``, labels in order of first appearance.
    """
    seqs = {}
    with open(path) as handle:
        for line in handle.readlines()[1:]:
            fields = line.rstrip("\r\n").split("\t")
            seqs.setdefault(fields[0], []).append(ungap(fields[1]))
    return {label: transition_matrix(set(s)) for label, s in seqs.items()}


def chi2(mat1, mat2):
    """Chi-squared statistic of ``mat1`` against the expected matrix ``mat2``.

    NaN if ``mat2`` has a null transition or if a row of ``mat1`` is NaN.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        return sum(sum(((mat1 - mat2) ** 2) / mat2))


def closest_label(seq, masks):
    """Label whose transition matrix is the closest (chi-squared) to the sequence's.

    Parameters
    ----------
    seq : str
        DNA sequence (gaps are removed).
    masks : dict
        ``{label: transition matrix}`` (see :func:`read_masks`).

    Returns
    -------
    str
        The label with the lowest chi-squared statistic. NaN statistics are
        not ordered: as in the original implementation, the sort keeps the
        labels' order when the comparisons fail.
    """
    target = transition_matrix([ungap(seq)])
    comp = [[chi2(target, mat), label] for label, mat in masks.items()]
    return sorted(comp, key=lambda x: x[0])[0][1]


def markov_filter(conf, id_run):
    """Flag (``markov_filter = 0``) the variants of a run not labeled as the project.

    Each trimmed sequence gets the label of the closest mask (see
    :func:`closest_label`); it is kept if this label is the project name.

    Parameters
    ----------
    conf : dict
        Project configuration (``mask_sequences``: mask file).
    id_run : int
        Run number.
    """
    conn, logs = conf["conn"], conf["logs"]
    logs.log("Filter", "Markov Filter")

    sequences = conn.execute(
        """SELECT id_sequence, trimmed_seq FROM variants
        WHERE project_name=? AND id_run=? ORDER BY id_sequence""",
        (conf["project_name"], id_run)).fetchall()
    masks = read_masks(conf["mask_sequences"])

    pb = ProgressBar(len(sequences), "Markov filter", enabled=conf.get("verbose", False))
    rejected = []
    for id_sequence, seq in sequences:
        pb.update()
        if seq is not None and closest_label(seq, masks) != conf["project_name"]:
            rejected.append((id_sequence,))

    conn.executemany("UPDATE variants SET markov_filter=0 WHERE id_sequence=?", rejected)
    conn.commit()

    n_tot = len(sequences)
    n_kept = n_tot - len(rejected)
    logs.log("Filter", f"Markov filter : {n_kept}/{n_tot} sequences kept ({percent(n_kept, n_tot)}%)")
