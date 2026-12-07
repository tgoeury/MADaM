"""Alignment of the variants of each sample with MAFFT."""

import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

from .fasta import read_fasta, write_fasta
from .progress import ProgressBar


def align_sequences(sequences):
    """Align sequences with MAFFT (default options).

    Parameters
    ----------
    sequences : list of (int, str)
        ``(identifier, sequence)`` pairs.

    Returns
    -------
    list of FastaRecord
        Aligned records (MAFFT writes lower case nucleotides), in the input
        order; the header is the identifier. Empty if MAFFT fails (ex: no
        sequence).

    Raises
    ------
    FileNotFoundError
        If ``mafft`` is not installed.
    """
    with tempfile.TemporaryDirectory() as temp_dir:
        query = os.path.join(temp_dir, "sequences.fasta")
        aligned = query + ".aligned"
        write_fasta(query, sequences)
        with open(aligned, "w") as out:
            subprocess.run(["mafft", query], stdout=out, stderr=subprocess.DEVNULL)
        return read_fasta(aligned)


def align_samples(conf, id_run):
    """Align the variants of each sample of a run, store the aligned sequences.

    Only the variants passing the filters are aligned (one alignment per
    sample). The alignments are run in parallel (``n_jobs``).

    Parameters
    ----------
    conf : dict
        Project configuration.
    id_run : int
        Run number.
    """
    conn = conf["conn"]
    conf["logs"].log("Filter", "Aligning sequences")

    samples = [row[0] for row in conn.execute(
        """SELECT DISTINCT id_sample FROM variants
        WHERE project_name=? AND id_run=? AND id_sample IS NOT NULL
        ORDER BY id_sample""", (conf["project_name"], id_run))]

    to_align = []
    for id_sample in samples:
        seqs = conn.execute(
            """SELECT id_sequence, trimmed_seq FROM variants
            WHERE id_sample=? AND size_filter=1 AND blast_filter=1 AND markov_filter=1
            ORDER BY id_sequence""", (id_sample,)).fetchall()
        if seqs:
            to_align.append(seqs)

    pb = ProgressBar(len(to_align), "Aligning sequences", enabled=conf.get("verbose", False))
    with ThreadPoolExecutor(max_workers=max(1, conf.get("n_jobs", 1))) as pool:
        for aligned in pool.map(align_sequences, to_align):
            pb.update()
            conn.executemany("UPDATE variants SET aligned_seq=? WHERE id_sequence=?",
                             ((rec.seq, int(rec.header)) for rec in aligned))
    conn.commit()
