"""Filters of the variants: size and BLAST.

See :mod:`madam.markov` for the Markov filter. A filtered variant is not
deleted: its flag is set to 0.
"""

import os
import tempfile
from concurrent.futures import ThreadPoolExecutor

from .fasta import write_fasta
from .utils import percent, run_command


def _count_variants(conf, id_run):
    """Return the number of variants of a run."""
    return conf["conn"].execute(
        "SELECT COUNT(*) FROM variants WHERE project_name=? AND id_run=?",
        (conf["project_name"], id_run)).fetchone()[0]


def size_filter(conf, id_run):
    """Flag (``size_filter = 0``) the variants of a run whose length is out of range.

    The bounds are ``size_min`` and ``size_max`` of the configuration (-1: no
    bound), compared to the length of the trimmed sequence. Done in SQL.

    Parameters
    ----------
    conf : dict
        Project configuration.
    id_run : int
        Run number.
    """
    conf["logs"].log("Filter", "Filtering on size")
    size_min, size_max = conf["size"]

    n_tot = _count_variants(conf, id_run)
    cursor = conf["conn"].execute(
        """UPDATE variants SET size_filter=0
        WHERE project_name=:project AND id_run=:run
          AND ((:min != -1 AND length(trimmed_seq) < :min)
            OR (:max != -1 AND length(trimmed_seq) > :max))""",
        {"project": conf["project_name"], "run": id_run, "min": size_min, "max": size_max})
    conf["conn"].commit()

    n_kept = n_tot - cursor.rowcount
    conf["logs"].log("Filter", f"Size filter : {n_kept}/{n_tot} variants kept ({percent(n_kept, n_tot)}%)")


def blast_hits(reference, sequences, evalue, n_jobs=1):
    """BLAST sequences against reference sequences.

    The queries are split in ``n_jobs`` chunks BLASTed in parallel (the hits of
    a query do not depend on the other queries). ``blastn`` is run with its
    default task (megablast: a hit requires a 28 bp exact word).

    Parameters
    ----------
    reference : str
        FASTA file of the reference sequence(s).
    sequences : list of (int, str)
        ``(identifier, sequence)`` pairs to BLAST.
    evalue : float
        Maximal e-value of a hit.
    n_jobs : int, optional
        Number of parallel ``blastn`` processes.

    Returns
    -------
    set of int
        Identifiers of the sequences with at least one hit.
    """
    n_jobs = max(1, n_jobs)
    with tempfile.TemporaryDirectory() as temp_dir:
        blast_db = os.path.join(temp_dir, "blast_db")
        run_command(["makeblastdb", "-in", reference, "-out", blast_db,
                     "-dbtype", "nucl", "-parse_seqids"])

        commands, outputs = [], []
        for i in range(n_jobs):
            chunk = sequences[i::n_jobs]
            if not chunk:
                continue
            query = os.path.join(temp_dir, f"sequences_{i}.fasta")
            output = os.path.join(temp_dir, f"blast_output_{i}.txt")
            write_fasta(query, chunk)
            commands.append(["blastn", "-db", blast_db, "-query", query, "-evalue", str(evalue),
                             "-outfmt", "6 qseqid", "-out", output])
            outputs.append(output)
        with ThreadPoolExecutor(max_workers=n_jobs) as pool:
            list(pool.map(run_command, commands))

        hits = set()
        for output in outputs:
            with open(output) as handle:
                hits.update(int(line) for line in handle if line.strip())
    return hits


def blast_filter(conf, id_run):
    """Flag (``blast_filter = 0``) the variants of a run without BLAST hit.

    The trimmed sequences are BLASTed against ``reference_sequences`` with
    the e-value threshold ``BLAST_eValue``; the variants without hit are
    flagged in SQL (temporary table of the hits).

    Parameters
    ----------
    conf : dict
        Project configuration.
    id_run : int
        Run number.
    """
    conn, logs = conf["conn"], conf["logs"]
    logs.log("Filter", "BLAST Filter")

    sequences = conn.execute(
        """SELECT id_sequence, trimmed_seq FROM variants
        WHERE project_name=? AND id_run=? ORDER BY id_sequence""",
        (conf["project_name"], id_run)).fetchall()

    logs.log("Filter", "Performing BLAST")
    hits = blast_hits(conf["reference_sequences"], sequences, conf["BLAST_eValue"],
                      conf.get("n_jobs", 1))

    conn.execute("CREATE TEMP TABLE IF NOT EXISTS blast_hits (id_sequence INTEGER PRIMARY KEY)")
    conn.execute("DELETE FROM temp.blast_hits")
    conn.executemany("INSERT INTO temp.blast_hits VALUES (?)", ((h,) for h in hits))
    cursor = conn.execute(
        """UPDATE variants SET blast_filter=0
        WHERE project_name=? AND id_run=?
          AND id_sequence NOT IN (SELECT id_sequence FROM temp.blast_hits)""",
        (conf["project_name"], id_run))
    conn.execute("DROP TABLE temp.blast_hits")
    conn.commit()

    n_tot = len(sequences)
    n_kept = n_tot - cursor.rowcount
    logs.log("Filter", f"BLAST filter : {n_kept}/{n_tot} variants kept ({percent(n_kept, n_tot)}%)")
