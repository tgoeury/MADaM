"""Loading of a run: samples' metadata (CSV) and raw reads (FASTA)."""

import os
from collections import Counter

import pandas as pd

from .fasta import iter_fasta


def next_sample_id(conn):
    """Return the next free ``id_sample``.

    The table ``samples`` is in a long format (one row per sample and
    metadata column), so ``id_sample`` has no UNIQUE constraint and must be
    computed manually. Ids are unique across projects and runs.
    """
    max_id = conn.execute("SELECT MAX(id_sample) FROM samples").fetchone()[0]
    return 1 if max_id is None else max_id + 1


def load_metadata(conf, metadata_path, id_run, sep=";"):
    """Load the samples' metadata of a run into the table ``samples``.

    The table is in a long format: one row ``(id_sample, sample_name, key,
    item)`` per sample and column of the file, except ``sample_name``. The
    previous metadata loaded from the same file for this project and run are
    replaced.

    Parameters
    ----------
    conf : dict
        Project configuration (see :func:`madam.config.read_config`).
    metadata_path : str
        Delimited text file with a header; it must have a ``sample_name``
        column and the columns named in the ``MID_pattern``.
    id_run : int
        Run number.
    sep : str, optional
        Column delimiter.
    """
    conn, project, logs = conf["conn"], conf["project_name"], conf["logs"]
    src = os.path.basename(metadata_path)
    logs.log("Samples", f"Loading samples for run {id_run}")

    logs.log("Samples", f"Deleting previous data for run {id_run}")
    conn.execute("DELETE FROM samples WHERE src=? AND project_name=? AND id_run=?",
                 (src, project, id_run))

    table = pd.read_table(metadata_path, sep=sep)
    logs.log("Samples", f"Read {table.shape[0]} samples data from {metadata_path}")

    id_sample = next_sample_id(conn)
    rows = []
    for record in table.to_dict(orient="records"):
        for key, value in record.items():
            if key != "sample_name":
                rows.append((id_sample, str(record["sample_name"]), key, str(value),
                             project, id_run, src))
        id_sample += 1

    conn.executemany(
        """INSERT INTO samples (id_sample, sample_name, key, item, project_name, id_run, src)
        VALUES (?, ?, ?, ?, ?, ?, ?)""", rows)
    conn.commit()
    logs.log("Samples", f"Database updated with file {metadata_path}, "
                        f"{table.shape[0]} samples data loaded in the database")


def load_reads(conf, fasta_path, id_run):
    """Load the raw reads of a run into the table ``sequences``, dereplicated.

    One row is stored per unique sequence, with its number of observations
    (``n_obs``), in order of first appearance. The previous reads loaded from
    the same file for this project and run are replaced.

    Parameters
    ----------
    conf : dict
        Project configuration.
    fasta_path : str
        FASTA file of the raw reads (tags and primers included).
    id_run : int
        Run number.
    """
    conn, project, logs = conf["conn"], conf["project_name"], conf["logs"]
    src = os.path.basename(fasta_path)
    logs.log("Reads", f"Loading {fasta_path} reads in the database")

    logs.log("Reads", f"Deleting previous data for run {id_run}")
    conn.execute("DELETE FROM sequences WHERE src=? AND project_name=? AND id_run=?",
                 (src, project, id_run))

    counts = Counter(record.seq for record in iter_fasta(fasta_path))
    conn.executemany(
        """INSERT INTO sequences (raw_sequence, src, id_run, project_name, n_obs)
        VALUES (?, ?, ?, ?, ?)""",
        ((seq, src, id_run, project, n_obs) for seq, n_obs in counts.items()))
    conn.commit()
    logs.log("Reads", f"{sum(counts.values())} sequences / {len(counts)} unique sequences "
                      f"read from {fasta_path} and loaded in the database")


def load_raw_data(conf, fasta_path, metadata_path, id_run, sep=";"):
    """Load the metadata and the raw reads of a run.

    See :func:`load_metadata` and :func:`load_reads`.
    """
    load_metadata(conf, metadata_path, id_run, sep)
    load_reads(conf, fasta_path, id_run)
