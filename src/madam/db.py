"""SQLite database: schema and connection."""

import os
import sqlite3

from .utils import create_dir

#: Tables of the database (see docs/algorithm.md for the description of the columns).
SCHEMA = """
    CREATE TABLE IF NOT EXISTS projects (
        id_project INTEGER PRIMARY KEY,
        project_name text,
        id_config INTEGER
    );

    CREATE TABLE IF NOT EXISTS sequences (
        id_sequence INTEGER PRIMARY KEY,
        project_name text,
        id_run INTEGER,
        n_obs INTEGER,
        raw_sequence text,
        src text
    );

    CREATE TABLE IF NOT EXISTS variants (
        id_sequence INTEGER PRIMARY KEY,
        id_sample INTEGER,
        project_name text,
        id_run INTEGER,
        n_obs INTEGER,
        trimmed_seq text,
        aligned_seq text,
        size_filter INTEGER,
        blast_filter INTEGER,
        markov_filter INTEGER
    );

    CREATE TABLE IF NOT EXISTS kmers (
        id_sample INTEGER,
        project_name text,
        id_run INTEGER,
        id_kmer INTEGER PRIMARY KEY,
        pos_kmer INTEGER,
        n_frags INTEGER,
        n_obs INTEGER,
        aligned_seq text
    );

    CREATE TABLE IF NOT EXISTS kmers_seq (
        project_name text,
        id_sample INTEGER,
        id_run INTEGER,
        id_sequence INTEGER,
        id_kmer INTEGER,
        pos_kmer INTEGER,
        n_frags INTEGER,
        n_obs INTEGER,
        aligned_seq text
    );

    CREATE TABLE IF NOT EXISTS samples (
        id_sample INTEGER,
        sample_name text,
        project_name text,
        id_run INTEGER,
        src text,
        key text,
        item text
    );

    CREATE TABLE IF NOT EXISTS assign_stats (
        id_sample INTEGER,
        project_name text,
        id_run INTEGER,
        id_kmer INTEGER PRIMARY KEY,
        frequency REAL,
        sd_byCol REAL,
        sd_byRow REAL,
        delta_sd_byCol REAL,
        delta_sd_byRow REAL,
        mean_byCol REAL,
        mean_byRow REAL,
        delta_mean_byCol REAL,
        delta_mean_byRow REAL,
        pred INTEGER,
        proba REAL,
        true_label INTEGER
    );

    CREATE TABLE IF NOT EXISTS tSNE_statistics(
        tSNE_id,
        project_name INTEGER,
        key text,
        value text
    );

    CREATE TABLE IF NOT EXISTS tSNE_results(
        tSNE_id INTEGER,
        project_name text,
        id_sequence INTEGER,
        axis1 REAL,
        axis2 REAL
    );

    CREATE TABLE IF NOT EXISTS replicates (
        id_sample_1 INTEGER,
        id_sample_2 INTEGER,
        id_replicates INTEGER PRIMARY KEY,
        project_name text,
        match INTEGER
    );
"""

#: Indexes on the columns used in the WHERE / JOIN clauses of the pipeline. They
#: are (re)created at each connection, so that databases created by older
#: versions of MADaM also benefit from them.
INDEXES = """
    CREATE INDEX IF NOT EXISTS idx_samples_project_run ON samples (project_name, id_run);
    CREATE INDEX IF NOT EXISTS idx_samples_sample_key ON samples (id_sample, key);
    CREATE INDEX IF NOT EXISTS idx_sequences_project_run ON sequences (project_name, id_run);
    CREATE INDEX IF NOT EXISTS idx_variants_project_run ON variants (project_name, id_run);
    CREATE INDEX IF NOT EXISTS idx_variants_sample ON variants (id_sample);
    CREATE INDEX IF NOT EXISTS idx_kmers_sample ON kmers (id_sample, pos_kmer);
    CREATE INDEX IF NOT EXISTS idx_kmers_project_run ON kmers (project_name, id_run);
    CREATE INDEX IF NOT EXISTS idx_kmers_seq_sample ON kmers_seq (id_sample, project_name);
    CREATE INDEX IF NOT EXISTS idx_kmers_seq_project_run ON kmers_seq (project_name, id_run);
    CREATE INDEX IF NOT EXISTS idx_assign_stats_project ON assign_stats (project_name);
    CREATE INDEX IF NOT EXISTS idx_tsne_results_id ON tSNE_results (tSNE_id);
    CREATE INDEX IF NOT EXISTS idx_tsne_statistics_id ON tSNE_statistics (tSNE_id, key);
"""


def open_database(path, logs=None):
    """Open (and create if needed) a MADaM database.

    The parent directory, the tables and the indexes are created if they do
    not exist, so this also upgrades databases created by older versions.

    Parameters
    ----------
    path : str
        Path of the SQLite file.
    logs : Logs, optional
        Logger, used to report the creation of a new database.

    Returns
    -------
    sqlite3.Connection
    """
    create_dir(os.path.dirname(path))
    exists = os.path.exists(path)
    conn = sqlite3.connect(path)
    conn.executescript(SCHEMA + INDEXES)
    if not exists and logs is not None:
        logs.log("Database", f"Database created at {path}")
    return conn
