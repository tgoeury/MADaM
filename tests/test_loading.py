"""Tests of the raw data loading."""

from helpers import make_dataset, write_dataset

from madam.loading import load_raw_data


def _load(conf, workdir, reads=None):
    samples, all_reads, _ = make_dataset(n_samples=3)
    csv, fasta = write_dataset(workdir, samples, reads or all_reads)
    load_raw_data(conf, str(fasta), str(csv), 1)
    return samples


def test_load_metadata_long_format(conf, workdir):
    samples = _load(conf, workdir)
    rows = conf["conn"].execute(
        "SELECT id_sample, sample_name, key, item FROM samples ORDER BY rowid").fetchall()
    # one row per (sample, column) except sample_name
    assert len(rows) == len(samples) * (len(samples[0]) - 1)
    assert rows[0] == (1, "S1", "tag_f", samples[0]["tag_f"])
    assert {r[0] for r in rows} == {1, 2, 3}


def test_load_reads_dereplicated(conf, workdir):
    _load(conf, workdir, reads=["AAAA", "CCCC", "AAAA"])
    rows = conf["conn"].execute(
        "SELECT raw_sequence, n_obs FROM sequences ORDER BY id_sequence").fetchall()
    assert rows == [("AAAA", 2), ("CCCC", 1)]


def test_reload_replaces_previous_run(conf, workdir):
    _load(conf, workdir, reads=["AAAA"])
    _load(conf, workdir, reads=["AAAA"])
    assert conf["conn"].execute("SELECT COUNT(*) FROM sequences").fetchone()[0] == 1
    assert conf["conn"].execute("SELECT COUNT(DISTINCT id_sample) FROM samples").fetchone()[0] == 3
