"""Shared fixtures for the MADaM test-suite."""

import shutil
import textwrap

import pytest

from madam.config import read_config

HAS_MAFFT = shutil.which("mafft") is not None
HAS_BLAST = shutil.which("blastn") is not None and shutil.which("makeblastdb") is not None

needs_mafft = pytest.mark.skipif(not HAS_MAFFT, reason="mafft not installed")
needs_blast = pytest.mark.skipif(not HAS_BLAST, reason="BLAST+ not installed")

INI_TEMPLATE = """
[General]
project_name = {project}
database = db/test.db
reference_sequences = {reference}
MID_pattern = tag_f-primer_f-read-*primer_r-*tag_r
replicates_file =
fragment_size = {frag_size}

[Filters]
T1_Galan = {t1}
size_min = {size_min}
size_max = {size_max}
BLAST_eValue = {evalue}
mask_sequences = {mask}

[Features]
max_var = 10

[t-SNE]
perplexities = 5,10
nb_reps = 1

[Clustering]
threshold = 0.05
epsilons = 0.5,3,0.5
"""


def write_ini(path, **kw):
    """Write a configuration file, with test defaults."""
    values = dict(project="TEST", reference="", frag_size=-1, t1=5,
                  size_min=-1, size_max=-1, evalue=-1, mask="")
    values.update(kw)
    path.write_text(textwrap.dedent(INI_TEMPLATE.format(**values)))
    return path


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    """Run the test from a temporary working directory."""
    monkeypatch.chdir(tmp_path)
    return tmp_path


@pytest.fixture
def make_conf(workdir):
    """Factory returning the configuration of a fresh project in a temp dir."""
    opened = []

    def _make(**kw):
        conf = read_config(str(write_ini(workdir / "test.ini", **kw)))
        opened.append(conf)
        return conf

    yield _make
    for conf in opened:
        conf["conn"].close()


@pytest.fixture
def conf(make_conf):
    """Default project configuration."""
    return make_conf()


def insert_variants(conf, rows, column="trimmed_seq"):
    """Insert variants ``(id_sample, n_obs, sequence)`` passing all the filters."""
    conf["conn"].executemany(
        f"""INSERT INTO variants (id_sample, project_name, id_run, n_obs, {column},
                                  size_filter, blast_filter, markov_filter)
        VALUES (?, 'TEST', 1, ?, ?, 1, 1, 1)""", rows)


def flags(conf, column):
    """Values of a filter flag, by id_sequence."""
    return [r[0] for r in conf["conn"].execute(f"SELECT {column} FROM variants ORDER BY id_sequence")]
