"""End-to-end test of the whole pipeline on a synthetic dataset."""

import pytest
from conftest import needs_mafft
from helpers import make_dataset, write_dataset

from madam.clustering import cluster
from madam.features import extract_features
from madam.loading import load_raw_data
from madam.phase import phase_and_export
from madam.preprocessing import filter_and_align
from madam.tsne import embed


@pytest.mark.slow
@needs_mafft
def test_pipeline_recovers_true_sequences(make_conf, workdir):
    conf = make_conf(t1=20)
    conf["perplexities"], conf["n_rep"], conf["seed"] = [10], 2, 1
    conf["eps"] = [i / 2 for i in range(1, 21)]
    samples, reads, truth = make_dataset(n_samples=15, reads_per_allele=80, n_errors=25)
    csv, fasta = write_dataset(workdir, samples, reads)

    load_raw_data(conf, str(fasta), str(csv), 1)
    filter_and_align(conf, 1)
    extract_features(conf)
    embed(conf)
    cluster(conf)
    phase_and_export(conf)

    rows = conf["conn"].execute(
        "SELECT s.sample_name, t.item FROM samples t "
        "JOIN (SELECT DISTINCT id_sample, sample_name FROM samples WHERE sample_name IS NOT NULL) s "
        "USING (id_sample) WHERE t.key LIKE 'seq_TS_%'").fetchall()
    found = {}
    for name, seq in rows:
        found.setdefault(name, set()).add(seq.replace("-", "").upper())
    n_ok = sum(found.get(name) == alleles for name, alleles in truth.items())
    assert n_ok >= 0.8 * len(truth)
