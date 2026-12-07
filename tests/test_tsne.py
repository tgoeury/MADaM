"""Tests of the t-SNE embedding."""

import numpy as np
import pytest

from madam import tsne


def _features(conf, n=40):
    rng = np.random.default_rng(0)
    for i in range(n):
        conf["conn"].execute(
            "INSERT INTO assign_stats (id_sample, project_name, id_run, id_kmer, frequency, "
            "sd_byCol, sd_byRow, delta_sd_byCol, delta_sd_byRow) VALUES (1, 'TEST', 1, ?, ?, ?, ?, ?, ?)",
            (i + 1, *rng.random(5)))


def test_embed_stores_results(conf, workdir):
    _features(conf)
    conf["seed"] = 3
    tsne.embed(conf)
    stats = conf["conn"].execute(
        "SELECT tSNE_id, value FROM tSNE_statistics WHERE key='perplexity' ORDER BY tSNE_id").fetchall()
    assert [s[1] for s in stats] == ["5", "10"]
    n = conf["conn"].execute("SELECT tSNE_id, COUNT(*) FROM tSNE_results GROUP BY tSNE_id").fetchall()
    assert n == [(1, 40), (2, 40)]
    assert (workdir / "TEST_res" / "TEST_tSNE_perp-5.pdf").exists()
    assert "seed : 3" in (workdir / "TEST.logs").read_text()


def test_too_high_perplexity_is_skipped(conf):
    _features(conf, n=8)
    tsne.embed(conf)
    stats = conf["conn"].execute("SELECT value FROM tSNE_statistics WHERE key='perplexity'").fetchall()
    assert stats == [("5",)]


@pytest.mark.slow
def test_results_do_not_depend_on_n_jobs():
    X = np.random.default_rng(1).random((60, 5))
    one = tsne.best_embeddings(X, [5, 10], 2, seed=11, n_jobs=1)
    two = tsne.best_embeddings(X, [5, 10], 2, seed=11, n_jobs=2)
    for perp in (5, 10):
        np.testing.assert_allclose(one[perp][0], two[perp][0])
