"""Tests of the DBSCAN clustering and Otsu thresholding."""

import numpy as np

from madam import clustering


def test_otsu_two_groups():
    assert clustering.otsu([0, 1, 2, 98, 99, 100]) == (2, 98)
    assert clustering.otsu([5]) == (5, 5)


def test_frequency_votes():
    labels = np.array([0, 0, 1, 1, -1])
    X = np.array([[0, 0.5], [0, 0.4], [0, 0.01], [0, 0.02], [0, 0.9]])
    assert list(clustering.frequency_votes(labels, X, 0.1)) == [1, 1, 0, 0, 1]


def _fake_embedding(conf, n_true=30, n_art=120, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n_true + n_art):
        is_true = i < n_true
        center = (20, 20) if is_true else (-20, -20)
        freq = rng.uniform(0.3, 0.6) if is_true else rng.uniform(0.001, 0.02)
        x, y = rng.normal(center, 1.0)
        rows.append((i + 1, freq, x, y, int(is_true)))
    conn = conf["conn"]
    conn.execute("INSERT INTO tSNE_statistics VALUES (1, 'TEST', 'perplexity', '30')")
    for id_kmer, freq, x, y, _ in rows:
        conn.execute("INSERT INTO assign_stats (id_sample, project_name, id_run, id_kmer, frequency)"
                     " VALUES (1, 'TEST', 1, ?, ?)", (id_kmer, freq))
        conn.execute("INSERT INTO tSNE_results VALUES (1, 'TEST', ?, ?, ?)", (id_kmer, x, y))
    conn.commit()
    return rows


def test_cluster_separates_true_and_artefacts(conf, workdir):
    rows = _fake_embedding(conf)
    clustering.cluster(conf)
    pred = dict(conf["conn"].execute("SELECT id_kmer, pred FROM assign_stats"))
    assert all(pred[r[0]] == r[4] for r in rows)
    assert (workdir / "TEST_res" / "proba_hist_TEST.pdf").exists()


def test_cluster_without_embedding(conf, workdir):
    clustering.cluster(conf)
    assert "No t-SNE results" in (workdir / "TEST.logs").read_text()


def test_equal_scores_predict_nothing(conf):
    """Original code: division by zero. Now all the scores are 0."""
    _fake_embedding(conf)
    conf["eps"] = [1000.0]           # a single cluster: every DBSCAN is ignored
    clustering.cluster(conf)
    assert conf["conn"].execute("SELECT SUM(pred), MAX(proba) FROM assign_stats").fetchone() == (0, 0.0)
