"""Tests of the features extraction."""

import numpy as np
import pytest
from conftest import insert_variants

from madam import features


def _kmers(*items):
    """(seq, n_obs) -> kmers rows (seq, id_kmer, n_obs), ids from 10."""
    return [(seq, 10 + i, n) for i, (seq, n) in enumerate(items)]


def test_position_features_general_case():
    # TS = AAAA; residual reads: AAAT (x1) and ATTT (x1)
    feats = features.position_features(_kmers(("AAAA", 2), ("AAAT", 1), ("ATTT", 1)), 1)
    res_col = np.array([0, 1, 1, 2]) / 4
    res_row = np.array([1, 3]) / 2
    assert feats.shape == (1, 10)
    assert feats[0, 0] == 10 and feats[0, 1] == 0.5
    assert feats[0, 2] == pytest.approx(np.std(res_col, ddof=1))
    assert feats[0, 3] == pytest.approx(np.std(res_row, ddof=1))
    assert feats[0, 6] == pytest.approx(res_col.mean())
    assert feats[0, 7] == pytest.approx(res_row.mean())


def test_all_reads_are_true_sequences():
    # Characterisation of the original behaviour: the residuals become -1
    # (np.invert of 0): mean by column -2/L, mean by row -L/2
    feats = features.position_features(_kmers(("AC", 3)), 1)
    assert feats[0, 2:4].tolist() == [0, 0]
    assert feats[0, 6:8].tolist() == [-1.0, -1.0]


def test_single_residual_read():
    # Characterisation of the original behaviour: a (2, 1, L) array is built
    feats = features.position_features(_kmers(("AC", 2), ("AT", 1)), 1)
    assert np.allclose(feats[0, [2, 3, 6, 7]], (np.sqrt(2), np.sqrt(1 / 12), 1.0, 0.25))


def test_order_frequencies_and_deltas():
    feats = features.position_features(_kmers(("TTTT", 1), ("AAAA", 6), ("AAAT", 3)), 2)
    assert feats[:, 0].tolist() == [11, 12]        # decreasing count, max_var = 2
    assert feats[:, 1].tolist() == [0.6, 0.3]       # frequencies
    assert feats[0, [4, 5, 8, 9]].tolist() == [0, 0, 0, 0]
    assert feats[1, 4] == pytest.approx(feats[0, 2] - feats[1, 2])


def test_unequal_lengths_are_rejected():
    with pytest.raises(ValueError, match="same length"):
        features.position_features(_kmers(("AAAA", 2), ("AAA", 1)), 2)


def _insert_kmers(conf, rows):
    for id_kmer, id_sample, pos, n_obs, seq in rows:
        conf["conn"].execute(
            "INSERT INTO kmers VALUES (?, 'TEST', 1, ?, ?, 1, ?, ?)", (id_sample, id_kmer, pos, n_obs, seq))
        insert_variants(conf, [(id_sample, n_obs, seq)], "aligned_seq")


def test_extract_features_respects_t1(conf):
    conf["T1_galan"] = 5
    _insert_kmers(conf, [(1, 1, 0, 8, "AAAA"), (2, 1, 0, 2, "AAAT"),
                         (3, 2, 0, 3, "CCCC"), (4, 2, 0, 1, "CCCA")])
    features.extract_features(conf)
    rows = conf["conn"].execute("SELECT id_sample, id_kmer, frequency FROM assign_stats").fetchall()
    assert sorted(rows) == [(1, 1, 0.8), (1, 2, 0.2)]   # sample 2 has 4 reads <= T1


def test_sample_without_valid_variant_is_skipped(conf):
    """The original code crashed (SUM(n_obs) is NULL)."""
    conf["T1_galan"] = -1
    insert_variants(conf, [(1, 3, "AAAA")], "aligned_seq")
    conf["conn"].execute("UPDATE variants SET size_filter=0")
    features.extract_features(conf)
    assert conf["conn"].execute("SELECT COUNT(*) FROM assign_stats").fetchone()[0] == 0
