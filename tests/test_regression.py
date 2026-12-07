"""Non-regression: the optimised kernels must give exactly the results of the
original implementations (tests/legacy_reference.py)."""

import random
import warnings

import legacy_reference as legacy
import numpy as np
import pytest

from madam import clustering, features, markov


def _random_position(rng, n_kmers, length, max_obs):
    """Random kmers of one (sample, position): [(seq, id_kmer, n_obs)]"""
    base = "".join(rng.choice("acgt-") for _ in range(length))
    seqs = {base}
    while len(seqs) < n_kmers:
        s = list(base)
        for _ in range(rng.randint(1, 3)):
            s[rng.randrange(length)] = rng.choice("acgt-")
        seqs.add("".join(s))
    return [(s, 100 + i, rng.randint(1, max_obs)) for i, s in enumerate(sorted(seqs))]


@pytest.mark.parametrize("seed", range(40))
def test_features_identical_to_original(seed):
    rng = random.Random(seed)
    n_kmers = rng.choice([1, 2, 3, 5, 12, 30])
    length = rng.choice([1, 2, 10, 60])
    n_kmers = min(n_kmers, 5 ** length)
    kmers = _random_position(rng, n_kmers, length, rng.choice([1, 2, 50]))
    max_var = min(rng.choice([1, 3, 10]), len(kmers))

    rows = [(s, i, 0, n) for s, i, n in kmers]
    with warnings.catch_warnings():
        # Degrees of freedom <= 0 (single row/column): NaN, replaced by 0
        warnings.simplefilter("ignore", category=RuntimeWarning)
        expected = legacy.sampleFeatures(rows, max_var)[0]
        got = features.position_features(kmers, max_var)
    np.testing.assert_array_equal(got, expected)


@pytest.mark.parametrize("seed", range(20))
def test_transition_matrix_identical_to_original(seed):
    rng = random.Random(seed)
    seqs = ["".join(rng.choice("ACGTacgt") for _ in range(rng.randint(0, 50)))
            for _ in range(rng.randint(1, 5))]
    np.testing.assert_array_equal(markov.transition_matrix(seqs), legacy.getMat(seqs))


@pytest.mark.parametrize("seed", range(20))
def test_otsu_identical_to_original(seed):
    rng = np.random.default_rng(seed)
    # Discrete scores with many ties, as produced by the DBSCAN votes
    votes = rng.integers(0, 30, size=rng.integers(2, 300)).astype(float)
    proba = (votes - votes.min()) / max(votes.max() - votes.min(), 1) * 100
    assert clustering.otsu(proba) == legacy.otsu(proba)
