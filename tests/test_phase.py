"""Tests of the phasing and of the export of the true sequences."""

import numpy as np

from madam import phase


def kmer(id_kmer, pos, n_obs, seq, freq, pred, id_sample=1):
    """Row as returned by phase._retrieve_kmers."""
    return (id_kmer, id_sample, pos, n_obs, seq, freq, pred)


def test_candidate_kmers():
    rows = [kmer(1, 0, 50, "AA", 0.5, 1), kmer(2, 0, 40, "AT", 0.4, 1), kmer(3, 0, 10, "TT", 0.1, 1),
            kmer(4, 1, 90, "CC", 0.9, 0), kmer(5, 1, 10, "CG", 0.1, 0)]
    alleles, fallback, n_multi, over = phase.candidate_kmers(rows, 2)
    assert [k[0] for k in alleles[0]] == [1, 2]       # truncated to the ploidy
    assert [k[0] for k in alleles[1]] == [4]          # fallback: most frequent kmer
    assert fallback == [1] and n_multi == 1 and over == [0]


def test_best_pairs_edge_cover():
    W = np.array([[10.0, 0.0], [0.0, 8.0]])
    assert phase.best_pairs(W, 2, 0.2) == [(0, 0), (1, 1)]
    # One haplotype, two kmers: the haplotype is split
    assert phase.best_pairs(np.array([[5.0, 5.0]]), 2, 0.2) == [(0, 0), (0, 1)]


def test_phase_haplotypes_follows_reads():
    # 2 heterozygous positions, reads link allele 0 with 1 and allele 1 with 0
    R = np.array([[0, 1], [0, 1], [1, 0], [1, 0], [1, 0]])
    w = np.ones(5)
    haps, scores, n_unlinked, conf = phase.phase_haplotypes(R, w, [2, 2], 2, 0.2)
    assert sorted(map(tuple, haps)) == [(0, 1), (1, 0)]
    assert n_unlinked == 0 and conf == 1.0
    assert np.isclose(sum(scores), 1)


def _populate(conf):
    """Sample 1: 2 positions, heterozygous on both, reads AA|CC and TT|GG."""
    conn = conf["conn"]
    kmers = [(1, 0, "AA", 30), (2, 0, "TT", 20), (3, 1, "CC", 30), (4, 1, "GG", 20)]
    for id_kmer, pos, seq, n_obs in kmers:
        conn.execute("INSERT INTO kmers VALUES (1, 'TEST', 1, ?, ?, 2, ?, ?)", (id_kmer, pos, n_obs, seq))
        conn.execute("INSERT INTO assign_stats (id_sample, project_name, id_run, id_kmer, frequency, pred)"
                     " VALUES (1, 'TEST', 1, ?, ?, 1)", (id_kmer, n_obs / 50))
    reads = [(10, 30, (1, 3)), (11, 20, (2, 4))]
    for id_seq, n_obs, ks in reads:
        for pos, id_kmer in enumerate(ks):
            conn.execute("INSERT INTO kmers_seq VALUES ('TEST', 1, 1, ?, ?, ?, 2, ?, NULL)",
                         (id_seq, id_kmer, pos, n_obs))
    conn.execute("INSERT INTO samples (id_sample, sample_name, project_name, id_run, key, item)"
                 " VALUES (1, 'S1', 'TEST', 1, 'population', 'pop')")
    conn.commit()


def test_phase_and_export(conf, workdir):
    _populate(conf)
    phase.phase_and_export(conf)
    items = dict(conf["conn"].execute("SELECT key, item FROM samples WHERE id_sample=1"))
    assert items["n_TS"] == "2"
    assert {items["seq_TS_1"], items["seq_TS_2"]} == {"AACC", "TTGG"}
    assert items["seq_TS_1"] == "AACC"               # best supported first
    fas = (workdir / "TEST_res" / "fasta" / "S1_id-1.fas").read_text()
    assert fas.count(">") == 2 and "AACC" in fas
    summary = (workdir / "TEST_res" / "TEST_true-sequences-results.txt").read_text().splitlines()
    assert summary[0].split("\t") == list(phase.SUMMARY_COLUMNS) and len(summary) == 3
    first = dict(zip(phase.SUMMARY_COLUMNS, summary[1].split("\t"), strict=True))
    assert first["sample_name"] == "S1" and first["id_run"] == "1" and first["sequence"] == "AACC"


def test_reads_matrix_marks_artefacts():
    alleles = {0: [kmer(1, 0, 5, "AA", 0.5, 1), kmer(2, 0, 5, "TT", 0.5, 1)]}
    reads = [(10, 0, 2, 3), (11, 0, 9, 1)]      # read 11 carries a non-candidate kmer
    R, w = phase.reads_matrix(reads, alleles, [0])
    assert R.tolist() == [[1], [-1]] and w.tolist() == [3.0, 1.0]


def test_failed_sample_is_logged(conf, workdir, monkeypatch):
    _populate(conf)
    monkeypatch.setattr(phase, "phase_sample", lambda *a: 1 / 0)
    phase.reconstruct_phase(conf)
    assert "Failed for sample's ID 1" in (workdir / "TEST.logs").read_text()
