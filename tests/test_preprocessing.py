"""Tests of the pre-processing: assignment, trimming, filters, alignment, kmers."""

import re

import pytest
from conftest import flags, insert_variants, needs_blast, needs_mafft
from helpers import make_dataset, write_dataset

from madam import assignment, filters, kmers, markov
from madam.alignment import align_sequences
from madam.loading import load_raw_data
from madam.preprocessing import filter_and_align


def _add_sample(conf, id_sample, **items):
    for key, item in items.items():
        conf["conn"].execute(
            "INSERT INTO samples (id_sample, sample_name, key, item, project_name, id_run)"
            " VALUES (?, ?, ?, ?, ?, 1)", (id_sample, f"S{id_sample}", key, item, conf["project_name"]))


# Assignment and trimming
def test_sample_pattern_with_reverse_complement_and_iupac(conf):
    _add_sample(conf, 1, tag_f="AAC", primer_f="GR", tag_r="TTG", primer_r="CCA")
    pattern = assignment.sample_pattern(conf, 1)
    assert pattern == "AACG(A|G)[ATCGN-]*TGGCAA"
    assert re.match(pattern, "AACGGTTTTTGGCAA")


def test_sample_pattern_missing_column(conf):
    _add_sample(conf, 1, tag_f="AAC")
    with pytest.raises(KeyError, match="primer_f"):
        assignment.sample_pattern(conf, 1)


def test_match_and_trim():
    pattern = "AACG(A|G)[ATCGN-]*TGGCAA"
    reads = [(3, "AACGATTTTGGCAA"), (1, "CCCC"), (2, "AACGGTTTTGGCAA")]
    assert assignment.match_reads(pattern, reads) == [0, 2]
    assert assignment.trim_reads([reads[0], reads[2]], pattern) == {"TTT": 5}


def test_literal_prefix():
    prefix = assignment.literal_prefix
    assert prefix("AACG(A|G)[ATCGN-]*TGG") == "AACG"
    assert prefix("AC.GT") == "AC"
    assert prefix("ACGT*") == "ACG"
    assert prefix("[ATCGN-]*AA") == ""
    assert prefix("ACGT") == "ACGT"


def _load_dataset(conf, workdir, **kw):
    samples, reads, truth = make_dataset(**kw)
    csv, fasta = write_dataset(workdir, samples, reads)
    load_raw_data(conf, str(fasta), str(csv), 1)
    return samples, reads, truth


def test_assign_and_trim(conf, workdir):
    _, reads, truth = _load_dataset(conf, workdir, n_samples=4)
    assignment.assign_and_trim(conf, 1)
    rows = conf["conn"].execute(
        "SELECT s.sample_name, v.trimmed_seq, v.n_obs FROM variants v "
        "JOIN (SELECT DISTINCT id_sample, sample_name FROM samples) s USING(id_sample)").fetchall()
    assert sum(r[2] for r in rows) == len(reads) - 10     # the 10 random reads are not assigned
    assert all(len(seq) == 120 for _, seq, _ in rows)
    for name, alleles in truth.items():
        assert {r[1] for r in rows if r[0] == name and r[2] >= 60} == alleles
    # Re-running replaces the variants
    n_variants = len(rows)
    assignment.assign_and_trim(conf, 1)
    assert conf["conn"].execute("SELECT COUNT(*) FROM variants").fetchone()[0] == n_variants


def test_assign_without_literal_prefix(conf):
    """A pattern starting with the read (no prefix) disables the index."""
    conf["pattern"] = "read-*primer_r"
    _add_sample(conf, 1, primer_r="TTG")
    conf["conn"].execute("INSERT INTO sequences (project_name, id_run, n_obs, raw_sequence)"
                         " VALUES ('TEST', 1, 4, 'ACGTCAA')")
    assignment.assign_and_trim(conf, 1)
    assert conf["conn"].execute("SELECT trimmed_seq, n_obs FROM variants").fetchall() == [("ACGT", 4)]


# Filters
def test_size_filter(conf):
    conf["size"] = [3, 5]
    insert_variants(conf, [(1, 1, "AA"), (1, 1, "AAAA"), (1, 1, "AAAAAAA")])
    filters.size_filter(conf, 1)
    assert flags(conf, "size_filter") == [0, 1, 0]


@needs_blast
@pytest.mark.parametrize("n_jobs", [1, 3])
def test_blast_filter(conf, workdir, n_jobs):
    conf["n_jobs"] = n_jobs
    _, _, truth = make_dataset()
    ref = sorted(truth["S1"])[0]
    (workdir / "ref.fasta").write_text(f">ref\n{ref}\n")
    conf["reference_sequences"] = str(workdir / "ref.fasta")
    conf["BLAST_eValue"] = 1e-10
    insert_variants(conf, [(1, 1, s) for s in (ref, "ACGT" * 30, ref[:100], "TTGA" * 30)])
    filters.blast_filter(conf, 1)
    assert flags(conf, "blast_filter") == [1, 0, 1, 0]


@needs_blast
def test_blast_reports_errors(conf, workdir):
    with pytest.raises(RuntimeError, match="makeblastdb"):
        filters.blast_hits(str(workdir / "missing.fasta"), [(1, "ACGT")], 1e-10)


# Markov filter
DEBRUIJN = "AACAGATCCGCTGGTTA"  # contains the 16 dinucleotides


def test_transition_matrix():
    import numpy as np
    mat = markov.transition_matrix(["AACG"])
    expected = np.zeros((4, 4))
    # order of rows/columns: A, T, C, G
    expected[0, 0] = expected[0, 2] = 0.5
    expected[2, 3] = 1
    np.testing.assert_array_equal(np.nan_to_num(mat), expected)


def test_markov_filter(conf, workdir):
    mask = workdir / "mask.txt"
    mask.write_text(f"group\tsequence\nTEST\t{DEBRUIJN}{'AT' * 20}\n"
                    f"OTHER\t{DEBRUIJN}{'GC' * 20}\nOTHER\t{DEBRUIJN}CCGG\n")
    masks = markov.read_masks(str(mask))
    assert list(masks) == ["TEST", "OTHER"]
    assert markov.closest_label("ATATATACGTATATAT", masks) == "TEST"
    assert markov.closest_label("GCGCGCATGCGCGCGC", masks) == "OTHER"

    conf["mask_sequences"] = str(mask)
    insert_variants(conf, [(1, 1, "ATATATACGTATATAT"), (1, 1, "GCGCGCATGCGCGCGC")])
    markov.markov_filter(conf, 1)
    assert flags(conf, "markov_filter") == [1, 0]


# Alignment
@needs_mafft
def test_align_sequences():
    aligned = align_sequences([(1, "ACGTACGTAC"), (2, "ACGTCGTAC")])
    assert [a.header for a in aligned] == ["1", "2"]
    assert len(aligned[0].seq) == len(aligned[1].seq) == 10
    assert aligned[1].seq.count("-") == 1


# Kmers
def test_fragment_layout():
    assert kmers.fragment_layout(-1, 250) == (1, 250)
    assert kmers.fragment_layout(100, 250) == (3, 84)
    assert kmers.fragment_layout(250, 250) == (1, 250)


def test_split_into_kmers(conf):
    conf["frag_size"] = 4
    insert_variants(conf, [(1, 5, "AAAACCCC"), (1, 2, "AAAAGGGG"), (2, 3, "TTTTCCCC")], "aligned_seq")
    kmers.split_into_kmers(conf, 1)
    rows = conf["conn"].execute(
        "SELECT id_kmer, id_sample, pos_kmer, n_frags, n_obs, aligned_seq FROM kmers ORDER BY id_kmer").fetchall()
    # ids in order of first appearance
    assert rows == [(1, 1, 0, 2, 7, "AAAA"), (2, 1, 1, 2, 5, "CCCC"), (3, 1, 1, 2, 2, "GGGG"),
                    (4, 2, 0, 2, 3, "TTTT"), (5, 2, 1, 2, 3, "CCCC")]
    links = conf["conn"].execute(
        "SELECT ks.id_sequence, ks.pos_kmer, ks.n_obs, k.aligned_seq FROM kmers_seq ks "
        "JOIN kmers k USING(id_kmer)").fetchall()
    assert sorted(links) == [(1, 0, 5, "AAAA"), (1, 1, 5, "CCCC"), (2, 0, 2, "AAAA"),
                             (2, 1, 2, "GGGG"), (3, 0, 3, "TTTT"), (3, 1, 3, "CCCC")]
    # Re-running replaces the kmers of the run; another run continues the ids
    kmers.split_into_kmers(conf, 1)
    assert conf["conn"].execute("SELECT COUNT(*), MIN(id_kmer) FROM kmers").fetchone() == (5, 1)
    conf["conn"].execute("UPDATE variants SET id_run=2 WHERE id_sample=2")
    kmers.split_into_kmers(conf, 2)
    assert conf["conn"].execute("SELECT COUNT(*) FROM kmers").fetchone()[0] == 7


@needs_mafft
def test_filter_and_align(make_conf, workdir):
    conf = make_conf(size_min=100, size_max=130)
    _load_dataset(conf, workdir, n_samples=3)
    filter_and_align(conf, 1)
    n_aligned = conf["conn"].execute(
        "SELECT COUNT(*) FROM variants WHERE aligned_seq IS NOT NULL").fetchone()[0]
    n_kmers = conf["conn"].execute("SELECT COUNT(*) FROM kmers").fetchone()[0]
    assert n_aligned > 0 and n_kmers == n_aligned
