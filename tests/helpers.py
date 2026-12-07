"""Synthetic data generators used by the tests."""

import random

DNA = "ACGT"
COMPLEMENT = str.maketrans("ATCG", "TAGC")


def revcomp(seq):
    """Reverse complement of a DNA sequence."""
    return seq[::-1].translate(COMPLEMENT)


def random_seq(rng, length):
    """Random DNA sequence."""
    return "".join(rng.choice(DNA) for _ in range(length))


def mutate(rng, seq, n_subs):
    """Return <seq> with <n_subs> random substitutions."""
    seq = list(seq)
    for pos in rng.sample(range(len(seq)), n_subs):
        seq[pos] = rng.choice([b for b in DNA if b != seq[pos]])
    return "".join(seq)


def make_dataset(seed=1, n_samples=12, n_alleles=3, length=120,
                 reads_per_allele=60, n_errors=15):
    """Build a small amplicon dataset.

    Returns (samples, reads, truth):
     - samples: list of dicts (sample_name, tag_f, primer_f, tag_r, primer_r, ploidy)
     - reads: list of raw reads (tags + primers + insert)
     - truth: {sample_name: set(true inserts)}
    """
    rng = random.Random(seed)
    base = random_seq(rng, length)
    alleles = [base] + [mutate(rng, base, 6) for _ in range(n_alleles - 1)]
    primer_f, primer_r = random_seq(rng, 18), random_seq(rng, 18)

    tags = set()
    while len(tags) < 2 * n_samples:
        tags.add(random_seq(rng, 8))
    tags = sorted(tags)

    samples, reads, truth = [], [], {}
    for i in range(n_samples):
        name = f"S{i + 1}"
        tag_f, tag_r = tags[2 * i], tags[2 * i + 1]
        samples.append(dict(sample_name=name, tag_f=tag_f, primer_f=primer_f,
                            tag_r=tag_r, primer_r=primer_r, ploidy=2))
        genotype = rng.sample(alleles, 2) if i % 3 else [alleles[0]]
        truth[name] = set(genotype)
        for allele in genotype:
            inserts = [allele] * reads_per_allele
            inserts += [mutate(rng, allele, rng.randint(1, 3)) for _ in range(n_errors)]
            for ins in inserts:
                reads.append(tag_f + primer_f + ins + revcomp(primer_r) + revcomp(tag_r))
    # Unassignable reads
    reads += [random_seq(rng, length + 52) for _ in range(10)]
    rng.shuffle(reads)
    return samples, reads, truth


def write_dataset(directory, samples, reads, sep=";"):
    """Write the metadata CSV and the reads FASTA, return their paths."""
    csv = directory / "samples.csv"
    keys = list(samples[0].keys())
    lines = [sep.join(keys)] + [sep.join(str(s[k]) for k in keys) for s in samples]
    csv.write_text("\n".join(lines) + "\n")
    fasta = directory / "reads.fasta"
    fasta.write_text("".join(f">read{i}\n{r}\n" for i, r in enumerate(reads)))
    return csv, fasta
