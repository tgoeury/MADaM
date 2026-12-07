#! /usr/bin/env python3
"""Generate the small synthetic dataset of this folder.

12 diploid samples genotyped at one ~150 bp amplicon (4 alleles in the
population). Each read is: tag_f + primer_f + insert + revcomp(primer_r) +
revcomp(tag_r). Reads carry PCR/sequencing-like substitutions; a few reads
cannot be assigned to any sample.

Usage: python3 make_dataset.py   (writes samples.csv, reads.fasta,
reference.fasta and truth.tsv next to this script)
"""

import os
import random

DNA = "ACGT"
COMPLEMENT = str.maketrans("ATCG", "TAGC")
HERE = os.path.dirname(os.path.abspath(__file__))


def revcomp(seq):
    """Reverse complement of a DNA sequence."""
    return seq[::-1].translate(COMPLEMENT)


def random_seq(rng, length):
    """Random DNA sequence."""
    return "".join(rng.choice(DNA) for _ in range(length))


def mutate(rng, seq, n_subs):
    """Return seq with n_subs random substitutions."""
    seq = list(seq)
    for pos in rng.sample(range(len(seq)), n_subs):
        seq[pos] = rng.choice([b for b in DNA if b != seq[pos]])
    return "".join(seq)


def main(seed=2024, n_samples=12, length=150, reads_per_allele=80, n_errors=25):
    """Write the dataset files."""
    rng = random.Random(seed)
    base = random_seq(rng, length)
    alleles = [base] + [mutate(rng, base, 8) for _ in range(3)]
    primer_f, primer_r = random_seq(rng, 20), random_seq(rng, 20)
    tags = sorted({random_seq(rng, 8) for _ in range(4 * n_samples)})[:2 * n_samples]

    samples, reads, truth = [], [], []
    for i in range(n_samples):
        name = f"IND{i + 1:02d}"
        tag_f, tag_r = tags[2 * i], tags[2 * i + 1]
        samples.append([name, tag_f, primer_f, tag_r, primer_r, "synthetic", "2"])
        genotype = rng.sample(alleles, 2) if i % 4 else [alleles[0]]
        truth += [(name, allele) for allele in genotype]
        for allele in genotype:
            inserts = [allele] * reads_per_allele
            inserts += [mutate(rng, allele, rng.randint(1, 3)) for _ in range(n_errors)]
            reads += [tag_f + primer_f + ins + revcomp(primer_r) + revcomp(tag_r) for ins in inserts]
    reads += [random_seq(rng, length + 56) for _ in range(20)]
    rng.shuffle(reads)

    with open(os.path.join(HERE, "samples.csv"), "w") as f:
        f.write("sample_name;tag_f;primer_f;tag_r;primer_r;population;ploidy\n")
        f.writelines(";".join(s) + "\n" for s in samples)
    with open(os.path.join(HERE, "reads.fasta"), "w") as f:
        f.writelines(f">read_{i}\n{r}\n" for i, r in enumerate(reads))
    # BLAST (megablast) needs a 28 bp exact word: give all the known alleles
    with open(os.path.join(HERE, "reference.fasta"), "w") as f:
        f.writelines(f">allele_{i + 1}\n{a}\n" for i, a in enumerate(alleles))
    with open(os.path.join(HERE, "truth.tsv"), "w") as f:
        f.write("sample_name\tsequence\n")
        f.writelines(f"{name}\t{seq}\n" for name, seq in truth)


if __name__ == "__main__":
    main()
