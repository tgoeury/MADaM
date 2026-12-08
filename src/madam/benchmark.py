"""Benchmark of MADaM on simulated data.

A population of individuals is drawn from a few random alleles, a PCR (errors,
chimeras) is simulated on each individual, then the reads are classified by
MADaM and the predictions are compared to the true genotypes.

Usage: ``madam-benchmark [options]`` (see ``madam-benchmark --help``).
"""

import argparse
import copy
import os
import random

import numpy as np

from .alignment import align_sequences
from .clustering import cluster
from .db import open_database
from .fasta import ungap
from .features import extract_features
from .kmers import split_into_kmers
from .logs import Logs
from .phase import phase_and_export
from .progress import ProgressBar
from .tsne import embed
from .utils import create_dir

DNA_CODE = ("A", "T", "C", "G")


def _parse_args(argv=None):
    """Parse the command line arguments."""
    parser = argparse.ArgumentParser(
        prog="madam-benchmark",
        description="Simulate a population and a sequencing run, classify the reads with MADaM "
                    "and score the predictions")
    parser.add_argument("-l", "--seq_length", help="Sequence length", dest="length",
                        default=300, type=int)
    parser.add_argument("-n", "--n_seqs", help="Number of different alleles to generate",
                        dest="n_seq", default=10, type=int)
    parser.add_argument("-d", "--difference", help="Proportion of differences between the alleles and the first one",
                        dest="dif", default=0.1, type=float)
    parser.add_argument("-N", "--n_samples", help="Number of samples to generate",
                        dest="n_samples", default=50, type=int)
    parser.add_argument("-p", "--ploidy", help="Samples' ploidy", dest="ploidy", default=2, type=int)
    parser.add_argument("-H", "--heterozygosity", help="Heterozygosity", dest="het",
                        default=0.8, type=float)
    parser.add_argument("-C", "--n_pcr_cycles", help="Number of PCR cycles",
                        dest="n_pcr_cycles", default=10, type=int)
    parser.add_argument("-r", "--random_seed", help="Seed for pseudo-random generation",
                        dest="seed", default=random.randint(1, int(1e8)), type=int)
    parser.add_argument("-e", "--error_rate", help="PCR error rate (per base, per cycle)",
                        dest="error_rate", default=1e-4, type=float)
    parser.add_argument("-c", "--chimera_rate", help="PCR chimera rate (for a sequence, per cycle)",
                        dest="chimera_rate", default=1e-2, type=float)
    parser.add_argument("-a", "--amplification_bias", help="Amplification bias (not implemented)",
                        dest="amplification_bias", default=1, type=int)
    parser.add_argument("-j", "--jobs", help="Number of parallel jobs", dest="jobs",
                        default=1, type=int)
    parser.add_argument("-v", "--verbose", help="verbose", dest="verb", action="store_true")
    parser.add_argument("-t", "--name", help="Name of the simulation", dest="sim_name",
                        default=str(random.randint(1, int(1e8))), type=str)
    return parser.parse_args(argv)


#### FUNCTIONS ####
def _make_config(args):
    """Return the MADaM configuration of the simulation (database in ``databases/``)."""
    conf = {
        "database": f"databases/stress_test_{args.sim_name}.db",
        "project_name": f"stress_test_{args.sim_name}",
        "frag_size": -1,
        "T1_galan": 50,
        "max_var": 10,
        "perplexities": [30, 40, 50],
        "n_rep": 5,
        "seed": args.seed,
        "threshold": 0.01,
        "eps": [i / 10 for i in range(1, 100)] + list(range(10, 50, 1)),
        "ploidy": args.ploidy,
        "min_extra_support": 0.2,
        "n_jobs": args.jobs,
        "verbose": args.verb,
    }
    conf["logs"] = Logs(f"{conf['project_name']}.logs", args.verb)
    conf["conn"] = open_database(conf["database"], conf["logs"])
    conf["folder"] = f"{conf['project_name']}_res"
    create_dir(conf["folder"])

    conf["logs"].log("Benchmark", f"Benchmark ref {args.sim_name}")
    return conf


def random_sequence(args):
    """Return a random DNA sequence of ``args.length`` bp."""
    return "".join(random.choices(DNA_CODE, k=args.length))


def similar_sequence(seq, args):
    """Return a copy of ``seq`` with a proportion ``args.dif`` of substitutions (on average)."""
    new_seq = ""
    for nt in seq:
        if random.random() < args.dif:
            new_seq += random.choice([n for n in DNA_CODE if n != nt])
        else:
            new_seq += nt
    return new_seq


def population_alleles(args):
    """Return the ``args.n_seq`` alleles of the population, similar to a random one."""
    base_seq = random_sequence(args)
    return [base_seq] + [similar_sequence(base_seq, args) for _ in range(1, args.n_seq)]


def generate_population(args):
    """Draw the genotypes of the population.

    Each of the ``args.n_samples`` individuals is heterozygous with probability
    ``args.het`` (``args.ploidy`` distinct alleles), else homozygous.

    Returns
    -------
    dict
        ``{sample index: [alleles]}``.
    """
    allele_list = population_alleles(args)
    population = {}
    for i in range(0, args.n_samples):
        if random.random() < args.het:
            population[i] = random.sample(allele_list, k=args.ploidy)
        else:
            population[i] = random.sample(allele_list, k=1) * args.ploidy
    return population


def pcr_errors(seq, args):
    """Return a copy of ``seq`` with PCR errors.

    Each base has an error with probability ``args.error_rate``: a substitution
    (3/4) or a deletion (1/4).
    """
    new_seq = ""
    for nt in seq:
        if random.random() <= args.error_rate:
            new_seq += random.choice([n for n in DNA_CODE if n != nt] + [""])
        else:
            new_seq += nt
    return new_seq


def chimera(sample):
    """Return a chimera of two sequences drawn in ``sample``.

    The more a sequence is present in the sample, the more it is likely to be drawn.
    """
    seq1, seq2 = random.choice(sample), random.choice(sample)
    pos_crossing = random.randint(0, len(seq1))
    return seq1[0:pos_crossing] + seq2[pos_crossing:]


def simulate_pcr(pop, args):
    """Simulate a PCR on each sample.

    At each of the ``args.n_pcr_cycles`` cycles every sequence is copied, with
    errors or as a chimera (probability ``args.chimera_rate``).
    """
    pb = ProgressBar(args.n_pcr_cycles * args.n_samples, "Generating reads", enabled=args.verb)
    for k in pop.keys():
        for _ in range(0, args.n_pcr_cycles):
            pb.update()
            new_seqs = []
            for seq in pop[k]:
                if random.random() <= args.chimera_rate:
                    new_seqs.append(chimera(pop[k]))
                else:
                    new_seqs.append(pcr_errors(seq, args))
            pop[k] += new_seqs
    return pop


def run_madam(args, conf, population):
    """Load the simulated reads directly as aligned variants, then run MADaM."""
    conn = conf["conn"]
    for table in ("projects", "variants", "sequences", "samples", "kmers", "kmers_seq",
                  "assign_stats", "tSNE_statistics", "tSNE_results", "replicates"):
        conn.execute(f"DELETE FROM {table}")
    conn.execute("INSERT INTO projects (project_name) VALUES (?)", (conf["project_name"],))

    pb = ProgressBar(len(population), "Uploading into variants", enabled=args.verb)
    for k, reads in population.items():
        pb.update()
        id_sample = k + 1
        conn.execute(
            """INSERT INTO samples (id_sample, sample_name, project_name, id_run, key, item)
            VALUES (?, ?, ?, 1, 'population', 'benchmark')""",
            (id_sample, f"sample_{id_sample}", conf["project_name"]))
        counts = {}
        for seq in reads:
            counts[seq] = counts.get(seq, 0) + 1
        unique = list(counts)
        aligned = {int(rec.header): rec.seq
                   for rec in align_sequences(list(enumerate(unique)))}
        conn.executemany(
            """INSERT INTO variants (id_sample, project_name, id_run, n_obs, trimmed_seq,
                                     aligned_seq, size_filter, blast_filter, markov_filter)
            VALUES (?, ?, 1, ?, ?, ?, 1, 1, 1)""",
            ((id_sample, conf["project_name"], counts[seq], seq, aligned.get(i))
             for i, seq in enumerate(unique)))
    conn.commit()

    split_into_kmers(conf, 1)
    extract_features(conf)
    embed(conf)
    cluster(conf)
    phase_and_export(conf)


def evaluate(conf, population_true_seqs):
    """Score the predictions.

    Returns
    -------
    (float, float, float)
        Precision and recall of the kmers predicted as true sequences, and
        proportion of samples whose phased genotype is exactly the true one.
    """
    rows = conf["conn"].execute(
        """SELECT k.id_sample, k.aligned_seq, a.pred
        FROM assign_stats a JOIN kmers k USING (id_kmer)""").fetchall()
    truth = {k + 1: {s.upper() for s in seqs} for k, seqs in population_true_seqs.items()}

    predicted = {(i, ungap(seq).upper()) for i, seq, pred in rows if pred == 1}
    match = sum(seq in truth[i] for i, seq in predicted)
    precision = match / len(predicted) if predicted else 0.0
    n_true = sum(len(seqs) for seqs in truth.values())
    recall = len({(i, s) for i, s in predicted if s in truth[i]}) / n_true if n_true else 0.0

    phased = {}
    for id_sample, item in conf["conn"].execute(
            "SELECT id_sample, item FROM samples WHERE key LIKE 'seq_TS_%'"):
        phased.setdefault(id_sample, set()).add(ungap(item).upper())
    genotypes = np.mean([phased.get(i) == seqs for i, seqs in truth.items()])

    conf["logs"].log(
        "Benchmark", f"Precision : {round(100 * precision, 2)}%, recall : {round(100 * recall, 2)}%, "
                     f"exact genotypes : {round(100 * genotypes, 2)}%")
    return precision, recall, float(genotypes)


def export_results(args, conf, scores):
    """Write the parameters and scores to ``<folder>/<project>_results.txt``."""
    with open(f"""{conf["folder"]}{os.sep}{conf["project_name"]}_results.txt""", "w") as ff:
        ff.write("key\tvalue")
        ff.write(f"\ngen_ref\t{args.sim_name}")
        for it in vars(args).items():
            ff.write("\n" + "\t".join([str(i) for i in it]))
        for key, value in zip(("score", "recall", "genotype_accuracy"), scores, strict=True):
            ff.write(f"\n{key}\t{value}")


def main(argv=None):
    """Run a simulation (entry point of ``madam-benchmark``)."""
    args = _parse_args(argv)
    random.seed(args.seed)
    conf = _make_config(args)

    population = generate_population(args)
    population_TS = copy.deepcopy(population)
    population_seqsim = simulate_pcr(population, args)

    run_madam(args, conf, population_seqsim)
    scores = evaluate(conf, population_TS)
    export_results(args, conf, scores)
    conf["conn"].close()


if __name__ == "__main__":
    main()
