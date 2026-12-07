"""Command line interface: ``madam -a <action> -c <configuration> [options]``."""

import argparse
import configparser
import sys

from . import __version__
from .config import read_config

#: Actions of the command line.
ACTIONS = ("load", "extract", "embed", "cluster", "phase", "classify")


def build_parser():
    """Return the parser of the command line arguments."""
    parser = argparse.ArgumentParser(
        prog="madam",
        description="MADaM: Multiplexed Amplicon Data Miner. Identifies the true sequences of "
                    "each individual of a pooled amplicon sequencing run.")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("-a", "--action", required=True, choices=ACTIONS,
                        help="load: load a run and pre-process it (assignment, filters, alignment, "
                             "kmers); extract: features; embed: t-SNE; cluster: DBSCAN + Otsu; "
                             "phase: phase and export the true sequences; classify: extract, embed, "
                             "cluster and phase")
    parser.add_argument("-c", "--conf", required=True, dest="conf_path",
                        help="Configuration file")
    parser.add_argument("-f", "--fasta", dest="fasta_path",
                        help="FASTA file of the raw reads of the run (action 'load')")
    parser.add_argument("-m", "--metadata", dest="metadata_path",
                        help="Samples' metadata file of the run (action 'load')")
    parser.add_argument("-r", "--run", type=int, dest="run",
                        help="Run number (action 'load')")
    parser.add_argument("-s", "--separator", type=str, nargs="?", default=";", dest="sep",
                        help="Column delimiter of the metadata file (default ';')")
    parser.add_argument("-j", "--jobs", type=int, dest="jobs",
                        help="Number of parallel jobs (alignments, BLAST, t-SNE); "
                             "overrides n_jobs of the configuration")
    parser.add_argument("--seed", type=int, dest="seed",
                        help="Seed of the t-SNE (default: random, written in the logs); "
                             "overrides the configuration")
    parser.add_argument("-v", "--verbose", action="store_true", dest="verb",
                        help="Print the logs and progress bars")
    return parser


def parse_args(argv=None):
    """Parse and check the command line arguments.

    Parameters
    ----------
    argv : list of str, optional
        Arguments (default: ``sys.argv[1:]``).

    Returns
    -------
    argparse.Namespace
    """
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.action == "load":
        missing = [opt for opt, value in (("-f/--fasta", args.fasta_path),
                                          ("-m/--metadata", args.metadata_path),
                                          ("-r/--run", args.run)) if value is None]
        if missing:
            parser.error(f"action 'load' requires {', '.join(missing)}")
    return args


def run(args, conf):
    """Run the requested action on a configured project."""
    if args.action == "load":
        from .loading import load_raw_data
        from .preprocessing import filter_and_align
        load_raw_data(conf, args.fasta_path, args.metadata_path, args.run, args.sep)
        filter_and_align(conf, args.run)

    if args.action in ("classify", "extract"):
        from .features import extract_features
        extract_features(conf)

    if args.action in ("classify", "embed"):
        from .tsne import embed
        embed(conf)

    if args.action in ("classify", "cluster"):
        from .clustering import cluster
        cluster(conf)

    if args.action in ("classify", "phase"):
        from .phase import phase_and_export
        phase_and_export(conf)


def main(argv=None):
    """Entry point of the ``madam`` command.

    Parameters
    ----------
    argv : list of str, optional
        Arguments (default: ``sys.argv[1:]``).
    """
    args = parse_args(argv)
    try:
        conf = read_config(args.conf_path, verbose=args.verb, n_jobs=args.jobs, seed=args.seed)
    except (FileNotFoundError, configparser.Error, ValueError) as error:
        sys.exit(f"madam: configuration error: {error}")

    try:
        run(args, conf)
    except FileNotFoundError as error:
        sys.exit(f"madam: {error}")
    finally:
        conf["conn"].close()


if __name__ == "__main__":
    main()
