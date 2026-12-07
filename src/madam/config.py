"""Configuration file (INI) parsing and project setup."""

import configparser
import decimal
import os

from .db import open_database
from .logs import Logs
from .utils import create_dir


def parse_config(conf_path):
    """Parse a configuration file, without any side effect.

    Parameters
    ----------
    conf_path : str
        Path of the INI file (see docs/user_manual.md for the parameters).

    Returns
    -------
    dict
        The parameters, with the keys used by the pipeline (``project_name``,
        ``database``, ``size``, ``eps``...).

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    configparser.Error
        If a mandatory section or option is missing.
    """
    if conf_path is None or not os.path.isfile(conf_path):
        raise FileNotFoundError(f"Configuration file not found: {conf_path}")

    config = configparser.ConfigParser()
    config.read(conf_path)

    mask = config.get("Filters", "mask_sequences", fallback="").strip()

    return {
        # General
        "project_name": config.get("General", "project_name"),
        "database": config.get("General", "database"),
        "reference_sequences": config.get("General", "reference_sequences", fallback=""),
        "pattern": config.get("General", "MID_pattern", fallback=""),
        "replicates_file": config.get("General", "replicates_file", fallback=""),
        # -1: no splitting, the whole aligned sequence is one kmer
        "frag_size": config.getint("General", "fragment_size", fallback=-1),
        # Number of parallel jobs (alignments, BLAST, t-SNE)
        "n_jobs": config.getint("General", "n_jobs", fallback=1),

        # Filters
        "size": [
            config.getint("Filters", "size_min", fallback=-1),
            config.getint("Filters", "size_max", fallback=-1),
        ],
        "BLAST_eValue": config.getfloat("Filters", "BLAST_eValue", fallback=-1),
        # "" or "-1": Markov filter disabled
        "mask_sequences": "" if mask == "-1" else mask,
        "T1_galan": config.getint("Filters", "T1_Galan", fallback=-1),

        # Features
        "max_var": config.getint("Features", "max_var"),

        # t-SNE
        "perplexities": [
            int(i) for i in config.get("t-SNE", "perplexities").replace(" ", "").split(",")
        ],
        "n_rep": config.getint("t-SNE", "nb_reps"),
        # Seed of the t-SNE (None: random, written in the logs)
        "seed": config.getint("t-SNE", "seed", fallback=None),

        # Clustering
        "threshold": config.getfloat("Clustering", "threshold"),
        "eps": parse_epsilons(config.get("Clustering", "epsilons")),

        # Phase (optional): default ploidy of the samples, used when the
        # metadata give none. -1: deduced from the data (max number of valid
        # kmers at a position)
        "ploidy": config.getint("Phase", "ploidy", fallback=-1),
        # Minimal share of the linking reads of a heterozygous position that an
        # additional haplotype (beyond the minimal number required to use every
        # valid kmer) must gather to be created. Only used if ploidy > 2
        "min_extra_support": config.getfloat("Phase", "min_extra_support", fallback=0.2),
    }


def read_config(conf_path, verbose=False, n_jobs=None, seed=None):
    """Read a configuration file and set the project up.

    Besides the parameters (see :func:`parse_config`), the returned dictionary
    holds the logger (``logs``, file ``<project_name>.logs``), the database
    connection (``conn``, the database is created if needed) and the results
    folder (``folder``, ``<project_name>_res``, created if needed). Paths are
    relative to the current directory.

    Parameters
    ----------
    conf_path : str
        Path of the INI file.
    verbose : bool, optional
        Print the logs and progress bars.
    n_jobs : int, optional
        Overrides the ``n_jobs`` option of the file.
    seed : int, optional
        Overrides the ``seed`` option of the file.

    Returns
    -------
    dict
    """
    conf = parse_config(conf_path)
    if n_jobs:
        conf["n_jobs"] = n_jobs
    if seed is not None:
        conf["seed"] = seed

    conf["verbose"] = bool(verbose)
    conf["logs"] = Logs(f"{conf['project_name']}.logs", verbose)
    conf["conn"] = open_database(conf["database"], conf["logs"])
    conf["logs"].log("Config", f"Config file read from {conf_path}")

    conf["folder"] = f"{conf['project_name']}_res"
    create_dir(conf["folder"])
    return conf


def _decimal_range(start, stop, step):
    """Yield floats from ``start`` to ``stop`` (included) by ``step``.

    The computation is done with :class:`decimal.Decimal` to avoid the floating
    point drift of repeated additions (from https://stackoverflow.com/a/7267280).
    """
    while start <= stop:
        yield float(start)
        start += decimal.Decimal(step)


def parse_epsilons(epsilons):
    """Parse the ``epsilons`` option (``"min,max,step"``).

    Parameters
    ----------
    epsilons : str
        Ex: ``"0.1,10,0.1"``.

    Returns
    -------
    list of float
        Ex: ``[0.1, 0.2, ..., 10.0]``.
    """
    start, stop, step = (i.strip() for i in epsilons.split(","))
    return list(_decimal_range(decimal.Decimal(start), decimal.Decimal(stop), step))
