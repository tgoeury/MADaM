"""Pre-processing of a run: from the raw reads to the kmers."""

from .alignment import align_samples
from .assignment import assign_and_trim
from .filters import blast_filter, size_filter
from .kmers import split_into_kmers
from .markov import markov_filter


def filter_and_align(conf, id_run):
    """Pre-process the reads of a run.

    Steps: assignment of the reads to the samples and trimming of the tags
    and primers, size filter, BLAST filter, Markov filter (each one only if
    enabled in the configuration), alignment of each sample's variants, and
    splitting into kmers.

    Parameters
    ----------
    conf : dict
        Project configuration.
    id_run : int
        Run number.
    """
    conf["logs"].log("Filters", "Applying filters")

    assign_and_trim(conf, id_run)
    if conf["size"] != [-1, -1]:
        size_filter(conf, id_run)
    if conf["BLAST_eValue"] != -1:
        blast_filter(conf, id_run)
    if conf["mask_sequences"] != "":
        markov_filter(conf, id_run)
    align_samples(conf, id_run)
    split_into_kmers(conf, id_run)

    conf["logs"].log("Filters", "Filters applied. Time for features extractions.")
