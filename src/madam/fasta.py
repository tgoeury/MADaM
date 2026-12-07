"""Reading and writing FASTA files."""

import re
from dataclasses import dataclass

_NON_NUCLEOTIDE = re.compile("[^ATCGatcg]")


@dataclass
class FastaRecord:
    """A FASTA record.

    Attributes
    ----------
    header : str
        Header line, without the leading ``>``.
    seq : str
        Sequence (lines concatenated).
    """

    header: str
    seq: str


def iter_fasta(path):
    r"""Iterate over the records of a FASTA file.

    Lines before the first header are ignored. Line ends (``\n`` or ``\r\n``)
    are stripped, so a missing final newline does not truncate the last sequence.

    Parameters
    ----------
    path : str
        Path of the FASTA file.

    Yields
    ------
    FastaRecord
    """
    header, chunks = None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    yield FastaRecord(header, "".join(chunks))
                header, chunks = line[1:], []
            elif header is not None:
                chunks.append(line)
    if header is not None:
        yield FastaRecord(header, "".join(chunks))


def read_fasta(path):
    """Read a FASTA file.

    Parameters
    ----------
    path : str
        Path of the FASTA file.

    Returns
    -------
    list of FastaRecord
    """
    return list(iter_fasta(path))


def write_fasta(path, records):
    """Write ``(identifier, sequence)`` pairs to a FASTA file.

    Parameters
    ----------
    path : str
        Output path (overwritten).
    records : iterable of (object, str)
        Identifiers (written after ``>``) and sequences.
    """
    with open(path, "w") as handle:
        for identifier, seq in records:
            handle.write(f">{identifier}\n{seq}\n")


def ungap(seq):
    """Remove everything that is not a nucleotide (gaps, dots, stars, N...).

    Parameters
    ----------
    seq : str
        DNA sequence, possibly aligned.

    Returns
    -------
    str
        The sequence restricted to the characters ``ATCGatcg``.
    """
    return _NON_NUCLEOTIDE.sub("", seq)
