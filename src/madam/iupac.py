"""IUPAC nucleotide ambiguity codes."""

#: Regular expression matching each ambiguous IUPAC nucleotide code.
IUPAC_REGEX = {
    "R": "(A|G)",
    "Y": "(C|T)",
    "S": "(G|C)",
    "W": "(A|T)",
    "K": "(G|T)",
    "M": "(A|C)",
    "B": "(C|G|T)",
    "D": "(A|G|T)",
    "H": "(A|C|T)",
    "V": "(A|C|G)",
    "N": ".",
}

_IUPAC_TABLE = str.maketrans(IUPAC_REGEX)


def replace_iupac(seq):
    """Replace the ambiguous IUPAC codes of a DNA string by regular expressions.

    Parameters
    ----------
    seq : str
        DNA sequence, possibly with IUPAC codes (ex: ``"ACRT"``).

    Returns
    -------
    str
        Regular expression matching the sequence (ex: ``"AC(A|G)T"``).
    """
    return seq.translate(_IUPAC_TABLE)
