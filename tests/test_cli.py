"""Tests of the command line interface."""

import pytest
from conftest import needs_mafft, write_ini
from helpers import make_dataset, write_dataset

from madam import __version__
from madam.cli import main, parse_args


def test_load_requires_inputs():
    with pytest.raises(SystemExit):
        parse_args(["-a", "load", "-c", "x.ini"])


def test_action_is_required():
    with pytest.raises(SystemExit):
        parse_args(["-c", "x.ini"])


def test_version(capsys):
    with pytest.raises(SystemExit):
        parse_args(["--version"])
    assert __version__ in capsys.readouterr().out


def test_missing_configuration_is_reported(workdir):
    with pytest.raises(SystemExit, match="configuration error"):
        main(["-a", "extract", "-c", "missing.ini"])


@pytest.mark.slow
@needs_mafft
def test_load_then_classify(workdir):
    ini = write_ini(workdir / "c.ini", t1=20)
    text = ini.read_text().replace("perplexities = 5,10", "perplexities = 10")
    ini.write_text(text + "\n[Phase]\nploidy = 2\n")
    samples, reads, truth = make_dataset(n_samples=12, reads_per_allele=80, n_errors=25)
    csv, fasta = write_dataset(workdir, samples, reads)

    main(["-a", "load", "-c", str(ini), "-f", str(fasta), "-m", str(csv), "-r", "1", "-j", "2"])
    main(["-a", "classify", "-c", str(ini), "--seed", "3"])

    summary = (workdir / "TEST_res" / "TEST_true-sequences-results.txt").read_text().splitlines()
    header = summary[0].split("\t")
    found = {}
    for line in summary[1:]:
        row = dict(zip(header, line.split("\t"), strict=True))
        found.setdefault(row["sample_name"], set()).add(row["sequence"].upper())
    assert sum(found.get(name) == alleles for name, alleles in truth.items()) >= 0.8 * len(truth)
    assert "seed : 3" in (workdir / "TEST.logs").read_text()
