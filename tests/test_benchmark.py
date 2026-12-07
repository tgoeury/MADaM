"""Test of the benchmark (simulation + classification + scoring)."""

import pytest
from conftest import needs_mafft

from madam import benchmark


@pytest.mark.slow
@needs_mafft
def test_benchmark_runs_and_scores(workdir):
    benchmark.main(["-l", "120", "-n", "4", "-d", "0.05", "-N", "15", "-C", "7",
                    "-e", "0.002", "-r", "7", "-t", "unit", "-j", "2"])
    results = (workdir / "stress_test_unit_res" / "stress_test_unit_results.txt").read_text()
    values = dict(line.split("\t") for line in results.splitlines()[1:])
    assert {"score", "recall", "genotype_accuracy", "seed"} <= values.keys()
    assert float(values["recall"]) > 0.9
