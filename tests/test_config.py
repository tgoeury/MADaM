"""Tests of the configuration parsing."""

import os

import pytest
from conftest import write_ini

from madam.config import parse_config, parse_epsilons, read_config


def test_read_config_values(make_conf):
    conf = make_conf(size_min=100, size_max=200, frag_size=50)
    assert conf["project_name"] == "TEST"
    assert conf["size"] == [100, 200]
    assert conf["frag_size"] == 50
    assert conf["perplexities"] == [5, 10]
    assert conf["n_rep"] == 1
    assert conf["eps"] == [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    assert conf["ploidy"] == -1 and conf["min_extra_support"] == 0.2
    assert conf["n_jobs"] == 1 and conf["seed"] is None
    assert os.path.isdir("TEST_res") and os.path.exists("db/test.db")


def test_epsilon_range_has_no_float_drift():
    assert parse_epsilons("0.1, 1, 0.1") == [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]


def test_optional_options_and_overrides(workdir):
    ini = write_ini(workdir / "c.ini", mask="-1")
    text = ini.read_text().replace("fragment_size = -1\n", "")
    ini.write_text(text + "\n[Phase]\nploidy = 4\n")
    params = parse_config(str(ini))
    assert params["frag_size"] == -1          # missing option (old configurations)
    assert params["mask_sequences"] == ""     # -1 disables the Markov filter
    assert params["ploidy"] == 4
    conf = read_config(str(ini), n_jobs=3, seed=7)
    assert conf["n_jobs"] == 3 and conf["seed"] == 7
    conf["conn"].close()


def test_missing_file():
    with pytest.raises(FileNotFoundError):
        parse_config("does-not-exist.ini")
