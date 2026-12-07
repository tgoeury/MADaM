"""Tests of the small utility modules: fasta, IUPAC, logs, progress bar, db, utils."""

import pytest

from madam import fasta, iupac
from madam.db import open_database
from madam.logs import Logs
from madam.progress import ProgressBar
from madam.utils import create_dir, percent, run_command


def test_read_fasta_multiline(tmp_path):
    path = tmp_path / "x.fasta"
    path.write_text("ignored\n>s1 desc\nACGT\nAC\n>s2\r\nGG")
    recs = fasta.read_fasta(str(path))
    assert [r.header for r in recs] == ["s1 desc", "s2"]
    assert [r.seq for r in recs] == ["ACGTAC", "GG"]   # no final newline: nothing lost


def test_write_then_read_fasta(tmp_path):
    path = str(tmp_path / "x.fasta")
    fasta.write_fasta(path, [(1, "AC"), ("b", "GT")])
    assert fasta.read_fasta(path) == [fasta.FastaRecord("1", "AC"), fasta.FastaRecord("b", "GT")]


def test_ungap_removes_non_nucleotides():
    assert fasta.ungap("A-C.G*TNn acgt") == "ACGTacgt"


def test_replace_iupac():
    assert iupac.replace_iupac("ARN") == "A(A|G)."
    assert iupac.replace_iupac("ACGT") == "ACGT"


def test_create_dir_idempotent(tmp_path):
    target = tmp_path / "a" / "b"
    create_dir(str(target))
    create_dir(str(target))
    create_dir("")
    assert target.is_dir()


def test_run_command_reports_failures():
    run_command(["true"])
    with pytest.raises(RuntimeError, match="Command failed"):
        run_command(["false"])
    with pytest.raises(FileNotFoundError):
        run_command(["madam-this-program-does-not-exist"])


def test_percent():
    assert percent(1, 3) == 33.33
    assert percent(1, 0) == 0


def test_logs_write_and_print(tmp_path, capsys):
    Logs(str(tmp_path / "P.logs"), verbose=True).log("title", "hello")
    assert "TITLE - hello" in (tmp_path / "P.logs").read_text()
    assert "hello" in capsys.readouterr().out


def test_progress_bar(capsys):
    pb = ProgressBar(2, "Bar", maxbar=10)
    pb.update()
    pb.update()
    out = capsys.readouterr().out
    assert "100 %" in out and out.endswith("\n")
    ProgressBar(2, "Quiet", enabled=False).update()
    assert capsys.readouterr().out == ""


def test_open_database_schema(tmp_path):
    path = str(tmp_path / "d" / "x.db")
    conn = open_database(path)
    tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    assert {"samples", "sequences", "variants", "kmers", "kmers_seq", "assign_stats",
            "tSNE_statistics", "tSNE_results", "projects", "replicates"} <= tables
    conn.execute("INSERT INTO samples (id_sample) VALUES (1)")
    conn.commit()
    conn.close()
    # Re-opening keeps the data and (re)creates the indexes
    conn = open_database(path)
    assert conn.execute("SELECT COUNT(*) FROM samples").fetchone()[0] == 1
    indexes = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='index'")}
    assert "idx_kmers_sample" in indexes
    conn.close()
