"""Tests for the command line: python -m vista."""

import os
import subprocess
import sys
from pathlib import Path

import pytest
from helpers import vcf_line, write_vcf

from vista.cli import main


def make_vcfs(tmp_path, names=("octopus", "manta", "delly", "genomestrip")):
    lengths = {"octopus": 60, "manta": 300, "delly": 700, "genomestrip": 2000}
    return [
        write_vcf(tmp_path / f"{name}_HG002.vcf", [vcf_line(1, 1000 + i, lengths[name])])
        for i, name in enumerate(names)
    ]


def test_legacy_style_invocation_still_works(tmp_path):
    out = tmp_path / "results"
    code = main(["-i", *make_vcfs(tmp_path), "-s", "human", "-o", str(out)])
    assert code == 0
    assert (out / "VISTA.vcf").exists()


def test_custom_profile_file_with_explicit_caller_names(tmp_path):
    profile = tmp_path / "p.toml"
    profile.write_text(
        'name = "custom"\n'
        '[[callers]]\nname = "gridss"\nmin_svlen = 50\nmax_svlen = 500\n'
        '[[callers]]\nname = "sniffles"\nmin_svlen = 500\n'
    )
    a = write_vcf(tmp_path / "run1.vcf", [vcf_line(1, 10, 60), vcf_line(1, 20, 900)])
    b = write_vcf(tmp_path / "run2.vcf", [vcf_line(2, 30, 900), vcf_line(2, 40, 60)])
    out = tmp_path / "results"
    main(["--profile", str(profile), "-o", str(out), "-i", f"gridss={a}", f"sniffles={b}"])
    body = [ln for ln in (out / "VISTA.vcf").read_text().splitlines() if not ln.startswith("#")]
    assert [ln.split("\t")[:2] for ln in body] == [["1", "10"], ["2", "30"]]


def test_analysis_flag_runs_compare_and_summarize(tmp_path):
    gold = write_vcf(tmp_path / "gold.vcf", [vcf_line(1, 1000, 60)])
    out = tmp_path / "results"
    main(["-i", *make_vcfs(tmp_path), "-s", "human", "-o", str(out), "-g", gold, "-a", "-t", "5"])
    assert (out / "modified_VISTA_5.vcf").exists()
    assert (out / "summary.txt").exists()


def test_analysis_without_gold_fails_before_doing_any_work(tmp_path, capsys):
    out = tmp_path / "results"
    with pytest.raises(SystemExit) as exc:
        main(["-i", *make_vcfs(tmp_path), "-s", "human", "-o", str(out), "-a"])
    assert exc.value.code == 2
    assert "--analysis requires --gold and --threshold" in capsys.readouterr().err
    assert not out.exists()


def test_a_threshold_of_zero_is_a_valid_value(tmp_path):
    gold = write_vcf(tmp_path / "gold.vcf", [vcf_line(1, 1000, 60)])
    out = tmp_path / "results"
    code = main(
        ["-i", *make_vcfs(tmp_path), "-s", "human", "-o", str(out), "-g", gold, "-a", "-t", "0"]
    )
    assert code == 0


def test_missing_caller_is_reported_as_a_usage_error(tmp_path, capsys):
    files = make_vcfs(tmp_path, names=("octopus", "manta", "delly"))
    with pytest.raises(SystemExit) as exc:
        main(["-i", *files, "-s", "human", "-o", str(tmp_path / "o")])
    assert exc.value.code == 2
    assert "missing input VCF for: genomestrip" in capsys.readouterr().err


def test_sample_and_profile_are_mutually_exclusive(tmp_path):
    with pytest.raises(SystemExit):
        main(["-i", "a=b", "-s", "human", "--profile", "x.toml", "-o", str(tmp_path)])


def test_missing_input_file_is_a_usage_error_not_a_traceback(tmp_path, capsys):
    names = ("octopus", "manta", "delly", "genomestrip")
    args = ["-i", *[f"{n}={tmp_path / n}.vcf" for n in names], "-s", "human", "-o", str(tmp_path)]
    with pytest.raises(SystemExit) as exc:
        main(args)
    assert exc.value.code == 2
    assert "No such file" in capsys.readouterr().err


def test_python_dash_m_vista_runs_from_any_directory(tmp_path):
    out = tmp_path / "results"
    result = subprocess.run(
        [sys.executable, "-m", "vista", "-i", *make_vcfs(tmp_path), "-s", "human", "-o", str(out)],
        cwd=tmp_path,
        env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parent.parent)},
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert (out / "VISTA.vcf").exists()
