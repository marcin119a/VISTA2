"""Tests for vista.py (CLI/orchestration). subprocess is mocked - the real scripts are not run."""

import argparse

import pytest

from vista import cli as vista


def make_args(**kw):
    defaults = dict(
        inputs=[], sample="human", output="out", gold=None, analysis=False, threshold=None
    )
    defaults.update(kw)
    return argparse.Namespace(**defaults)


# --- filter_vcfs_by_name ---------------------------------------------------


def test_filter_returns_files_in_order_of_names_not_inputs():
    inputs = ["delly_x.vcf", "manta_x.vcf"]
    assert vista.filter_vcfs_by_name(inputs, ["manta", "delly"]) == ["manta_x.vcf", "delly_x.vcf"]


def test_filter_raises_when_tool_missing():
    with pytest.raises(ValueError, match="octopus"):
        vista.filter_vcfs_by_name(["manta.vcf"], ["octopus"])


# --- merge_vcfs / analyze_vcfs --------------------------------------------


def test_merge_vcfs_rejects_unknown_sample():
    with pytest.raises(ValueError, match="Invalid sample"):
        vista.merge_vcfs(["a.vcf"], "cat", "out")


def test_merge_vcfs_builds_expected_command(monkeypatch):
    calls = []
    monkeypatch.setattr(vista.subprocess, "run", lambda cmd, check: calls.append((cmd, check)))
    vista.merge_vcfs(["a.vcf", "b.vcf"], "human", "out")
    assert calls == [
        (["python", "scripts/vista_merge.py", "out/VISTA.vcf", "a.vcf", "b.vcf"], True)
    ]


def test_analyze_vcfs_runs_compare_then_summarize(monkeypatch):
    calls = []
    monkeypatch.setattr(vista.subprocess, "run", lambda cmd, check: calls.append(cmd))
    vista.analyze_vcfs("gold.vcf", 10, "out")
    assert calls[0] == [
        "python",
        "scripts/compare_script.py",
        "10",
        "out/VISTA.vcf",
        "gold.vcf",
        "out/modified_VISTA_10.vcf",
    ]
    assert calls[1] == [
        "python",
        "scripts/summarize2.py",
        "out/modified_VISTA_10.vcf",
        "gold.vcf",
        "out/summary.txt",
    ]


# --- vista() ---------------------------------------------------------------


def test_vista_requires_at_least_four_inputs():
    with pytest.raises(ValueError, match="At least 4"):
        vista.vista(make_args(inputs=["a", "b", "c"]))


@pytest.mark.parametrize(
    "sample, tools",
    [
        ("human", ["octopus", "manta", "delly", "genomestrip"]),
        ("mouse", ["lumpy", "manta", "clever", "popdel"]),
    ],
)
def test_vista_passes_inputs_to_merge_in_fixed_tool_order(monkeypatch, sample, tools):
    # Order matters: vista_merge.py assigns the SVLEN range by file position.
    merged = {}
    monkeypatch.setattr(
        vista, "merge_vcfs", lambda files, s, out: merged.update(files=files, sample=s, out=out)
    )
    shuffled = [f"{t}.vcf" for t in reversed(tools)]
    vista.vista(make_args(inputs=shuffled, sample=sample))
    assert merged["files"] == [f"{t}.vcf" for t in tools]
    assert merged["sample"] == sample


def test_vista_analysis_requires_gold_and_threshold(monkeypatch):
    monkeypatch.setattr(vista, "merge_vcfs", lambda *a: None)
    inputs = [f"{t}.vcf" for t in ["octopus", "manta", "delly", "genomestrip"]]
    with pytest.raises(ValueError, match="Missing Gold"):
        vista.vista(make_args(inputs=inputs, analysis=True))


def test_vista_runs_analysis_when_requested(monkeypatch):
    seen = []
    monkeypatch.setattr(vista, "merge_vcfs", lambda *a: None)
    monkeypatch.setattr(vista, "analyze_vcfs", lambda *a: seen.append(a))
    inputs = [f"{t}.vcf" for t in ["octopus", "manta", "delly", "genomestrip"]]
    vista.vista(make_args(inputs=inputs, analysis=True, gold="g.vcf", threshold="5"))
    assert seen == [("g.vcf", "5", "out")]
