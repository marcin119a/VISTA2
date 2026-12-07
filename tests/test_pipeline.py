"""Tests for vista.pipeline: input resolution and the merge -> compare -> summarize run."""

import pytest
from helpers import vcf_line, write_vcf

from vista.config import load_profile
from vista.pipeline import resolve_inputs, run

HUMAN = load_profile("human")


# --- resolve_inputs -----------------------------------------------------------


def test_bare_paths_are_matched_by_file_name_in_any_order():
    tokens = ["d/delly_x.vcf", "d/Octopus.vcf", "d/genomestrip.vcf", "d/manta_x.vcf"]
    assert resolve_inputs(tokens, HUMAN) == {
        "delly": "d/delly_x.vcf",
        "octopus": "d/Octopus.vcf",
        "genomestrip": "d/genomestrip.vcf",
        "manta": "d/manta_x.vcf",
    }


def test_caller_equals_path_ignores_the_file_name():
    assert resolve_inputs(["manta=calls_1.vcf"], HUMAN) == {"manta": "calls_1.vcf"}


def test_directory_names_do_not_influence_bare_path_matching():
    # The legacy substring match on the full path assigned this file to 'manta'.
    assert resolve_inputs(["/runs/manta_run/delly.vcf"], HUMAN) == {
        "delly": "/runs/manta_run/delly.vcf"
    }


def test_path_containing_an_equals_sign_in_a_directory_is_a_bare_path():
    assert resolve_inputs(["/runs/a=b/manta.vcf"], HUMAN) == {"manta": "/runs/a=b/manta.vcf"}


def test_unknown_caller_name_is_rejected():
    with pytest.raises(ValueError, match="unknown caller 'lumpy'"):
        resolve_inputs(["lumpy=a.vcf"], HUMAN)


def test_file_name_matching_no_caller_asks_for_an_explicit_name():
    with pytest.raises(ValueError, match="matches no caller.*CALLER=PATH"):
        resolve_inputs(["calls.vcf"], HUMAN)


def test_file_name_matching_two_callers_is_ambiguous():
    with pytest.raises(ValueError, match="matches manta, delly"):
        resolve_inputs(["manta_delly.vcf"], HUMAN)


def test_two_files_for_one_caller_are_rejected():
    with pytest.raises(ValueError, match="more than one input VCF for 'manta'"):
        resolve_inputs(["manta=a.vcf", "manta=b.vcf"], HUMAN)


# --- run ----------------------------------------------------------------------


def make_inputs(tmp_path):
    rows = {
        "octopus": [(1000, 60)],
        "manta": [(2000, 300)],
        "delly": [(3000, 700)],
        "genomestrip": [(4000, 2000), (9000, 3000)],
    }
    return {
        name: write_vcf(tmp_path / f"{name}.vcf", [vcf_line(1, p, n) for p, n in calls])
        for name, calls in rows.items()
    }


def test_run_merges_into_the_output_folder(tmp_path):
    out = tmp_path / "results" / "nested"
    run(make_inputs(tmp_path), HUMAN, str(out))
    merged = [ln for ln in (out / "VISTA.vcf").read_text().splitlines() if not ln.startswith("#")]
    assert [ln.split("\t")[1] for ln in merged] == ["1000", "2000", "3000", "4000", "9000"]
    assert not (out / "summary.txt").exists()


def test_run_with_analysis_writes_labelled_vcf_and_summary(tmp_path, capsys):
    out = tmp_path / "out"
    gold = write_vcf(
        tmp_path / "gold.vcf",
        [vcf_line(1, 1002, 60), vcf_line(1, 2001, 300), vcf_line(1, 7000, 100)],
    )
    run(make_inputs(tmp_path), HUMAN, str(out), analysis=True, gold=gold, threshold=10)

    labelled = (out / "modified_VISTA_10.vcf").read_text()
    assert labelled.count("FLAG=TP") == 2
    assert labelled.count("FLAG=FP") == 3
    summary = (out / "summary.txt").read_text()
    assert "Precision:  0.4\n" in summary
    assert "Sensitivity:  0.6666666666666666\n" in summary
    assert "Comparison for 10 completed" in capsys.readouterr().out


def test_run_with_analysis_requires_gold_and_threshold(tmp_path):
    with pytest.raises(ValueError, match="requires a gold standard"):
        run(make_inputs(tmp_path), HUMAN, str(tmp_path / "o"), analysis=True)
