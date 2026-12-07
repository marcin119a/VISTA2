"""Tests for vista.compare."""

import pytest
from helpers import vcf_line, write_vcf

from vista.compare import compare
from vista.vcfio import VcfError


def run_compare(tmp_path, calls, gold, threshold=10, **kwargs):
    calls_vcf = write_vcf(tmp_path / "calls.vcf", calls)
    gold_vcf = write_vcf(tmp_path / "gold.vcf", gold)
    out = tmp_path / "out.vcf"
    compare(calls_vcf, gold_vcf, threshold, out, **kwargs)
    return [ln.split("\t") for ln in out.read_text().splitlines() if not ln.startswith("#")]


def flags(rows):
    return {row[1]: row[7].rsplit("FLAG=", 1)[1] for row in rows}


def test_matching_call_is_tp_and_unmatched_is_fp(tmp_path):
    rows = run_compare(
        tmp_path,
        calls=[vcf_line(1, 1005, 58, end=1063), vcf_line(1, 9000, 80)],
        gold=[vcf_line(1, 1000, 58, end=1058)],
    )
    assert flags(rows) == {"1005": "TP", "9000": "FP"}


def test_call_outside_threshold_is_fp(tmp_path):
    rows = run_compare(
        tmp_path,
        calls=[vcf_line(1, 1100, 58, end=1158)],
        gold=[vcf_line(1, 1000, 58, end=1058)],
    )
    assert flags(rows) == {"1100": "FP"}


def test_threshold_is_exclusive(tmp_path):
    rows = run_compare(
        tmp_path,
        calls=[vcf_line(1, 1010, 58, end=1068)],
        gold=[vcf_line(1, 1000, 58, end=1058)],
        threshold=10,
    )
    assert flags(rows) == {"1010": "FP"}


def test_start_and_end_must_both_match(tmp_path):
    rows = run_compare(
        tmp_path,
        calls=[vcf_line(1, 1001, 58, end=5000)],
        gold=[vcf_line(1, 1000, 58, end=1058)],
    )
    assert flags(rows) == {"1001": "FP"}


def test_one_gold_record_claims_only_one_call(tmp_path):
    rows = run_compare(
        tmp_path,
        calls=[vcf_line(1, 1000, 58, end=1058), vcf_line(1, 1001, 58, end=1059)],
        gold=[vcf_line(1, 1000, 58, end=1058)],
    )
    assert flags(rows) == {"1000": "TP", "1001": "FP"}


def test_chromosomes_are_compared_independently(tmp_path):
    rows = run_compare(
        tmp_path,
        calls=[vcf_line(2, 1000, 58, end=1058)],
        gold=[vcf_line(1, 1000, 58, end=1058)],
    )
    assert [(r[0], flags([r])["1000"]) for r in rows] == [("2", "FP")]


def test_only_listed_chromosomes_are_evaluated(tmp_path):
    rows = run_compare(
        tmp_path,
        calls=[vcf_line("X", 5, 60), vcf_line(1, 5, 60)],
        gold=[],
        chromosomes=["X"],
    )
    assert [r[0] for r in rows] == ["X"]


def test_records_without_end_are_reported(tmp_path):
    no_end = "1\t10\t.\t.\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=60\n"
    with pytest.raises(VcfError, match="no INFO END"):
        run_compare(tmp_path, calls=[no_end], gold=[vcf_line(1, 10, 60)])


def test_output_is_tab_separated_with_a_flag_header(tmp_path):
    calls = write_vcf(tmp_path / "c.vcf", [vcf_line(1, 5, 60)])
    gold = write_vcf(tmp_path / "g.vcf", [])
    out = tmp_path / "o.vcf"
    compare(calls, gold, 10, out)
    text = out.read_text()
    assert "##INFO=<ID=FLAG" in text
    assert text.splitlines()[-1] == "1\t5\t.\t.\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=60;END=65;FLAG=FP"
