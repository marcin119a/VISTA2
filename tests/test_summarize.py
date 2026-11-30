"""Tests for vista.summarize."""

import pytest
from helpers import vcf_line, write_vcf

from vista.summarize import Summary, append_summary, format_summary, summarize


def labelled(flag, pos):
    return f"1\t{pos}\t.\t.\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=60;END={pos + 60};FLAG={flag}\n"


def test_counts_tp_fp_and_gold_records(tmp_path):
    out = write_vcf(tmp_path / "o.vcf", [labelled("TP", 1), labelled("TP", 2), labelled("FP", 3)])
    gold = write_vcf(tmp_path / "g.vcf", [vcf_line(1, n, 60) for n in range(1, 5)])
    assert summarize(out, gold) == Summary(tp=2, fp=1, gold_total=4)


def test_metrics():
    s = Summary(tp=2, fp=1, gold_total=4)
    assert s.precision == pytest.approx(2 / 3)
    assert s.sensitivity == pytest.approx(0.5)
    assert s.f_score == pytest.approx(2 * (2 / 3) * 0.5 / (2 / 3 + 0.5))


def test_no_calls_gives_zeros_instead_of_dividing_by_zero():
    s = Summary(tp=0, fp=0, gold_total=0)
    assert (s.precision, s.sensitivity, s.f_score) == (0.0, 0.0, 0.0)


def test_only_false_positives_gives_zero_f_score():
    assert Summary(tp=0, fp=5, gold_total=3).f_score == 0.0


def test_summary_text_matches_the_legacy_layout():
    text = format_summary("out/mod.vcf", Summary(tp=1, fp=1, gold_total=2))
    assert text == ("out/mod.vcf\n\nf score:  0.5\nPrecision:  0.5\nSensitivity:  0.5\n\n\n")


def test_append_summary_appends(tmp_path):
    path = tmp_path / "summary.txt"
    s = Summary(tp=1, fp=0, gold_total=1)
    append_summary(path, "a", s)
    append_summary(path, "b", s)
    assert path.read_text().count("f score:") == 2
