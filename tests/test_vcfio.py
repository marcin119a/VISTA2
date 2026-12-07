"""Tests for vista.vcfio."""

import pytest
from helpers import vcf_line, write_vcf

from vista.vcfio import VcfError, parse_info, read_records


def test_parse_info_handles_values_and_flags():
    assert parse_info("SVTYPE=DEL;SVLEN=-58;IMPRECISE;END=10") == {
        "SVTYPE": "DEL",
        "SVLEN": "-58",
        "IMPRECISE": "",
        "END": "10",
    }


def test_read_records_skips_headers_and_blank_lines(tmp_path):
    path = write_vcf(tmp_path / "a.vcf", [vcf_line(1, 100, 58), "\n", vcf_line("X", 200, 60)])
    records = list(read_records(path))
    assert [(r.chrom, r.pos) for r in records] == [("1", 100), ("X", 200)]
    assert records[0].int_info("SVLEN") == 58
    assert records[0].line == vcf_line(1, 100, 58).rstrip("\n")


def test_int_info_is_none_for_a_missing_key(tmp_path):
    path = write_vcf(tmp_path / "a.vcf", ["1\t10\t.\t.\t<DEL>\t.\tPASS\tSVTYPE=DEL\n"])
    assert next(read_records(path)).int_info("SVLEN") is None


def test_non_integer_value_raises(tmp_path):
    path = write_vcf(tmp_path / "a.vcf", ["1\t10\t.\t.\t<DEL>\t.\tPASS\tSVLEN=5,6\n"])
    with pytest.raises(VcfError, match="not an integer"):
        next(read_records(path)).int_info("SVLEN")


def test_short_lines_report_file_and_line_number(tmp_path):
    path = write_vcf(tmp_path / "a.vcf", ["1\t10\t.\n"])
    with pytest.raises(VcfError, match=r"a\.vcf:3: expected at least 8 columns"):
        list(read_records(path))
