"""Tests for scripts/vista_merge.py - the SVLEN filter depends on the file position."""

from helpers import vcf_line, write_vcf
from vista_merge import merge_vcfs


def body(path):
    return [ln for ln in path.read_text().splitlines() if not ln.startswith("#")]


def test_each_input_keeps_only_its_own_length_range(tmp_path):
    files = [
        write_vcf(
            tmp_path / "f0.vcf", [vcf_line(1, 100, 40), vcf_line(1, 200, 60)]
        ),  # range 50-100
        write_vcf(
            tmp_path / "f1.vcf", [vcf_line(1, 300, 100), vcf_line(1, 400, 600)]
        ),  # range 100-500
        write_vcf(
            tmp_path / "f2.vcf", [vcf_line(1, 500, 700), vcf_line(1, 600, 1500)]
        ),  # range 500-1000
        write_vcf(
            tmp_path / "f3.vcf", [vcf_line(1, 700, 999), vcf_line(1, 800, 2000)]
        ),  # range >= 1000
    ]
    out = tmp_path / "VISTA.vcf"
    merge_vcfs(files, str(out))

    kept_positions = [ln.split("\t")[1] for ln in body(out)]
    assert kept_positions == ["200", "300", "500", "800"]


def test_output_has_header_and_original_lines(tmp_path):
    line = vcf_line(2, 1000, 75)
    files = [write_vcf(tmp_path / f"f{i}.vcf", [line] if i == 0 else []) for i in range(4)]
    out = tmp_path / "VISTA.vcf"
    merge_vcfs(files, str(out))

    text = out.read_text()
    assert text.startswith("##fileformat=VCFv4.2\n##source=VISTA")
    assert body(out) == [line.rstrip("\n")]


def test_records_without_plain_svlen_are_dropped(tmp_path):
    no_svlen = "1\t10\t.\t.\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=100\n"
    files = [write_vcf(tmp_path / f"f{i}.vcf", [no_svlen] if i == 0 else []) for i in range(4)]
    out = tmp_path / "VISTA.vcf"
    merge_vcfs(files, str(out))
    assert body(out) == []
