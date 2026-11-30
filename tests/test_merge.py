"""Tests for vista.merge: profile-driven merging of caller VCFs."""

import pytest
from helpers import vcf_line, write_vcf

from vista.config import Caller, Profile, load_profile
from vista.merge import merge_records, merge_vcfs


def body(path):
    return [ln for ln in path.read_text().splitlines() if not ln.startswith("#")]


def human_inputs(tmp_path, per_caller):
    return {
        name: write_vcf(tmp_path / f"{name}.vcf", [vcf_line(1, pos, n) for pos, n in rows])
        for name, rows in per_caller.items()
    }


def test_each_caller_contributes_only_its_own_range(tmp_path):
    inputs = human_inputs(
        tmp_path,
        {
            "octopus": [(10, 40), (20, 60)],
            "manta": [(30, 300), (40, 600)],
            "delly": [(50, 700), (60, 1500)],
            "genomestrip": [(70, 999), (80, 2000)],
        },
    )
    merged = [r.pos for r in merge_records(inputs, load_profile("human"))]
    assert merged == [20, 30, 50, 80]


def test_boundary_lengths_are_taken_from_exactly_one_caller(tmp_path):
    # The legacy script took 100/500/1000 from both neighbouring callers.
    inputs = human_inputs(
        tmp_path,
        {name: [(1, 100), (2, 500), (3, 1000)] for name in load_profile("human").caller_names},
    )
    merged = list(merge_records(inputs, load_profile("human")))
    assert sorted(r.int_info("SVLEN") for r in merged) == [100, 500, 1000]


def test_output_follows_profile_order_not_dict_order(tmp_path):
    inputs = human_inputs(
        tmp_path,
        {
            "genomestrip": [(4, 2000)],
            "delly": [(3, 700)],
            "manta": [(2, 300)],
            "octopus": [(1, 60)],
        },
    )
    assert [r.pos for r in merge_records(inputs, load_profile("human"))] == [1, 2, 3, 4]


def test_missing_caller_input_is_reported(tmp_path):
    inputs = human_inputs(tmp_path, {"octopus": [], "manta": [], "delly": []})
    with pytest.raises(ValueError, match="missing input VCF for: genomestrip"):
        list(merge_records(inputs, load_profile("human")))


def test_unknown_caller_input_is_reported(tmp_path):
    inputs = human_inputs(tmp_path, {n: [] for n in ("octopus", "manta", "delly", "genomestrip")})
    inputs["lumpy"] = inputs["manta"]
    with pytest.raises(ValueError, match="not in profile 'human': lumpy"):
        list(merge_records(inputs, load_profile("human")))


def test_custom_profile_with_other_field_and_negative_lengths(tmp_path):
    profile = Profile(
        "custom",
        (Caller("sniffles", 50, 200, svlen_field="LEN", abs_svlen=True), Caller("other", 200)),
    )
    sniffles = tmp_path / "s.vcf"
    sniffles.write_text(
        "1\t1\t.\t.\t<DEL>\t.\tPASS\tLEN=-80\n"  # kept: |-80| in [50, 200)
        "1\t2\t.\t.\t<DEL>\t.\tPASS\tLEN=-300\n"  # out of range
        "1\t3\t.\t.\t<DEL>\t.\tPASS\tSVLEN=-80\n"  # no LEN field: skipped
    )
    other = write_vcf(tmp_path / "o.vcf", [vcf_line(2, 9, 500)])
    merged = merge_records({"sniffles": sniffles, "other": other}, profile)
    assert [(r.chrom, r.pos) for r in merged] == [("1", 1), ("2", 9)]


def test_merge_vcfs_writes_a_valid_header_and_the_original_lines(tmp_path):
    inputs = human_inputs(
        tmp_path, {"octopus": [(5, 75)], "manta": [], "delly": [], "genomestrip": []}
    )
    out = tmp_path / "VISTA.vcf"
    merge_vcfs(inputs, load_profile("human"), out)
    text = out.read_text()
    assert text.startswith("##fileformat=VCFv4.2\n##source=VISTA\n")
    assert "\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" in text
    assert body(out) == [vcf_line(1, 5, 75).rstrip("\n")]
