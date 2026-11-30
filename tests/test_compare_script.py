"""compare_script.py runs at import time (no main guard), so it is tested as a subprocess."""

import subprocess
import sys
from pathlib import Path

from helpers import vcf_line, write_vcf

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "compare_script.py"


def run_compare(tmp_path, software, gold, threshold):
    sw = write_vcf(tmp_path / "sw.vcf", software)
    gd = write_vcf(tmp_path / "gold.vcf", gold)
    out = tmp_path / "out.vcf"
    subprocess.run([sys.executable, str(SCRIPT), str(threshold), sw, gd, str(out)], check=True)
    return [ln.split() for ln in out.read_text().splitlines() if not ln.startswith("#")]


def test_matching_call_is_tp_and_unmatched_is_fp(tmp_path):
    rows = run_compare(
        tmp_path,
        software=[vcf_line(1, 1005, 58, end=1063), vcf_line(1, 9000, 80)],
        gold=[vcf_line(1, 1000, 58, end=1058)],
        threshold=10,
    )
    text = {r[1]: ";".join(r) for r in rows}
    assert "FLAG=TP" in text["1005"]
    assert "FLAG=FP" in text["9000"]


def test_call_outside_threshold_is_fp(tmp_path):
    rows = run_compare(
        tmp_path,
        software=[vcf_line(1, 1100, 58, end=1158)],
        gold=[vcf_line(1, 1000, 58, end=1058)],
        threshold=10,
    )
    assert len(rows) == 1 and "FLAG=FP" in ";".join(rows[0])


def test_same_gold_record_does_not_claim_two_calls(tmp_path):
    rows = run_compare(
        tmp_path,
        software=[vcf_line(1, 1000, 58, end=1058), vcf_line(1, 1001, 58, end=1059)],
        gold=[vcf_line(1, 1000, 58, end=1058)],
        threshold=10,
    )
    joined = [";".join(r) for r in rows]
    assert sum("FLAG=TP" in j for j in joined) == 1
    assert sum("FLAG=FP" in j for j in joined) == 1
