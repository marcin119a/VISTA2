"""vista.compare must label calls exactly like scripts/compare_script.py."""

import subprocess
import sys
from pathlib import Path

from helpers import vcf_line, write_vcf

from vista.compare import compare

LEGACY = Path(__file__).resolve().parent.parent / "scripts" / "compare_script.py"


def rows(path):
    # The legacy output is space-separated, the new one tab-separated: compare the tokens.
    return [ln.split() for ln in path.read_text().splitlines() if not ln.startswith("#")]


def test_same_labels_as_legacy_script(tmp_path):
    gold, calls = [], []
    for chrom in (1, 2, 22):
        for i in range(12):
            start = 10_000 * chrom + 500 * i
            gold.append(vcf_line(chrom, start, 80))
            if i % 3 == 0:
                calls.append(vcf_line(chrom, start + 3, 82, end=start + 80))  # TP
            if i % 4 == 0:
                calls.append(vcf_line(chrom, start + 4, 80))  # duplicate claim -> FP
            if i % 5 == 0:
                calls.append(vcf_line(chrom, start + 300, 80))  # unrelated -> FP
    calls_vcf = write_vcf(tmp_path / "calls.vcf", calls)
    gold_vcf = write_vcf(tmp_path / "gold.vcf", gold)

    legacy_out = tmp_path / "legacy.vcf"
    subprocess.run(
        [sys.executable, str(LEGACY), "10", str(calls_vcf), str(gold_vcf), str(legacy_out)],
        check=True,
    )
    new_out = tmp_path / "new.vcf"
    compare(calls_vcf, gold_vcf, 10, new_out)

    assert rows(new_out) == rows(legacy_out)
    assert any("FLAG=TP" in r[-1] for r in rows(new_out))
    assert any("FLAG=FP" in r[-1] for r in rows(new_out))
