"""The new merge must select the same records as scripts/vista_merge.py.

Lengths sitting exactly on a range boundary are excluded on purpose: the legacy script
duplicated them into both neighbouring callers (see test_merge.py for the new behaviour).
"""

import subprocess
import sys
from pathlib import Path

from helpers import vcf_line, write_vcf

from vista.config import load_profile
from vista.merge import merge_vcfs

LEGACY = Path(__file__).resolve().parent.parent / "scripts" / "vista_merge.py"


def body(path):
    return [ln for ln in path.read_text().splitlines() if not ln.startswith("#")]


def test_same_records_as_legacy_script(tmp_path):
    lengths = [10, 49, 50, 75, 99, 101, 250, 499, 501, 750, 999, 1001, 5000, -60]
    profile = load_profile("human")
    inputs = {
        name: write_vcf(
            tmp_path / f"{name}.vcf",
            [vcf_line(c, 1000 * c + i, n) for c in (1, 2) for i, n in enumerate(lengths)],
        )
        for name in profile.caller_names
    }
    legacy_out = tmp_path / "legacy.vcf"
    subprocess.run(
        [sys.executable, str(LEGACY), str(legacy_out)]
        + [str(inputs[name]) for name in profile.caller_names],
        check=True,
    )
    new_out = tmp_path / "new.vcf"
    merge_vcfs(inputs, profile, new_out)

    assert body(new_out) == body(legacy_out)
    assert body(new_out)  # guard against comparing two empty outputs
