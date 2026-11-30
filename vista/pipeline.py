"""The VISTA pipeline: merge caller VCFs, then optionally label and summarize them."""

from __future__ import annotations

import os
from collections.abc import Mapping, Sequence
from pathlib import Path

from vista.compare import compare
from vista.config import Profile
from vista.merge import merge_vcfs
from vista.summarize import append_summary, summarize


def resolve_inputs(tokens: Sequence[str], profile: Profile) -> dict[str, str]:
    """Map command-line input tokens to profile callers.

    A token is either 'caller=path' or a bare path, which is assigned to the one caller
    whose name appears (case-insensitively) in the file name.
    """
    resolved: dict[str, str] = {}

    def assign(caller: str, path: str) -> None:
        if caller in resolved:
            raise ValueError(f"more than one input VCF for '{caller}': {resolved[caller]}, {path}")
        resolved[caller] = path

    for token in tokens:
        name, sep, path = token.partition("=")
        if sep and os.sep not in name:
            if name not in profile.caller_names:
                raise ValueError(
                    f"unknown caller '{name}' in '{token}' "
                    f"(profile '{profile.name}' has: {', '.join(profile.caller_names)})"
                )
            assign(name, path)
            continue
        basename = os.path.basename(token).lower()
        matches = [c for c in profile.caller_names if c.lower() in basename]
        if len(matches) != 1:
            reason = "matches no caller" if not matches else f"matches {', '.join(matches)}"
            raise ValueError(
                f"cannot tell which caller '{token}' belongs to: its file name {reason}; "
                f"use CALLER=PATH (callers: {', '.join(profile.caller_names)})"
            )
        assign(matches[0], token)
    return resolved


def run(
    inputs: Mapping[str, str],
    profile: Profile,
    output_dir: str,
    analysis: bool = False,
    gold: str | None = None,
    threshold: int | None = None,
) -> None:
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    merged = f"{output_dir}/VISTA.vcf"
    merge_vcfs(inputs, profile, merged)

    if not analysis:
        return
    if gold is None or threshold is None:
        raise ValueError("analysis requires a gold standard VCF and a threshold")

    compared = f"{output_dir}/modified_VISTA_{threshold}.vcf"
    compare(merged, gold, threshold, compared, profile.chromosomes)
    print(f"Comparison for {threshold} completed. Output file: {compared}")

    record = f"{output_dir}/summary.txt"
    append_summary(record, compared, summarize(compared, gold))
    print(f"Summarization for {threshold} completed. Summary output file: {record}")
