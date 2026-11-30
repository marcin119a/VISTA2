"""Merge per-caller VCFs into one, keeping from each caller only its configured SVLEN range."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping
from pathlib import Path

from vista.config import Profile
from vista.vcfio import Record, read_records

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##source=VISTA\n"
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant detected">\n'
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of structural variant">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of structural variant">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


def check_inputs(inputs: Mapping[str, str | Path], profile: Profile) -> None:
    unknown = sorted(set(inputs) - set(profile.caller_names))
    if unknown:
        raise ValueError(
            f"inputs for callers not in profile '{profile.name}': {', '.join(unknown)} "
            f"(profile callers: {', '.join(profile.caller_names)})"
        )
    missing = [name for name in profile.caller_names if name not in inputs]
    if missing:
        raise ValueError(f"missing input VCF for: {', '.join(missing)}")


def merge_records(inputs: Mapping[str, str | Path], profile: Profile) -> Iterator[Record]:
    """Yield records caller by caller (in profile order), keeping each caller's SVLEN range."""
    check_inputs(inputs, profile)
    for caller in profile.callers:
        for record in read_records(inputs[caller.name]):
            svlen = record.int_info(caller.svlen_field)
            if svlen is not None and caller.accepts(svlen):
                yield record


def write_vcf(records: Iterable[Record], output: str | Path) -> None:
    with open(output, "w") as handle:
        handle.write(HEADER)
        for record in records:
            handle.write(record.line + "\n")


def merge_vcfs(inputs: Mapping[str, str | Path], profile: Profile, output: str | Path) -> None:
    write_vcf(merge_records(inputs, profile), output)
