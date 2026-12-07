"""Label merged calls as TP/FP against a gold standard (port of scripts/compare_script.py)."""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

from vista.config import DEFAULT_CHROMOSOMES
from vista.vcfio import Record, VcfError, read_records

HEADER = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant detected">\n'
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of structural variant">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of structural variant">\n'
    '##INFO=<ID=FLAG,Number=1,Type=String,Description="TP or FP relative to the gold standard">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


def _required(record: Record, key: str) -> int:
    value = record.int_info(key)
    if value is None:
        raise VcfError(f"record has no INFO {key}: {record.line!r}")
    return value


def label_calls(
    calls: list[Record], gold: list[Record], threshold: int
) -> tuple[list[Record], list[Record]]:
    """Split calls into (true positives, false positives) for one chromosome.

    A call is a TP when its start and end are both within `threshold` (exclusive) of a gold
    record. Each call can satisfy only one gold record, and gold records claim calls in order.
    """
    used = [False] * len(calls)
    true_positives = []
    for g in gold:
        g_end = _required(g, "END")
        for j, call in enumerate(calls):
            if (
                not used[j]
                and abs(g.pos - call.pos) < threshold
                and abs(g_end - _required(call, "END")) < threshold
            ):
                used[j] = True
                true_positives.append(call)
                break
    false_positives = [call for j, call in enumerate(calls) if not used[j]]
    return true_positives, false_positives


def _format(record: Record, flag: str) -> str:
    svlen = _required(record, "SVLEN")
    end = _required(record, "END")
    info = f"SVTYPE=DEL;SVLEN={svlen};END={end};FLAG={flag}"
    return f"{record.chrom}\t{record.pos}\t.\t.\t<DEL>\t.\tPASS\t{info}\n"


def compare(
    calls_vcf: str | Path,
    gold_vcf: str | Path,
    threshold: int,
    output: str | Path,
    chromosomes: Iterable[str] = DEFAULT_CHROMOSOMES,
) -> None:
    """Write `calls_vcf` records flagged TP/FP to `output`, chromosome by chromosome."""
    calls = list(read_records(calls_vcf))
    gold = list(read_records(gold_vcf))
    with open(output, "w") as handle:
        handle.write(HEADER)
        for chrom in chromosomes:
            tp, fp = label_calls(
                [r for r in calls if r.chrom == chrom],
                [r for r in gold if r.chrom == chrom],
                threshold,
            )
            handle.writelines(_format(r, "TP") for r in tp)
            handle.writelines(_format(r, "FP") for r in fp)
