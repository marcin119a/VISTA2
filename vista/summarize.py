"""Precision / sensitivity / F-score of a TP/FP-labelled VCF (port of scripts/summarize2.py)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from vista.vcfio import read_records


@dataclass(frozen=True)
class Summary:
    tp: int
    fp: int
    gold_total: int

    @property
    def precision(self) -> float:
        called = self.tp + self.fp
        return self.tp / called if called else 0.0

    @property
    def sensitivity(self) -> float:
        return self.tp / self.gold_total if self.gold_total else 0.0

    @property
    def f_score(self) -> float:
        p, s = self.precision, self.sensitivity
        return 2 * p * s / (p + s) if p + s else 0.0


def summarize(labelled_vcf: str | Path, gold_vcf: str | Path) -> Summary:
    flags = [record.info.get("FLAG") for record in read_records(labelled_vcf)]
    gold_total = sum(1 for _ in read_records(gold_vcf))
    return Summary(flags.count("TP"), flags.count("FP"), gold_total)


def format_summary(label: str, summary: Summary) -> str:
    """Same text layout as the legacy summary.txt entries."""
    return (
        f"{label}\n\n"
        f"f score:  {summary.f_score}\n"
        f"Precision:  {summary.precision}\n"
        f"Sensitivity:  {summary.sensitivity}\n"
        "\n\n"
    )


def append_summary(path: str | Path, label: str, summary: Summary) -> None:
    with open(path, "a") as handle:
        handle.write(format_summary(label, summary))
