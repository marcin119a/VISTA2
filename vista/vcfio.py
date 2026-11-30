"""Minimal VCF reading for VISTA: just enough to filter records by an INFO integer field."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path


class VcfError(ValueError):
    """Raised for VCF content VISTA cannot interpret."""


@dataclass(frozen=True)
class Record:
    chrom: str
    pos: int
    info: dict[str, str]
    line: str  # the original data line, without the trailing newline

    def int_info(self, key: str) -> int | None:
        """Integer value of an INFO key, or None if the key is absent."""
        value = self.info.get(key)
        if value is None:
            return None
        try:
            return int(value)
        except ValueError:
            raise VcfError(f"INFO {key}={value!r} is not an integer: {self.line!r}") from None


def parse_info(text: str) -> dict[str, str]:
    info: dict[str, str] = {}
    for part in text.split(";"):
        if part:
            key, _, value = part.partition("=")
            info[key] = value
    return info


def read_records(path: str | Path) -> Iterator[Record]:
    """Yield the data records of a VCF file, skipping header and blank lines."""
    with open(path) as handle:
        for number, raw in enumerate(handle, start=1):
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 8:
                raise VcfError(f"{path}:{number}: expected at least 8 columns, got {len(fields)}")
            try:
                pos = int(fields[1])
            except ValueError:
                raise VcfError(f"{path}:{number}: invalid POS {fields[1]!r}") from None
            yield Record(fields[0], pos, parse_info(fields[7]), line)
