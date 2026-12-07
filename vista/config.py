"""Profile configuration: which callers VISTA merges and which SVLEN range each one owns."""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover - exercised only on Python < 3.11
    import tomli as tomllib

PROFILES_DIR = Path(__file__).parent / "profiles"
DEFAULT_CHROMOSOMES = tuple(str(i) for i in range(1, 23))

_CALLER_KEYS = {"name", "min_svlen", "max_svlen", "svlen_field", "abs_svlen"}
_PROFILE_KEYS = {"name", "callers", "chromosomes"}


class ConfigError(ValueError):
    """Raised when a profile is malformed."""


@dataclass(frozen=True)
class Caller:
    """One SV caller and the half-open SVLEN range [min_svlen, max_svlen) it contributes."""

    name: str
    min_svlen: int = 0
    max_svlen: int | None = None
    svlen_field: str = "SVLEN"
    abs_svlen: bool = False  # many callers report deletions with a negative SVLEN

    def __post_init__(self) -> None:
        if not self.name:
            raise ConfigError("caller name must not be empty")
        if self.max_svlen is not None and self.max_svlen <= self.min_svlen:
            raise ConfigError(
                f"caller '{self.name}': max_svlen ({self.max_svlen}) must be greater "
                f"than min_svlen ({self.min_svlen})"
            )

    def accepts(self, svlen: int) -> bool:
        if self.abs_svlen:
            svlen = abs(svlen)
        return svlen >= self.min_svlen and (self.max_svlen is None or svlen < self.max_svlen)

    def _overlaps(self, other: Caller) -> bool:
        inf = float("inf")
        self_max = inf if self.max_svlen is None else self.max_svlen
        other_max = inf if other.max_svlen is None else other.max_svlen
        return self.min_svlen < other_max and other.min_svlen < self_max


@dataclass(frozen=True)
class Profile:
    name: str
    callers: tuple[Caller, ...]
    chromosomes: tuple[str, ...] = field(default=DEFAULT_CHROMOSOMES)

    def __post_init__(self) -> None:
        if not self.callers:
            raise ConfigError(f"profile '{self.name}' defines no callers")
        names = [c.name for c in self.callers]
        for name in names:
            if names.count(name) > 1:
                raise ConfigError(f"profile '{self.name}': duplicate caller '{name}'")
        for i, a in enumerate(self.callers):
            for b in self.callers[i + 1 :]:
                if a._overlaps(b):
                    raise ConfigError(
                        f"profile '{self.name}': SVLEN ranges of '{a.name}' and '{b.name}' overlap"
                    )

    @property
    def caller_names(self) -> tuple[str, ...]:
        return tuple(c.name for c in self.callers)


def _check_keys(table: dict[str, Any], allowed: set[str], where: str) -> None:
    unknown = sorted(set(table) - allowed)
    if unknown:
        raise ConfigError(f"{where}: unknown key(s) {', '.join(unknown)}")


def parse_profile(data: dict[str, Any]) -> Profile:
    """Build a Profile from an already-parsed TOML table."""
    _check_keys(data, _PROFILE_KEYS, "profile")
    name = data.get("name")
    if not name:
        raise ConfigError("profile: missing 'name'")
    raw_callers = data.get("callers", [])
    callers = []
    for raw in raw_callers:
        _check_keys(raw, _CALLER_KEYS, f"profile '{name}' caller {raw.get('name', '?')!r}")
        if "name" not in raw:
            raise ConfigError(f"profile '{name}': a caller is missing 'name'")
        callers.append(Caller(**raw))
    kwargs: dict[str, Any] = {}
    if "chromosomes" in data:
        kwargs["chromosomes"] = tuple(str(c) for c in data["chromosomes"])
    return Profile(name=name, callers=tuple(callers), **kwargs)


def load_profile(ref: str | Path) -> Profile:
    """Load a profile from a TOML file path, or a bundled profile by name ('human', 'mouse')."""
    path = Path(ref)
    if not path.suffix and not path.exists():
        path = PROFILES_DIR / f"{ref}.toml"
    if not path.is_file():
        bundled = ", ".join(bundled_profile_names())
        raise ConfigError(f"profile '{ref}' not found (bundled profiles: {bundled})")
    try:
        with path.open("rb") as handle:
            data = tomllib.load(handle)
    except tomllib.TOMLDecodeError as exc:
        raise ConfigError(f"{path}: invalid TOML: {exc}") from exc
    return parse_profile(data)


def bundled_profile_names() -> list[str]:
    return sorted(p.stem for p in PROFILES_DIR.glob("*.toml"))
