"""Published sources for measured values, and the exact conditions of one measurement.

A `Source` is a named edition of a publication. `source` registers one under a stable key, and
`measured` (in `unit_parsing.py`) refuses a key that was never registered. Registrations are kept
per program while it is checked, so unrelated programs cannot disagree about a key.
"""

from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from fractions import Fraction

from totum.errors import ChemError


@dataclass(frozen=True, order=True)
class Source:
    """A named edition of a published source for measured values."""

    key: str
    title: str
    edition: str = ""
    year: int | None = None
    doi: str = ""
    url: str = ""

    def __str__(self) -> str:
        """A short citation for printed claim evidence."""
        details = [self.edition, str(self.year) if self.year is not None else ""]
        return " ".join(part for part in (self.title, *details) if part)


@dataclass(frozen=True)
class MeasurementContext:
    """Exact conditions, sample label, and organism recorded with one measurement."""

    temperature: Fraction | None = None
    ph: Fraction | None = None
    sample: str | None = None
    organism: str | None = None

    def __str__(self) -> str:
        """Print only the context fields that were supplied."""
        fields = []
        if self.temperature is not None:
            fields.append(f"temperature {self.temperature} K")
        if self.ph is not None:
            fields.append(f"pH {self.ph}")
        if self.sample is not None:
            fields.append(f"sample {self.sample}")
        if self.organism is not None:
            fields.append(f"organism {self.organism}")
        return ", ".join(fields)


_CODATA_2022 = Source(
    "nist-codata-2022",
    "CODATA recommended values",
    year=2022,
    url="https://physics.nist.gov/cuu/Constants",
)
_BUILTIN_SOURCES = {_CODATA_2022.key: _CODATA_2022}
_PYTHON_SOURCES: dict[str, Source] = {}
_SOURCE_SCOPE: ContextVar[dict[str, Source] | None] = ContextVar("source_scope", default=None)


@contextmanager
def _source_scope(registry: dict[str, Source]) -> Iterator[None]:
    """Keep a program's declarations distinct from those of unrelated checks."""
    token = _SOURCE_SCOPE.set(registry)
    try:
        yield
    finally:
        _SOURCE_SCOPE.reset(token)


def _registry() -> dict[str, Source]:
    scoped = _SOURCE_SCOPE.get()
    return _PYTHON_SOURCES if scoped is None else scoped


def _registered_source(key: str) -> Source | None:
    return _BUILTIN_SOURCES.get(key) or _registry().get(key)


def _import_sources(sources: Mapping[str, Source]) -> None:
    """Merge a dependency's declarations only if all keys agree."""
    for key, found in sources.items():
        previous = _registered_source(key)
        if previous is not None and previous != found:
            raise ChemError(f"source key '{key}' already names {previous.title} {previous.edition}")
    _registry().update(sources)


def source(
    key: str,
    title: str | None = None,
    *,
    edition: str = "",
    year: int | None = None,
    doi: str = "",
    url: str = "",
) -> Source:
    """Register a bibliographic source with a title, or retrieve one by its stable key."""
    if title is None:
        if edition or year is not None or doi or url:
            raise ChemError("give a title when registering a source")
        found = _registered_source(key)
        if found is None:
            raise ChemError(f"unknown source key {key!r}; register it with source(...)")
        return found
    if not key.strip() or not title.strip():
        raise ChemError("a source needs a nonempty key and title")
    if year is not None and (type(year) is not int or year < 1):
        raise ChemError("a source year is a positive whole number")
    if doi and url:
        raise ChemError("give a source DOI or URL, not both")
    found = Source(key, title, edition, year, doi, url)
    _import_sources({key: found})
    return found
