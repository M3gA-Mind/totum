"""Read tables whose numeric columns name their units in a CSV header."""

import csv
import hashlib
import io
import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from totum.errors import ChemError
from totum.sequences import beside_caller, read_lines
from totum.units import DataIdentity, Quantity, Source, _with_data, measured, parse_unit, quantity

_HEADER = re.compile(r"\s*(.*?)\s+\[([^\]]+)\]\s*")
Cell = Quantity | str | None


@dataclass(frozen=True)
class Column:
    """A named table column, with its unit or the marker `text`."""

    name: str
    unit: str
    cells: tuple[Cell, ...]


@dataclass(frozen=True)
class Table:
    """A CSV table whose numeric cells are quantities with their measured bounds."""

    columns: tuple[Column, ...]
    sources: frozenset[Source]

    @property
    def names(self) -> tuple[str, ...]:
        """The column names, in file order."""
        return tuple(column.name for column in self.columns)

    @property
    def rows(self) -> tuple[dict[str, Cell], ...]:
        """The records as mappings from column name to cell."""
        return tuple(
            {column.name: column.cells[row] for column in self.columns}
            for row in range(len(self.columns[0].cells))
        )

    def __getitem__(self, name: str) -> Column:
        """Find a column by name."""
        for column in self.columns:
            if column.name == name:
                return column
        raise KeyError(name)


def _header(text: str, path: Path, number: int) -> tuple[str, str]:
    """Read a header that makes its kind explicit."""
    match = _HEADER.fullmatch(text)
    if match is None or not match[1].strip():
        raise ChemError(
            f"{path.name}:{number}: write each heading as 'name [unit]' or 'name [text]'"
        )
    name, unit = match[1].strip(), match[2].strip()
    if not unit:
        raise ChemError(f"{path.name}:{number}: {name!r} needs a unit in brackets")
    if unit != "text":
        try:
            parse_unit("" if unit == "1" else unit)
        except ChemError as error:
            raise ChemError(f"{path.name}:{number}: {error}") from None
    return name, unit


def _cell(text: str, unit: str, source: Source | str, path: Path, row: int, name: str) -> Cell:
    """Read a cell, retaining a missing value and refusing malformed numbers."""
    if unit == "text":
        return text if text else None
    if not text:
        return None
    try:
        if "(" in text:
            return measured(f"{text} {'' if unit == '1' else unit}", source)
        return quantity(f"{text} {'' if unit == '1' else unit}")
    except ChemError as error:
        raise ChemError(f"{path.name}:{row}: cannot read {name!r}: {error}") from None


def read_csv_table(
    path: str | Path,
    source: Source | str | Mapping[str, Source | str],
) -> Table:
    """Read a UTF-8 CSV table; every heading names a unit, or says `[text]`.

    Numeric cells are exact quantities unless their value carries an uncertainty in brackets,
    as in `9.109(2)`. An empty cell is `None`. A relative path is beside the program that reads it.
    `source` is the citation for every measured cell, or a mapping from column names to citations.
    """
    file = beside_caller(path, 1)
    lines = read_lines(file)
    try:
        records = list(csv.reader(io.StringIO("\n".join(lines), newline=""), strict=True))
    except csv.Error as error:
        raise ChemError(f"{file.name}: cannot read CSV: {error}") from None
    if not records or not records[0] or not any(records[0]):
        raise ChemError(f"{file.name}: the first row must name its columns")
    headings = [_header(text, file, 1) for text in records[0]]
    digest = hashlib.sha256("\n".join(lines).encode("utf-8")).hexdigest()
    dataset = str(file.resolve())
    names = [name for name, _ in headings]
    if len(names) != len(set(names)):
        raise ChemError(f"{file.name}: column names must be unique")
    citations = tuple(
        source.get(name, "") if isinstance(source, Mapping) else source for name in names
    )
    columns: list[list[Cell]] = [[] for _ in headings]
    used_sources: set[Source] = set()
    for row_number, record in enumerate(records[1:], 2):
        if not any(record):
            continue
        if len(record) != len(headings):
            raise ChemError(
                f"{file.name}:{row_number}: has {len(record)} cells, but the header has "
                f"{len(headings)}"
            )
        for (name, unit), citation, text, cells in zip(
            headings, citations, record, columns, strict=True
        ):
            if unit != "text" and not isinstance(citation, (Source, str)):
                raise ChemError(f"{file.name}: no source was given for measured column {name!r}")
            if unit != "text" and citation == "" and "(" in text:
                raise ChemError(f"{file.name}:{row_number}: no source was given for {name!r}")
            cell = _cell(text, unit, citation, file, row_number, name)
            if isinstance(cell, Quantity):
                identity: DataIdentity = (dataset, digest, row_number, name)
                cell = _with_data(cell, identity)
                used_sources.update(cell.sources)
            cells.append(cell)
    return Table(
        tuple(
            Column(name, unit, tuple(cells))
            for (name, unit), cells in zip(headings, columns, strict=True)
        ),
        frozenset(used_sources),
    )
