"""A person's genotypes, read from the raw file that 23andMe or AncestryDNA gives its customers.

Each row names a variant by its rsid, where it lies on the reference genome, and the two bases (or
one, on a chromosome that a person has once) found there. The reader says nothing about what a
variant does: the library does that, for the few variants it lists
([ADR 51](../../docs/adr/0051-describe-the-chemistry-of-life.md)).

A genome is private. No message from here shows a genotype; a message may name the rsid and the
line. Printing a `Genotypes` shows only where it came from and how many rows it has.
"""

import re
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path

from totum.errors import ChemError
from totum.biology.sequences import beside_caller, read_lines

_GENOMES = ("NCBI36", "GRCh37", "GRCh38")
_BUILDS = {"36": "NCBI36", "37": "GRCh37", "38": "GRCh38", "18": "NCBI36", "19": "GRCh37"}
# A file names its reference genome as NCBI's build ("build 37", "NCBI36", "GRCh37.p13") or as
# UCSC's ("hg18", "hg19", "hg38"). Every spelling is read, so that `build=` cannot silently
# relabel positions that the file says are on another one.
_BUILD = re.compile(r"\b(?:(?:build|GRCh|NCBI)\s*(3[678])(?:\.\d+)?|hg(18|19|38))\b", re.IGNORECASE)
_COLUMNS = {
    ("rsid", "chromosome", "position", "genotype"): "23andMe",
    ("rsid", "chromosome", "position", "allele1", "allele2"): "AncestryDNA",
}
# AncestryDNA numbers the chromosomes that are not numbered in a cell.
_ANCESTRY_CHROMOSOMES = {"23": "X", "24": "Y", "25": "XY", "26": "MT"}
_CHROMOSOMES = {str(n) for n in range(1, 23)} | {"X", "Y", "XY", "MT"}
# A base, or the D and I with which these files mark a deletion or an insertion.
_ALLELES = set("ACGTDI")
_NO_CALL = {"--", "0", "00", "-"}


@dataclass(frozen=True)
class Genotype:
    """What a file says of one variant: where it lies, and the bases found there.

    `alleles` has two letters, or one on a chromosome that this person has only once, such as
    X in most men, Y, and MT. Each is A, C, G, or T, or D or I for a deletion or an insertion.
    The bases are on the strand that the file uses, which both companies give as the forward
    strand of the reference.
    """

    rsid: str
    chromosome: str
    position: int
    build: str
    alleles: tuple[str, ...]

    def __repr__(self) -> str:
        """Where it lies, but not the bases, so that a log does not keep them by accident."""
        return f"Genotype({self.rsid}, chromosome {self.chromosome}, {self.build}:{self.position})"


@dataclass(frozen=True)
class Genotypes:
    """The genotypes of one person, looked up by rsid: `genome["rs671"]`.

    A variant that the file did not call, which it writes as `--` or `0`, is in the file but has
    no genotype, so looking it up is an error. So is a variant that the file does not hold.
    """

    source: str
    build: str
    file: str
    _rows: dict[str, tuple[str, int, tuple[str, ...] | None]] = field(repr=False)

    def __len__(self) -> int:
        """The number of rows, called or not."""
        return len(self._rows)

    def __contains__(self, rsid: object) -> bool:
        """Whether the file has a row for this variant, called or not."""
        return rsid in self._rows

    def __iter__(self) -> Iterator[str]:
        """The rsids, in the order of the file."""
        return iter(self._rows)

    def called(self, rsid: str) -> bool:
        """Whether the file has a genotype for this variant."""
        return rsid in self._rows and self._rows[rsid][2] is not None

    def __getitem__(self, rsid: str) -> Genotype:
        """The genotype of one variant."""
        if not isinstance(rsid, str):
            raise ChemError(
                f"a variant is named by its rsid as text, such as 'rs671', not {rsid!r}"
            )
        if rsid not in self._rows:
            raise ChemError(f"{self.file} has no row for {rsid}")
        chromosome, position, alleles = self._rows[rsid]
        if alleles is None:
            raise ChemError(f"{self.file} has a row for {rsid}, but no genotype was called there")
        return Genotype(rsid, chromosome, position, self.build, alleles)

    def __repr__(self) -> str:
        """Where it came from, and how many rows it has; never a genotype."""
        return f"Genotypes({self.source}, {self.build}, {len(self)} rows from {self.file})"


def _build(comments: list[str], stated: str | None, name: str) -> str:
    """The reference genome that the positions are on, from the file or from the reader."""
    found = {_BUILDS[a or b] for line in comments for a, b in _BUILD.findall(line)}
    if len(found) > 1:
        raise ChemError(f"{name} names several reference genomes: {', '.join(sorted(found))}")
    if stated is not None and stated not in _GENOMES:
        raise ChemError(f"a reference genome is one of {', '.join(_GENOMES)}, not {stated!r}")
    if found and stated is not None and stated not in found:
        raise ChemError(f"{name} says its positions are on {found.pop()}, not {stated}")
    if found:
        return found.pop()
    if stated is None:
        raise ChemError(
            f"{name} does not say which reference genome its positions are on; find out, and "
            "say it: read_genotypes(path, build='GRCh37')"
        )
    return stated


def _alleles(cells: list[str], source: str) -> tuple[str, ...] | None:
    """The alleles of a row, or None where no genotype was called; never a guess."""
    if source == "23andMe":
        call = cells[3]
        if call in _NO_CALL:
            return None
        alleles = tuple(call)
    else:
        if cells[3] in _NO_CALL and cells[4] in _NO_CALL:
            return None
        alleles = (cells[3], cells[4])
    if not 1 <= len(alleles) <= 2 or not set(alleles) <= _ALLELES:
        raise ValueError
    return alleles


def read_genotypes(path: str | Path, build: str | None = None) -> Genotypes:
    """Read the raw genotypes that 23andMe or AncestryDNA gives its customers.

    The file must be the text inside the download, with its header. A relative path is read from
    the folder of the program. If the header does not name the reference genome, give it, as in
    `build="GRCh37"`; if it does, `build` must agree.
    """
    file = beside_caller(path, 1)
    lines = read_lines(file)
    comments, columns, rows = [], None, {}
    for number, line in enumerate(lines, 1):
        if not line.strip():
            continue
        if columns is None:
            named = tuple(line.lstrip("#").split())
            if named in _COLUMNS:
                columns = named
            elif line.startswith("#"):
                comments.append(line)
            else:
                raise ChemError(
                    f"{file.name}:{number}: expected the header of a raw file from 23andMe "
                    "(rsid, chromosome, position, genotype) or AncestryDNA "
                    "(rsid, chromosome, position, allele1, allele2); no other is read"
                )
            continue
        if line.startswith("#"):
            # A comment below the header still counts, so that a reference genome named there
            # is checked against `build` like one named above it.
            comments.append(line)
            continue
        cells = line.split()
        if len(cells) != len(columns):
            raise ChemError(f"{file.name}:{number}: expected {len(columns)} columns")
        rsid, chromosome, position = cells[:3]
        source = _COLUMNS[columns]
        if source == "AncestryDNA":
            chromosome = _ANCESTRY_CHROMOSOMES.get(chromosome, chromosome)
        if chromosome not in _CHROMOSOMES:
            raise ChemError(f"{file.name}:{number}: {rsid} is on no chromosome that is known")
        if not position.isdigit():
            raise ChemError(f"{file.name}:{number}: the position of {rsid} is not a whole number")
        try:
            alleles = _alleles(cells, source)
        except ValueError:
            raise ChemError(
                f"{file.name}:{number}: the genotype of {rsid} is not one or two of A, C, G, T, "
                "D, and I"
            ) from None
        if rsid in rows:
            raise ChemError(f"{file.name}:{number}: {rsid} has two rows")
        rows[rsid] = (chromosome, int(position), alleles)
    if columns is None:
        raise ChemError(f"{file.name} has no header naming its columns, so it is not read")
    if not rows:
        raise ChemError(f"{file.name} has a header but no genotypes")
    return Genotypes(_COLUMNS[columns], _build(comments, build, file.name), file.name, rows)
