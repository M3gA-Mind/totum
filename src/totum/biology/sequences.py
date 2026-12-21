"""DNA, RNA, and proteins as letters, read from FASTA files and gene tables.

A sequence is only its letters, checked against the alphabet of its kind. What the letters mean,
such as the genetic code or the atoms of each residue, belongs to the library in `src/lib/`.
Anything that is not exactly one of the letters is refused, because a guess would change the
molecule: an unknown base, a lowercase letter, a space.
"""

import sys
from collections.abc import Callable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import overload

from totum.errors import ChemError

_ALPHABETS = {
    "DNA": "ACGT",
    "RNA": "ACGU",
    "protein": "ACDEFGHIKLMNPQRSTVWY",
}
_WORDS = {"DNA": "dna", "RNA": "rna", "protein": "protein"}
_PAIRS = {"DNA": str.maketrans("ACGT", "TGCA"), "RNA": str.maketrans("ACGU", "UGCA")}
_STOP = "*"


def _refusal(kind: str, letters: str, at: int) -> str:
    """Say why the letter at `at` cannot be read, and what to write instead."""
    letter = letters[at]
    word, alphabet = _WORDS[kind], _ALPHABETS[kind]
    where = f"letter {at + 1} of {word}(...)"
    if letter.isspace():
        return f"{where} is a space or a line break; write the letters with nothing between them"
    if letter.islower() and letter.upper() in alphabet + ("U" if kind == "DNA" else ""):
        return (
            f"{where} is the lowercase {letter!r}; write capitals, and if lowercase marks a "
            "repeat in your file, decide first whether to keep that part"
        )
    if kind == "DNA" and letter == "U":
        return f"{where} is U, which is a base of RNA; write rna(...) or T"
    if kind == "RNA" and letter == "T":
        return f"{where} is T, which is a base of DNA; write dna(...) or U"
    if kind == "protein" and letter == _STOP:
        return f"{where} is a stop, '*', which may only end a protein"
    if kind != "protein" and letter in "NRYKMSWBDHV":
        return (
            f"{where} is {letter!r}, which stands for more than one base; "
            "use a source that states every base"
        )
    if kind == "protein" and letter in "BJOUXZ":
        return (
            f"{where} is {letter!r}, which is not one of the 20 amino acids that the genetic "
            "code gives; use a protein sequence with known, supported amino acids"
        )
    return f"{where} is {letter!r}, and {word}(...) is written only with {', '.join(alphabet)}"


@dataclass(frozen=True)
class Sequence:
    """A strand of DNA or RNA, or a protein, as the letters of its bases or amino acids.

    `dna("ATG")[0]` is `dna("A")`, and `dna("AT") + dna("G")` is `dna("ATG")`. Two sequences are
    equal when they are of one kind and have the same letters.
    """

    kind: str
    letters: str

    def __post_init__(self) -> None:
        """Refuse a sequence that is empty, or has a letter outside its alphabet."""
        if self.kind not in _ALPHABETS:
            raise ChemError(f"a sequence is DNA, RNA, or protein, not {self.kind!r}")
        word = _WORDS[self.kind]
        if not isinstance(self.letters, str):
            raise ChemError(f'{word}(...) takes its letters as text, such as {word}("ATG")')
        if not self.letters:
            raise ChemError(f"{word}(...) needs at least one letter")
        alphabet = _ALPHABETS[self.kind]
        body = self.letters
        # A stop may be the last letter, even the only one: the end of a protein, or a piece of it.
        if self.kind == "protein" and body.endswith(_STOP):
            body = body[:-1]
        for at, letter in enumerate(body):
            if letter not in alphabet:
                raise ChemError(_refusal(self.kind, self.letters, at))

    def __len__(self) -> int:
        """The number of bases or amino acids, counting a closing stop of a protein."""
        return len(self.letters)

    def __iter__(self) -> Iterator[Sequence]:
        """Each base or amino acid in turn, as a sequence of one letter."""
        return (Sequence(self.kind, letter) for letter in self.letters)

    @overload
    def __getitem__(self, at: int) -> Sequence: ...
    @overload
    def __getitem__(self, at: slice) -> Sequence: ...
    def __getitem__(self, at: int | slice) -> Sequence:
        """One letter, or a stretch of them, counted from 0 as in Python."""
        if isinstance(at, bool) or not isinstance(at, int | slice):
            raise ChemError(f"a place in a sequence is a whole number or a slice, not {at!r}")
        if isinstance(at, slice) and at.step not in (None, 1):
            raise ChemError("a stretch of a sequence is read in order, without a step")
        try:
            part = self.letters[at]
        except IndexError:
            raise ChemError(f"place {at} is outside a sequence of {len(self)}") from None
        if isinstance(at, slice) and not part:
            raise ChemError(
                f"the stretch {at.start}:{at.stop} of a sequence of {len(self)} is empty"
            )
        return Sequence(self.kind, part)

    def __add__(self, other: object) -> Sequence:
        """Join two sequences of one kind, end to start."""
        if not isinstance(other, Sequence) or other.kind != self.kind:
            raise ChemError(f"{_WORDS[self.kind]}(...) can only be joined to another of its kind")
        return Sequence(self.kind, self.letters + other.letters)

    def __str__(self) -> str:
        """The letters alone."""
        return self.letters

    def __repr__(self) -> str:
        """The way to write it again."""
        return f'{_WORDS[self.kind]}("{self.letters}")'

    def _pairs(self) -> dict[int, int]:
        if self.kind not in _PAIRS:
            raise ChemError("a protein has no bases to pair; only DNA and RNA do")
        return _PAIRS[self.kind]

    def complement(self) -> Sequence:
        """The bases that pair with these, each across from its partner, in the same order."""
        return Sequence(self.kind, self.letters.translate(self._pairs()))

    def reverse_complement(self) -> Sequence:
        """The other strand, read from its own start, as every strand is read."""
        return Sequence(self.kind, self.letters.translate(self._pairs())[::-1])

    def transcribed(self) -> Sequence:
        """The RNA copied from this DNA: the same letters, with U for T."""
        if self.kind != "DNA":
            raise ChemError(f"only DNA is transcribed; this is {self.kind}")
        return Sequence("RNA", self.letters.replace("T", "U"))


def dna(letters: str) -> Sequence:
    """A strand of DNA, from its start (the 5' end) to its end, such as `dna("ATGGCC")`."""
    return Sequence("DNA", letters)


def rna(letters: str) -> Sequence:
    """A strand of RNA, from its start (the 5' end) to its end, such as `rna("AUGGCC")`."""
    return Sequence("RNA", letters)


def protein(letters: str) -> Sequence:
    """A protein, from its first amino acid to its last, in one-letter codes; `*` may end it."""
    return Sequence("protein", letters)


def beside_caller(path: str | Path, depth: int) -> Path:
    """Find a file from the folder of the program that names it, unless the path is absolute.

    `depth` counts the frames between this function and that program.
    """
    if not isinstance(path, str | Path) or not str(path):
        raise ChemError(f"a file is named by its path as text, not {path!r}")
    if "\x00" in str(path):
        raise ChemError("give a file path without a null character")
    path = Path(path).expanduser()
    if path.is_absolute():
        return path
    caller = sys._getframe(depth + 1)
    named = caller.f_globals.get("__file__")
    # A program with a name reads beside it, even when that name is not a file on disk, as on the
    # site, which checks each program as /programs/program.totum.py. One with no name reads from
    # the working folder.
    return Path(named).resolve().parent / path if named else path.resolve()


def read_lines(path: Path) -> list[str]:
    """The lines of a text file, refused with a reason if it cannot be read as text."""
    try:
        raw = path.read_bytes()
    except OSError as error:
        raise ChemError(f"cannot read {path}: {error.strerror or error}") from None
    if raw[:2] == b"PK" or raw[:2] == b"\x1f\x8b":
        raise ChemError(f"{path.name} is compressed; unzip it first, and read the text inside")
    try:
        return raw.decode("utf-8-sig").splitlines()
    except UnicodeDecodeError:
        raise ChemError(f"{path.name} is not text in UTF-8") from None


def read_fasta(path: str | Path, kind: Callable[[str], Sequence]) -> dict[str, Sequence]:
    """Read the sequences of a FASTA file, by the first word of each `>` line.

    FASTA does not say what its letters are, so say it: `read_fasta("insulin.fa", dna)`. A
    relative path is read from the folder of the program.
    """
    if kind not in (dna, rna, protein):
        raise ChemError("say what the file holds: read_fasta(path, dna), rna, or protein")
    file = beside_caller(path, 1)
    found: dict[str, list[str]] = {}
    name = ""
    for number, line in enumerate(read_lines(file), 1):
        if line.startswith(">"):
            words = line[1:].split()
            if not words:
                raise ChemError(f"{file.name}:{number}: a '>' line must name its sequence")
            name = words[0]
            if name in found:
                raise ChemError(f"{file.name}:{number}: {name} is named twice; rename one")
            found[name] = []
        elif line.strip() and not line.startswith(";"):
            if not name:
                raise ChemError(f"{file.name}:{number}: letters before the first '>' line")
            found[name].append(line.strip())
    if not found:
        raise ChemError(f"{file.name} holds no '>' line, so it is not FASTA")
    read = {}
    for name, lines in found.items():
        if not lines:
            raise ChemError(f"{file.name}: {name} has no letters")
        try:
            read[name] = kind("".join(lines))
        except ChemError as error:
            raise ChemError(f"{file.name}: {name}: {error}") from None
    return read


@dataclass(frozen=True)
class Gene:
    """One contiguous coding region and its protein annotation on a stated reference build.

    `start` and `end` count from 1 and include both ends on the reference. `sequence` is
    supplied in coding order, from its own 5' end, on either strand. `protein` is the sequence
    stated by the file.
    """

    name: str
    build: str
    contig: str
    start: int
    end: int
    strand: str
    sequence: Sequence = field(repr=False)
    protein: Sequence = field(repr=False)


_GENE_COLUMNS = ("name", "contig", "start", "end", "strand", "sequence", "protein")
_BUILD_PREFIX = "# build:"


def _read_gene(cells: list[str], build: str, where: str) -> Gene:
    """Read one row without translating the DNA or making a reference lookup."""
    if len(cells) != len(_GENE_COLUMNS):
        raise ChemError(f"{where}: write seven tab-separated fields")
    name, contig, first, last, strand, bases, amino_acids = cells
    if not name.strip() or not contig.strip():
        raise ChemError(f"{where}: give the name and contig")
    where = f"{where}: {name}"
    try:
        if not all(value.isascii() and value.isdecimal() for value in (first, last)):
            raise ValueError
        start, end = int(first), int(last)
    except ValueError:
        raise ChemError(f"{where}: write start and end as positive whole numbers") from None
    if start < 1:
        raise ChemError(f"{where}: write start and end as positive whole numbers")
    if start > end:
        raise ChemError(f"{where}: start must be at or before end")
    if strand not in ("+", "-"):
        raise ChemError(f"{where}: write + or - for the strand")
    try:
        sequence = dna(bases)
        product = protein(amino_acids)
    except ChemError as error:
        raise ChemError(f"{where}: {error}") from None
    if len(sequence) % 3:
        raise ChemError(f"{where}: {len(sequence)} bases; supply a sequence of whole codons")
    if end - start + 1 != len(sequence):
        raise ChemError(f"{where}: give a contiguous interval to match the coding sequence length")
    return Gene(name, build, contig, start, end, strand, sequence, product)


def read_gene_set(path: str | Path, kind: Callable[[str], Sequence]) -> dict[str, Gene]:
    """Read a local UTF-8 gene table by name, with the coding sequence kind stated as `dna`.

    Write `# build: BUILD` before the tab-separated header, then one contiguous coding
    region and its annotated protein per row. A relative path is read beside the program.
    """
    if kind is not dna:
        raise ChemError("say what the coding sequences hold: read_gene_set(path, dna)")
    file = beside_caller(path, 1)
    build = ""
    columns_read = False
    genes: dict[str, Gene] = {}
    for number, line in enumerate(read_lines(file), 1):
        where = f"{file.name}:{number}"
        if line.startswith(_BUILD_PREFIX):
            if build:
                raise ChemError(f"{where}: state the reference build just once, before the header")
            build = line.removeprefix(_BUILD_PREFIX).strip()
            if not build:
                raise ChemError(f"{where}: state the reference build with '# build: BUILD'")
        elif line.startswith("#") or not line.strip():
            continue
        elif not build:
            raise ChemError(f"{where}: state the reference build with '# build: BUILD'")
        elif not columns_read:
            if tuple(line.split("\t")) != _GENE_COLUMNS:
                columns = ", ".join(_GENE_COLUMNS)
                raise ChemError(f"{where}: write the tab-separated header in this order: {columns}")
            columns_read = True
        else:
            gene = _read_gene(line.split("\t"), build, where)
            if gene.name in genes:
                raise ChemError(f"{where}: {gene.name} is named twice; give each row a unique name")
            genes[gene.name] = gene
    if not build:
        raise ChemError(f"{file.name}: state the reference build with '# build: BUILD'")
    if not genes:
        raise ChemError(f"{file.name}: add at least one gene row after the tab-separated header")
    return genes
