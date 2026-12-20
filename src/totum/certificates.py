"""A second, small checker for proofs about every case, which trusts nothing of the prover.

`totum --proofs proofs.json program.totum.py` writes down each proof that the prover found, and
this reads it and checks each step. It imports nothing else of Totum, and it searches for
nothing. It can run by itself:

    python -m totum.certificates proofs.json

**What a formula is here.** A polynomial with exact fractions, in *atoms*. An atom is an unknown, or
the root of a polynomial in earlier atoms, or one over such a polynomial, or e to the power of such
a polynomial, or its natural logarithm, or a definite integral, which is its antiderivative at the
end less at the start, by the fundamental theorem, or the least of finitely many polynomials in
unknowns, which is one of them and not above any. An `exp` or `log` atom is opaque to
`_vanishes`: only the steps `exp`, `exp_zero`, `exp_add`, `exp_log`, `log_exp`, `exp_mono`,
`log_mono`, `exp_bound`, `exp_strict`, `exp_quadratic`, `exp_midpoint`, `log_bound`,
and `log_enclosure` say anything of it. So
`1 / x + sqrt(y)` is the sum of two atoms. A polynomial is `[[number, [[atom, power], ...]], ...]`,
and a claim is `[kind, polynomial]`, which says that the polynomial is `>`, `>=`, `==`, or `!=`
zero.

**What a proof is here.** A list of steps, each of which adds one fact. `Run` has all the kinds.
Nearly all the work is done by one of them: a sum of products of known facts and squares is the
goal. `_vanishes` decides whether two formulas are the same, wherever they have a value.

**What has to be trusted.** This file: about a dozen kinds of steps, and the rules at the end
for motion and for steps, which the docstrings of `lasts`, `happens`, `settles`, `repeats`, and
`joined` argue, and here those of `_check_reaches`, `_turned`, and `_check_encloses`.
And that the formulas written down are those of the program, which is up to `witness.py`. A claim
says nothing of units, as the prover has checked those.
"""

import gzip
import hashlib
import io
import json
import os
import re
import sys
import tempfile
import unicodedata
from collections.abc import Callable, Container, Iterable, Mapping, Sequence
from contextlib import ExitStack, suppress
from dataclasses import dataclass, field, replace
from fractions import Fraction
from functools import partial
from graphlib import CycleError, TopologicalSorter
from itertools import chain, pairwise, permutations, product
from math import ceil, comb, factorial, floor, gcd, isqrt
from pathlib import Path
from typing import Any
from zlib import ZLIB_RUNTIME_VERSION, ZLIB_VERSION
from zlib import error as ZlibError

Monomial = tuple[tuple[int, int], ...]
Polynomial = dict[Monomial, Fraction]
Claim = tuple[str, Polynomial]
Json = Any
"""What `json` gives. Each part is checked where it is read, and whatever else fails is refused."""

FORMAT = 2
_KINDS = (">", ">=", "==", "!=")
_UNIVERSAL_NUMBERS = ("numbers", "cases", "partials")
_NUMBERS = (*_UNIVERSAL_NUMBERS, "there_is", "there_is_by", "refutes")
_OPPOSITE = {">": ">=", ">=": ">"}
_MOTIONS = ("lasts", "happens", "hits", "settles", "settles_at", "joined", "reaches", "eventually")


class Refused(Exception):
    """A proof that does not show what it says, or that cannot be read."""


@dataclass
class _StreamSteps:
    """A statement's motion steps, stored one JSON object per line outside memory."""

    source: Any
    start: int
    count: int

    def __iter__(self) -> Iterable[Json]:
        self.source.seek(self.start)
        for _ in range(self.count):
            line = self.source.readline()
            if not line:
                raise Refused("a streamed step is missing")
            yield json.loads(line)

    def __bool__(self) -> bool:
        return self.count > 0

    def __len__(self) -> int:
        return self.count


class _JsonStream:
    """Read JSON recursively, spooling each statement's motion-step array."""

    def __init__(self, source: Any, spool: Any) -> None:
        self.source = source
        self.spool = spool
        self.buffer = ""
        self.position = 0

    def _fill(self) -> bool:
        if self.position:
            self.buffer = self.buffer[self.position :]
            self.position = 0
        chunk = self.source.read(65536)
        self.buffer += chunk
        return bool(chunk)

    def _peek(self) -> str:
        while self.position >= len(self.buffer):
            if not self._fill():
                return ""
        return self.buffer[self.position]

    def _take(self) -> str:
        char = self._peek()
        if char:
            self.position += 1
        return char

    def _space(self) -> None:
        while self._peek() and self._peek() in " \t\r\n":
            self.position += 1

    def _value(
        self, *, statement: bool = False, statement_list: bool = False, steps: bool = False
    ) -> Json:
        self._space()
        char = self._peek()
        if char == "{":
            self._take()
            found: dict[str, Json] = {}
            self._space()
            if self._peek() == "}":
                self._take()
                return found
            while True:
                self._space()
                key = self._scalar()
                if type(key) is not str:
                    raise ValueError("object key is not text")
                if key in found:
                    raise ValueError(f"object key repeated: {key!r}")
                self._space()
                if self._take() != ":":
                    raise ValueError("expected ':'")
                value = self._value(
                    statement=key == "statements" and not statement,
                    statement_list=key == "statements" and not statement,
                    steps=statement and key == "steps",
                )
                found[key] = value
                self._space()
                separator = self._take()
                if separator == "}":
                    return found
                if separator != ",":
                    raise ValueError("expected ',' or '}'")
        if char == "[":
            self._take()
            self._space()
            if steps:
                start = self.spool.tell()
                count = 0
                if self._peek() != "]":
                    while True:
                        item = self._value(statement=statement_list)
                        self.spool.write(json.dumps(item, separators=(",", ":")) + "\n")
                        count += 1
                        self._space()
                        separator = self._take()
                        if separator == "]":
                            break
                        if separator != ",":
                            raise ValueError("expected ',' or ']'")
                else:
                    self._take()
                return _StreamSteps(self.spool, start, count)
            found_list: list[Json] = []
            if self._peek() == "]":
                self._take()
                return found_list
            while True:
                found_list.append(self._value(statement=statement_list))
                self._space()
                separator = self._take()
                if separator == "]":
                    return found_list
                if separator != ",":
                    raise ValueError("expected ',' or ']'")
        return self._scalar()

    def _scalar(self) -> Json:
        self._space()
        char = self._peek()
        if char == '"':
            return self._string()
        if char and char in "tfn":
            literals = {"t": "true", "f": "false", "n": "null"}
            literal = literals[char]
            for expected in literal:
                if self._take() != expected:
                    raise ValueError("invalid JSON literal")
            self._delimiter()
            return {"true": True, "false": False, "null": None}[literal]
        if char != "-" and not char.isdigit():
            raise ValueError("expected a JSON value")
        token = []
        while (char := self._peek()) and char in "-+0123456789.eE":
            token.append(self._take())
        text = "".join(token)
        if _JSON_NUMBER.fullmatch(text) is None:
            raise ValueError("invalid JSON number")
        self._delimiter()
        return json.loads(text)

    def _string(self) -> str:
        """Read one quoted JSON string without buffering the rest of the document."""
        raw = [self._take()]
        while True:
            char = self._take()
            if not char:
                raise ValueError("unterminated JSON string")
            raw.append(char)
            if char == '"':
                value = json.loads("".join(raw))
                assert type(value) is str
                return value
            if ord(char) < 0x20:
                raise ValueError("a JSON string has an unescaped control character")
            if char == "\\":
                escaped = self._take()
                if escaped not in '"\\/bfnrtu':
                    raise ValueError("invalid JSON string escape")
                raw.append(escaped)
                if escaped == "u":
                    for _ in range(4):
                        digit = self._take()
                        if not digit or digit not in "0123456789abcdefABCDEF":
                            raise ValueError("invalid JSON unicode escape")
                        raw.append(digit)

    def _delimiter(self) -> None:
        """Require a token boundary before accepting a primitive value."""
        char = self._peek()
        if char and char not in " \t\r\n,]}":
            raise ValueError("invalid character after a JSON value")

    def read(self) -> Json:
        value = self._value()
        self._space()
        if self._peek():
            raise ValueError("extra data after JSON value")
        return value


def _ask(true: bool, why: str) -> None:
    if not true:
        raise Refused(why)


_NAME = re.compile(r"(?=[^A-Za-z]*[A-Za-z])[A-Za-z0-9_'^|#]+(?: [A-Za-z0-9_'^|#]+)*")
_JSON_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")


def _plain_name(name: object) -> bool:
    """Whether an unknown's name is a plain word that cannot pass for anything else when printed.

    It is a `str` of its own (not a subclass that prints another way), of ASCII letters, digits,
    and a few marks, with single spaces inside and at least one letter. So it has no line break, no
    sign or comparison that a reader could take for part of a claim, and no look-alike letters.
    """
    return type(name) is str and _NAME.fullmatch(name) is not None


def _theorem_name(name: object) -> bool:
    """Whether a theorem's name is one name, as Python writes the name of a function.

    The name of a function may have letters of any alphabet, so this is not `_plain_name`. It is a
    `str` of its own that Python takes as a name, in the form that Python reads it in (NFKC), and
    it prints as it is. So it has no space, line break, or mark that is not seen, such as a joiner
    or one that turns the text right to left, and no sign or comparison. A letter of another
    alphabet that looks like a Latin one is still taken, as Python takes it.
    """
    return (
        type(name) is str
        and name.isidentifier()
        and name.isprintable()
        and unicodedata.normalize("NFKC", name) == name
    )


_BLANK_LOOKING = frozenset("\u034f\u115f\u1160\u17b4\u17b5\u2800\u3164\uffa0")
"""Printable characters that draw nothing: a mark joiner, fillers, and the blank braille cell."""
_BLANK_RANGES = ((0x180B, 0x180D), (0xFE00, 0xFE0F), (0xE0100, 0xE01EF))
"""The selectors that change a glyph, and are not seen when nothing precedes them."""


def _hides_in_text(text: str) -> bool:
    """Whether a character of this text draws nothing, though Python takes it as printable."""
    return any(
        letter in _BLANK_LOOKING or any(low <= ord(letter) <= high for low, high in _BLANK_RANGES)
        for letter in text
    )


def _mixes_alphabets(text: str) -> bool:
    """Whether one word has letters of two alphabets, such as a Latin word with a Cyrillic letter.

    A word ends at a space or a mark of ASCII, so a Greek letter, a hyphen, and a Latin name are
    three words, each of one alphabet. The alphabet of a letter is the first word of its Unicode
    name. This does not find a word that is entirely in another alphabet and looks like a Latin
    one: no table in the standard library says which letters look alike, and the text is only
    quoted and compared as it is.
    """
    alphabets: set[str] = set()
    for letter in text + " ":
        if letter.isascii() and not letter.isalnum():  # A space or a mark of ASCII ends a word.
            if len(alphabets) > 1:
                return True
            alphabets = set()
        elif unicodedata.category(letter).startswith("L"):
            alphabets.add(unicodedata.name(letter, "?").split()[0])
    return False


def _quoted(text: object, what: str) -> str:
    """Free text from the file, such as a name or a citation, as it goes into the words.

    It is written as Python writes a string, in quotes, so a name such as `a) or (b` cannot seem
    to be part of the sentence around it. Text with a line break, a control character, or a mark
    that is not seen, such as one that turns text right to left, is refused, as it could make the
    words seem to say something else. So is text of nothing but characters that draw nothing, or
    with one among its letters, text that NFKC writes another way, such as a full-width letter,
    and a word that mixes alphabets, as a Latin letter and a Cyrillic one that looks like it.
    """
    _ask(
        type(text) is str and bool(text.strip()) and text.isprintable(),
        f"give the {what} as printable text, with no line break or control character",
    )
    assert isinstance(text, str)
    _ask(not _hides_in_text(text), f"give the {what} with no blank or invisible character")
    _ask(
        unicodedata.normalize("NFKC", text) == text,
        f"give the {what} in the form NFKC, with no full-width or compatibility letters",
    )
    _ask(not _mixes_alphabets(text), f"give the {what} with one alphabet in each word")
    return repr(text)


# --- Polynomials. ---


def _polynomial(data: Json, atoms: int) -> Polynomial:
    """Read a polynomial in the first `atoms` atoms. Floats are refused, as they are not exact."""
    found: Polynomial = {}
    for number, powers in data:
        _ask(isinstance(number, str | int) and not isinstance(number, bool), "a number is inexact")
        monomial = tuple((atom, power) for atom, power in powers)
        for atom, power in monomial:
            _ask(type(atom) is int and 0 <= atom < atoms, "an atom is used before it is defined")
            _ask(type(power) is int and power > 0, "a power is not a whole number above zero")
        _ask(list(monomial) == sorted(dict(monomial).items()), "atoms are out of order")
        _ask(monomial not in found, "a term is there twice")
        found[monomial] = Fraction(number)
    return {monomial: number for monomial, number in found.items() if number}


def _add(a: Polynomial, b: Polynomial, scale: Fraction | int = 1) -> Polynomial:
    total = dict(a)
    for monomial, number in b.items():
        total[monomial] = total.get(monomial, Fraction(0)) + scale * number
    return {monomial: number for monomial, number in total.items() if number}


def _times(a: Polynomial, b: Polynomial) -> Polynomial:
    total: Polynomial = {}
    for (one, p), (two, q) in product(a.items(), b.items()):
        powers = dict(one)
        for atom, power in two:
            powers[atom] = powers.get(atom, 0) + power
        monomial = tuple(sorted(powers.items()))
        total[monomial] = total.get(monomial, Fraction(0)) + p * q
    return {monomial: number for monomial, number in total.items() if number}


def _power(a: Polynomial, power: int) -> Polynomial:
    total = _number(1)
    for _ in range(power):
        total = _times(total, a)
    return total


def _number(value: Fraction | int) -> Polynomial:
    return {(): Fraction(value)} if value else {}


def _atom(number: int) -> Polynomial:
    return {((number, 1),): Fraction(1)}


def _partial_derivative(polynomial: Polynomial, axis: int) -> Polynomial:
    """Differentiate a rational polynomial with respect to one variable index."""
    result: Polynomial = {}
    for monomial, coefficient in polynomial.items():
        powers = dict(monomial)
        power = powers.pop(axis, 0)
        if power:
            if power > 1:
                powers[axis] = power - 1
            reduced = tuple(sorted(powers.items()))
            term = {reduced: coefficient * power}
            result = _add(result, term)
    return result


def _by_power(a: Polynomial, atom: int) -> dict[int, Polynomial]:
    """What each power of an atom is multiplied by."""
    found: dict[int, Polynomial] = {}
    for monomial, number in a.items():
        power = dict(monomial).get(atom, 0)
        rest = tuple(pair for pair in monomial if pair[0] != atom)
        found.setdefault(power, {})[rest] = number
    return found


def _atoms_in(a: Polynomial) -> set[int]:
    return {atom for monomial in a for atom, _ in monomial}


def _whole_valued(atoms: Sequence[Atom], a: Polynomial) -> bool:
    """Whether a formula is a whole number wherever its atoms have a value.

    It is, if each number in it is whole, and each atom in it is a whole unknown or a floor. The
    whole numbers are closed under sums and products, so this is all that has to be asked.
    """
    return all(number.denominator == 1 for number in a.values()) and all(
        atoms[atom].kind in ("whole", "floor") for atom in _atoms_in(a)
    )


# --- Atoms. ---


@dataclass(frozen=True)
class _CheckedBox:
    """The equations and bounds of a system whose Krawczyk witness passed."""

    equations: tuple[Polynomial, ...]
    bounds: tuple[Interval, ...]


@dataclass(frozen=True)
class Atom:
    """An unknown, a whole unknown, a floor, a root, one over, e to a power, a log, an integral, or
    a least.

    `of` is what it is of. A whole unknown (`whole`) is one of ..., -1, 0, 1, ...; it has no bound
    and never moves. A floor is the greatest whole number not above `of`, and has a value where
    `of` does. A `log` atom has a value only where `of` is above zero. Like a root, it is only used
    where that was shown, or where a theorem takes it for true with a value.


    A least is the least of `members`, finitely many polynomials in unknowns, at least one. In each
    state it is one of them and not above any. Nothing else is known of it, so for a proof it is a
    number like an unknown, with the facts that its `least` step adds. It has no rate.

    An integral is `of` integrated by the parameter `by` from the value `at_from[by]` to
    `at_to[by]`. Only the parameter's end values are kept. `value` is what the fundamental theorem
    makes it: its antiderivative at the end less its antiderivative at the start, with any sin(by)
    and cos(by) rebuilt at those ends. The rest is kept so that a reader can check that.

    An integral with a log, a root, or one over something in it is `between`. It has that value
    only where each of those has a value at every point between its ends, which its `integral`
    step asks a proof of. Until then it is a number of which nothing is known.
    """

    kind: str
    name: str = ""
    above: Fraction | None = None
    below: Fraction | None = None
    of: Polynomial = field(default_factory=dict)
    value: Polynomial = field(default_factory=dict)
    by: int | None = None
    antiderivative: Polynomial = field(default_factory=dict)
    rates: dict[int, Polynomial] = field(default_factory=dict)
    at_from: dict[int, Polynomial] = field(default_factory=dict)
    at_to: dict[int, Polynomial] = field(default_factory=dict)
    against: int | None = None
    """For an integral that closes an open one: the open integral that its value takes away."""
    wave: str = ""
    """For an integral of `factor * |wave|`: "sin" or "cos". Empty for an ordinary integral."""
    factor: Polynomial = field(default_factory=dict)
    opaque: bool = False
    """A window: an integral with no antiderivative, so no value. Only `window` gives it facts."""
    between: bool = False
    """An integral that has its value only by a proof for each point between its ends."""
    members: tuple[Polynomial, ...] = ()
    range: tuple[Fraction, Fraction] | None = None
    box_root: _CheckedBox | None = None
    coordinate: int = 0
    side: int = 0
    abel: bool = False
    jet: Jet | None = None


_ANALYTIC = ("atan", "erf_integral", "gamma", "gamma_prime")
_GAMMA = ("gamma", "gamma_prime")
_COMPLEX_COMPONENTS = ("gamma_re", "gamma_im")
_GAMMA_INTEGRALS = ("gamma_integral_re", "gamma_integral_im")
_COMPLEX_GAMMA = (*_COMPLEX_COMPONENTS, *_GAMMA_INTEGRALS, "gamma_axis_norm")
_FUNCTION_WORDS = frozenset(
    (
        "sin",
        "cos",
        "exp",
        "log",
        "pi",
        "sqrt",
        "floor",
        "least",
        "whole_turn",
        "integral",
        "open_integral",
        "partial",
        "first_order",
        *_ANALYTIC,
        *_COMPLEX_GAMMA,
    )
)
"""The words that `_formula_in_words` and the partial rows print for an operation or function.

A field is printed as its name and its arguments, `F(x)`. If its name were one of these words, its
application would read as that operation, so a field may not have one. A test reads the strings of
those two functions and holds this set to every word that they print before a bracket.
"""


@dataclass(frozen=True)
class Jet:
    """A field declaration and the derivative index of one of its applications."""

    coordinates: tuple[tuple[int, tuple[int, ...]], ...]
    dimension: tuple[int, ...]
    order: int
    index: tuple[int, ...]
    result_dimension: tuple[int, ...]


def _jet_dependencies(atom: Atom) -> set[int]:
    return {part for argument in atom.members for part in _atoms_in(argument)}


_FIELD_NAME_TAKEN = "a field has the name of an unknown or a box root"


def _read_jet(data: Json, atoms: Sequence[Atom]) -> Atom:
    """Read a field application and check its slots, order and derivative dimension."""
    _ask(
        isinstance(data, dict)
        and set(data)
        == {"name", "coordinates", "dimension", "order", "arguments", "index", "result_dimension"},
        "a jet needs a field declaration, its arguments and its derivative index",
    )
    name, slots, order, arguments, index = (
        data["name"],
        data["coordinates"],
        data["order"],
        data["arguments"],
        data["index"],
    )

    def dimension(raw: Json) -> tuple[int, ...]:
        _ask(
            isinstance(raw, list) and len(raw) == 7 and all(type(n) is int for n in raw),
            "a field dimension needs seven integer powers of the SI base units",
        )
        return tuple(raw)

    unit = dimension(data["dimension"])
    result = dimension(data["result_dimension"])
    _ask(_plain_name(name), "a field has a plain name")
    _ask(
        name not in _FUNCTION_WORDS,
        "the name of a field reads as a word of a formula; rename the field",
    )
    _ask(type(order) is int and order >= 0, "a field needs a nonnegative integer order")
    _ask(
        all(isinstance(row, list) for row in (slots, arguments, index))
        and len(slots) == len(arguments) == len(index) > 0,
        "a jet has one argument and index count for each coordinate",
    )
    _ask(
        all(type(n) is int and n >= 0 for n in index) and sum(index) <= order,
        "a jet index exceeds the field's declared order or has an invalid count",
    )
    coordinates: list[tuple[int, tuple[int, ...]]] = []
    members = []
    seen: set[int] = set()
    for slot, argument in zip(slots, arguments, strict=True):
        _ask(
            isinstance(slot, list)
            and len(slot) == 2
            and isinstance(argument, list)
            and len(argument) == 2,
            "a field slot and its argument both need a dimension",
        )
        axis, raw_unit = slot
        _ask_unknowns(atoms, [axis])
        coord = atoms[axis]
        _ask(
            axis not in seen
            and coord.above is None
            and coord.below is None
            and coord.range is None,
            "field coordinates must be distinct unbounded real unknowns",
        )
        seen.add(axis)
        axis_unit = dimension(raw_unit)
        _ask(dimension(argument[0]) == axis_unit, "a field argument has the wrong dimension")
        coordinates.append((axis, axis_unit))
        members.append(_polynomial(argument[1], len(atoms)))
    expected = tuple(
        power - sum(n * axis_unit[i] for n, (_, axis_unit) in zip(index, coordinates, strict=True))
        for i, power in enumerate(unit)
    )
    _ask(result == expected, "a field derivative has the wrong dimension")
    return Atom(
        "jet",
        name,
        members=tuple(members),
        jet=Jet(tuple(coordinates), unit, order, tuple(index), result),
    )


def _read_atoms(data: Json) -> list[Atom]:
    atoms: list[Atom] = []
    names: set[str] = set()
    fields: dict[str, tuple[object, ...]] = {}
    entries: set[tuple[object, ...]] = set()
    coordinate_units: dict[int, tuple[int, ...]] = {}
    for one in data:
        # An atom is one kind, and an unknown may have a bound. Nothing else in it is read.
        _ask(isinstance(one, dict), "an atom is not written as its kind")
        # A whole unknown and a floor say why, below, if they have more.
        _ask(
            len(one) == 1
            or set(one) <= {"name", "above", "below", "between"}
            or {"whole", "floor"} & one.keys(),
            "an atom has a field that is not read",
        )
        if "name" in one:
            _ask(
                set(one) <= {"name", "above", "below", "between"},
                "an atom has a field that is not read",
            )
            name, above, below, between = (
                one["name"],
                one.get("above"),
                one.get("below"),
                one.get("between"),
            )
            _ask(_plain_name(name), "the name of an unknown is a plain word")
            _ask(name not in names, "two unknowns have the same name")
            _ask(name not in fields, _FIELD_NAME_TAKEN)
            _ask(above is None or isinstance(above, str), "a bound is inexact")
            _ask(below is None or isinstance(below, str), "a bound is inexact")
            _ask(
                between is None
                or (
                    isinstance(between, list)
                    and len(between) == 2
                    and all(isinstance(n, str) for n in between)
                ),
                "a range is inexact",
            )
            names.add(name)
            interval = None if between is None else (Fraction(between[0]), Fraction(between[1]))
            _ask(interval is None or interval[0] <= interval[1], "an unknown has an empty range")
            lower = None if above is None else (Fraction(above), False)
            upper = None if below is None else (Fraction(below), False)
            if interval is not None:
                low, high = interval
                lower = (low, True) if lower is None or low > lower[0] else lower
                upper = (high, True) if upper is None or high < upper[0] else upper
            _ask(
                lower is None
                or upper is None
                or lower[0] < upper[0]
                or (lower[0] == upper[0] and lower[1] and upper[1]),
                "an unknown has an empty range",
            )
            atoms.append(
                Atom(
                    "unknown",
                    name,
                    above=None if above is None else Fraction(above),
                    below=None if below is None else Fraction(below),
                    range=interval,
                )
            )
        elif "jet" in one:
            atom = _read_jet(one["jet"], atoms)
            jet = atom.jet
            assert jet is not None
            _ask(atom.name not in names, _FIELD_NAME_TAKEN)
            declaration = (jet.coordinates, jet.dimension, jet.order)
            _ask(
                fields.setdefault(atom.name, declaration) == declaration,
                "a field must keep the same declaration throughout a statement",
            )
            for axis, unit in jet.coordinates:
                _ask(
                    coordinate_units.setdefault(axis, unit) == unit,
                    "a field coordinate must keep the same dimension",
                )
            key = (atom.name, jet.index, *(frozenset(arg.items()) for arg in atom.members))
            _ask(key not in entries, "a field jet entry is written twice")
            entries.add(key)
            atoms.append(atom)
        elif "box_root" in one:
            root = _read_box_root(one["box_root"], atoms)
            _ask(root.name not in names, "two atoms have the same name")
            _ask(root.name not in fields, _FIELD_NAME_TAKEN)
            names.add(root.name)
            atoms.append(root)
        elif "integral" in one:
            atoms.append(_read_integral(one["integral"], atoms))
        elif "open_integral" in one:
            atoms.append(_read_open_integral(one["open_integral"], atoms))
        elif "least" in one:
            atoms.append(_read_least(one["least"], atoms))
        elif "whole" in one:
            _ask(len(one) == 1, "a whole unknown has only a name")
            name = one["whole"]
            _ask(_plain_name(name), "the name of an unknown is a plain word")
            _ask(name not in names, "two unknowns have the same name")
            _ask(name not in fields, _FIELD_NAME_TAKEN)
            names.add(name)
            atoms.append(Atom("whole", name))
        elif "floor" in one:
            _ask(len(one) == 1, "a floor has only what it is the floor of")
            atoms.append(Atom("floor", of=_polynomial(one["floor"], len(atoms))))
        else:
            [(kind, of)] = one.items()
            _ask(
                kind
                in (
                    "root",
                    "inverse",
                    "exp",
                    "log",
                    "pi",
                    "whole_turn",
                    "sin",
                    "cos",
                    *_ANALYTIC,
                    *_COMPLEX_GAMMA,
                ),
                f"nothing is known of atoms of the kind {kind!r}",
            )
            if kind in _COMPLEX_GAMMA:
                atoms.append(_read_complex_gamma(kind, of, len(atoms)))
            elif kind == "pi":
                _ask(not any(atom.kind == "pi" for atom in atoms), "there are two angles pi")
                _ask(not _polynomial(of, len(atoms)), "the angle pi is not a formula")
                atoms.append(Atom("pi"))
            elif kind in ("sin", "cos"):
                atoms.append(Atom(kind, of=_polynomial(of, len(atoms))))
            elif kind == "whole_turn":
                count = _polynomial(of, len(atoms))
                _ask(
                    all(atoms[atom].kind == "whole" for atom in _atoms_in(count))
                    and all(number.denominator == 1 for number in count.values()),
                    "a whole turn is not a whole number of turns",
                )
                atoms.append(Atom(kind, of=count))
            else:
                atoms.append(Atom(kind, of=_polynomial(of, len(atoms))))
    return atoms


def _read_complex_gamma(kind: str, data: Json, count: int) -> Atom:
    """Read the arguments of a complex Gamma rule, with the side of an integral's contour."""
    side, abel = 0, False
    if kind in _GAMMA_INTEGRALS:
        _ask(
            type(data) is list and len(data) == 3, "a Gamma integral needs arguments, side and mode"
        )
        data, side, abel = data
        _ask(type(side) is int and side in (-1, 0, 1), "invalid principal branch of log(b)")
        _ask(type(abel) is bool, "a Gamma integral must specify its Abel mode")
        arity = 4
    else:
        arity = 2 if kind in _COMPLEX_COMPONENTS else 1
    _ask(type(data) is list and len(data) == arity, "wrong number of complex Gamma arguments")
    return Atom(kind, members=tuple(_polynomial(arg, count) for arg in data), side=side, abel=abel)


def _read_box_root(data: Json, atoms: Sequence[Atom]) -> Atom:
    """Read a root coordinate and check its system, or refer to an earlier checked system."""
    _ask(isinstance(data, list) and len(data) == 3, "a box root has a name, system and coordinate")
    name, source, coordinate = data
    _ask(_plain_name(name), "a box root has a plain name")
    if type(source) is int:
        _ask(0 <= source < len(atoms), "the box root system must come first")
        root = atoms[source].box_root
        _ask(root is not None and atoms[source].coordinate == 0, "expected the first coordinate")
        assert root is not None
        _ask(type(coordinate) is int and coordinate > 0, "expected a later box coordinate")
    else:
        root = _check_krawczyk_certificate(source)
        _ask(type(coordinate) is int and coordinate == 0, "expected the first box coordinate")
    _ask(coordinate < len(root.bounds), "no such box coordinate")
    return Atom("box_root", name, box_root=root, coordinate=coordinate)


def _read_ends(data: Json, atoms: Sequence[Atom]) -> dict[int, Polynomial]:
    """The value of each named atom at one end of an integral."""
    _ask(isinstance(data, list), "the ends of an integral are not a list")
    found: dict[int, Polynomial] = {}
    for atom, of in data:
        _ask(type(atom) is int and 0 <= atom < len(atoms), "an end is at no such atom")
        _ask(atoms[atom].kind == "unknown", "an end names the value of something else")
        _ask(atom not in found, "an atom has two values at one end")
        found[atom] = _polynomial(of, len(atoms))
    return found


def _is_wave_integral_atom(atoms: Sequence[Atom], atom: int, by: int) -> bool:
    """Whether an atom is t, sin(t), cos(t), or a fixed ordinary unknown coefficient."""
    one = atoms[atom]
    if one.kind == "unknown":
        return True
    return one.kind in ("sin", "cos") and one.of == _atom(by)


def _is_exp_wave_integral_atom(atoms: Sequence[Atom], atom: int, by: int) -> bool:
    """Whether an atom is allowed in waves times e to a polynomial in the parameter."""
    one = atoms[atom]
    if _is_wave_integral_atom(atoms, atom, by):
        return True
    return one.kind == "exp" and all(atoms[inner].kind == "unknown" for inner in _atoms_in(one.of))


def _is_wave_integral_end(atoms: Sequence[Atom], end: Polynomial, by: int) -> bool:
    """Whether an end is zero, one fixed ordinary angle, or a direct whole_turn(k)."""
    if not end:
        return True
    if len(end) != 1:
        return False
    [(monomial, number)] = end.items()
    if number != 1 or len(monomial) != 1:
        return False
    ((atom, power),) = monomial
    if power != 1 or atom == by:
        return False
    one = atoms[atom]
    if one.kind == "unknown":
        return True
    if one.kind != "whole_turn":
        return False
    count = one.of
    if not count:
        return True
    if set(count) == {()}:
        return next(iter(count.values())).denominator == 1
    if len(count) != 1:
        return False
    [(count_monomial, count_number)] = count.items()
    return (
        count_number == 1
        and len(count_monomial) == 1
        and count_monomial[0][1] == 1
        and atoms[count_monomial[0][0]].kind == "whole"
    )


def _tail_limit(atoms: Sequence[Atom], formula: Polynomial, by: int) -> Polynomial:
    """Verify the limit at positive infinity using an inverse-linear bound per term.

    For t >= 1 and degree d, the polynomial and wave factors grow at most as C*t**d.
    For a negative net slope -c, exp(c*t) >= (c*t)**(d+1)/(d+1)!.
    """
    limit: Polynomial = {}
    for term, coefficient in formula.items():
        if by not in _unknowns(atoms, {term: coefficient}):
            limit[term] = coefficient
            continue
        slope = Fraction(0)
        for atom, power in term:
            one = atoms[atom]
            if one.kind != "exp":
                continue
            for monomial, factor in one.of.items():
                if monomial == ((by, 1),):
                    slope += power * factor
                else:
                    _ask(
                        by not in _unknowns(atoms, {monomial: factor}),
                        "an integral to infinity has no decaying exponential tail",
                    )
        _ask(slope < 0, "an integral to infinity has no decaying exponential tail")
    return limit


def _read_integral(data: Json, atoms: Sequence[Atom]) -> Atom:
    """Read a definite integral, and check that it is one by the fundamental theorem.

    The original path accepts polynomials in the parameter and fixed ordinary unknowns. It also
    takes e to a power of these, with exactly the rate map t' = 1: e to a polynomial has a value
    and a rate at every number, as a polynomial has, so the theorem holds on every interval. A
    separate path accepts polynomials in t, sin(t), cos(t), and fixed ordinary coefficients, also
    multiplied by exponentials of polynomials in t and fixed ordinary names. It has exactly the
    rate map t' = 1 and zero, fixed ordinary-angle, or direct whole-turn ends. Neither takes a
    root, inverse, nested integral, or nested wave. The only end values in the
    certificate are the parameter's. The rate of the antiderivative is checked against the
    integrand, and the value is recomputed as `F(end) - F(start)`, including semantic endpoint
    waves and e to a power at each end (FTC part 2).
    """
    n = len(atoms)
    _ask(isinstance(data, dict), "an integral is not written as a list of its parts")
    infinite = data["at_to"] is None
    if data.get("against") is not None:
        _ask(not infinite, "integration by parts needs finite ends")
        _ask("wave" not in data, "an integral by parts is not of the size of a wave")
        return _read_closing_integral(data, atoms)
    of = _polynomial(data["of"], n)
    antiderivative = _polynomial(data["antiderivative"], n)
    by = data["by"]
    _ask(type(by) is int and 0 <= by < n, "an integral is over no such atom")
    _ask(atoms[by].kind == "unknown", "an integral is only over an unknown")
    rates: dict[int, Polynomial] = {}
    for atom, rate in data["rates"]:
        _ask(type(atom) is int and 0 <= atom < n, "a rate is for no such atom")
        _ask(atoms[atom].kind == "unknown", "only an unknown changes at a rate")
        _ask(atom not in rates, "an unknown has two rates")
        rates[atom] = _polynomial(rate, n)
    at_from = _read_ends(data["at_from"], atoms)
    at_to = {} if infinite else _read_ends(data["at_to"], atoms)
    _ask(
        rates.get(by, {}) == _number(1),
        "an integral is over a parameter that changes at the rate 1",
    )
    changing = {atom for atom, rate in rates.items() if rate}
    _ask(set(at_from) == {by}, "an integral has only the parameter's value at the start")
    _ask(infinite or set(at_to) == {by}, "an integral has only the parameter's value at the end")
    if "wave" in data:
        _ask(not infinite, "an absolute wave integral needs finite ends")
        return _read_abs_integral(data, atoms, of, antiderivative, by, rates, at_from, at_to)
    wave_aware = any(atoms[atom].kind in ("sin", "cos") for atom in _atoms_in(antiderivative))
    exp_wave = wave_aware and any(atoms[atom].kind == "exp" for atom in _atoms_in(antiderivative))
    with_e = False
    if wave_aware:
        _ask(set(rates) == {by}, "a wave integral has exactly the rate of its parameter")
        for one in (of, antiderivative):
            _ask(
                all(
                    (
                        _is_exp_wave_integral_atom(atoms, atom, by)
                        if exp_wave
                        else _is_wave_integral_atom(atoms, atom, by)
                    )
                    for atom in _atoms_in(one)
                ),
                "a wave integral is only a polynomial in t, sin(t), cos(t), allowed e powers, "
                "and fixed unknowns",
            )
        for one in (*at_from.values(), *at_to.values()):
            _ask(
                _is_wave_integral_end(atoms, one, by),
                "a wave integral end is only 0, one fixed ordinary angle, or whole_turn(k)",
            )
        with_e = exp_wave
    else:
        for one in rates.values():
            _ask(
                all(atoms[atom].kind == "unknown" for atom in _atoms_in(one)),
                "an integral is only of polynomials in unknowns",
            )
        for one in (*at_from.values(), *at_to.values()):
            _ask(
                all(atoms[atom].kind == "unknown" for atom in _atoms_in(one)),
                "the ends of an integral are polynomials in unknowns",
            )
        made_of = _made_of(atoms, of, antiderivative)
        if any(atoms[atom].kind in ("log", "inverse", "root") for atom in made_of):
            _ask(not infinite, "an integral to infinity needs an entire exponential antiderivative")
            return _read_integral_between(atoms, of, antiderivative, by, rates, at_from, at_to)
        _ask(
            all(atoms[atom].kind in ("unknown", "exp") for atom in made_of),
            "an integral is only of polynomials in unknowns and in e to a power of these",
        )
        with_e = any(atoms[atom].kind == "exp" for atom in made_of)
        if with_e:
            # Then a name could change inside a power, so nothing but the parameter may change.
            _ask(
                set(rates) == {by},
                "an integral with e to a power has exactly the rate of its parameter",
            )
        for atom in _atoms_in(antiderivative):
            _ask(
                atom == by or atom not in changing,
                "the antiderivative may depend only on the parameter and names fixed along it",
            )
        for one in (*at_from.values(), *at_to.values()):
            _ask(
                _atoms_in(one).isdisjoint(changing),
                "the ends of an integral are values of names that do not change",
            )
    needed: set[int] = set()
    change = _change(atoms, antiderivative, rates, needed)
    _ask(
        _vanishes(atoms, _add(change, of, -1)),
        "the antiderivative does not change at the integrand",
    )
    if infinite:
        _ask(with_e, "an integral to infinity needs an entire exponential antiderivative")
        at_end = _tail_limit(atoms, antiderivative, by)
        at_start = _at(atoms, antiderivative, by, at_from[by])
    elif wave_aware and not with_e:
        at_end = _put_wave_end(atoms, antiderivative, by, at_to[by])
        at_start = _put_wave_end(atoms, antiderivative, by, at_from[by])
    elif wave_aware:
        at_end = _at(atoms, antiderivative, by, at_to[by])
        at_start = _at(atoms, antiderivative, by, at_from[by])
    elif with_e:
        # e to a power is made again at each end, from an atom that is in the list before this one.
        at_end = _at(atoms, antiderivative, by, at_to[by])
        at_start = _at(atoms, antiderivative, by, at_from[by])
    else:
        at_end = _put_atoms(antiderivative, at_to, keep=True)
        at_start = _put_atoms(antiderivative, at_from, keep=True)
    value = _add(at_end, at_start, -1)
    return Atom(
        "integral",
        of=of,
        value=value,
        by=by,
        antiderivative=antiderivative,
        rates=rates,
        at_from=at_from,
        at_to=at_to,
    )


_BETWEEN = ("unknown", "exp", "log", "inverse", "root")
"""The kinds of atom in an integral that has its value by a proof between its ends."""


def _read_integral_between(
    atoms: Sequence[Atom],
    of: Polynomial,
    antiderivative: Polynomial,
    by: int,
    rates: dict[int, Polynomial],
    at_from: dict[int, Polynomial],
    at_to: dict[int, Polynomial],
) -> Atom:
    """Read an integral with a log, a root, or one over something in it.

    These have no value at some numbers, and a root has no rate where it is zero. So the
    fundamental theorem holds only on an interval that stays away from those, and that cannot be
    asked here, where no fact is known yet. This reads what can be: the kinds of atom, that only
    the parameter changes and that it has no bound, that the ends are polynomials in other
    unknowns, and that the antiderivative changes at the integrand wherever both have a value. The
    value is the antiderivative at the end less it at the start, with each atom made again there,
    from an atom that is in the list before this one.

    The atom is marked `between`. Nothing is known of it until its `integral` step, which asks
    for the order of the ends and for a proof that all of this has a value between them.
    """
    made_of = _made_of(atoms, of, antiderivative)
    _ask(
        all(atoms[atom].kind in _BETWEEN for atom in made_of),
        "an integral with a log, a root, or one over something is only of unknowns, e to a power, "
        "logs, roots, and one over these",
    )
    _ask(
        set(rates) == {by},
        "an integral with a log, a root, or one over something has exactly the rate of its "
        "parameter",
    )
    _ask(
        atoms[by].above is None,
        "the parameter of an integral with a log, a root, or one over something has no bound",
    )
    for one in (*at_from.values(), *at_to.values()):
        _ask(by not in _atoms_in(one), "the ends of an integral are values that do not change")
    needed: set[int] = set()
    change = _change(atoms, antiderivative, rates, needed)
    _ask(
        _vanishes(atoms, _add(change, of, -1)),
        "the antiderivative does not change at the integrand",
    )
    value = _add(
        _at(atoms, antiderivative, by, at_to[by]), _at(atoms, antiderivative, by, at_from[by]), -1
    )
    return Atom(
        "integral",
        of=of,
        value=value,
        by=by,
        antiderivative=antiderivative,
        rates=rates,
        at_from=at_from,
        at_to=at_to,
        between=True,
    )


def _made_of(atoms: Sequence[Atom], *formulas: Polynomial) -> set[int]:
    """Every atom in some formulas, and in what each of those atoms is of, all the way down."""
    found: set[int] = set()
    waiting = [atom for one in formulas for atom in _atoms_in(one)]
    while waiting:
        atom = waiting.pop()
        if atom not in found:
            found.add(atom)
            one = atoms[atom]
            waiting += _atoms_in(one.of)
            if one.kind in (*_COMPLEX_GAMMA, "jet"):
                waiting += [part for arg in one.members for part in _atoms_in(arg)]
    return found


# --- Integrals of a wave that is split where it changes sign. ---

_MOST_QUARTERS = 64
"""The most quarter turns that a sign-split integral may cross. The prover has the same."""


def _pi_units(atoms: Sequence[Atom], end: Polynomial) -> Fraction | None:
    """How many pi an end is, if it is a sum of pi and of whole turns by a literal number of turns.

    Only a half number of pi counts, as only those have a sine and cosine that are exactly known.
    """
    total = Fraction(0)
    for monomial, number in end.items():
        if len(monomial) != 1 or monomial[0][1] != 1:
            return None
        one = atoms[monomial[0][0]]
        if one.kind == "pi":
            total += number
        elif one.kind == "whole_turn" and set(one.of) <= {()}:
            total += 2 * number * one.of.get((), Fraction(0))
        else:
            return None
    return total if (2 * total).denominator == 1 else None


def _quarter_wave(kind: str, quarter: int) -> int:
    """The sine or cosine at `quarter` halves of pi: 0, 1, 0, -1 around for the sine."""
    return (0, 1, 0, -1)[quarter % 4] if kind == "sin" else (1, 0, -1, 0)[quarter % 4]


def _quarter_sign(kind: str, quarter: int) -> int:
    """The sign of the sine or cosine between `quarter` and `quarter + 1` halves of pi.

    One of its two values there is 0 and the other is 1 or -1, as read off the exact values. The
    sine is zero only at the multiples of pi and the cosine only at the odd multiples of pi / 2,
    which are the ends of such a stretch, so it has no zero inside, and the sign is that of the
    end that is not zero.
    """
    one, two = _quarter_wave(kind, quarter), _quarter_wave(kind, quarter + 1)
    _ask(one * two == 0 and one != two, "a stretch has a zero inside, or at neither end")
    return 1 if one + two > 0 else -1


def _abs_atoms_ok(atoms: Sequence[Atom], one: Polynomial, by: int) -> bool:
    """Whether a polynomial is only in sin(by), cos(by), and fixed unknowns other than by."""
    for atom in _atoms_in(one):
        item = atoms[atom]
        if item.kind == "unknown":
            if atom == by:
                return False
        elif item.kind not in ("sin", "cos") or item.of != _atom(by):
            return False
    return True


def _nonnegative_factor(atoms: Sequence[Atom], factor: Polynomial) -> bool:
    """Whether a factor is not below zero for any angle: numbers not below zero, times even powers
    of sines and cosines of the parameter."""
    for monomial, number in factor.items():
        if number < 0:
            return False
        for atom, power in monomial:
            if atoms[atom].kind not in ("sin", "cos") or power % 2:
                return False
    return True


def _wave_atom(atoms: Sequence[Atom], kind: str, angle: Polynomial) -> int | None:
    """The atom for the sine or cosine of exactly this angle, if there is one."""
    return next((n for n, a in enumerate(atoms) if a.kind == kind and a.of == angle), None)


def _vanishing_part(
    atoms: Sequence[Atom], top: Polynomial, by: int, kind: str
) -> Polynomial | None:
    """R with F = W R, if F is a polynomial that is zero wherever the wave W is, or None.

    A sine of power two or more is one less the cosine squared, so F = F0(c) + s F1(c) with a sine
    of power at most 1 after `_settle_waves`. It is zero where s is, where c is 1 or -1, exactly if
    F0 has a factor 1 - c^2, which is s^2; then F = s (s G + F1) with F0 = (1 - c^2) G. A cosine is
    zero where it is, with s = 1 or -1, exactly if each term has a cosine.
    """
    sine, cosine = _wave_atom(atoms, "sin", _atom(by)), _wave_atom(atoms, "cos", _atom(by))
    if sine is None or cosine is None:
        return None
    top = _settle_waves(atoms, top)
    if kind == "cos":
        found: Polynomial = {}
        for monomial, number in top.items():
            powers = dict(monomial)
            if not powers.get(cosine):
                return None
            powers[cosine] -= 1
            made = tuple(sorted((x, n) for x, n in powers.items() if n))
            found[made] = found.get(made, Fraction(0)) + number
        return {m: n for m, n in found.items() if n}
    even: dict[int, Polynomial] = {}
    odd: Polynomial = {}
    for monomial, number in top.items():
        powers = dict(monomial)
        if powers.get(sine, 0) > 1:
            return None
        if powers.pop(sine, 0):
            odd = _add(odd, {tuple(sorted((x, n) for x, n in powers.items() if n)): number})
            continue
        degree = powers.pop(cosine, 0)
        rest = {tuple(sorted((x, n) for x, n in powers.items() if n)): number}
        even[degree] = _add(even.get(degree, {}), rest)
    quotient: dict[int, Polynomial] = {}
    # Dividing by 1 - c^2 pushes a remainder down by two degrees, so go down every degree.
    for degree in range(max(even, default=0), 1, -1):
        if even.get(degree):
            quotient[degree - 2] = even[degree]
            even[degree - 2] = _add(even.get(degree - 2, {}), even[degree])
            even[degree] = {}
    if even.get(0) or even.get(1):
        return None
    result = dict(odd)
    for degree, part in quotient.items():
        shape = _times(_atom(sine), _power(_atom(cosine), degree))
        result = _add(result, _times(shape, part), -1)
    return result


def _end_wave_magnitude(atoms: Sequence[Atom], kind: str, end: Polynomial) -> Polynomial:
    """|sin| or |cos| at an end: exact where the angle is known, or else a root that is it.

    The root atom must already be there, and be the root of the square of the genuine wave atom
    of that angle, taken down by the circle. Nothing is invented here.
    """
    exact = _exact_angle_wave(atoms, kind, end)
    if exact is not None:
        return _number(abs(exact))
    wave = _wave_atom(atoms, kind, end)
    _ask(wave is not None, "a symbolic end of a sign-split integral has no genuine wave atom")
    assert wave is not None
    square = _settle_waves(atoms, _times(_atom(wave), _atom(wave)))
    root = next((n for n, a in enumerate(atoms) if a.kind == "root" and a.of == square), None)
    _ask(root is not None, "a symbolic end of a sign-split integral has no root for its magnitude")
    assert root is not None
    return _atom(root)


def _read_motion(
    data: Json, atoms: Sequence[Atom]
) -> tuple[int, dict[int, Polynomial], dict[int, Polynomial], dict[int, Polynomial]]:
    """The parameter, rates and ends of an open integral, and of the one that closes it."""
    n = len(atoms)
    _ask(isinstance(data, dict), "an integral is not written as a list of its parts")
    by = data["by"]
    _ask(type(by) is int and 0 <= by < n, "an integral is over no such atom")
    _ask(atoms[by].kind == "unknown", "an integral is only over an unknown")
    rates: dict[int, Polynomial] = {}
    for atom, rate in data["rates"]:
        _ask(type(atom) is int and 0 <= atom < n, "a rate is for no such atom")
        _ask(atoms[atom].kind == "unknown", "only an unknown changes at a rate")
        _ask(atom not in rates, "an unknown has two rates")
        rates[atom] = _polynomial(rate, n)
    return by, rates, _read_ends(data["at_from"], atoms), _read_ends(data["at_to"], atoms)


def _check_motion(
    atoms: Sequence[Atom],
    by: int,
    rates: dict[int, Polynomial],
    at_from: dict[int, Polynomial],
    at_to: dict[int, Polynomial],
    inside: Sequence[Polynomial],
    waves: bool,
) -> tuple[set[int], set[int]]:
    """Check what makes an open integral one that a real motion has. Give what moves, and rates.

    Each unknown that changes along the integral is any C^1 function. Its rate is one other
    unknown that nothing else here is, so the rate is a free continuous function and is never
    itself differentiated. Any end values are then reached by some such function, if the ends of
    the parameter differ, and the closing step asks for that. The ends are values of unknowns that
    do not change along the integral. The parameter has the rate 1, and a sine or cosine is only
    of the parameter itself.
    """
    _ask(rates.get(by) == _number(1), "an integral is over a parameter that changes at the rate 1")
    moving = {atom for atom in rates if atom != by}
    drivers: list[int] = []
    for atom in sorted(moving):
        rate = rates[atom]
        _ask(
            len(rate) == 1 and next(iter(rate.values())) == 1 and len(next(iter(rate))) == 1,
            "an unknown that changes along an open integral changes at one other unknown",
        )
        [(driver, power)] = next(iter(rate))
        _ask(power == 1 and atoms[driver].kind == "unknown", "a rate is one other unknown")
        drivers.append(driver)
    bound = {by, *moving, *drivers}
    _ask(
        len(bound) == 1 + 2 * len(moving),
        "an unknown is the parameter, or changes, or is the rate of one change, and is only one",
    )
    _ask(set(at_from) == {by, *moving}, "an open integral has the start of each unknown that moves")
    _ask(set(at_to) == {by, *moving}, "an open integral has the end of each unknown that moves")
    for one in inside:
        for atom in _atoms_in(one):
            _ask(
                atoms[atom].kind == "unknown"
                or (atoms[atom].kind in ("sin", "cos") and atoms[atom].of == _atom(by)),
                "an open integral is only of polynomials in unknowns, sin(t), and cos(t)",
            )
    for ends in (at_from, at_to):
        for atom, end in ends.items():
            wave_end = atom == by and waves
            _ask(
                all(
                    atoms[a].kind == "unknown" or (wave_end and atoms[a].kind == "whole_turn")
                    for a in _atoms_in(end)
                ),
                "the end of an open integral is a polynomial in unknowns",
            )
            _ask(_atoms_in(end).isdisjoint(bound), "an end is a value that does not change")
            if wave_end:
                _ask(
                    _is_wave_integral_end(atoms, end, by),
                    "a wave integral end is only 0, one fixed ordinary angle, or whole_turn(k)",
                )
    return moving, set(drivers)


def _has_waves(atoms: Sequence[Atom], *formulas: Polynomial) -> bool:
    return any(atoms[atom].kind in ("sin", "cos") for one in formulas for atom in _atoms_in(one))


def _read_open_integral(data: Json, atoms: Sequence[Atom]) -> Atom:
    """An integral that is left open: a number that is not worked out, and has a value.

    Nothing says what it is. It is the integral of a continuous function, so it is a real number.
    Only a closing integral over the same motion and ends relates it to anything.
    """
    by, rates, at_from, at_to = _read_motion(data, atoms)
    of = _polynomial(data["of"], len(atoms))
    _check_motion(atoms, by, rates, at_from, at_to, [of], _has_waves(atoms, of))
    return Atom("open", of=of, by=by, rates=rates, at_from=at_from, at_to=at_to)


def _read_closing_integral(data: Json, atoms: Sequence[Atom]) -> Atom:
    """An integral whose value is `F(end) - F(start)` less an open integral, by the rule of parts.

    If F changes at A + B along the motion, then B is F at the ends less A. For F = u v, A is the
    integral of u v' and B that of u' v. The value is recomputed here from the rates of the motion,
    the ends are evaluated exactly, and the open integral has to be over the same motion and ends.
    """
    n = len(atoms)
    of = _polynomial(data["of"], n)
    antiderivative = _polynomial(data["antiderivative"], n)
    against = data["against"]
    _ask(type(against) is int and 0 <= against < n, "an integral closes no such atom")
    other = atoms[against]
    _ask(other.kind == "open", "only an open integral may be closed")
    by, rates, at_from, at_to = _read_motion(data, atoms)
    _ask(
        (by, rates, at_from, at_to) == (other.by, other.rates, other.at_from, other.at_to),
        "an integral has to be over the same motion and ends as the open one that it closes",
    )
    waves = _has_waves(atoms, of, antiderivative, other.of)
    _, drivers = _check_motion(atoms, by, rates, at_from, at_to, [of, antiderivative], waves)
    _ask(
        _atoms_in(antiderivative).isdisjoint(drivers),
        "the antiderivative may not be made of a rate, as a rate is never differentiated",
    )
    needed: set[int] = set()
    change = _change(atoms, antiderivative, rates, needed)
    _ask(
        _vanishes(atoms, _add(_add(change, other.of, -1), of, -1)),
        "the antiderivative does not change at the sum of the two integrands",
    )
    if waves:
        at_end = _put_wave_end(atoms, antiderivative, by, at_to[by], at_to)
        at_start = _put_wave_end(atoms, antiderivative, by, at_from[by], at_from)
    else:
        at_end = _put_atoms(antiderivative, at_to, keep=True)
        at_start = _put_atoms(antiderivative, at_from, keep=True)
    value = _add(_add(at_end, at_start, -1), _atom(against), -1)
    return Atom(
        "integral",
        of=of,
        value=value,
        by=by,
        antiderivative=antiderivative,
        rates=rates,
        at_from=at_from,
        at_to=at_to,
        against=against,
    )


def _read_abs_integral(
    data: Json,
    atoms: Sequence[Atom],
    of: Polynomial,
    antiderivative: Polynomial,
    by: int,
    rates: dict[int, Polynomial],
    at_from: dict[int, Polynomial],
    at_to: dict[int, Polynomial],
) -> Atom:
    """Read the integral of `factor * |wave|`, and work out its value from its parts.

    The wave is the sine or cosine of the parameter. On a stretch where it has one sign, the
    integrand is that sign times `factor * wave`, whose antiderivative F is shown to change at
    exactly `of = factor * wave`. With both ends a half number of pi, the stretches are the quarters
    of a half turn, and the sign of each is read off the exact values at its two ends. With other
    ends, F is zero where the wave is, so that the sign times F does not jump there, and the value
    is the magnitude of the wave times R at the ends, for F = wave R. With no antiderivative, this
    is a window, which has no value. Every sine and cosine here is of the parameter alone.
    """
    kind, opaque = data["wave"], data.get("opaque", False)
    _ask(kind in ("sin", "cos"), "a sign-split integral is of a sine or a cosine")
    _ask(type(opaque) is bool, "a window is yes or no")
    factor = _polynomial(data["factor"], len(atoms))
    _ask(set(rates) == {by}, "a sign-split integral has exactly the rate of its parameter")
    wave = _wave_atom(atoms, kind, _atom(by))
    _ask(wave is not None, "a sign-split integral has no wave of its parameter")
    assert wave is not None
    _ask(
        _abs_atoms_ok(atoms, factor, by) and _abs_atoms_ok(atoms, antiderivative, by),
        "a sign-split integral is only of sin(t), cos(t), and fixed unknowns",
    )
    _ask(
        _vanishes(atoms, _add(of, _times(factor, _atom(wave)), -1)),
        "the integrand of a sign-split integral is not its factor times its wave",
    )
    ends = (at_from[by], at_to[by])
    for end in ends:
        _ask(
            _pi_units(atoms, end) is not None or _is_wave_integral_end(atoms, end, by),
            "the end of a sign-split integral is only 0, one fixed angle, whole_turn(k), or a "
            "half number of pi",
        )
    plain = Atom(
        "integral",
        of=of,
        by=by,
        antiderivative=antiderivative,
        rates=rates,
        at_from=at_from,
        at_to=at_to,
        wave=kind,
        factor=factor,
        opaque=opaque,
    )
    if opaque:
        _ask(not antiderivative, "a window has no antiderivative")
        return plain
    needed: set[int] = set()
    change = _change(atoms, antiderivative, rates, needed)
    _ask(
        _vanishes(atoms, _add(change, of, -1)),
        "the antiderivative does not change at the integrand",
    )
    low, high = (_pi_units(atoms, end) for end in ends)
    value: Polynomial = {}
    if low is not None and high is not None:
        first, last = int(2 * low), int(2 * high)
        _ask(first <= last, "a sign-split integral runs from the lower end to the higher one")
        _ask(last - first <= _MOST_QUARTERS, "a sign-split integral crosses too many quarter turns")
        waves = {
            n: a.kind for n, a in enumerate(atoms) if a.kind in ("sin", "cos") and a.of == _atom(by)
        }

        def at(quarter: int) -> Polynomial:
            return _put_atoms(
                antiderivative,
                {n: _number(_quarter_wave(kind_, quarter)) for n, kind_ in waves.items()},
                keep=True,
            )

        before = at(first)
        for quarter in range(first, last):
            after = at(quarter + 1)
            gain = _add(after, before, -1)
            value = _add(value, gain, _quarter_sign(kind, quarter))
            before = after
    else:
        part = _vanishing_part(atoms, antiderivative, by, kind)
        _ask(part is not None, "the antiderivative is not zero where the wave is, for these ends")
        assert part is not None
        for end, sign in ((ends[1], 1), (ends[0], -1)):
            size = _end_wave_magnitude(atoms, kind, end)
            value = _add(value, _times(size, _put_wave_end(atoms, part, by, end)), sign)
    return Atom(
        "integral",
        of=of,
        value=value,
        by=by,
        antiderivative=antiderivative,
        rates=rates,
        at_from=at_from,
        at_to=at_to,
        wave=kind,
        factor=factor,
    )


def _window_parts(one: Atom) -> list[int]:
    """What a window is made of: its ends and its fixed coefficients, as it has no value."""
    found = [
        atom for end in (*one.at_from.values(), *one.at_to.values()) for atom in _atoms_in(end)
    ]
    return found + [atom for atom in _atoms_in(one.factor) if atom != one.by]


def _read_least(data: Json, atoms: Sequence[Atom]) -> Atom:
    """Read the least of finitely many polynomials in unknowns.

    There is at least one member, so that the set is not empty and has a least. Each member is a
    polynomial in unknowns, so that it has a value in every state and there is nothing to ask of
    it: finitely many numbers have a least, and it is one of them. A member may not be another
    least, a root, one over something, or an integral.
    """
    _ask(isinstance(data, list) and bool(data), "a least is of at least one formula")
    n = len(atoms)
    members = tuple(_polynomial(one, n) for one in data)
    for one in members:
        _ask(
            all(atoms[atom].kind == "unknown" for atom in _atoms_in(one)),
            "a least is only of polynomials in unknowns",
        )
    return Atom("least", members=members)


def _unknowns(atoms: Sequence[Atom], *formulas: Polynomial) -> set[int]:
    """Every unknown in some formulas, also in a root, below a line, or in an integral's value."""
    return {atom for atom in _reachable(atoms, *formulas) if atoms[atom].kind == "unknown"}


def _reachable(atoms: Sequence[Atom], *formulas: Polynomial) -> set[int]:
    """Every atom in some formulas, and in what each of them is made of, all the way down."""
    found, waiting = set(), [atom for one in formulas for atom in _atoms_in(one)]
    while waiting:
        atom = waiting.pop()
        if atom not in found:
            found.add(atom)
            if atoms[atom].kind == "open" or (
                atoms[atom].kind == "integral" and atoms[atom].against is not None
            ):
                # Its value is not known, so it depends on all it is made of: the integrand, the
                # antiderivative and the ends, except what it binds. A moving end moves it.
                waiting += _open_free_all(atoms, atoms[atom])
            elif atoms[atom].kind == "integral" and atoms[atom].between:
                # Its value may not hold, so it depends on all that it is made of. Its parameter
                # is counted too, which only refuses more.
                waiting += _between_parts(atoms[atom])
            elif atoms[atom].kind == "integral":
                # Only the value is a formula in the state; the rest is how it was checked.
                waiting += _atoms_in(atoms[atom].value)
                if atoms[atom].opaque:
                    waiting += _window_parts(atoms[atom])
            elif atoms[atom].kind in ("least", *_COMPLEX_GAMMA, "jet"):
                waiting += [a for one in atoms[atom].members for a in _atoms_in(one)]
            else:
                waiting += _atoms_in(atoms[atom].of)
    return found


def _vanishes(atoms: Sequence[Atom], a: Polynomial) -> bool:
    """Whether a formula is zero wherever all its atoms have a value. A "no" can be wrong.

    Atoms are taken out from the last one on, so that what each is made of is still to come.

    - Let i be one over D. Times a power of D, which is not zero, each power of i is one of D.
    - Let r be the root of p. Then r^2 is p, so what is left is A + B r. It is zero if A and B are.
    - A sine squared and its cosine squared are one, and a wave of a whole turn is known.
    - What is left is a polynomial in unknowns, and in e's and logs, which are only names here.
      It is zero if it has no terms. That e^x e^y and e^(x + y) are one is not seen: a "no" is safe.
      A least is taken for an unknown here: a formula that is zero for any number in its place is
      zero for it.
    """
    a = _settle_waves(atoms, a)
    while a:
        last = max(_atoms_in(a), default=None)
        if last is None or _is_opaque(atoms[last]):
            # All that are left are unknowns, e, and logs, which are only themselves. Another atom
            # may be below them in the order, as each is after what it is made of.
            others = [atom for atom in _atoms_in(a) if not _is_opaque(atoms[atom])]
            if not others:
                return False
            last = max(others)
        parts, of = _by_power(a, last), atoms[last].of
        if atoms[last].kind == "integral":
            # The fundamental theorem makes the atom its value at the ends.
            a = {}
            for power, part in parts.items():
                a = _add(a, _times(part, _power(atoms[last].value, power)))
            continue
        if atoms[last].kind == "inverse":
            highest, a = max(parts), {}
            for power, part in parts.items():
                a = _add(a, _times(part, _power(of, highest - power)))
        else:
            _ask(atoms[last].kind == "root", "an atom of an unknown kind")
            even: Polynomial = {}
            odd: Polynomial = {}
            for power, part in parts.items():
                whole = _times(part, _power(of, power // 2))
                even, odd = (even, _add(odd, whole)) if power % 2 else (_add(even, whole), odd)
            if odd and not _vanishes(atoms, odd):
                return False
            a = even
    return True


_OPAQUE = frozenset(
    (
        "unknown",
        "jet",
        "least",
        "exp",
        "log",
        "pi",
        "whole",
        "whole_turn",
        "sin",
        "cos",
        "floor",
        "open",
        *_ANALYTIC,
    )
)
"""Atoms that `_vanishes` leaves alone: what they are made of does not make two formulas equal."""


def _is_opaque(one: Atom) -> bool:
    """Whether an atom is left as it is, and not rewritten as what it is made of.

    An integral by parts is, as its value holds only once its ends are shown to differ. That is a
    fact that a step adds, and not a rewrite that every formula may use. A window is too, as it has
    no value to rewrite it as. So is an integral with a log, a root, or one over something: its
    value holds only once all of it is shown to have a value between its ends.
    """
    return one.kind in _OPAQUE or (
        one.kind == "integral" and (one.against is not None or one.opaque or one.between)
    )


def _between_parts(one: Atom) -> list[int]:
    """The atoms that an integral with a proof between its ends is written with."""
    found = _atoms_in(one.of) | _atoms_in(one.antiderivative)
    for ends in (one.at_from, one.at_to):
        found |= {atom for end in ends.values() for atom in _atoms_in(end)}
    return sorted(found)


def _exact_angle_wave(atoms: Sequence[Atom], kind: str, angle: Polynomial) -> Fraction | None:
    """The exact value of a sine or cosine at an angle, when it is a known one."""
    if not angle:
        return Fraction(0 if kind == "sin" else 1)
    if len(angle) != 1:
        return None
    [(monomial, number)] = angle.items()
    powers = dict(monomial)
    if len(powers) != 1:
        return None
    ((base, power),) = powers.items()
    if power != 1:
        return None
    if atoms[base].kind == "whole_turn" and number.denominator == 1:
        return Fraction(0 if kind == "sin" else 1)
    if atoms[base].kind != "pi" or number.denominator not in (1, 2):
        return None
    quarter = number % 2
    if quarter == 0:
        return Fraction(0 if kind == "sin" else 1)
    if quarter == 1:
        return Fraction(0 if kind == "sin" else -1)
    if quarter == Fraction(1, 2):
        return Fraction(1 if kind == "sin" else 0)
    if quarter == Fraction(3, 2):
        return Fraction(-1 if kind == "sin" else 0)
    return None


def _exact_wave(atoms: Sequence[Atom], atom: int) -> Fraction | None:
    """The exact value of a sine or cosine, when its angle is a known one, or `None`."""
    one = atoms[atom]
    return _exact_angle_wave(atoms, one.kind, one.of)


def _settle_waves(atoms: Sequence[Atom], a: Polynomial) -> Polynomial:
    """Find what the circle and the whole turns make of a formula, and take every sine down.

    A sine squared is one less the cosine squared, so a sine that is left has power zero or one.
    A wave of a whole turn is 0 or 1, and a wave of a whole or half number of pi is known too.
    """
    while True:
        for atom, one in enumerate(atoms):
            if atom not in _atoms_in(a) or one.kind not in ("sin", "cos"):
                continue
            value = _exact_wave(atoms, atom)
            if value is not None:
                a = _put_atoms(a, {atom: _number(value)}, keep=True)
                break
        else:
            pairs: dict[object, dict[str, int]] = {}
            for atom, one in enumerate(atoms):
                if one.kind in ("sin", "cos"):
                    pairs.setdefault(frozenset(one.of.items()), {})[one.kind] = atom
            for pair in pairs.values():
                sine, cosine = pair.get("sin"), pair.get("cos")
                if sine is None or cosine is None or sine not in _atoms_in(a):
                    continue
                if max(_by_power(a, sine)) < 2:
                    continue
                a = _take_down_sines(a, sine, cosine)
                break
            else:
                return a


def _take_down_sines(a: Polynomial, sine: int, cosine: int) -> Polynomial:
    """Replace `sin^2` by `1 - cos^2` wherever it appears."""
    total: Polynomial = {}
    for monomial, number in a.items():
        powers = dict(monomial)
        power = powers.pop(sine, 0)
        if power < 2:
            total = _add(total, {monomial: number})
            continue
        for taken in range(power // 2 + 1):
            made = dict(powers)
            if power % 2:
                made[sine] = 1
            if taken:
                made[cosine] = made.get(cosine, 0) + 2 * taken
            key = tuple(sorted(made.items()))
            size = number * comb(power // 2, taken) * (-1) ** taken
            total[key] = total.get(key, Fraction(0)) + size
    return {monomial: number for monomial, number in total.items() if number}


def _wave_partner(atoms: Sequence[Atom], atom: int) -> int | None:
    """The cosine of the same angle as a sine, or the sine of the same angle as a cosine."""
    one = atoms[atom]
    other = "cos" if one.kind == "sin" else "sin"
    return next(
        (n for n, b in enumerate(atoms) if b.kind == other and b.of == one.of),
        None,
    )


def _open_free_all(atoms: Sequence[Atom], one: Atom) -> set[int]:
    """What an integral by parts is made of, waves and all, but not the names it runs over.

    A name that drives a rate stays in: it may be a free name that moves.
    """
    assert one.by is not None
    bound = {one.by, *one.rates}
    found = _atoms_in(one.of) | _atoms_in(one.antiderivative)
    for ends in (one.at_from, one.at_to):
        found |= {atom for end in ends.values() for atom in _atoms_in(end)}
    return found - bound


def _open_free(atoms: Sequence[Atom], one: Atom) -> set[int]:
    """The atoms that an integral by parts depends on: all but those that it binds."""
    assert one.by is not None
    bound = {one.by, *one.rates, *(atom for rate in one.rates.values() for atom in _atoms_in(rate))}
    found = _atoms_in(one.of) | _atoms_in(one.antiderivative)
    for ends in (one.at_from, one.at_to):
        found |= {atom for end in ends.values() for atom in _atoms_in(end)}
    return {atom for atom in found - bound if atoms[atom].kind not in ("sin", "cos")}


def _jet_change(
    atoms: Sequence[Atom], one: Atom, rates: dict[int, Polynomial], needed: set[int]
) -> Polynomial:
    """Replay the multi-index chain rule at exactly the recorded argument formulas."""
    jet = one.jet
    assert jet is not None
    total: Polynomial = {}
    for slot, argument in enumerate(one.members):
        slope = _change(atoms, argument, rates, needed)
        if not slope or _vanishes(atoms, slope):
            continue
        index = tuple(count + (i == slot) for i, count in enumerate(jet.index))
        _ask(sum(index) <= jet.order, "a partial derivative exceeds the field's declared order")
        higher = next(
            (
                n
                for n, part in enumerate(atoms)
                if part.jet is not None
                and part.name == one.name
                and part.jet.index == index
                and part.members == one.members
            ),
            None,
        )
        _ask(higher is not None, "a field derivative needs the next jet at the same arguments")
        assert higher is not None
        needed.add(higher)
        total = _add(total, _times(_atom(higher), slope))
    return total


def _change(
    atoms: Sequence[Atom], a: Polynomial, rates: dict[int, Polynomial], needed: set[int]
) -> Polynomial:
    """How fast a formula changes, if each unknown changes at its rate, and others not at all.

    This is only so where every atom in `needed` has a value, which this adds to. Some of them may
    cancel, and are then not in the result.

    Below, r' is p' / (2 r) for the root r of p, i' is -i^2 D' for i = 1 / D, (e^p)' is e^p p', and
    (log p)' is p' / p, where p is above zero and one over p is an atom. An integral changes as the
    formula of its value does.
    """
    total: Polynomial = {}
    for atom in _atoms_in(a):
        one = atoms[atom]
        _ask(one.kind != "floor", "a floor does not move")
        if one.kind in ("pi", "whole", "whole_turn"):
            continue
        if one.kind in ("sin", "cos"):
            rate = _change(atoms, one.of, rates, needed)
            if rate:
                partner = _wave_partner(atoms, atom)
                _ask(partner is not None, "the change of a wave needs the other one")
                assert partner is not None
                rate = _times(_atom(partner), rate)
                if one.kind == "cos":
                    rate = _times(_number(-1), rate)
                needed.add(partner)
        elif one.kind == "unknown":
            rate = rates.get(atom, {})
        elif one.kind == "jet":
            rate = _jet_change(atoms, one, rates, needed)
        elif one.kind == "integral" and one.opaque:
            # A window has no value to differentiate, so none of its ends may move.
            for end in (*one.at_from.values(), *one.at_to.values(), one.factor):
                _ask(
                    not _change(atoms, end, rates, needed),
                    "a window cannot move with its ends or its factor",
                )
            rate = {}
        elif one.kind in _COMPLEX_GAMMA:
            _ask(
                all(not _change(atoms, arg, rates, needed) for arg in one.members),
                "rates of complex Gamma and its integrals are not supported",
            )
            rate = {}
        elif one.kind == "least":
            raise Refused("the least of some numbers has no rate")
        elif one.kind == "integral" and one.between:
            # Its value was shown for the ends as they are, so nothing that it is made of may move.
            assert one.by is not None
            free = _unknowns(atoms, *(_atom(part) for part in _between_parts(one))) - {one.by}
            _ask(
                all(not rates.get(part) for part in free),
                "an integral with a log, a root, or one over something depends on a name that "
                "changes in this motion",
            )
            rate = {}
        elif one.kind == "integral" and one.against is None:
            # Its value may still depend on names that move in this motion.
            rate = _change(atoms, one.value, rates, needed)
        elif one.kind in ("open", "integral"):
            # Nothing is known of how it changes, so it may only be in a motion that leaves it be.
            _ask(
                all(not rates.get(free) for free in _open_free(atoms, one)),
                "an open integral depends on a name that changes in this motion",
            )
            rate = {}
        else:
            rate = _change(atoms, one.of, rates, needed)
            if rate and one.kind == "inverse":
                rate = _times(_number(-1), _times(_power(_atom(atom), 2), rate))
            elif rate and one.kind == "exp":
                rate = _times(_atom(atom), rate)
            elif rate and one.kind in _ANALYTIC:
                if one.kind == "atan":
                    kind = "inverse"
                    of = _add(_number(1), _power(one.of, 2))
                elif one.kind == "erf_integral":
                    kind = "exp"
                    of = _times(_number(-1), _power(one.of, 2))
                    if not of:
                        kind = ""
                else:
                    _ask(one.kind == "gamma", "higher derivatives of gamma are not supported")
                    kind, of = "gamma_prime", one.of
                if kind:
                    sibling = next(
                        (n for n, part in enumerate(atoms) if part.kind == kind and part.of == of),
                        None,
                    )
                    _ask(sibling is not None, "the derivative needs an atom which was not written")
                    assert sibling is not None
                    rate = _times(_atom(sibling), rate)
                    needed.add(sibling)
            elif rate and one.kind == "log":
                over = [n for n, b in enumerate(atoms) if b.kind == "inverse" and b.of == one.of]
                _ask(bool(over), "the change of a log needs one over what it is the log of")
                rate = _times(_atom(over[0]), rate)
                needed.add(over[0])
            elif rate:
                _ask(one.kind == "root", "an atom of an unknown kind")
                over = [
                    n for n, b in enumerate(atoms) if b.kind == "inverse" and b.of == _atom(atom)
                ]
                _ask(bool(over), "the change of a root needs one over that root")
                rate = _times(_times(_number(Fraction(1, 2)), _atom(over[0])), rate)
                needed.add(over[0])
        if rate:
            slope: Polynomial = {}
            for power, part in _by_power(a, atom).items():
                if power:
                    rest = _times(part, _power(_atom(atom), power - 1))
                    slope = _add(slope, rest, power)
            total = _add(total, _times(slope, rate))
    needed |= _atoms_in(a) | _atoms_in(total)
    return total


def _ask_held_still(
    atoms: Sequence[Atom], rates: dict[int, Polynomial], *formulas: Polynomial
) -> None:
    """No integral whose value is not known, in these formulas or in what they are made of, moves.

    Such an integral is a number for each state, but nothing says that it changes without a jump
    as the state does: an open integral over a path from 0 to z may be any number for each z. So
    it may be in what has to change without a jump only if the motion leaves it be. That is what
    `_change` asks of it, and so this asks it there. An integral whose value is known moves as its
    value does, and is not asked.
    """
    for atom in sorted(_reachable(atoms, *formulas)):
        one = atoms[atom]
        if one.kind in ("open", *_COMPLEX_GAMMA) or (
            one.kind == "integral" and (one.opaque or one.between or one.against is not None)
        ):
            _change(atoms, _atom(atom), rates, set())


_VALUED = ("unknown", "pi", "whole", "whole_turn", "open", "box_root")
"""The kinds of atom that have a value with nothing known: an open integral is any number."""


def _has_a_value(atoms: Sequence[Atom], atom: int) -> bool:
    """Whether an atom has a value whatever is true: one of `_VALUED`, or a wave or e of those."""
    one = atoms[atom]
    if one.kind in ("sin", "cos", "exp", "atan", "erf_integral"):
        return all(_has_a_value(atoms, part) for part in _atoms_in(one.of))
    if one.kind == "jet":
        return all(_has_a_value(atoms, part) for part in _jet_dependencies(one))
    return one.kind in _VALUED


_SMOOTH = ("unknown", "pi", "sin", "cos", "root", "inverse", "exp", "log", *_ANALYTIC)


def _is_smooth(atoms: Sequence[Atom], a: Polynomial) -> bool:
    """Whether every atom in a formula, and in what it is made of, is of a kind with a rate.

    An unknown, the exact angle pi, a sine, a cosine, a root, one over something, e to a power,
    and a log are. Where each has a value, and where the root and one over something are not zero,
    they are differentiable, and `_change` gives the derivative by the chain rule. A log has a
    value only where what it is the log of is above zero, and it is differentiable there. A floor,
    a whole number, a whole turn, a least, and an integral are not taken here.
    """
    seen: set[int] = set()
    waiting = list(_atoms_in(a))
    while waiting:
        atom = waiting.pop()
        if atom not in seen:
            seen.add(atom)
            if atoms[atom].kind not in _SMOOTH:
                return False
            waiting += _atoms_in(atoms[atom].of)
    return True


def _exact_square_root(a: Polynomial) -> Fraction | None:
    """The root that is not below zero of a number that is the square of a fraction, or `None`."""
    if set(a) != {()} or a[()] < 0:
        return None
    number = a[()]
    top, bottom = isqrt(number.numerator), isqrt(number.denominator)
    return (
        Fraction(top, bottom)
        if top * top == number.numerator and bottom**2 == number.denominator
        else None
    )


_AT_AN_END = ("sin", "cos", "root", "inverse", "exp", "log", *_ANALYTIC)
"""The kinds of atom that `_at` makes again where the unknown that runs is at an end."""


def _at(atoms: Sequence[Atom], a: Polynomial, by: int, end: Polynomial) -> Polynomial:
    """A formula where the unknown `by` is the formula `end`, and each atom is rebuilt with it.

    An atom that is about `by` is another atom there: the sine of its angle there, one over what is
    under the line there, the root of what is under the root there, e to its power there, the log
    of what it is the log of there. It has to be an atom that is already in the list, of the same
    kind and of the same formula, so that nothing is taken on trust: for a wave at a known angle
    there is the exact value, and one over a number is that number's inverse. e to the power 0 is
    1, and the log of 1 is 0. No other e to a number or log of a number is worked out: it is the
    atom of that number, if the list has one. A wave of an angle that has no atom of its own is
    made from the waves that are in the list, by the laws of `_wave_by_laws`. A formula that is not
    about `by` is as it was.
    """
    put: dict[int, Polynomial] = {by: end}

    def rebuilt(atom: int) -> Polynomial:
        if atom in put:
            return put[atom]
        if by not in _unknowns(atoms, _atom(atom)):
            return _atom(atom)
        one = atoms[atom]
        _ask(one.kind in _AT_AN_END, "an atom of this kind has no end")
        of = _put_atoms(one.of, {x: rebuilt(x) for x in _atoms_in(one.of)}, keep=True)
        found: Polynomial
        exact = _exact_angle_wave(atoms, one.kind, of) if one.kind in ("sin", "cos") else None
        if exact is not None:
            found = _number(exact)
        elif one.kind == "inverse" and set(of) == {()}:
            _ask(of[()] != 0, "one over zero has no value at an end")
            found = _number(1 / of[()])
        elif one.kind == "root" and (_square := _exact_square_root(of)) is not None:
            found = _number(_square)
        elif one.kind == "root" and not of:
            found = _number(0)
        elif one.kind in ("atan", "erf_integral") and not of:
            found = {}
        elif (one.kind == "gamma" and of in (_number(1), _number(2))) or (
            one.kind == "exp" and not of
        ):
            found = _number(1)
        elif one.kind == "log" and of == _number(1):
            found = _number(0)
        else:
            same = next((n for n, b in enumerate(atoms) if b.kind == one.kind and b.of == of), None)
            if same is None and one.kind in ("sin", "cos"):
                found = _settle_waves(atoms, _wave_by_laws(atoms, one.kind, of))
            else:
                _ask(same is not None, "an atom at an end is not in the list of atoms")
                assert same is not None
                found = _atom(same)
        put[atom] = found
        return found

    for atom in _atoms_in(a):
        rebuilt(atom)
    return _put_atoms(a, put, keep=True)


_Waves = tuple[Polynomial | None, Polynomial | None]
"""The sine and the cosine of one angle. One that is `None` is not in the list of atoms."""


def _wave_by_laws(
    atoms: Sequence[Atom], kind: str, angle: Polynomial, *, budget: int | None = None
) -> Polynomial:
    """The sine or cosine of an angle that has no atom of its own, from waves that are in the list.

    The angle is a sum of terms, each a number times a product of atoms, and three laws are used.
    The opposite angle turns the sine and keeps the cosine. The sum of two angles has the sine
    `sin a cos b + cos a sin b` and the cosine `cos a cos b - sin a sin b`. A whole multiple of an
    angle is that angle added up. Each holds for every angle, so the wave that is made is the wave
    of this angle, whichever way the prover wrote it. If the prover wrote it another way, the two
    differ as formulas only by the circle, which `same` settles.

    Every wave that a law needs has to be an atom in the list, or to have an exact value.
    """
    missing = "an atom at an end is not in the list of atoms"
    # A term with zero in front adds nothing, and is no multiple of any angle.
    angle = {monomial: share for monomial, share in angle.items() if share}
    _ask(budget is None or len(angle) <= budget, "too many terms in a wave expansion")
    terms = [
        _waves_of_term(atoms, monomial, share, max_multiple=budget)
        for monomial, share in sorted(angle.items())
    ]
    if len(terms) == 1:
        alone = terms[0][0 if kind == "sin" else 1]
        _ask(alone is not None, missing)
        assert alone is not None
        return alone
    sine, cosine = _number(0), _number(1)
    for term in terms:
        _ask(term[0] is not None and term[1] is not None, missing)
        assert term[0] is not None and term[1] is not None
        sine, cosine = _waves_added((sine, cosine), (term[0], term[1]))
    return sine if kind == "sin" else cosine


def _waves_added(
    one: tuple[Polynomial, Polynomial], other: tuple[Polynomial, Polynomial]
) -> tuple[Polynomial, Polynomial]:
    """The sine and cosine of the sum of two angles, from those of each: the addition law."""
    return (
        _add(_times(one[0], other[1]), _times(one[1], other[0])),
        _add(_times(one[1], other[1]), _times(one[0], other[0]), -1),
    )


def _waves_of_term(
    atoms: Sequence[Atom], monomial: Monomial, share: Fraction, *, max_multiple: int | None = None
) -> _Waves:
    """The sine and cosine of one term of an angle: `share` times a product of atoms.

    It is exact where the term is a known angle. Otherwise it is made from the two waves of a part
    of the term: an angle in the list that the term is a whole number of times, with either sign.
    Of several such parts, the one that takes the fewest steps is used, and the term itself first.
    """
    term = {monomial: share}
    exact = _exact_angle_wave(atoms, "sin", term), _exact_angle_wave(atoms, "cos", term)
    if exact[0] is not None and exact[1] is not None:
        return _number(exact[0]), _number(exact[1])
    parts: dict[Fraction, dict[str, int]] = {}
    for number, one in enumerate(atoms):
        if one.kind in ("sin", "cos") and set(one.of) == {monomial} and one.of[monomial]:
            times = share / one.of[monomial]
            if (
                times.denominator == 1
                and times
                and (max_multiple is None or abs(times) <= max_multiple)
            ):
                parts.setdefault(times, {}).setdefault(one.kind, number)
    if not parts:
        return None, None
    times = min(parts, key=lambda times: (abs(times), times < 0))
    found = parts[times]
    sine = _atom(found["sin"]) if "sin" in found else None
    cosine = _atom(found["cos"]) if "cos" in found else None
    if abs(times) > 1:
        if sine is None or cosine is None:
            return None, None
        part = (sine, cosine)
        whole = part
        for _ in range(abs(int(times)) - 1):
            whole = _waves_added(whole, part)
        sine, cosine = whole
    if times < 0 and sine is not None:
        sine = _add({}, sine, -1)
    return sine, cosine


# --- Steps of a proof. ---


class Run:
    """One proof, gone through step by step. It keeps the facts that were shown, in their order.

    It is about numbers at one moment. `exist` holds the atoms that are known to have a value, and
    a fact can only be about those.
    """

    def __init__(
        self, atoms: list[Atom], statements: Sequence[Statement], moves: Iterable[int] = ()
    ) -> None:
        """Begin with nothing. `moves` are the atoms in the rates of a motion, if this is in one."""
        self.atoms, self.statements = atoms, statements
        self.moves = set(moves)
        self.exist = {n for n, atom in enumerate(atoms) if atom.kind in _VALUED}
        self._waves_follow()
        self.facts: list[Claim] = []
        self.whole: list[Claim] = []
        """What was taken for true, and with it that all in it has a value."""
        self.taken: list[Claim] = []
        """What was taken for true once all in it was shown to have a value."""
        self.bounds: set[int] = set()
        """Unknowns whose bound was used."""
        self.induction: Statement | None = None
        """For "repeats": the statement whose proof this is, so that an earlier one can be kept."""
        self.phase = ""
        """For "repeats": "start" for a proof about the start, or "step" for one about a step."""
        self.first_kept: int | None = None
        """The first fact that an earlier induction keeps. What that one needs comes before it."""
        self.outer: list[Claim] | None = None
        """For the proof inside `increases`: the facts of the proof around it, as they were."""
        self.outer_exist: set[int] = set()
        """For the proof inside `increases`: the atoms that had a value around it."""
        self.free: int | None = None
        """For the proof inside `increases`: the unknown that runs over the interval."""
        self.increased: list[tuple[int, Polynomial, Polynomial, Polynomial]] = []
        """Each `increases` step of this proof: the unknown that runs, the ends, and the formula."""

    def _waves_follow(self) -> None:
        """A wave has a value wherever its angle has one, so it is there with the angle.

        This is asked again whenever an atom gets a value, as a root or an inverse that an angle
        is made of may get its value after the proof begins.
        """
        waiting = [
            n
            for n, atom in enumerate(self.atoms)
            if atom.kind in ("sin", "cos", "atan", "erf_integral", "jet") and n not in self.exist
        ]
        while waiting:
            left = []
            for n in waiting:
                one = self.atoms[n]
                parts = _jet_dependencies(one) if one.kind == "jet" else _atoms_in(one.of)
                if parts <= self.exist:
                    self.exist.add(n)
                else:
                    left.append(n)
            if len(left) == len(waiting):
                break
            waiting = left

    def go(self, steps: Json) -> Run:
        """Take every step, or refuse."""
        for step in steps:
            word, *rest = step
            act = getattr(self, f"_{word}", None)
            _ask(isinstance(word, str) and word in _STEPS and act is not None, f"unknown: {word!r}")
            assert act is not None
            act(*rest)
        return self

    def last(self) -> Claim:
        """What it shows."""
        _ask(bool(self.facts), "a proof has no steps")
        return self.facts[-1]

    def fact(self, number: Json) -> Claim:
        """One of the facts so far."""
        _ask(type(number) is int and 0 <= number < len(self.facts), "there is no such fact")
        return self.facts[number]

    def read(self, data: Json) -> Polynomial:
        """A formula in which everything has a value."""
        found = _polynomial(data, len(self.atoms))
        _ask(_atoms_in(found) <= self.exist, "it uses what may have no value")
        return found

    def same(self, a: Polynomial, b: Polynomial) -> bool:
        """Whether two formulas are the same."""
        return _vanishes(self.atoms, _add(a, b, -1))

    def _given(self, kind: Json, data: Json, whole: Json) -> None:
        """Take something for true. The rule that this proof is for has to allow it."""
        _ask(kind in _KINDS and type(whole) is bool, "a claim is of no known kind")
        claim = (kind, _polynomial(data, len(self.atoms)))
        if whole:
            self._let_exist(_atoms_in(claim[1]))
        else:
            _ask(_atoms_in(claim[1]) <= self.exist, "what is given may have no value")
        (self.whole if whole else self.taken).append(claim)
        self.facts.append(claim)

    def _let_exist(self, atoms: set[int]) -> None:
        self._let_exist_with_parts(atoms)
        self._waves_follow()

    def _let_exist_with_parts(self, atoms: set[int]) -> None:
        for atom in atoms - self.exist:
            self.exist.add(atom)
            one = self.atoms[atom]
            if one.kind == "integral" and one.opaque:
                self._let_exist(set(_window_parts(one)))
            elif one.kind == "integral" and one.between:
                # It can have a value where its antiderivative at an end has none: the integral of
                # 1 / x from -2 to -1 is a number, and the log of -1 is not. So this gives no more.
                pass
            elif one.kind == "integral":
                # What it is in the state is its value, not how that value was checked.
                self._let_exist_with_parts(_atoms_in(one.value))
            elif one.kind in ("least", *_COMPLEX_GAMMA, "jet"):
                self._let_exist_with_parts({a for member in one.members for a in _atoms_in(member)})
            else:
                self._let_exist_with_parts(_atoms_in(one.of))

    def _moving(self) -> None:
        """A motion obeys its rates, so all that is in them has a value at every moment."""
        self._let_exist(self.moves)

    def _box_bound(self, atom: Json, upper: Json) -> None:
        """A coordinate lies strictly between its certified box ends."""
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such box coordinate")
        one = self.atoms[atom]
        root = one.box_root
        _ask(root is not None and type(upper) is bool, "expected a box coordinate and a side")
        assert root is not None
        low, high = root.bounds[one.coordinate]
        gap = _add(_number(high), _atom(atom), -1) if upper else _add(_atom(atom), _number(low), -1)
        self.facts.append((">", gap))

    def _box_equation(self, coordinates: Json, index: Json) -> None:
        """An equation of the certified system vanishes at its ordered coordinates."""
        _ask(isinstance(coordinates, list) and bool(coordinates), "expected box coordinates")
        _ask(
            all(type(n) is int and 0 <= n < len(self.atoms) for n in coordinates),
            "there is no such box coordinate",
        )
        root = self.atoms[coordinates[0]].box_root
        _ask(root is not None, "expected a certified box system")
        assert root is not None
        _ask(
            len(coordinates) == len(root.bounds)
            and all(
                self.atoms[atom].box_root is root and self.atoms[atom].coordinate == column
                for column, atom in enumerate(coordinates)
            ),
            "expected all coordinates from the same box in order",
        )
        _ask(type(index) is int and 0 <= index < len(root.equations), "no such box equation")
        equation = _put_atoms(
            root.equations[index], {i: _atom(n) for i, n in enumerate(coordinates)}
        )
        self.facts.append(("==", equation))

    def _above(self, atom: Json) -> None:
        """An unknown is above its bound."""
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such unknown")
        bound = self.atoms[atom].above
        _ask(bound is not None, "an unknown has no bound")
        assert bound is not None
        self.bounds.add(atom)
        self.facts.append((">", _add(_atom(atom), _number(bound), -1)))

    def _below(self, atom: Json) -> None:
        """An unknown is below its strict upper bound."""
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such unknown")
        bound = self.atoms[atom].below
        _ask(bound is not None, "an unknown has no upper bound")
        assert bound is not None
        self.bounds.add(atom)
        self.facts.append((">", _add(_number(bound), _atom(atom), -1)))

    def _between_bound(self, atom: Json, side: Json) -> None:
        """One closed end of an unknown's declared range."""
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such unknown")
        interval = self.atoms[atom].range
        _ask(
            interval is not None and type(side) is int and side in (0, 1),
            "an unknown has no such range end",
        )
        assert interval is not None
        self.bounds.add(atom)
        bound = interval[side]
        gap = (
            _add(_atom(atom), _number(bound), -1)
            if side == 0
            else _add(_number(bound), _atom(atom), -1)
        )
        self.facts.append((">=", gap))

    def _exists(self, atom: Json, why: Json) -> None:
        """The root of what is not below zero, one over what is not zero, or a log of what is above.

        A root is not below zero. For one over something, this adds that it is not zero. A log
        is only given a value by `>`, so there is no log of zero or of a number below it. It adds
        that what it is the log of is above zero.
        """
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such atom")
        one, (kind, shown) = self.atoms[atom], self.fact(why)
        _ask(_atoms_in(one.of) <= self.exist, "an atom is made of what may have no value")
        _ask(self.same(shown, one.of), "that is shown of another formula")
        allowed = {
            "root": (">", ">=", "=="),
            "inverse": (">", "!="),
            "log": (">",),
            **{kind: (">",) for kind in _GAMMA},
        }
        _ask(kind in allowed.get(one.kind, ()), "that does not give it a value")
        self.exist.add(atom)
        self._waves_follow()
        if one.kind in ("log", *_GAMMA):
            self.facts.append((">", one.of))
        else:
            self.facts.append((">=" if one.kind == "root" else "!=", _atom(atom)))

    def _pi_positive(self, atom: Json) -> None:
        """A semicircle of unit radius has positive arc length."""
        self._exp_atom(atom, "pi")
        self.facts.append((">", _atom(atom)))

    def _check_complex_gamma_domain(self, atom: Json, reasons: Json) -> Atom:
        """Verify convergence or the domain of a complex Gamma value."""
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such atom")
        one = self.atoms[atom]
        _ask(one.kind in _COMPLEX_GAMMA, "expected a complex Gamma atom")
        _ask(
            all(_atoms_in(arg) <= self.exist for arg in one.members),
            "a complex Gamma argument has no value",
        )
        if one.kind == "gamma_axis_norm":
            (y,) = one.members
            guards = [(">", _power(y, 2), "Gamma reflection needs y != 0")]
        else:
            a, *_ = one.members
            guards = [(">", a, "complex Gamma needs Re s > 0")]
            if one.kind in _GAMMA_INTEGRALS:
                _, _, r, w = one.members
                if one.side:
                    guards += [
                        ("==", r, "the boundary branch needs Re b = 0"),
                        (">", _times(_number(one.side), w), "wrong principal branch or zero b"),
                    ]
                    if not one.abel:
                        guards.append(
                            (">", _add(_number(1), a, -1), "ordinary oscillation needs Re s < 1")
                        )
                else:
                    guards.append((">", r, "the interior branch needs Re b > 0"))
        _ask(
            type(reasons) is list and len(reasons) == len(guards),
            "missing complex Gamma conditions",
        )
        for reason, (kind, expected, message) in zip(reasons, guards, strict=True):
            seen_kind, seen = self.fact(reason)
            _ask(seen_kind == kind and self.same(seen, expected), message)
        self._let_exist({atom})
        return one

    def _complex_gamma_value(self, atom: Json, reasons: Json) -> None:
        self._check_complex_gamma_domain(atom, reasons)
        self.facts.append(("==", {}))

    def _gamma_function(self, kind: str, *args: Polynomial) -> Polynomial:
        """Read the value of an elementary function or Gamma component at these arguments."""
        (arg, *_) = args
        if kind in ("atan", "sin") and not arg:
            return {}
        if (kind in ("exp", "cos") and not arg) or (
            kind == "gamma" and arg in (_number(1), _number(2))
        ):
            return _number(1)
        if kind == "log" and arg == _number(1):
            return {}
        for n in sorted(self.exist):
            candidate = self.atoms[n]
            if candidate.kind != kind:
                continue
            actual = candidate.members if kind in _COMPLEX_COMPONENTS else (candidate.of,)
            if all(self.same(x, y) for x, y in zip(args, actual, strict=True)):
                return _atom(n)
            if kind in ("sin", "cos") and self.same(candidate.of, _times(_number(-1), arg)):
                return _times(_number(-1 if kind == "sin" else 1), _atom(n))
        if kind in ("sin", "cos"):
            wave = _wave_by_laws(self.atoms, kind, arg, budget=10)
            _ask(_atoms_in(wave) <= self.exist, "a Gamma integral wave has no value")
            return wave
        raise Refused(f"the complex Gamma equation needs {kind} at its specified argument")

    def _gamma_components(self, a: Polynomial, y: Polynomial) -> tuple[Polynomial, Polynomial]:
        if not y:
            return self._gamma_function("gamma", a), {}
        return self._gamma_function("gamma_re", a, y), self._gamma_function("gamma_im", a, y)

    def _complex_gamma_equation(self, atom: Json, index: Json, reasons: Json) -> None:
        """Replay the Euler transform or imaginary-axis reflection with its domain proofs."""
        one = self._check_complex_gamma_domain(atom, reasons)
        _ask(type(index) is int, "expected a complex Gamma equation index")
        if one.kind == "gamma_axis_norm":
            (y,) = one.members
            if index == 0:
                real, imag = self._gamma_components(_number(1), y)
                factor, right = _power(y, 2), _add(_power(real, 2), _power(imag, 2))
            else:
                _ask(index == 1, "no such Gamma reflection equation")
                circle = self._gamma_function("pi", {})
                angle = _times(circle, y)
                forward = self._gamma_function("exp", angle)
                backward = self._gamma_function("exp", _times(_number(-1), angle))
                factor = _times(_times(_number(Fraction(1, 2)), y), _add(forward, backward, -1))
                right = circle
        else:
            _ask(
                one.kind in _GAMMA_INTEGRALS
                and (index == 0 or (index == 1 and one.kind.endswith("_re"))),
                "no such Gamma integral equation",
            )
            a, y, r, w = one.members
            if one.side:
                angle = _times(_number(Fraction(one.side, 2)), self._gamma_function("pi", {}))
            else:
                # The producer may simplify a rational or a factored divisor. Check
                # atan's argument by cross multiplication with the proved positive r.
                angle = self._gamma_integral_angle(r, w)
            radius_log = _times(
                _number(Fraction(1, 2)),
                self._gamma_function("log", _add(_power(r, 2), _power(w, 2))),
            )
            scale = self._gamma_function("exp", _add(_times(y, angle), _times(a, radius_log), -1))
            real, imag = self._gamma_components(a, y)
            if index == 1:
                partner = next(
                    (
                        n
                        for n in sorted(self.exist)
                        if self.atoms[n].kind == "gamma_integral_im"
                        and self.atoms[n].members == one.members
                        and self.atoms[n].side == one.side
                        and self.atoms[n].abel == one.abel
                    ),
                    None,
                )
                _ask(partner is not None, "the Gamma integral norm needs its imaginary component")
                assert partner is not None
                norm = _add(_power(_atom(atom), 2), _power(_atom(partner), 2))
                rotated = _add(_power(real, 2), _power(imag, 2))
                self.facts.append(("==", _add(norm, _times(_power(scale, 2), rotated), -1)))
                return
            phase = _times(_number(-1), _add(_times(a, angle), _times(y, radius_log)))
            c, d = self._gamma_function("cos", phase), self._gamma_function("sin", phase)
            rotated = (
                _add(_times(real, c), _times(imag, d), -1)
                if one.kind == "gamma_integral_re"
                else _add(_times(real, d), _times(imag, c))
            )
            factor, right = _number(1), _times(scale, rotated)
        self.facts.append(("==", _add(_times(_atom(atom), factor), right, -1)))

    def _gamma_integral_angle(self, real: Polynomial, imag: Polynomial) -> Polynomial:
        if not imag:
            return {}
        for n in sorted(self.exist):
            one = self.atoms[n]
            if one.kind == "atan" and self.same(_times(one.of, real), imag):
                return _atom(n)
        raise Refused("the Gamma integral needs atan(Im b / Re b)")

    def _gamma_positive(self, atom: Json) -> None:
        """The integrand of Gamma is positive for positive integration variables."""
        self._exp_atom(atom, "gamma")
        self.facts.append((">", _atom(atom)))

    def _gamma_prime_sign(self, atom: Json, why: Json, increasing: Json) -> None:
        """Strict convexity and Gamma(1) = Gamma(2) put the minimum between 1 and 2."""
        one = self._exp_atom(atom, "gamma_prime")
        _ask(type(increasing) is bool, "a derivative sign must have a direction")
        kind, shown = self.fact(why)
        gap = _add(one.of, _number(2), -1) if increasing else _add(_number(1), one.of, -1)
        _ask(kind in (">", ">=", "==") and self.same(shown, gap), "wrong gamma argument range")
        self.facts.append((">", _times(_number(1 if increasing else -1), _atom(atom))))

    def _exp_atom(self, atom: Json, kind: str = "exp") -> Atom:
        """An atom of this kind that has a value."""
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such atom")
        one = self.atoms[atom]
        _ask(one.kind == kind, f"this step is only for an atom of the kind {kind}")
        _ask(atom in self.exist, "an atom may have no value")
        return one

    def _exp(self, atom: Json) -> None:
        """e to any power has a value, if the power has one, and is above zero."""
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such atom")
        one = self.atoms[atom]
        _ask(one.kind == "exp", "only e to a power has this step")
        _ask(_atoms_in(one.of) <= self.exist, "an atom is made of what may have no value")
        self.exist.add(atom)
        self._waves_follow()
        self.facts.append((">", _atom(atom)))

    def _exp_zero(self, atom: Json) -> None:
        """e to the power 0 is 1."""
        one = self._exp_atom(atom)
        _ask(not one.of, "the power is not zero")
        self.facts.append(("==", _add(_atom(atom), _number(1), -1)))

    def _exp_add(self, atom: Json, left: Json, right: Json) -> None:
        """e^(a + b) is e^a times e^b."""
        one = self._exp_atom(atom)
        first, second = self._exp_atom(left), self._exp_atom(right)
        _ask(self.same(one.of, _add(first.of, second.of)), "the powers do not add up")
        both = _times(_atom(left), _atom(right))
        self.facts.append(("==", _add(_atom(atom), both, -1)))

    def _exp_log(self, atom: Json, log: Json) -> None:
        """e to the power of a log is what the log is of, which is above zero as it has a value."""
        one, other = self._exp_atom(atom), self._exp_atom(log, "log")
        _ask(self.same(one.of, _atom(log)), "e is not to the power of that log")
        self.facts.append(("==", _add(_atom(atom), other.of, -1)))

    def _log_exp(self, atom: Json, exp: Json) -> None:
        """The log of e to a power is that power."""
        one, other = self._exp_atom(atom, "log"), self._exp_atom(exp)
        _ask(self.same(one.of, _atom(exp)), "it is not the log of that e to a power")
        self.facts.append(("==", _add(_atom(atom), other.of, -1)))

    def _exp_mono(self, high: Json, low: Json, why: Json) -> None:
        """If one power is above (not below) another, so is e to it, as e^x only climbs."""
        first, second = self._exp_atom(high), self._exp_atom(low)
        kind, shown = self.fact(why)
        _ask(kind in (">", ">="), "that does not say a power is above another")
        _ask(self.same(shown, _add(first.of, second.of, -1)), "that is shown of other powers")
        self.facts.append((kind, _add(_atom(high), _atom(low), -1)))

    def _log_mono(self, high: Json, low: Json, why: Json) -> None:
        """If one number is above (not below) another, so is its log, as log only climbs."""
        first, second = self._exp_atom(high, "log"), self._exp_atom(low, "log")
        kind, shown = self.fact(why)
        _ask(kind in (">", ">="), "that does not say a number is above another")
        _ask(self.same(shown, _add(first.of, second.of, -1)), "that is shown of other numbers")
        self.facts.append((kind, _add(_atom(high), _atom(low), -1)))

    def _exp_bound(self, atom: Json) -> None:
        """e^x is not below 1 + x, for any x."""
        one = self._exp_atom(atom)
        self.facts.append((">=", _add(_add(_atom(atom), _number(1), -1), one.of, -1)))

    def _exp_strict(self, atom: Json, why: Json) -> None:
        """The gap exp(x) - 1 - x has its unique minimum at zero.

        Its derivative exp(x) - 1 is negative before zero and positive after zero.
        """
        one = self._exp_atom(atom)
        kind, shown = self.fact(why)
        _ask(
            kind == ">"
            and any(
                self.same(shown, premise)
                for premise in (one.of, _add({}, one.of, -1), _power(one.of, 2))
            ),
            "the power is not shown to differ from zero",
        )
        self.facts.append((">", _add(_add(_atom(atom), _number(1), -1), one.of, -1)))

    def _exp_quadratic(self, atom: Json, why: Json) -> None:
        """For x >= 0 every term x**n / n! after the quadratic is nonnegative."""
        one = self._exp_atom(atom)
        kind, shown = self.fact(why)
        _ask(
            kind in (">", ">=") and self.same(shown, one.of),
            "the power is not shown to be nonnegative",
        )
        linear = _add(_add(_atom(atom), _number(1), -1), one.of, -1)
        self.facts.append((">=", _add(linear, _power(one.of, 2), Fraction(-1, 2))))

    def _exp_midpoint(self, left: Json, right: Json, middle: Json) -> None:
        """The midpoint gap is (exp(left / 2) - exp(right / 2))**2."""
        first, second, midpoint = (self._exp_atom(atom) for atom in (left, right, middle))
        _ask(
            self.same(_add(first.of, second.of), _add(midpoint.of, midpoint.of)),
            "the third power is not the midpoint of the other two",
        )
        self.facts.append((">=", _add(_add(_atom(left), _atom(right)), _atom(middle), -2)))

    def _log_bound(self, atom: Json) -> None:
        """The log of x is not above x - 1. It has a value, so x is above zero."""
        one = self._exp_atom(atom, "log")
        self.facts.append((">=", _add(_add(one.of, _number(1), -1), _atom(atom), -1)))

    def _log_enclosure(self, atom: Json, side: Json, endpoint: Json) -> None:
        """Verify one rational endpoint for the log of a positive rational."""
        one = self._exp_atom(atom, "log")
        _ask(set(one.of) == {()} and one.of[()] > 0, "the log argument must be a positive rational")
        _ask(side in ("lower", "upper"), "a log endpoint is lower or upper")
        bound = _fraction(endpoint, "a log endpoint must be rational")
        low, high = _rational_log_bounds(one.of[()])
        if side == "lower":
            _ask(bound <= low, "the series does not verify this log endpoint")
            self.facts.append((">=", _add(_atom(atom), _number(bound), -1)))
        else:
            _ask(bound >= high, "the series does not verify this log endpoint")
            self.facts.append((">=", _add(_number(bound), _atom(atom), -1)))

    def _floor(self, atom: Json, side: Json) -> None:
        """The floor `f` of P is not above P, and P is below f + 1. Both need P to have a value.

        That is what the greatest whole number not above P is. `below` adds `P - f >= 0`, and
        `above` adds `f + 1 - P > 0`.
        """
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such atom")
        one = self.atoms[atom]
        _ask(one.kind == "floor", "only a floor has this step")
        _ask(_atoms_in(one.of) <= self.exist, "a floor is of what may have no value")
        _ask(side in ("below", "above"), "a floor is below or above what it is of")
        self.exist.add(atom)
        self._waves_follow()
        if side == "below":
            self.facts.append((">=", _add(one.of, _atom(atom), -1)))
        else:
            self.facts.append((">", _add(_add(_atom(atom), _number(1)), one.of, -1)))

    def _whole(self, data: Json, why: Json) -> None:
        """What is a whole number and above zero is not below 1.

        The formula has to have whole numbers only, and whole unknowns and floors only. Then it
        is a whole number, and no whole number lies above 0 and below 1. This adds `P - 1 >= 0`.
        """
        goal, (kind, shown) = self.read(data), self.fact(why)
        _ask(_whole_valued(self.atoms, goal), "that may not be a whole number")
        _ask(kind == ">" and self.same(shown, goal), "a whole number is shown above zero first")
        self.facts.append((">=", _add(goal, _number(1), -1)))

    def _multiple(self, small: Json, big: Json, by: Json, why_small: Json, why_big: Json) -> None:
        """A positive whole number that divides a positive one is not above it.

        `by` is the witness: a whole number k with big = small * k, as formulas. With small and
        big above zero, k is above zero, as small * k is, and k is whole, so k is not below 1.
        Then big - small = small * (k - 1) is not below zero. This adds `big - small >= 0`.
        """
        a, b, k = self.read(small), self.read(big), self.read(by)
        _ask(
            all(_whole_valued(self.atoms, one) for one in (a, b, k)),
            "a divisor, a multiple and a witness are whole numbers",
        )
        _ask(self.same(_times(a, k), b), "the witness does not make the multiple")
        (first, shown_a), (second, shown_b) = self.fact(why_small), self.fact(why_big)
        _ask(first == second == ">", "both are shown above zero first")
        _ask(self.same(shown_a, a) and self.same(shown_b, b), "another formula")
        self.facts.append((">=", _add(b, a, -1)))

    def _sum(self, kind: Json, data: Json, parts: Json) -> None:
        """The goal is a sum of parts: a number, times known facts, times squares.

        A part is not below zero if its number is above zero and its facts are `>` or `>=`. It is
        above zero if they are all `>`, and it has no squares. With a fact that is `==`, it is zero,
        whatever its number.
        """
        goal = self.read(data)
        total, above, plain = self._added(parts, None)
        _ask(self.same(total, goal), "the parts do not add up to the goal")
        _ask(
            kind == ">=" or (kind == ">" and above) or (kind == "==" and plain),
            "the parts may add up to zero, or to more than that",
        )
        self.facts.append((kind, goal))

    def _absurd(self, kind: Json, data: Json, parts: Json) -> None:
        """If the goal were not so, the parts would add up to 0 > 0. The fact -1 is that it is not.

        That it is not `N > 0` is `-N >= 0`, and the other way round.
        """
        goal = self.read(data)
        _ask(kind in _OPPOSITE, "only > and >= can be shown in this way")
        against = (_OPPOSITE[kind], _add({}, goal, -1))
        total, above, _ = self._added(parts, against)
        _ask(self.same(total, {}) and above, "the parts do not add up to 0 > 0")
        self.facts.append((kind, goal))

    def _added(self, parts: Json, against: Claim | None) -> tuple[Polynomial, bool, bool]:
        """The sum, whether it is surely above zero, and whether each part is zero."""
        total: Polynomial = {}
        above, plain = False, True
        for number, facts, squares in parts:
            _ask(isinstance(number, str), "a number is inexact")
            part, kinds = _number(Fraction(number)), []
            for one in facts:
                kind, shown = against if one == -1 and against is not None else self.fact(one)
                _ask(kind != "!=", "what is not zero may be below it")
                kinds.append(kind)
                part = _times(part, shown)
            for one in squares:
                root = self.read(one)
                part = _times(part, _times(root, root))
            if "==" not in kinds:
                _ask(Fraction(number) > 0, "a part may be below zero")
                above |= not squares and all(kind == ">" for kind in kinds)
                plain = False
            total = _add(total, part)
        return total, above, plain

    def _equal(self, data: Json, one: Json, two: Json) -> None:
        """It is zero, as it is neither below zero nor above it."""
        goal, (first, above), (second, below) = self.read(data), self.fact(one), self.fact(two)
        _ask(first == second == ">=", "an equality needs two claims of the kind >=")
        _ask(self.same(above, goal) and self.same(below, _add({}, goal, -1)), "another formula")
        self.facts.append(("==", goal))

    def _nonzero(self, data: Json, of: Json, why: Json) -> None:
        """It is not zero, as it times the formula `of` is what is known not to be zero."""
        goal, (kind, shown) = self.read(data), self.fact(why)
        _ask(kind in (">", "!="), "that may be zero")
        _ask(self.same(_times(goal, self.read(of)), shown), "another formula")
        self.facts.append(("!=", goal))

    def _factors(self, data: Json, whys: Json) -> None:
        """It is not zero, as it is a product of facts that say the same of their formulas."""
        goal, total = self.read(data), _number(1)
        for why in whys:
            kind, shown = self.fact(why)
            _ask(kind in (">", "!="), "a factor may be zero")
            total = _times(total, shown)
        _ask(self.same(total, goal), "another formula")
        self.facts.append(("!=", goal))

    def _square(self, why: Json) -> None:
        """The square of what is not zero is above zero."""
        kind, shown = self.fact(why)
        _ask(kind in (">", "!="), "that may be zero")
        self.facts.append((">", _times(shown, shown)))

    def _integral(self, atom: Json, apart: Json = None, steps: Json = None) -> None:
        """A definite integral is its antiderivative at the end, less it at the start.

        The atom itself was checked when it was read: the rate of the antiderivative along the
        rates is the integrand, and its parameter changes at the rate 1. So this adds what the
        fundamental theorem says of it, and that it has a value.

        An integral that closes an open one, with unknowns that change along it, also needs a fact
        that its two ends differ. Otherwise the values of those unknowns at the ends could not be
        any two numbers, as the same point has one value.

        An integral with a log, a root, or one over something needs the order of its ends and a
        proof for each point between them, which `_integral_between` asks for.
        """
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such atom")
        one = self.atoms[atom]
        _ask(one.kind == "integral" and not one.opaque, "only a definite integral has this step")
        if one.between:
            self._integral_between(atom, apart, steps)
            return
        _ask(steps is None, "only an integral with a log, a root, or one over has a proof inside")
        if one.against is not None and set(one.rates) != {one.by}:
            assert one.by is not None
            _ask(
                type(apart) is int,
                "an integral by parts with a changing unknown needs the fact that its ends differ",
            )
            kind, shown = self.fact(apart)
            gap = _add(one.at_to[one.by], one.at_from[one.by], -1)
            _ask(
                kind in (">", "!=")
                and (self.same(shown, gap) or self.same(shown, _add({}, gap, -1))),
                "the ends of an integral by parts with a changing unknown are not shown to differ",
            )
        else:
            _ask(
                apart is None,
                "only a closing integral with a changing unknown needs its ends apart",
            )
        _ask(_atoms_in(one.value) <= self.exist, "the value of an integral may have no value")
        self.exist.add(atom)
        self._waves_follow()
        self.facts.append(("==", _add(_atom(atom), one.value, -1)))

    def _integral_between(self, atom: int, ordered: Json, steps: Json) -> None:
        """An integral with a log, a root, or one over something, between ends that are in order.

        `ordered` is a fact that the end is not below the start, or that the start is not below
        the end. `steps` is a proof for any one number of the parameter between the two. It begins
        with the two facts that say so, takes nothing for true, and may `import` what says nothing
        of the parameter, as the proof inside `increases` does. It has to give a value to every
        atom of the antiderivative, of the integrand, and of the rate that is worked out here.

        Why that is enough: fix every number but the parameter. At each point from the lower end
        to the upper one, each atom has a value, and what `_change` needs for a rate has one: one
        over a root, so the root is not zero, and one over what a log is of. So the antiderivative
        is differentiable at each point of the closed interval, and its derivative is the
        integrand, as was compared when the atom was read. The integrand is made of functions that
        are continuous where they have a value, so it is continuous on the interval, and its
        integral is a number. The fundamental theorem then gives the antiderivative at the upper
        end less it at the lower one. With the ends turned, both sides have the other sign.
        """
        one = self.atoms[atom]
        assert one.by is not None
        _ask(
            type(ordered) is int and isinstance(steps, list),
            "an integral with a log, a root, or one over something needs the order of its ends "
            "and a proof between them",
        )
        start, end = one.at_from[one.by], one.at_to[one.by]
        kind, shown = self.fact(ordered)
        _ask(kind in (">", ">=", "=="), "the order of the ends of an integral is not shown")
        gap = _add(end, start, -1)
        if self.same(shown, gap):
            low, high = start, end
        else:
            _ask(self.same(shown, _add({}, gap, -1)), "what is shown of the ends is another thing")
            low, high = end, start
        needed: set[int] = set()
        _change(self.atoms, one.antiderivative, one.rates, needed)
        needed |= _made_of(self.atoms, one.of, one.antiderivative)
        inside = self._between(one.by, low, high, steps)
        _ask(
            not inside.whole and not inside.taken,
            "nothing is taken for true between the ends of an integral",
        )
        _ask(
            needed <= inside.exist,
            "the integrand or the antiderivative may have no value between the ends",
        )
        self.bounds |= inside.bounds
        # The same atoms at the two ends, which the proof outside has to give a value.
        _ask(_atoms_in(one.value) <= self.exist, "the value of an integral may have no value")
        self.exist.add(atom)
        self._waves_follow()
        self.facts.append(("==", _add(_atom(atom), one.value, -1)))

    def _between(self, by: int, low: Polynomial, high: Polynomial, steps: Json) -> Run:
        """A proof for any one number of `by` from `low` to `high`, gone through.

        It is a run of its own. It begins with two facts, that `by` is not below `low` and not
        above `high`. It knows the facts of this run only through `import`, which refuses one that
        is about `by`. Whoever calls this asks that it took nothing for true.
        """
        inside = Run(self.atoms, self.statements)
        inside.outer, inside.outer_exist, inside.free = list(self.facts), set(self.exist), by
        inside._let_exist(_atoms_in(low) | _atoms_in(high))
        inside.facts = [
            (">=", _add(_atom(by), low, -1)),
            (">=", _add(high, _atom(by), -1)),
        ]
        inside.go(steps)
        return inside

    def _window(self, inner: Json, outer: Json, *orders: Json) -> None:
        """An integral of what is not below zero over a window inside another is not the larger.

        The two are integrals of the same integrand: a factor that is not below zero for any angle,
        times the sign-split wave. With the ends c, a, b, d of the outer start, inner start, inner
        end, and outer end, each order c <= a, a <= b, and b <= d is a fact shown before. The
        difference of the integrals is then the integral over [c, a] and over [b, d], and the
        integrand is not below zero. Turned the other way round, an integral has the other sign, so
        the orders are needed. Both integrals have a value, as the integrand does and the ends do.
        """
        _ask(len(orders) == 3, "the window rule needs three orders")
        for atom in (inner, outer):
            _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such atom")
        small, big = self.atoms[inner], self.atoms[outer]
        _ask(small.kind == "integral" and big.kind == "integral", "a window is an integral")
        _ask(small.wave != "" and small.wave == big.wave, "the integrals are of different waves")
        _ask(small.by == big.by and small.of == big.of, "the integrals are of different integrands")
        _ask(small.factor == big.factor, "the integrals have different factors")
        _ask(
            _nonnegative_factor(self.atoms, small.factor),
            "the integrand of a window may be below zero",
        )
        assert small.by is not None
        (a,), (b,) = small.at_from.values(), small.at_to.values()
        (c,), (d,) = big.at_from.values(), big.at_to.values()
        for order, (high, low) in zip(orders, ((a, c), (b, a), (d, b)), strict=True):
            kind, shown = self.fact(order)
            _ask(kind in (">", ">=", "=="), "an order has to be at least zero")
            _ask(self.same(shown, _add(high, low, -1)), "that is not the order of these ends")
        for atom in (inner, outer):
            _ask(
                set(_window_parts(self.atoms[atom])) <= self.exist,
                "an integral here has an end that may have no value",
            )
        self.exist |= {inner, outer}
        self.facts.append((">=", _add(_atom(outer), _atom(inner), -1)))

    def _least(self, atom: Json, which: Json) -> None:
        """What a least is: not above a member, or one of them.

        With `which` below the number of members, it adds that the member is not below the least.
        With `which` the number of members, it adds that the product of the gaps, each member less
        the least, is zero. That is so as the least is one of the members, and a gap is zero. Every
        member has a value, as it is a polynomial in unknowns, and so has the least.
        """
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such atom")
        one = self.atoms[atom]
        _ask(one.kind == "least", "only a least has this step")
        _ask(type(which) is int and 0 <= which <= len(one.members), "it has no such member")
        for member in one.members:
            _ask(_atoms_in(member) <= self.exist, "a member of a least may have no value")
        self.exist.add(atom)
        self._waves_follow()
        gaps = [_add(member, _atom(atom), -1) for member in one.members]
        if which < len(gaps):
            self.facts.append((">=", gaps[which]))
            return
        total = _number(1)
        for gap in gaps:
            total = _times(total, gap)
        self.facts.append(("==", total))

    def _lower(self, kind: Json, data: Json, atom: Json, whys: Json) -> None:
        """The goal is the least plus a rest: each member plus the rest is so, so the least is.

        The goal is the least, and only that atom, with the number 1, and a formula without it.
        Each member of the least plus that formula has to be shown, in order, to be above zero for
        `>`, and not below it for `>=`. The least is one of its members, and has a value, so the
        least plus the formula is so too. A member shown only not below zero cannot give `>`.
        """
        goal = self.read(data)
        _ask(kind in _OPPOSITE, "only > and >= can be shown from the members of a least")
        _ask(type(atom) is int and 0 <= atom < len(self.atoms), "there is no such atom")
        one = self.atoms[atom]
        _ask(one.kind == "least", "only a least has members")
        _ask(atom in self.exist, "a least may have no value")
        rest = _add(goal, _atom(atom), -1)
        _ask(atom not in _atoms_in(rest), "the rest of the goal is made of the least")
        _ask(isinstance(whys, list) and len(whys) == len(one.members), "each member needs a fact")
        for member, why in zip(one.members, whys, strict=True):
            known, shown = self.fact(why)
            good = known == kind or (known, kind) == (">", ">=")
            _ask(good and self.same(shown, _add(member, rest)), "a member is not shown")
        self.facts.append((kind, goal))

    def _import(self, number: Json) -> None:
        """A fact of the proof around this one, if it says nothing of the unknown that runs.

        This is only in a proof for any point between two ends: the one inside `increases`, and
        the one inside the step of an integral with a log, a root, or one over something. What it
        takes was so for the numbers around it. Where only the unknown that runs is another number,
        it is still so, as it is not about that unknown, not even inside a root, below a line, or
        in the value of an integral.
        """
        outer, free = self.outer, self.free
        _ask(outer is not None and free is not None, "only the proof of an increase takes this")
        assert outer is not None and free is not None
        _ask(type(number) is int and 0 <= number < len(outer), "there is no such fact outside")
        kind, shown = outer[number]
        _ask(_atoms_in(shown) <= self.outer_exist, "a fact outside is about what has no value")
        _ask(free not in _unknowns(self.atoms, shown), "a fact outside is about the runner")
        self._let_exist(_atoms_in(shown))
        self.facts.append((kind, shown))

    def _increases(
        self,
        by: Json,
        start: Json,
        end: Json,
        of: Json,
        ordered: Json,
        steps: Json,
        strict: Json = False,
    ) -> None:
        """A polynomial does not fall as its unknown `by` runs from `start` to `end`, if its rate
        is not below zero at each point between.

        `of` is a polynomial in unknowns. The rate is worked out here: the change of `of` by `by`
        at the rate 1. The proof `steps` is for any one number between the two ends. It begins
        with two facts, that `by` is not below `start` and that it is not above `end`, and it may
        `import` facts of the proof around it that say nothing of `by`. It has to end with that
        the rate is not below zero. Then this adds that `of` at `end`, less `of` at `start`, is not
        below zero, if `ordered` is the fact that `start` is not above `end`.

        Why that is enough: fix every number but `by`. Then `of` is a polynomial in one number,
        and its derivative is the rate. For each number from `start` to `end`, the proof shows
        that the rate is not below zero there, from what is said of that number and from facts
        that do not change with `by`. A polynomial whose derivative is not below zero on an
        interval is not lower at its end than at its start (the mean value theorem). The ends do
        not change with `by`, so the interval is the same for each number, and what is added is
        not about `by`.

        Inside there is no `given`, as it could take for true what is about `by`. And `by` has no
        bound, as it has to be any number from `start` to `end`.
        """
        n = len(self.atoms)
        _ask(type(strict) is bool, "strict is neither True nor False")
        _ask(type(by) is int and 0 <= by < n, "an increase is over no such atom")
        _ask(self.atoms[by].kind == "unknown", "an increase is only over an unknown")
        _ask(self.atoms[by].above is None, "an unknown with a bound may not run")
        low, high, poly = self.read(start), self.read(end), _polynomial(of, n)
        _ask(
            by not in _unknowns(self.atoms, low, high),
            "the ends of an increase may not be about the unknown that runs",
        )
        _ask(
            _is_smooth(self.atoms, poly),
            "an increase is only of a polynomial in unknowns, waves, roots, one over a "
            "polynomial of these, e to a power, and logs",
        )
        kind, shown = self.fact(ordered)
        _ask(
            kind in ((">",) if strict else (">", ">=", "==")),
            "that the start is not above the end is not shown",
        )
        _ask(self.same(shown, _add(high, low, -1)), "what is shown of the ends is another thing")
        needed: set[int] = set()
        rate = _change(self.atoms, poly, {by: _number(1)}, needed)
        inside = self._between(by, low, high, steps)
        _ask(not inside.whole and not inside.taken, "an increase takes nothing for true inside")
        found, last = inside.last()
        _ask(
            found == (">" if strict else ">=") and inside.same(last, rate),
            "the proof inside shows another rate",
        )
        # Every atom of the polynomial, and of the rate, has a value at each point between the
        # ends, and is differentiable there: a root and one over something only where the proof
        # inside showed that it is not zero, and so that what is under a root is above zero. A log
        # has a value only by `exists` with a fact `>`, so what it is the log of is above zero at
        # each point, and e to a power has one wherever its power has.
        _ask(needed <= inside.exist, "the polynomial or its rate may have no value inside")
        self.bounds |= inside.bounds
        gap = _add(_at(self.atoms, poly, by, high), _at(self.atoms, poly, by, low), -1)
        # The same atoms at the two ends, which are not points that the proof inside spoke of.
        _ask(_atoms_in(gap) <= self.exist, "the polynomial may have no value at an end")
        self.facts.append((">" if strict else ">=", gap))
        self.increased.append((by, low, high, poly))

    def _use(self, number: Json, which: Json, into: Json, given: Json, bounds: Json) -> None:
        """What another statement shows about numbers, a row member, or an initial state."""
        _ask(type(number) is int and 0 <= number < len(self.statements), "no such statement yet")
        other = self.statements[number]
        _ask(
            other.rule in (*_UNIVERSAL_NUMBERS, "each_n", "repeats"),
            "only a claim about every number or a checked row or start can be used at one moment",
        )
        claims = other.initial if other.rule == "repeats" else other.always
        _ask(type(which) is int and 0 <= which < len(claims), "it says no such thing")
        placed = Placed(self, other, into)
        needed = (
            [*other.given, *other.each, *other.large] if other.rule == "each_n" else other.given
        )
        placed.ask_for(needed, given)
        placed.ask_for_bounds(bounds)
        kind, shown = claims[which]
        self.facts.append((kind, placed.put(shown)))

    def _kept(
        self, number: Json, which: Json, at: Json, names: Json, given: Json, each: Json
    ) -> None:
        """What an earlier induction over the same steps keeps: at the start, now, or next.

        This is only in a proof for "repeats". `names` has, for each atom there, the unknown here
        that it is, or null. What changes there changes here, from the same start by the same
        step, and what is fixed there is fixed here. Then the states that the steps here go
        through are among those that the steps there go through, and all that it keeps is so in
        each of them. "now" is the state before the step, and "next" the one after it.

        The other one has to be given what it was given, and, at a step, what it takes at every
        step. Those facts have to come before the first fact that any induction keeps. Otherwise
        what it takes at a step could rest on what it keeps after that step.
        """
        here, run_is = self.induction, self.phase
        _ask(here is not None, "an earlier induction is kept only in a proof by induction")
        assert here is not None
        _ask(at in ("start", "now", "next"), "a step is at the start, now, or next")
        _ask(at == "start" or run_is == "step", "only a step has a state now and next")
        _ask(type(number) is int and 0 <= number < len(self.statements), "no such statement yet")
        other = self.statements[number]
        _ask(other.rule == "repeats", "only what holds after any number of steps can be kept")
        _ask(type(which) is int and 0 <= which < len(other.always), "it says no such thing")
        _ask(isinstance(names, list) and len(names) == len(other.atoms), "each atom needs a name")
        used = [*(of for _, of in (*other.given, *other.always, *other.throughout))]
        used += [part for first, after in other.steps.values() for part in (first, after)]
        needed = {atom for one in used for atom in _atoms_in(one)} | other.bounds
        for atom in needed:
            _ask(other.atoms[atom].kind == "unknown", "only steps of plain unknowns can be kept")
            to = names[atom]
            _ask(type(to) is int and 0 <= to < len(here.atoms), "an unknown there has no name")
            _ask(here.atoms[to].kind == "unknown", "an unknown there is not one here")
            if atom in other.steps:
                _ask(to in here.steps, "what changes there does not change here")
            elif atom not in other.fresh:
                _ask(to not in here.steps and to not in here.fresh, "what is fixed there changes")
        moved = [names[atom] for atom in other.steps]
        _ask(len(set(moved)) == len(moved), "two unknowns there are one here")

        def renamed(a: Polynomial) -> Polynomial:
            return _put_atoms(a, {atom: _atom(names[atom]) for atom in _atoms_in(a)})

        for atom, (first, after) in other.steps.items():
            start, step = here.steps[names[atom]]
            same = self.same(renamed(first), start) and self.same(renamed(after), step)
            _ask(same, "the steps there are not those here")
        for atom in other.bounds:
            above = other.atoms[atom].above
            _ask(here.atoms[names[atom]].above == above, "a bound there is another one here")
            self.bounds.add(names[atom])
        needs = [*other.given, *(other.throughout if at != "start" else [])]
        _ask(isinstance(given, list) and isinstance(each, list), "what is needed is not listed")
        _ask(len(given) + len(each) == len(needs), "each claim that is needed has to be shown")
        limit = len(self.facts) if self.first_kept is None else self.first_kept
        for (kind, shown), fact in zip(needs, [*given, *each], strict=True):
            _ask(type(fact) is int and fact < limit, "what is needed rests on what is kept")
            known, there = self.fact(fact)
            good = known == kind or (known, kind) in ((">", ">="), ("==", ">="), (">", "!="))
            _ask(good and self.same(renamed(shown), there), "a claim that is needed is missing")
        kind, shown = other.always[which]
        formula = renamed(shown)
        if at != "now":
            column = 0 if at == "start" else 1
            formula = _put_atoms(
                formula, {to: pair[column] for to, pair in here.steps.items()}, keep=True
            )
        _ask(_atoms_in(formula) <= self.exist, "a formula may have no value")
        if self.first_kept is None:
            self.first_kept = len(self.facts)
        self.facts.append((kind, formula))


def _put_wave_end(
    atoms: Sequence[Atom],
    antiderivative: Polynomial,
    by: int,
    end: Polynomial,
    ends: dict[int, Polynomial] | None = None,
) -> Polynomial:
    """Evaluate a wave antiderivative at one end, rebuilding every wave at that angle.

    No endpoint value is read from the certificate. At a symbolic angle, the exact wave atom must
    already be present with the same kind and angle; this local rule never invents a new atom.
    """
    replacements = {atom: value for atom, value in (ends or {}).items() if atom != by}
    replacements[by] = end
    for atom in _atoms_in(antiderivative):
        one = atoms[atom]
        if one.kind not in ("sin", "cos"):
            continue
        angle = _put_atoms(one.of, {by: end}, keep=True)
        exact = _exact_angle_wave(atoms, one.kind, angle)
        if exact is not None:
            replacements[atom] = _number(exact)
            continue
        found = next(
            (n for n, other in enumerate(atoms) if other.kind == one.kind and other.of == angle),
            None,
        )
        _ask(found is not None, "a symbolic end of a wave integral has no genuine wave atom")
        assert found is not None
        replacements[atom] = _atom(found)
    return _put_atoms(antiderivative, replacements, keep=True)


def _put_atoms(a: Polynomial, by: dict[int, Polynomial], keep: bool = False) -> Polynomial:
    """A polynomial with other polynomials for some atoms. With `keep`, the others stay."""
    total: Polynomial = {}
    for monomial, number in a.items():
        part = _number(number)
        for atom, power in monomial:
            value = by.get(atom, _atom(atom)) if keep else by[atom]
            part = _times(part, _power(value, power))
        total = _add(total, part)
    return total


_STEPS = {
    "given",
    "moving",
    "above",
    "below",
    "between_bound",
    "exists",
    "sum",
    "absurd",
    "equal",
    "nonzero",
    "factors",
}
_STEPS |= {"square", "integral", "least", "lower", "use", "kept", "window"}
_STEPS |= {"import", "increases", "floor", "whole", "multiple"}
_STEPS |= {"exp", "exp_zero", "exp_add", "exp_log", "log_exp", "exp_mono", "log_mono"}
_STEPS |= {"exp_bound", "exp_strict", "exp_quadratic", "exp_midpoint", "log_bound", "log_enclosure"}
_STEPS |= {"box_bound", "box_equation"}

_STEPS |= {
    "pi_positive",
    "gamma_positive",
    "gamma_prime_sign",
    "complex_gamma_value",
    "complex_gamma_equation",
}

_FIXED_ATOMS = frozenset(("pi", "whole", "whole_turn", "sin", "cos", "box_root"))
_KIND_WORDS = {
    "box_root": "certified root coordinate",
    "pi": "angle pi",
    "whole": "whole number",
    "whole_turn": "whole turn",
    "sin": "sine",
    "cos": "cosine",
    "gamma_re": "real Gamma component",
    "gamma_im": "imaginary Gamma component",
    "gamma_axis_norm": "Gamma squared magnitude",
    "gamma_integral_re": "real Gamma integral component",
    "gamma_integral_im": "imaginary Gamma integral component",
}


_PUT_FOR = {"exp": "e to a power", "log": "a log"}


def _in_words(kind: str) -> str:
    """An atom's kind as a sentence says it."""
    return _KIND_WORDS[kind]


Key = tuple[object, ...]
"""What an atom or a formula is, as nested tuples, so that its size grows with the atoms in it."""


def _atom_key(atoms: Sequence[Atom], atom: int, known: dict[int, Key] | None = None) -> Key:
    """What an atom is, in a form that says whether another statement has the same one.

    `known` holds the key of each atom that was met, so that each is worked out once.
    """
    known = {} if known is None else known
    if atom in known:
        return known[atom]
    one = atoms[atom]
    if one.kind in ("unknown", "whole"):
        found: Key = (one.kind, one.name)
    elif one.jet is not None:
        jet = one.jet
        found = (
            one.kind,
            one.name,
            jet.dimension,
            jet.order,
            jet.index,
            tuple((_atom_key(atoms, axis, known), unit) for axis, unit in jet.coordinates),
            tuple(_formula_key(atoms, arg, known) for arg in one.members),
        )
    elif one.kind == "integral":
        # Two integrals of the same integrand may still differ in their ends, so all is kept.
        assert one.by is not None
        parts: list[object] = [
            _formula_key(atoms, one.of, known),
            _formula_key(atoms, one.value, known),
            _atom_key(atoms, one.by, known),
            _formula_key(atoms, one.antiderivative, known),
        ]
        for ends in (one.rates, one.at_from, one.at_to):
            parts.append(
                tuple(
                    sorted(
                        (_atom_key(atoms, n, known), _formula_key(atoms, f, known))
                        for n, f in ends.items()
                    )
                )
            )
        parts.append(() if one.against is None else _atom_key(atoms, one.against, known))
        parts += [one.wave, _formula_key(atoms, one.factor, known), repr(one.opaque)]
        found = (one.kind, *parts)
    elif one.kind == "open":
        assert one.by is not None
        parts = [_formula_key(atoms, one.of, known), _atom_key(atoms, one.by, known)]
        for ends in (one.rates, one.at_from, one.at_to):
            parts.append(
                tuple(
                    sorted(
                        (_atom_key(atoms, n, known), _formula_key(atoms, f, known))
                        for n, f in ends.items()
                    )
                )
            )
        found = (one.kind, *parts)
    elif one.box_root is not None:
        root = one.box_root
        equations = tuple(tuple(sorted(poly.items())) for poly in root.equations)
        found = (one.kind, root.bounds, equations, one.coordinate)
    elif one.kind in _COMPLEX_GAMMA:
        found = (
            one.kind,
            one.side,
            one.abel,
            tuple(_formula_key(atoms, m, known) for m in one.members),
        )
    elif one.kind == "least":
        found = (one.kind, tuple(_formula_key(atoms, m, known) for m in one.members))
    else:
        found = (one.kind, _formula_key(atoms, one.of, known))
    known[atom] = found
    return found


def _formula_key(atoms: Sequence[Atom], a: Polynomial, known: dict[int, Key] | None = None) -> Key:
    """A formula in a form that says whether another statement has the same one."""
    known = {} if known is None else known
    terms = []
    for monomial, number in a.items():
        powers = tuple(sorted((_atom_key(atoms, atom, known), power) for atom, power in monomial))
        terms.append((str(number), powers))
    # In the order of what the terms are. That of their atoms' numbers is another one in another
    # statement, which may have met its atoms in another order.
    return tuple(sorted(terms))


def _lone_atom(value: Polynomial) -> int | None:
    """The atom that a formula is exactly, with the number 1 and the power 1, or None."""
    if len(value) != 1:
        return None
    [(monomial, number)] = value.items()
    if number != 1 or len(monomial) != 1 or monomial[0][1] != 1:
        return None
    return monomial[0][0]


def _same_atom(run: Run, other: Statement, there: int, value: Polynomial) -> bool:
    """Whether a formula here is exactly the atom that another statement has there."""
    here = _lone_atom(value)
    return (
        here is not None
        and run.atoms[here].kind == other.atoms[there].kind
        and _atom_key(run.atoms, here) == _atom_key(other.atoms, there)
    )


def _written_with(one: Atom) -> set[int]:
    """Every atom that an atom is written with, in any of its fields, whatever its kind.

    Each kind keeps what it is made of in its own fields: a root in `of`, a least in `members`, an
    integral in its value, its antiderivative, its ends and more. This reads them all, so that a
    walk that has to see everything misses nothing, and a kind added later is read too.
    """
    found: set[int] = set()
    for formula in (one.of, one.value, one.antiderivative, one.factor, *one.members):
        found |= _atoms_in(formula)
    for ends in (one.rates, one.at_from, one.at_to):
        found |= set(ends) | {atom for f in ends.values() for atom in _atoms_in(f)}
    return found | {atom for atom in (one.by, one.against) if atom is not None}


def _wave_angle_atoms(atoms: Sequence[Atom]) -> set[int]:
    """Every atom that a wave's angle is made of, all the way down, through every kind of atom.

    That is inside a root, below a line, in the members of a least, and in all that an integral
    is written with, not only in its value. More is held than may be needed, which only refuses
    more.
    """
    found: set[int] = set()
    waiting = [atom for one in atoms if one.kind in ("sin", "cos") for atom in _atoms_in(one.of)]
    while waiting:
        atom = waiting.pop()
        if atom not in found:
            found.add(atom)
            waiting += _written_with(atoms[atom])
    return found


def _total_integral(atom: Atom) -> bool:
    """Whether the endpoint value needs no hypotheses about the integration domain."""
    return not atom.between and not atom.opaque and atom.against is None


class Placed:
    """Another statement, with formulas in for its unknowns.

    `into` has one entry for each atom there. For an unknown it is any formula that has a value. For
    a root, it is `[formula, fact]`, where the square of the formula is what that is the root of,
    and the fact says that it is not below zero. For one over something, it is a formula
    that gives 1 times that. It is null for what is not needed.

    For e to a power, or a log, the entry is exactly one atom here, with the number 1 and the
    power 1, of the same kind, and its power, or what it is the log of, is the one there with the
    formulas put in. So e to a power stands for e to the power that is put in, and a log for the
    log of what is put in, and for nothing else: not for 2 times it, nor its square, nor a plain
    unknown, nor the other kind. The entry is read with `Run.read`, so it has a value here: a log
    has one by `exists`, by being taken for true with a value, or by being in the rates of a
    motion. A total integral stands for its checked value after substitution. A domain-dependent
    integral, an open integral, a least, and a floor are refused.

    A sine, a cosine, pi, a whole number, and a whole turn are not free: each may stand only for
    the same one, and never for a formula that merely has the same kind. Nor may an angle that a
    wave is made of be replaced, as the wave would then no longer be the one that was shown. That
    holds for each atom in the angle, all the way down, such as the members of a least in it.

    A complex Gamma atom or integral is also only itself, and at the same arguments: each of its
    arguments, with the formulas put in, is the argument of the atom that stands for it.
    """

    def __init__(self, run: Run, other: Statement, into: Json, *, law: bool = False) -> None:
        """Check that each formula may stand for its atom."""
        self.run, self.other = run, other
        _ask(len(into) == len(other.atoms), "each atom needs an entry")
        self.by: list[Polynomial | None] = []
        # A whole number that a whole turn counts may stand only for itself, as the turn is fixed.
        turn_counts = {
            n for one in other.atoms if one.kind == "whole_turn" for n in _atoms_in(one.of)
        }
        for there, (atom, entry) in enumerate(zip(other.atoms, into, strict=True)):
            if entry is None:
                self.by.append(None)
                continue
            _ask(
                atom.kind not in ("open", "least")
                and (atom.kind != "integral" or _total_integral(atom)),
                "an integral or a least is not put in for another value yet",
            )
            _ask(atom.kind != "floor", "a floor is not put in for another value yet")
            if law and atom.kind in (*_COMPLEX_GAMMA, "sin", "cos"):
                value = run.read(entry)
                if atom.kind in _COMPLEX_GAMMA:
                    self._ask_complex_gamma_arguments(atom, value)
                else:
                    angle = self.put(atom.of)
                    lone = _lone_atom(value)
                    direct = (
                        lone is not None
                        and run.atoms[lone].kind == atom.kind
                        and run.same(run.atoms[lone].of, angle)
                    )
                    _ask(
                        direct
                        or run.same(value, _wave_by_laws(run.atoms, atom.kind, angle, budget=10)),
                        "it is a wave at another angle",
                    )
            elif atom.kind in (*_FIXED_ATOMS, *_COMPLEX_GAMMA) and not (
                atom.kind == "whole" and there not in turn_counts
            ):
                value = run.read(entry)
                _ask(
                    _same_atom(run, other, there, value),
                    f"a {_in_words(atom.kind)} may stand only for itself",
                )
                if atom.kind in _COMPLEX_GAMMA:
                    self._ask_complex_gamma_arguments(atom, value)
            elif atom.kind == "whole":
                value = run.read(entry)
                _ask(_whole_valued(run.atoms, value), "a whole number is only for a whole number")
            elif atom.kind == "integral":
                value = run.read(entry)
                _ask(
                    run.same(value, self.put(atom.value)),
                    "an integral must stand for its checked endpoint value",
                )
            elif atom.kind in ("exp", "log"):
                # It stands for e to a power, or a log, of what it is of here, and for nothing
                # else: not 2 times it, nor its square, nor a plain unknown, nor the other kind.
                value = run.read(entry)
                lone = _lone_atom(value)
                argument = self.put(atom.of)
                if law and (
                    (atom.kind == "exp" and not argument and value == _number(1))
                    or (atom.kind == "log" and argument == _number(1) and not value)
                ):
                    self.by.append(value)
                    continue
                _ask(
                    lone is not None and run.atoms[lone].kind == atom.kind,
                    f"{_PUT_FOR[atom.kind]} may stand only for {_PUT_FOR[atom.kind]}, by itself",
                )
                assert lone is not None
                _ask(
                    run.same(run.atoms[lone].of, argument),
                    "it is e to another power" if atom.kind == "exp" else "it is another log",
                )
            elif atom.kind in _ANALYTIC:
                value = run.read(entry)
                argument = self.put(atom.of)
                lone = _lone_atom(value)
                folded = (atom.kind in ("atan", "erf_integral") and not argument and not value) or (
                    atom.kind == "gamma"
                    and argument in (_number(1), _number(2))
                    and value == _number(1)
                )
                _ask(
                    folded
                    or (
                        lone is not None
                        and run.atoms[lone].kind == atom.kind
                        and run.same(run.atoms[lone].of, argument)
                    ),
                    "it is another function value",
                )
            elif atom.kind == "root":
                value, why = run.read(entry[0]), run.fact(entry[1])
                _ask(why[0] in (">", ">=") and run.same(why[1], value), "a root may be below zero")
                _ask(run.same(_times(value, value), self.put(atom.of)), "it is another root")
            else:
                value = run.read(entry)
                if atom.kind == "inverse":
                    one = _times(value, self.put(atom.of))
                    _ask(run.same(one, _number(1)), "it is one over something else")
            self.by.append(value)
        for angle_atom in () if law else _wave_angle_atoms(other.atoms):
            angle_value = self.by[angle_atom]
            if angle_value is not None:
                _ask(
                    _same_atom(run, other, angle_atom, angle_value),
                    "an angle of a wave may stand only for itself",
                )

    def _ask_complex_gamma_arguments(self, atom: Atom, value: Polynomial) -> None:
        """A complex Gamma atom stands for the one at its arguments with the formulas put in.

        The key of an atom names the unknowns in its arguments, but not what those unknowns are
        put for, so it cannot say this. Without it, a claim about Gamma at `y` would stand for a
        claim about Gamma at `y` where `y` is 1.
        """
        lone = _lone_atom(value)
        _ask(lone is not None, "it is another complex Gamma atom")
        assert lone is not None
        here = self.run.atoms[lone]
        _ask(
            here.kind == atom.kind and here.side == atom.side and here.abel == atom.abel,
            "it is another complex Gamma atom",
        )
        _ask(
            len(here.members) == len(atom.members)
            and all(
                self.run.same(mine, self.put(there))
                for mine, there in zip(here.members, atom.members, strict=True)
            ),
            "it is a complex Gamma atom at other arguments",
        )

    def put(self, formula: Polynomial) -> Polynomial:
        """A formula from there, in terms of what is here."""
        total: Polynomial = {}
        for monomial, number in formula.items():
            part = _number(number)
            for atom, power in monomial:
                value = self.by[atom] if atom < len(self.by) else None
                _ask(value is not None, "nothing is said of an atom that is needed")
                assert value is not None
                part = _times(part, _power(value, power))
            total = _add(total, part)
        return total

    def ask_for(self, claims: Sequence[Claim], facts: Json, run: Run | None = None) -> None:
        """Each of these claims has to be a fact here."""
        _ask(len(claims) == len(facts), "each claim that is needed has to be shown")
        for (kind, shown), number in zip(claims, facts, strict=True):
            known, here = (run or self.run).fact(number)
            good = known == kind or (known, kind) in ((">", ">="), ("==", ">="), (">", "!="))
            _ask(good and self.run.same(self.put(shown), here), "a claim that is needed is missing")

    def ask_for_bounds(self, facts: Json) -> None:
        """For each unknown whose bound was used there, its formula has to be above that here."""
        shown = dict(facts)
        for atom in self.other.bounds:
            bound = self.other.atoms[atom].above
            assert bound is not None
            _ask(atom in shown, "a bound was used there, and is not shown here")
            over = _add(_atom(atom), _number(bound), -1)
            self.ask_for([(">", over)], [shown[atom]])


# --- Statements. ---


@dataclass
class Says:
    """One thing that an ending says of the motion from its start on. See `Ending`."""

    each: set[int]
    """The unknowns that may be any numbers in it: it is said for each of them."""
    goal: list[Claim]
    """True together at the start or at a later moment, unless the motion ends first."""
    always: list[Claim]
    """True from that moment on, or from the start on if there is no `goal`."""


@dataclass
class Ending:
    """One of the answers that a method may give in "tells", and what it then says.

    It says that there are numbers, one for each unknown in `some`, with which all of `says` is
    true of the motion. The same numbers do for all of it, and they are there before any number in
    `each` is chosen. They may be others for another start.
    """

    name: str
    some: set[int]
    says: list[Says]


@dataclass
class Statement:
    """What was shown: whatever the unknowns are, if what is needed is so, then so is the rest.

    See `Shown` in `prover_motion.py` for what each part means. Here it is read again by itself:

    - "numbers", "cases": if all of `given` is true, so is all of `always`.
    - "lasts", "happens", "hits", "settles", "settles_at", "joined": for each motion obeying
      `rates`, where the unknowns in `fixed` never change and `given` and `throughout` hold at each
      moment. If `start` is true at a moment, there is a later one, or the same, at which all of
      `goal` is true, or the motion ends first. From that moment on, `always` is true. Without a
      `goal`, it is the first moment.
      For "lasts", the motion may also jump at any of its `events`, at a moment at which the `when`
      of that event is true. From there it goes on from what the event makes of the state.
      For "settles" and "joined", an unknown in `limits` is not any number. It is the one at which
      its formula settles in this motion: the greatest floor of what never rises from some moment
      on, or the least ceiling of what never falls. That there is such a number rests on no claim
      that is about it, or about one that comes after it in `limits`.
      "settles_at" proves existence for all forward time and two-sided convergence to the
      checked point. Its `goal` is reached on the maximal solution and `always` holds thereafter.
    - "each_n": if there are numbers that meet `each` for each n, with `grows` as large as you like
      and the unknowns in `varies` other for each n, then all of `always` is true. `given` and
      `always` are about no unknown in `varies`. Each claim in `large` is `grows * a + b >= 0`,
      with `a` above 0 by `given`, so it is true for large `grows`.
    - "reaches": the same as "happens", for motions that start in a box and are followed there. And
      the motion does not end first: the moment of `goal` comes. `sure` says that, and "joined" and
      "comes_back" have it too where all that they wait for has it, and a "joined" also follows or
      adds up each unknown that moves in it (`_carried`).
    - "encloses": `start` says exactly where each unknown begins, and `rates` are polynomials. Then
      the motion exists and is the only one from the start, for the whole `time`. At every moment
      from 0 to `time`, all of `always` is true, and at the moment `time`, all of `goal` is. Each
      claim is `>` or `>=`.
    - "emerges": `rates` has a clock, which begins at 0, where the other rates are singular.
      There is one motion that is regular there: each other unknown is its series in the clock
      plus a power of the clock times a number in a box. It goes on until the clock is `until`,
      and at that moment all of `goal` is true. `start` is the place that the series has at the
      clock 0.
    - "handover": two statements in `links`, in order, each about a motion with rates of its own.
      Every motion that obeys the rates of the first from `start` reaches the goal of the first,
      and then obeys the rates of the second from there, as one that begins at that state, and
      reaches `goal`. It has no rates of its own. Each claim of the second's `start` and `given`
      follows from one fact at the moment of the hand-over: a claim of the first's `goal`, or one
      of its `given` or `start` that is about nothing that moves in the first. `sure` is true if
      both are. It does not say that the hand-over is the first moment at which that goal is met.
    - "repeats": `always` is true after any number of steps, if `given` is true, and `throughout`
      is true at each step.
    - "tells": there is one method, made of exact sums, products, divisions, and comparisons. Put in
      any fractions for the unknowns in `fixed` of which `given` is true. Then it stops, and gives
      one of `endings`. What that ending says is true of each motion that obeys `rates` and begins
      as `start` says, which is one state. The method is the same for all those fractions. It is
      in the file, and not in the words. `_check_tells` argues why its proof is enough.
    - "comes_back": all of it is made of plain unknowns, so `rates` are polynomials. Each unknown
      that changes is a clock or comes back. A clock changes at the rate 1 and is in no other rate;
      `start` says that it is 0, and `goal` that it is above 0. One that comes back begins at a
      formula of what is fixed, by a claim with `==` in `start`, and `goal` has that claim too.
      The rest is as for "joined": for each motion that obeys `rates` and begins as `start` says,
      there is a later moment at which all of `goal` is true, or the motion ends first. A turn is
      the time from the start to that moment. If there is such a moment, then from it on, for as
      long as the motion goes on, each unknown that comes back is what it was one turn before. And
      then nothing ends it: one motion from that start goes on for ever, and any other from there
      is a part of it.

    `bounds` has the unknowns that also have to be above their bound.
    """

    rule: str
    atoms: list[Atom]
    given: list[Claim]
    always: list[Claim]
    start: list[Claim]
    throughout: list[Claim]
    goal: list[Claim]
    rates: dict[int, Polynomial]
    fixed: set[int]
    witness: dict[int, Fraction] = field(default_factory=dict)
    """An exact assignment that meets every given claim."""
    bounds: set[int] = field(default_factory=set)
    at_once: bool = False
    """For "joined": that `goal` is true at the first moment, and not only at some later one."""
    steps: dict[int, tuple[Polynomial, Polynomial]] = field(default_factory=dict)
    """For "repeats": what each unknown starts at, and what a step makes it."""
    initial: list[Claim] = field(default_factory=list)
    """For "repeats": the claims proved at the initial state."""
    fresh: set[int] = field(default_factory=set)
    """For "repeats": the unknowns that are other numbers at each step."""
    events: list[tuple[dict[int, Polynomial], list[Claim]]] = field(default_factory=list)
    """For "lasts": what each event makes of the unknowns, and what is true just before it."""
    limits: dict[int, Polynomial] = field(default_factory=dict)
    """For "settles" and "joined": what settles at each of these unknowns."""
    each: list[Claim] = field(default_factory=list)
    """For "each_n": what is true for each n."""
    large: list[Claim] = field(default_factory=list)
    """For "each_n": what is true from some n on."""
    varies: set[int] = field(default_factory=set)
    """For "each_n": the unknowns that are other numbers for each n."""
    grows: int | None = None
    """For "each_n": the unknown among them that is as large as you like."""
    root_at: int = -1
    """For "root": the unknown that stands for the root."""
    time: Fraction | None = None
    """For "encloses": how long the motion is followed, from the start."""
    endings: list[Ending] = field(default_factory=list)
    """For "tells": the answers that the method may give."""
    open: str = ""
    """What is still to be shown, for a statement that is stated and not shown. It has no proof,
    and is not checked. What a proof reads of it rests on it: see `check`."""
    weight: Polynomial | None = None
    """For "no_closed_orbit": the formula that the two rates are weighed by."""
    sure: bool = False
    """That the moment of `goal` comes, as the motion does not end before it. "reaches" shows
    that, for the unknowns that it follows. "joined" passes it on from what it waits for, but only
    if it has no `throughout`, as a claim at every moment may stop being true first and the
    motion ends there, and only if each link that it waits for carries each unknown that moves in
    the join (`_carried`): one that no link follows may have no value before the goal, as `w` in
    `w' = w^2` has none at `y = 1` beside a clock that gets to 5. "comes_back" takes `sure` from
    the statement that it builds on, and has no `throughout` that ends it. What is given is about
    nothing that moves, in each of the three. Without `sure`, they say only that the motion gets
    there, or ends first."""
    section: tuple[int, Fraction, Fraction, Fraction] | None = None
    """Axis, level and interval of a checked existential periodic return."""
    point_witness: dict[int, Fraction] = field(default_factory=dict)
    """An exact assignment used by a point witness for `there_is` or `refutes`."""
    witness_terms: dict[int, Polynomial] = field(default_factory=dict)
    """Terms substituted simultaneously for bound unknowns."""
    refuted: int | None = None
    """The earlier statement whose one claim a refutation makes false."""
    given_words: list[str] = field(default_factory=list)
    """The checked givens when a premise uses partial derivatives."""
    partial_words: list[str] = field(default_factory=list)
    """The checked residual, including any partial derivatives marked in the statement."""
    explicit_words: list[str] = field(default_factory=list)
    """The checked statement of a rule whose input is separate from scalar claims."""
    matrix_rank: tuple[list[list[Polynomial]], int] | None = None
    """The verified matrix and rank for a scalar statement with matrix products."""
    indexed: tuple[int, list[int], list[tuple[str, int, Polynomial]]] | None = None
    """The position, family values and verified folds of an indexed induction."""
    emergence: Emergence | None = None
    """For "emerges": the clock, the series, and the boxes of what is left over."""
    handed: list[str] = field(default_factory=list)
    """For "handover": the rates of each stage, in words, as the stage says them."""


@dataclass
class Emergence:
    """For "emerges": what is said of the one motion that is regular at a singular point.

    Each unknown z that moves, but the clock, is `series[z]` plus the clock to the power `order`
    times a number in `box`, as far as the clock goes, up to `until`. `remainders` names, for some
    of them, the unknown that stands for what is left of z over its series at the end.
    """

    clock: int
    until: Fraction
    series: dict[int, Polynomial]
    orders: dict[int, int]
    boxes: dict[int, tuple[Fraction, Fraction]]
    remainders: dict[int, int]


def _ask_unknowns(atoms: Sequence[Atom], numbers: Iterable[Json]) -> None:
    for atom in numbers:
        _ask(type(atom) is int and 0 <= atom < len(atoms), "there is no such unknown")
        _ask(atoms[atom].kind == "unknown", "only an unknown changes or is fixed by itself")


_CLAIM_FIELDS = ("given", "always", "start", "throughout", "goal")
_CLAIMS = frozenset(("rule", "atoms", "witness", "construction", *_CLAIM_FIELDS))
_MOTION = frozenset(("rates", "fixed"))
_GATED = _MOTION | {"at_once", "limits", "time", "back", "each", "large", "varies", "grows"}
_FIELDS = {
    "finite_states": {"graph", "finite_claim"},
    "gene_reaction": {"gene_reaction"},
    "linear_program": {"linear_program"},
    "finite_spectrum": {"finite_spectrum"},
    "hopf": {"hopf"},
    "network_production": {"production"},
    "numbers": {"proofs", "matrix_rank"},
    "partials": {"proofs", "matrix_rank", "residuals", "given_residuals"},
    "cases": {"on", "proofs"},
    "each_n": {"each", "large", "varies", "grows", "proofs"},
    "eventually": {*_MOTION, "counts", "proofs"},
    "lasts": {*_MOTION, "events", "values", "proofs"},
    "happens": {*_MOTION, "counts", "proofs"},
    "returns": {*_MOTION, "counts", "proofs"},
    "hits": {*_MOTION, "counts", "clocked", "proofs"},
    "settles": {*_MOTION, "limits", "margin", "bound", "falls", "proofs"},
    "settles_at": {
        *_MOTION,
        "box",
        "point",
        "formula",
        "margin",
        "lyapunov",
        "order",
        "at_limit",
        "invariant",
        "proofs",
    },
    "root": {"by", "at", "of", "low", "high", "rise", "proofs"},
    "repeats": {"first", "after", "new", "proofs", "indexed"},
    "joined": {*_MOTION, "limits", "at_once", "links", "proofs"},
    "reaches": {*_MOTION, "many", "most", "bits", "when", "gaps", "steps"},
    "periodic_orbit": {*_MOTION, "many", "most", "bits", "when", "gaps", "steps", "section"},
    "encloses": {*_MOTION, "time", "steps"},
    "emerges": {*_MOTION, "clock", "until", "series", "errors", "remainders"},
    "comes_back": {*_MOTION, "back"},
    "handover": {"links"},
    "tells": {*_MOTION, "endings", "method"},
    "no_closed_orbit": {*_MOTION, "weight", "proofs"},
    "there_is": {"witness"},
    "there_is_by": {"terms", "proofs"},
    "refutes": {"witness", "of"},
}
"""The fields of a statement that each rule reads, beside those in `_CLAIMS` and `_GATED`."""
_EXPLICIT_WORDS = frozenset(
    (
        "finite_spectrum",
        "finite_states",
        "gene_reaction",
        "linear_program",
        "hopf",
        "network_production",
    )
)
"""The rules that write their own words from data that the file gives, such as a network or a
genetic code. Their words name every premise that the rule replays: what the rule reads, beside
the witnesses that only show how a claim holds. Two such statements in the same words rest on
the same data, and a file cannot hold two that seem to contradict each other."""
_OPEN = {"numbers": frozenset({"proofs", "matrix_rank"}), "tells": frozenset({"method"})}
"""The rules whose statements can be open (`stated`), with the fields of their proofs, which an
open one is without."""
_PARTS = {
    "lasts": ("events", {"steps", "when", "proofs", "witness"}),
    "joined": (
        "links",
        {
            "statement",
            "fits",
            "into",
            "changes",
            "given",
            "throughout",
            "bounds",
            "start",
            "begins",
            "goal",
            "always",
        },
    ),
    "reaches": ("steps", {"time", "grow", "tubes", "turned"}),
    "periodic_orbit": ("steps", {"time", "grow", "tubes", "turned"}),
    "encloses": ("steps", {"time", "box", "end"}),
    "handover": ("links", {"statement", "into"}),
    "repeats": ("proofs", {"steps", "into"}),
}
"""For a rule whose statement has a list of parts, the fields that it reads of each."""


def _only(data: Json, fields: Iterable[str], why: str) -> None:
    """Refuse a field that nothing reads: a reader would take it to have been checked."""
    _ask(not isinstance(data, dict) or set(data) <= set(fields), why)


def _read_fields(data: Json) -> None:
    """Refuse each field of a statement, and of its parts, that its rule does not read."""
    _ask(isinstance(data, dict), "a statement is not written as its fields")
    rule = data.get("rule")
    _ask(type(rule) is str and rule in _FIELDS, f"there is no rule {rule!r}")
    # `_read_statement` reads those of `_GATED` for each rule, and refuses them where they do not
    # belong, with a message that says why. "repeats" has no motion, and never asks of one.
    gated = _GATED - _MOTION if rule == "repeats" else _GATED
    read = _CLAIMS | gated | _FIELDS[rule]
    if "open" in data:
        _ask(rule in _OPEN, "only a claim about numbers or a method can be left open")
        why = data["open"]
        _ask(
            type(why) is str and bool(why.strip()),
            "an open statement says what is still to be shown",
        )
        _ask(not data.keys() & _OPEN[rule], "an open statement has no proof")
        read = (read - _OPEN[rule]) | {"open"}
    _only(data, read, "a statement has a field that its rule does not read")
    if rule in _PARTS:
        word, fields = _PARTS[rule]
        what = {"links": "a link", "events": "an event"}.get(word, "a step")
        for part in data.get(word, []) if isinstance(data.get(word), list) else []:
            _only(part, fields, f"{what} has a field that is not read")
    if rule == "lasts" and isinstance(data.get("proofs"), list):
        for proof in data["proofs"]:
            _only(
                proof, ("lasts", "share", "rest", "value"), "a proof has a field that is not read"
            )
    if rule == "lasts" and isinstance(data.get("events"), list):
        for event in data["events"]:
            if isinstance(event, dict) and isinstance(event.get("proofs"), list):
                for proof in event["proofs"]:
                    _only(proof, ("steps", "into"), "a proof has a field that is not read")


def _read_given_witness(witness_data: Json) -> dict[int, Fraction]:
    """Read a list of exact assignments, without duplicate atoms."""
    _ask(isinstance(witness_data, list), "a witness is a list of exact values")
    witness: dict[int, Fraction] = {}
    for pair in witness_data:
        _ask(
            isinstance(pair, list) and len(pair) == 2 and type(pair[0]) is int,
            "a witness gives each unknown one exact value",
        )
        atom, value = pair
        _ask(atom not in witness, "a witness gives each unknown only once")
        witness[atom] = _fraction(value, "a witness value is not exact")
    return witness


def _positive_simple_unknown(atoms: Sequence[Atom], divisor: Polynomial) -> int | None:
    """Whether a divisor is one declared unknown whose bound proves it is positive."""
    if len(divisor) != 1:
        return None
    ((monomial, coefficient),) = divisor.items()
    if coefficient != 1 or len(monomial) != 1:
        return None
    atom, power = monomial[0]
    if power != 1 or not 0 <= atom < len(atoms) or atoms[atom].kind != "unknown":
        return None
    above = atoms[atom].above
    return atom if above is not None and above >= 0 else None


def _construction_zero(
    atoms: Sequence[Atom], difference: Polynomial, bounds: Container[int], *, roots: bool = False
) -> bool:
    """Compare constructions using the circle and the explicitly allowed rewrites."""
    if _has_waves(atoms, difference):
        difference = _settle_waves(atoms, difference)
    if not difference:
        return True
    return all(
        _is_opaque(atoms[n])
        or (roots and atoms[n].kind == "root")
        or (atoms[n].kind == "inverse" and _positive_simple_unknown(atoms, atoms[n].of) in bounds)
        for n in _reachable(atoms, difference)
    ) and _vanishes(atoms, difference)


def _construction_wave(
    atoms: Sequence[Atom],
    kind: str,
    argument: Polynomial,
    parts: Json,
    earlier: Callable[[Json], Polynomial],
    bounds: Container[int],
) -> Polynomial:
    """Replay the addition, opposite-angle, and exact-angle laws on the recorded parts."""
    _ask(isinstance(parts, list), "a wave construction has a list of angle parts")
    angle: Polynomial = {}
    waves = (_number(0), _number(1))
    budget = 10
    for part in parts:
        match part:
            case [index]:
                term = earlier(index)
                sine = _exact_angle_wave(atoms, "sin", term)
                cosine = _exact_angle_wave(atoms, "cos", term)
                _ask(sine is not None and cosine is not None, "a wave part needs an exact angle")
                assert sine is not None and cosine is not None
                pair = (_number(sine), _number(cosine))
            case [multiple, sine_atom, cosine_atom]:
                _ask(
                    type(multiple) is int and 0 < abs(multiple) <= budget,
                    "a wave construction expands at most ten nonexact angles",
                )
                budget -= abs(multiple)
                _ask(
                    type(sine_atom) is int
                    and type(cosine_atom) is int
                    and 0 <= sine_atom < len(atoms)
                    and 0 <= cosine_atom < len(atoms)
                    and atoms[sine_atom].kind == "sin"
                    and atoms[cosine_atom].kind == "cos"
                    and atoms[sine_atom].of == atoms[cosine_atom].of,
                    "a wave part needs the sine and cosine of one angle",
                )
                term = _add({}, atoms[sine_atom].of, multiple)
                base = (_atom(sine_atom), _atom(cosine_atom))
                pair = base
                for _ in range(abs(multiple) - 1):
                    pair = _waves_added(pair, base)
                if multiple < 0:
                    pair = (_add({}, pair[0], -1), pair[1])
            case _:
                raise Refused("a wave part needs an exact angle or two wave atoms")
        angle = _add(angle, term)
        waves = _waves_added(waves, pair)

    difference = _add(angle, argument, -1)
    pi = next((n for n, atom in enumerate(atoms) if atom.kind == "pi"), None)
    if pi is not None and difference:
        turns = {
            n: _times(_add({}, atoms[n].of, 2), _atom(pi))
            for n in _atoms_in(difference)
            if atoms[n].kind == "whole_turn"
        }
        if turns:
            difference = _put_atoms(difference, turns, keep=True)
    _ask(
        _construction_zero(atoms, difference, bounds),
        "the construction does not match the wave argument",
    )
    return waves[0 if kind == "sin" else 1]


def _read_construction(
    atoms: Sequence[Atom], records: Json, claims: dict[str, list[Claim]], *, variable_inverses: bool
) -> set[int]:
    """Rebuild recorded polynomials from exact arithmetic operations in dependency order."""
    bounds: set[int] = set()
    _ask(isinstance(records, list), "construction records must be a list")
    seen: set[tuple[str, int]] = set()

    def earlier(known: list[Polynomial], index: Json) -> Polynomial:
        _ask(
            type(index) is int and 0 <= index < len(known),
            "a construction reads an earlier operation",
        )
        return known[index]

    def matches(left: Polynomial, right: Polynomial) -> bool:
        return _construction_zero(atoms, _add(left, right, -1), bounds, roots=True)

    def entries(known: list[Polynomial], row: Json, size: int) -> list[Polynomial]:
        _ask(isinstance(row, list) and len(row) == size, "a construction row has the wrong size")
        return [earlier(known, entry) for entry in row]

    for record in records:
        _ask(isinstance(record, list) and len(record) == 3, "a construction names one claim")
        field, index, operations = record
        _ask(type(field) is str and field in claims, "a construction names a given or result")
        _ask(type(index) is int and 0 <= index < len(claims[field]), "there is no such claim")
        _ask((field, index) not in seen, "a claim has two constructions")
        seen.add((field, index))
        _ask(isinstance(operations, list) and bool(operations), "a construction has operations")
        if len(operations) == 1:
            match operations[0]:
                case ["normalized", of]:
                    _ask(
                        _polynomial(of, len(atoms)) == claims[field][index][1],
                        "the construction does not match the written polynomial",
                    )
                    continue
        known: list[Polynomial] = []
        for operation in operations:
            match operation:
                case ["number", value]:
                    result = _number(_fraction(value, "a construction number has to be exact"))
                case ["atom", atom]:
                    _ask(
                        type(atom) is int
                        and 0 <= atom < len(atoms)
                        and atoms[atom].kind in ("unknown", "whole", "pi", "whole_turn"),
                        "a construction atom is an unknown or an exact angle",
                    )
                    result = _atom(atom)
                case ["+", left, right]:
                    result = _add(earlier(known, left), earlier(known, right))
                case ["*", left, right]:
                    result = _times(earlier(known, left), earlier(known, right))
                case ["neg", part]:
                    result = _add({}, earlier(known, part), -1)
                case ["^", part, power]:
                    _ask(
                        type(power) is int and power >= 0,
                        "a construction power is nonnegative and whole",
                    )
                    result = _power(earlier(known, part), power)
                case ["inv", part]:
                    divisor = earlier(known, part)
                    _ask(set(divisor) == {()}, "a construction divisor must be a nonzero number")
                    result = _number(1 / divisor[()])
                case ["inv", part, atom]:
                    divisor = earlier(known, part)
                    _ask(
                        type(atom) is int
                        and 0 <= atom < len(atoms)
                        and atoms[atom].kind == "inverse"
                        and atoms[atom].of == divisor,
                        "the construction does not match the reciprocal argument",
                    )
                    _ask(variable_inverses, "a variable reciprocal construction is for numbers")
                    positive = _positive_simple_unknown(atoms, divisor)
                    _ask(
                        positive is not None,
                        "a variable reciprocal needs a declared positive unknown",
                    )
                    assert positive is not None
                    bounds.add(positive)
                    result = _atom(atom)
                case ["sqrt", part, None, number]:
                    root = _fraction(number, "a construction square root must be an exact number")
                    _ask(
                        root >= 0 and matches(earlier(known, part), _number(root**2)),
                        "the construction does not match the written polynomial",
                    )
                    result = _number(root)
                case ["sqrt", part, atom]:
                    argument = earlier(known, part)
                    _ask(
                        type(atom) is int
                        and 0 <= atom < len(atoms)
                        and atoms[atom].kind == "root"
                        and matches(argument, atoms[atom].of),
                        "the construction does not match the square root argument",
                    )
                    result = _atom(atom)
                case ["log", part, atom]:
                    argument = earlier(known, part)
                    if atom is None:
                        _ask(
                            matches(argument, _number(1)),
                            "a construction log without an atom is log(1)",
                        )
                        result = {}
                    else:
                        _ask(
                            type(atom) is int
                            and 0 <= atom < len(atoms)
                            and atoms[atom].kind == "log"
                            and matches(argument, atoms[atom].of),
                            "the construction does not match the logarithm argument",
                        )
                        result = _atom(atom)
                case ["exp", part, atom]:
                    argument = earlier(known, part)
                    _ask(
                        (atom is None and matches(argument, {}))
                        or (
                            type(atom) is int
                            and 0 <= atom < len(atoms)
                            and atoms[atom].kind == "exp"
                            and matches(argument, atoms[atom].of)
                        ),
                        "the construction does not match the exponential argument",
                    )
                    result = _number(Fraction(1)) if atom is None else _atom(atom)
                case ["wave", ("sin" | "cos") as kind, part, parts]:
                    result = _construction_wave(
                        atoms,
                        kind,
                        earlier(known, part),
                        parts,
                        partial(earlier, known),
                        bounds,
                    )
                case ["cross", axis, left, right]:
                    _ask(type(axis) is int and 0 <= axis < 3, "a cross product has three axes")
                    u, v = entries(known, left, 3), entries(known, right, 3)
                    j, k = (axis + 1) % 3, (axis + 2) % 3
                    result = _add(_times(u[j], v[k]), _times(u[k], v[j]), -1)
                case ["det", rows]:
                    _ask(
                        isinstance(rows, list) and 1 <= len(rows) <= 6,
                        "a construction determinant has one to six rows",
                    )
                    size = len(rows)
                    matrix = [entries(known, row, size) for row in rows]
                    result = _determinant_construction(matrix)
                case _:
                    raise Refused("there is no such polynomial construction operation")
            known.append(_settle_waves(atoms, result) if _has_waves(atoms, result) else result)
        _ask(
            _construction_zero(atoms, _add(known[-1], claims[field][index][1], -1), bounds),
            "the construction does not match the written polynomial",
        )
    _ask(
        len(seen) == sum(map(len, claims.values())),
        "a claim is missing its construction",
    )
    return bounds


def _determinant_construction(matrix: list[list[Polynomial]]) -> Polynomial:
    """Multiply along each permutation of the columns and add with its parity."""
    size = len(matrix)
    total: Polynomial = {}
    for columns in permutations(range(size)):
        inversions = sum(columns[i] > columns[j] for i in range(size) for j in range(i + 1, size))
        term = _number(Fraction(1))
        for row, column in zip(matrix, columns, strict=True):
            term = _times(term, row[column])
        total = _add(total, term, -1 if inversions % 2 else 1)
    return total


def _read_statement(data: Json) -> Statement:
    _read_fields(data)
    atoms = _read_atoms(data["atoms"])
    n = len(atoms)
    _ask(
        data["rule"] in ("numbers", "partials") or all(atom.jet is None for atom in atoms),
        "field applications are for pointwise comparisons",
    )
    _ask(
        data["rule"] in _NUMBERS or all(atom.kind not in ("whole", "floor") for atom in atoms),
        "whole numbers and floors are only for what is about numbers",
    )

    def claims(word: str) -> list[Claim]:
        found = [(kind, _polynomial(of, n)) for kind, of in data.get(word, [])]
        _ask(all(kind in _KINDS for kind, _ in found), "a claim is of no known kind")
        return found

    stated = {field: claims(field) for field in _CLAIM_FIELDS}
    if data["rule"] == "numbers" and any(atom.jet is not None for atom in atoms):
        _ask(
            not any(_has_derivative_jet(atoms, of) for _, of in stated["given"]),
            "a field derivative premise needs a residual",
        )
    each, large = claims("each"), claims("large")
    rates = {atom: _polynomial(of, n) for atom, of in data.get("rates", [])}
    fixed = set(data.get("fixed", []))
    _ask(
        data["rule"] in _NUMBERS or all(one.kind != "least" for one in atoms),
        "a least is only for claims about numbers, as it has no rate",
    )
    _ask_unknowns(atoms, {*rates, *fixed})
    _ask(not fixed & rates.keys(), "an unknown cannot be fixed and have a rate")
    at_once = data.get("at_once", False)
    _ask(type(at_once) is bool, "a moment is neither the first one nor a later one")
    _ask(not at_once or data["rule"] == "joined", "only what is joined can be so at once")
    limits = {atom: _polynomial(of, n) for atom, of in data.get("limits", [])}
    _ask_unknowns(atoms, limits)
    _ask(len(limits) == len(data.get("limits", [])), "one unknown stands for two limits")
    _ask(not limits or data["rule"] in ("settles", "joined"), "nothing settles by this rule")
    for atom in limits:
        _ask(atoms[atom].above is None, "a limit has a bound that was not shown")
        in_rates = _unknowns(atoms, *rates.values()) | rates.keys()
        _ask(
            atom not in in_rates and atom in fixed, "a limit is a number that the rates are without"
        )
    _ask(
        data["rule"] == "comes_back" or "back" not in data,
        "only a motion that goes round builds on one that is back",
    )
    _ask(data["rule"] == "lasts" or "values" not in data, "only what lasts has `values`")
    time = None
    if data["rule"] == "encloses":
        time = _fraction(data.get("time"), "the time is not an exact number")
        _ask(time > 0, "the time is not above zero")
    else:
        _ask("time" not in data, "only what is enclosed has a time")
    varies = data.get("varies", [])
    grows = data.get("grows")
    _ask(
        data["rule"] == "each_n" or not (each or large or varies or grows is not None),
        "only a proof for each n has what is true for each n",
    )
    if data["rule"] == "each_n":
        _ask(all(type(a) is int for a in varies), "a number that changes with n is no atom")
        _ask(type(grows) is int, "it is not said which number grows")
        _ask_unknowns(atoms, {*varies, grows})
        _ask(grows in varies, "the number that grows changes with n")
    point_rule = data["rule"] in ("there_is", "refutes")
    serialized_witness = data.get("witness", [])
    statement = Statement(
        data["rule"],
        atoms,
        given=stated["given"],
        always=stated["always"],
        start=stated["start"],
        throughout=stated["throughout"],
        goal=stated["goal"],
        rates=rates,
        fixed=fixed,
        witness={} if point_rule else _read_given_witness(serialized_witness),
        at_once=at_once,
        limits=limits,
        each=each,
        large=large,
        varies=set(varies),
        grows=grows if data["rule"] == "each_n" else None,
        time=time,
        root_at=data["at"] if data["rule"] == "root" and type(data.get("at")) is int else -1,
        endings=_read_endings(data["endings"], atoms) if data["rule"] == "tells" else [],
        open=" ".join(data["open"].split()) if "open" in data else "",
        weight=_polynomial(data["weight"], n) if data["rule"] == "no_closed_orbit" else None,
        point_witness=_read_point_witness(serialized_witness) if point_rule else {},
        refuted=data.get("of") if data["rule"] == "refutes" else None,
    )
    if statement.rule == "tells":
        _ask_what_it_tells(statement)
    if statement.rule == "emerges":
        statement.emergence = _read_emergence(data, atoms)
    if statement.rule == "there_is_by":
        statement.witness_terms = _read_witness_terms(data["terms"], atoms)
    if statement.rule in ("there_is", "refutes"):
        _ask(
            not statement.start and not statement.throughout and not statement.goal,
            "a point witness is only about numbers",
        )
    if statement.rule == "refutes":
        _ask(type(statement.refuted) is int, "a refutation names its statement")
    return statement


def _read_witness_terms(data: Json, atoms: Sequence[Atom]) -> dict[int, Polynomial]:
    _ask(isinstance(data, list) and bool(data), "a witness binds at least one unknown")
    terms: dict[int, Polynomial] = {}
    for pair in data:
        _ask(isinstance(pair, list) and len(pair) == 2, "a witness gives an atom and a term")
        atom, term = pair
        _ask(type(atom) is int and 0 <= atom < len(atoms), "a witness names no such unknown")
        _ask(atom not in terms, "a witness binds an unknown twice")
        terms[atom] = _polynomial(term, len(atoms))
    return terms


def _read_point_witness(data: Json) -> dict[int, Fraction]:
    """Read exact values for a point witness."""
    _ask(isinstance(data, list), "a witness is a list of exact values")
    found: dict[int, Fraction] = {}
    for pair in data:
        _ask(isinstance(pair, list) and len(pair) == 2, "a witness gives an atom and a value")
        atom, value = pair
        _ask(type(atom) is int and atom >= 0, "a witness names no such unknown")
        _ask(atom not in found, "a witness gives each unknown only once")
        found[atom] = _fraction(value, "a witness value is not exact")
    return found


_ENDING = re.compile(r"[A-Za-z][A-Za-z0-9]*( [A-Za-z0-9]+)*", re.ASCII)
"""The name of an ending: plain words. It is printed, so it has no sign, quote, or line break."""


def _read_endings(data: Json, atoms: Sequence[Atom]) -> list[Ending]:
    """What a method may answer, each with a name of its own."""

    def claims(found: Json) -> list[Claim]:
        read = [(kind, _polynomial(of, len(atoms))) for kind, of in found]
        _ask(all(kind in _KINDS for kind, _ in read), "a claim is of no known kind")
        return read

    def names(found: Json) -> set[int]:
        _ask(isinstance(found, list), "the numbers that an ending speaks of are not a list")
        _ask_unknowns(atoms, found)
        _ask(len(set(found)) == len(found), "an ending names a number twice")
        return set(found)

    _ask(isinstance(data, list) and bool(data), "there is no ending to tell")
    endings = []
    for one in data:
        _only(one, ("name", "some", "says"), "an ending has a field that is not read")
        name = one["name"]
        _ask(
            type(name) is str and len(name) <= 80 and _ENDING.fullmatch(name) is not None,
            "the name of an ending is plain words",
        )
        says = []
        for part in one["says"]:
            _only(part, ("each", "goal", "always"), "an ending has a field that is not read")
            says.append(Says(names(part["each"]), claims(part["goal"]), claims(part["always"])))
        endings.append(Ending(name, names(one["some"]), says))
    _ask(len({one.name.lower() for one in endings}) == len(endings), "two endings have one name")
    return endings


def _ask_what_it_tells(s: Statement) -> None:
    """The words of "tells" have to mean something, whatever its method is.

    - Each unknown has one part: it moves, it is an exact number of the start, or it is a number
      that an ending speaks of. No other is in any formula.
    - What is given is about the exact numbers alone, so that it says for which starts the method
      has to work, and nothing of what then happens.
    - `start` has one claim `x == f` for each `x` that moves, with `f` made of the exact numbers.
      So the exact numbers say which state it is, and a method that has them has all of it.
    - Each ending says something, and each number that it speaks of is in what it says.
    """
    moving, exact = s.rates.keys(), s.fixed
    _ask(bool(moving), "nothing moves")
    _ask(not (s.always or s.goal or s.throughout), "what a method tells is in its endings")
    _ask(_unknowns(s.atoms, *s.rates.values()) <= exact | moving, "a rate is not all of the start")
    given = _unknowns(s.atoms, *(of for _, of in s.given))
    _ask(given <= exact, "what is given is not about the exact numbers of the start alone")
    begins: set[int] = set()
    for kind, of in s.start:
        here = _atoms_in(of) & moving
        _ask(kind == "==" and len(here) == 1, "the start does not say where each unknown begins")
        [atom] = here
        alone = ((atom, 1),)
        rest = {monomial: number for monomial, number in of.items() if monomial != alone}
        _ask(
            alone in of and _unknowns(s.atoms, rest) <= exact,
            "the start does not say where each unknown begins",
        )
        _ask(atom not in begins, "an unknown begins twice")
        begins.add(atom)
    _ask(begins == set(moving), "an unknown that moves has no start")
    some = {atom for ending in s.endings for atom in ending.some}
    each = {atom for ending in s.endings for part in ending.says for atom in part.each}
    _ask(not (some | each) & (exact | moving), "an ending chooses a number that is not free")
    _ask(not some & each, "one unknown is both some number and any number")
    _ask(all(s.atoms[n].above is None for n in some | each), "a number of an ending has a bound")
    for ending in s.endings:
        _ask(bool(ending.says), "an ending says nothing")
        spoken: set[int] = set()
        for part in ending.says:
            _ask(bool(part.goal or part.always), "an ending says nothing")
            inside = _unknowns(s.atoms, *(of for _, of in [*part.goal, *part.always]))
            _ask(inside <= exact | moving | ending.some | part.each, "an ending has a free unknown")
            _ask(part.each <= inside, "an ending chooses a number that it does not speak of")
            spoken |= inside
        _ask(ending.some <= spoken, "an ending chooses a number that it does not speak of")


def _check(statement: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Check one statement with its proofs, and note which bounds it used."""
    rules: dict[str, Callable[[Statement, Json, Sequence[Statement]], None]] = {
        "finite_states": _check_finite_statement,
        "gene_reaction": _check_gene_reaction_statement,
        "linear_program": _check_linear_statement,
        "finite_spectrum": _check_spectrum_statement,
        "hopf": _check_hopf_statement,
        "network_production": _check_production_statement,
        "numbers": _check_numbers,
        "partials": _check_partials,
        "cases": _check_cases,
        "each_n": _check_each_n,
        "lasts": _check_lasts,
        "eventually": _check_eventually,
        "happens": _check_happens,
        "returns": _check_returns,
        "hits": _check_hits,
        "settles": _check_settles,
        "settles_at": _check_settles_at,
        "root": _check_root,
        "repeats": _check_repeats,
        "joined": _check_joined,
        "reaches": _check_reaches,
        "periodic_orbit": _check_periodic_orbit,
        "encloses": _check_encloses,
        "emerges": _check_emerges,
        "comes_back": _check_comes_back,
        "handover": _check_handover,
        "tells": _check_tells,
        "no_closed_orbit": _check_no_closed_orbit,
        "there_is": _check_point,
        "there_is_by": _check_witness_terms,
        "refutes": _check_point,
    }
    _ask(statement.rule in rules, f"there is no rule {statement.rule!r}")
    if statement.rule not in ("there_is", "refutes") and (statement.given or statement.witness):
        _check_witness(statement.atoms, statement.given, statement.witness)
    rules[statement.rule](statement, data, before)
    _ask(
        bool(statement.explicit_words) == (statement.rule in _EXPLICIT_WORDS),
        "only the rules that name every premise write their own words, and each of them does",
    )
    # The least that a statement says: a claim, or, for "encloses", that the motion goes on, or, for
    # a rule that writes its own words, those words.
    _ask(
        bool(statement.always or statement.goal or statement.endings)
        or statement.rule == "encloses"
        or bool(statement.explicit_words)
        or statement.section is not None,
        "it says nothing",
    )


def _in_declared_bounds(atom: Atom, value: Fraction) -> bool:
    return (
        (atom.above is None or atom.above < value)
        and (atom.below is None or value < atom.below)
        and (atom.range is None or atom.range[0] <= value <= atom.range[1])
    )


def _check_witness(
    atoms: Sequence[Atom],
    claims: Sequence[Claim],
    witness: dict[int, Fraction],
    moving: Container[int] = (),
) -> None:
    """Check an exact rational assignment against every given claim."""
    reachable = _reachable(atoms, *(of for _, of in claims))
    _ask(
        set(witness)
        == {atom for atom in reachable if atoms[atom].kind in ("unknown", "whole", "jet")},
        "the witness gives a value for every unknown in the givens, and no others",
    )
    for atom, value in witness.items():
        name = atoms[atom]
        _ask(
            atom in moving or name.above is None or value > name.above,
            "the witness is at or below the declared bound",
        )
        _ask(
            atom in moving or _in_declared_bounds(name, value),
            "the witness is outside a declared bound",
        )
        _ask(name.kind != "whole" or value.denominator == 1, "the witness must give a whole number")
    values = {atom: (value, value) for atom, value in witness.items()}

    def evaluate(formula: Polynomial) -> Interval:
        return _interval_of(formula, values, most_power=None)

    jets: dict[tuple[str, tuple[Fraction, ...], tuple[int, ...]], Fraction] = {}
    for atom in sorted(reachable):
        one = atoms[atom]
        if one.jet is not None:
            point = tuple(evaluate(argument) for argument in one.members)
            _ask(all(low == high for low, high in point), "a witness needs an exact jet point")
            key = (one.name, tuple(low for low, _ in point), one.jet.index)
            value = witness[atom]
            _ask(jets.setdefault(key, value) == value, "a witness disagrees at the same jet point")
        if atom in values:
            continue
        if one.kind == "integral" and _total_integral(one):
            values[atom] = evaluate(one.value)
            continue
        if one.kind == "pi":
            values[atom] = _witness_pi()
            continue
        if one.kind == "whole_turn":
            # A unit circle lies between the inscribed hexagon and circumscribed square.
            # Their perimeters give 6 < 2 pi < 8.
            values[atom] = _times_interval((Fraction(6), Fraction(8)), evaluate(one.of))
            continue
        if one.kind == "least":
            members = [evaluate(member) for member in one.members]
            values[atom] = (min(low for low, _ in members), min(high for _, high in members))
            continue
        _ask(
            one.kind in ("inverse", "root", "floor", "sin", "cos", "exp", "log"),
            "the checker cannot evaluate an atom in this witness exactly",
        )
        low, high = evaluate(one.of)
        if one.kind == "inverse":
            _ask(high < 0 or low > 0, "an inverse may divide by zero in a witness")
            values[atom] = (1 / high, 1 / low)
        elif one.kind == "root":
            _ask(low >= 0, "a root may be below zero in a witness")
            values[atom] = (_witness_root(low)[0], _witness_root(high)[1])
        elif one.kind == "floor":
            values[atom] = (Fraction(low.__floor__()), Fraction(high.__floor__()))
        elif one.kind == "log":
            _ask(low > 0, "a log argument may be nonpositive in a witness")
            values[atom] = (_rational_log_bounds(low)[0], _rational_log_bounds(high)[1])
        elif one.kind in ("sin", "cos"):
            exact = _exact_wave(atoms, atom)
            values[atom] = (
                (exact, exact) if exact is not None else _witness_wave(one.kind, low, high)
            )
        elif low == high == 0:
            values[atom] = (Fraction(1), Fraction(1))
        else:
            # exp is increasing, so its ends enclose it; `_exp_point` rounds each outward.
            grid = 2**96
            values[atom] = (_exp_point(low, grid)[0], _exp_point(high, grid)[1])

    for kind, formula in claims:
        low, high = evaluate(formula)
        holds = {">": low > 0, ">=": low >= 0, "==": low == high == 0, "!=": low > 0 or high < 0}
        _ask(holds[kind], "the witness does not meet every given")


def _witness_pi() -> Interval:
    """Enclose pi via Machin's identity and alternating arctangent tails."""

    def inverse_atan(n: int) -> Fraction:
        return sum(
            (Fraction((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(24)), Fraction(0)
        )

    middle = 16 * inverse_atan(5) - 4 * inverse_atan(239)
    # Both partial sums end with a negative term, so the tails are positive
    # and bounded by the first omitted term.
    return middle - Fraction(4, 49 * 239**49), middle + Fraction(16, 49 * 5**49)


def _witness_wave(kind: str, low: Fraction, high: Fraction) -> Interval:
    """Enclose an interval of a wave using periodicity, Taylor's theorem and |f'| <= 1."""
    if low == high == 0:
        exact = Fraction(kind == "cos")
        return exact, exact
    middle = (low + high) / 2
    radius = (high - low) / 2
    if abs(middle) > 4:
        pi_low, pi_high = _witness_pi()
        turns = round(middle / (pi_low + pi_high))
        middle -= turns * (pi_low + pi_high)
        radius += abs(turns) * (pi_high - pi_low)
    if radius >= 2:
        return Fraction(-1), Fraction(1)
    scale = 2**96
    at = Fraction(round(middle * scale), scale)
    radius += abs(at - middle)
    exponent = int(kind == "sin")
    term = at**exponent
    value = term
    for power in range(exponent + 2, exponent + 32, 2):
        term *= -(at**2) / (power * (power - 1))
        value += term
    # The Taylor remainder uses the next order, whose derivative is bounded by 1.
    order = exponent + 31
    radius += abs(at) ** order / factorial(order)
    return max(Fraction(-1), value - radius), min(Fraction(1), value + radius)


def _witness_root(value: Fraction) -> Interval:
    """Enclose a nonnegative rational's square root with integer arithmetic."""
    exact = _exact_square_root({(): value})
    if exact is not None:
        return exact, exact
    # Scale small inputs too, so a positive root always has a positive lower endpoint.
    size = max(0, value.denominator.bit_length() - value.numerator.bit_length())
    scale = 1 << (96 + (size + 1) // 2)
    low = isqrt(value.numerator * scale**2 // value.denominator)
    return Fraction(low, scale), Fraction(low + 1, scale)


def _check_open(s: Statement) -> None:
    """What an open statement says is checked as for one that is shown. Only its proof is not there.

    Its rule's checks that are not about a proof are made here: a claim about numbers is not about
    a motion, and it says something. `_read_statement` has checked the words of a method. A proof
    may take an unknown to be above its bound, and whoever builds on it then has to show the bound.
    So an open statement takes each bound that a proof of it could take (for a method, those of the
    exact numbers of the start), and whoever builds on it shows each.
    """
    if s.rule == "numbers":
        motion = (s.rates, s.fixed, s.start, s.throughout, s.goal)
        _ask(not any(motion), "what is said of numbers is not about a motion")
    _ask(bool(s.always or s.endings), "it says nothing")
    s.bounds = {
        n
        for n, atom in enumerate(s.atoms)
        if atom.kind == "unknown"
        and (atom.above is not None or atom.below is not None or atom.range is not None)
    }
    if s.rule == "tells":
        # A proof of a method takes only bounds of the exact numbers of the start (`_check_tells`):
        # what moves, or what an ending speaks of, is not above its bound for being declared so.
        s.bounds &= s.fixed


def _run(s: Statement, steps: Json, before: Sequence[Statement], phase: str = "") -> Run:
    moves = {atom for rate in s.rates.values() for atom in _atoms_in(rate)}
    run = Run(s.atoms, before, moves)
    run.induction, run.phase = (s if phase else None), phase
    run.go(steps)
    s.bounds |= run.bounds
    return run


def _allow(run: Run, whole: Iterable[Claim], taken: Iterable[Claim] = ()) -> None:
    """Only these may have been taken for true. Those in `taken` need not have a value by then."""
    whole, taken = list(whole), list(taken)
    _ask(all(claim in whole for claim in run.whole), "a proof assumes what it may not")
    both = [*whole, *taken]
    _ask(all(claim in both for claim in run.taken), "a proof assumes what it may not")


def _shows(run: Run, kind: str, goal: Polynomial, needed: Iterable[int] = ()) -> None:
    """The last fact is this claim, and these atoms have a value too."""
    found, shown = run.last()
    _ask(found == kind and run.same(shown, goal), "a proof shows something else")
    _ask({*_atoms_in(goal), *needed} <= run.exist, "a formula may have no value")


def _check_numbers(
    s: Statement, data: Json, before: Sequence[Statement], *, residuals: Json = None
) -> None:
    motion = (s.rates, s.fixed, s.start, s.throughout, s.goal)
    _ask(not any(motion), "what is said of numbers is not about a motion")
    _ask(len(data["proofs"]) == len(s.always), "each claim needs a proof")
    rank_goals: list[Polynomial] = []
    needed: set[int] = set()
    if "matrix_rank" in data:
        s.matrix_rank, rank_goals, needed = _matrix_rank_goals(s.atoms, data["matrix_rank"])
    _ask(not rank_goals or len(rank_goals) == len(s.always), "each matrix product needs a proof")
    traces = [None] * len(s.always) if residuals is None else residuals
    for i, ((kind, goal), steps, trace) in enumerate(
        zip(s.always, data["proofs"], traces, strict=True)
    ):
        run = _run(s, steps, before)
        _ask("moving" not in {step[0] for step in steps}, "nothing moves here")
        _allow(run, s.given)
        _shows(run, kind, goal)
        if trace is not None:
            s.partial_words.append(_read_residual(run, trace, kind, goal, s.given))
        elif residuals is not None:
            s.partial_words.append(f"{_formula_in_words(s.atoms, goal)} {kind} 0")

        if rank_goals:
            if i == 0:
                _ask(needed <= run.exist, "a matrix rank operand may have no value")
            _ask(
                kind == "==" and run.same(goal, rank_goals[i]),
                "a proof shows another matrix product",
            )


def _check_partials(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Check the numeric proofs and independently rebuild the residuals they compare."""
    rows = data.get("residuals")
    premises = data.get("given_residuals")
    _ask(
        rows is None or (isinstance(rows, list) and len(rows) == len(s.always)),
        "a partial claim needs a residual with partial derivatives or an empty entry for each goal",
    )
    _ask(
        premises is None or (isinstance(premises, list) and len(premises) == len(s.given)),
        "each given has a residual or an empty entry",
    )
    _ask(
        any(rows or ()) or any(premises or ()),
        "a partial claim needs a residual with partial derivatives",
    )
    _check_given_residuals(s, premises, before)
    _check_numbers(s, data, before, residuals=rows)


def _has_derivative_jet(atoms: Sequence[Atom], *formulas: Polynomial) -> bool:
    return any(
        jet is not None and any(jet.index)
        for jet in (atoms[n].jet for n in _reachable(atoms, *formulas))
    )


def _check_given_residuals(s: Statement, rows: Json, before: Sequence[Statement]) -> None:
    """Rebuild a derivative premise using domain facts available before that premise."""
    for i, (kind, formula) in enumerate(s.given):
        row = rows[i] if rows is not None else None
        if row is None:
            _ask(
                not _has_derivative_jet(s.atoms, formula),
                "a field derivative premise needs a residual",
            )
            if rows is not None:
                s.given_words.append(f"{_formula_in_words(s.atoms, formula)} {kind} 0")
            continue
        _only(row, ("steps", "residual"), "a derivative premise has an unread field")
        earlier = s.given[:i]
        run = _run(s, row["steps"], before)
        _allow(run, earlier)
        s.given_words.append(
            _read_residual(run, row["residual"], kind, formula, earlier, premise=True)
        )
        # The residual equals the premise only up to what `run.same` sees as zero, such as
        # sqrt(p)^2 - p or x (1/x) - 1. An atom of the premise with no value before it would be
        # given one when the premise is taken whole, and the printed residual would not say so.
        _ask(
            _atoms_in(formula) <= run.exist,
            "a derivative premise uses what may have no value before it",
        )


def _read_residual(
    run: Run,
    rows: Json,
    kind: str,
    goal: Polynomial,
    given: Sequence[Claim],
    *,
    premise: bool = False,
) -> str:
    """Replay the arithmetic of a residual, including the chain rule and its domain."""
    _ask(isinstance(rows, list) and bool(rows), "a partial residual is a list of operations")
    known: list[tuple[Polynomial, str, int, set[int]]] = []
    expansions: dict[int, tuple[int, Polynomial, str]] = {}
    names: dict[int, str] = {}
    # Track which derivative steps a row depends on, including through arithmetic.
    plain, partial, evaluated = 0, 1, 2

    def earlier(index: Json) -> tuple[Polynomial, str, int, set[int]]:
        _ask(
            type(index) is int and 0 <= index < len(known),
            "a partial residual uses an earlier operation",
        )
        value, text, stage, domain = known[index]
        if len(text) > 180:
            names[index] = text
            text = f"[operation {index + 1}]"
        return value, text, stage, domain

    def defined(domain: Json) -> set[int]:
        _ask(
            isinstance(domain, list) and all(type(n) is int and n in run.exist for n in domain),
            "a partial residual uses what may have no value",
        )
        return set(domain)

    for row in rows:
        match row:
            case ["formula", value, domain]:
                result = run.read(value)
                domain = defined(domain)
                if premise:
                    _ask(
                        not _has_derivative_jet(run.atoms, result, *(_atom(n) for n in domain)),
                        "a field derivative in a premise must come from a partial operation",
                    )
                name, stage = _formula_in_words(run.atoms, result), plain
            case [
                ("first_order" | "first_order_from") as operation,
                source,
                domain,
                by,
                point,
                value,
                entries,
                proof,
                signs,
            ]:
                text = None
                source_domain: set[int] = set()
                if operation == "first_order_from":
                    source, text, stage, source_domain = earlier(source)
                    _ask(
                        stage == partial,
                        "a first_order source row must use partial derivatives only",
                    )
                else:
                    source = _polynomial(source, len(run.atoms))
                    _ask(
                        not _has_derivative_jet(run.atoms, source),
                        "a first_order source with a field derivative must be a "
                        "first_order_from row that follows its partial derivative",
                    )
                result, name, at_zero, expression = _read_first_order(
                    run,
                    given,
                    source,
                    domain,
                    by,
                    point,
                    value,
                    entries,
                    proof,
                    signs,
                    source_domain=source_domain,
                    source_text=text,
                )
                expansions[len(known)] = (by, at_zero, expression)
                stage, domain = evaluated, set()
            case [("first_order_sum" | "first_order_product") as op, a, b]:
                left, _, _, _ = earlier(a)
                right, _, _, _ = earlier(b)
                _ask(
                    a in expansions and b in expansions, "first_order arithmetic needs coefficients"
                )
                axis, at_left, u = expansions[a]
                other_axis, at_right, v = expansions[b]
                _ask(axis == other_axis, "first_order arithmetic needs the same axis")
                if op == "first_order_sum":
                    at_zero, result, sign = _add(at_left, at_right), _add(left, right), "+"
                else:
                    at_zero = _times(at_left, at_right)
                    result = _add(_times(at_left, right), _times(left, at_right))
                    sign = "*"

                def operand(index: int, text: str) -> str:
                    if len(text) > 180:
                        # The earlier operation already names the expansion of this operand.
                        earlier(index)
                        return f"source of [operation {index + 1}]"
                    return f"({text})"

                expression = f"{operand(a, u)} {sign} {operand(b, v)}"
                expansions[len(known)] = (axis, at_zero, expression)
                name = f"first_order({expression}, {run.atoms[axis].name})"
                stage, domain = evaluated, set()
            case ["first_order_value", index]:
                earlier(index)
                _ask(index in expansions, "first_order value needs a coefficient")
                axis, result, expression = expansions[index]
                name = f"({expression}) at {run.atoms[axis].name} = 0"
                stage, domain = evaluated, set()
            case ["partial", part, by, value, domain, root_facts]:
                source, text, source_stage, source_domain = earlier(part)
                _ask_unknowns(run.atoms, [by])
                domain = defined(domain)
                _ask(source_domain <= domain, "a partial derivative must retain its source domain")
                reach = _reachable(run.atoms, source, *(_atom(n) for n in domain))
                _ask(
                    all(run.atoms[n].kind in (*_SMOOTH, "jet") for n in reach),
                    "a partial derivative needs a smooth formula in real unknowns",
                )
                roots = sorted(n for n in reach if run.atoms[n].kind == "root")
                _ask(
                    isinstance(root_facts, list) and len(roots) == len(root_facts),
                    "a partial derivative needs every root to be strictly positive",
                )
                for root, (n, proof) in zip(roots, root_facts, strict=True):
                    sign, fact = run.fact(proof)
                    _ask(
                        type(n) is int
                        and n == root
                        and sign == ">"
                        and run.same(fact, run.atoms[root].of),
                        "a partial derivative needs every root to be strictly positive",
                    )
                needed: set[int] = set()
                rates = {by: _number(1)}
                derivative = _change(run.atoms, source, rates, needed)
                for n in sorted(source_domain - _atoms_in(source)):
                    if run.atoms[n].jet is not None:
                        _change(run.atoms, _atom(n), rates, needed)
                _ask(needed <= run.exist, "the partial derivative may have no value")
                result = run.read(value)
                _ask(run.same(result, derivative), "the partial derivative does not match")
                domain |= {n for n in needed if run.atoms[n].jet is not None}
                name = f"partial({text}, {run.atoms[by].name})"
                stage = max(partial, source_stage)
            case [("+" | "*") as op, a, b]:
                left, u, first, left_domain = earlier(a)
                right, v, second, right_domain = earlier(b)
                result = _add(left, right) if op == "+" else _times(left, right)
                domain = left_domain | right_domain
                name, stage = f"({u}) {op} ({v})", max(first, second)
            case ["neg", a]:
                value, text, stage, domain = earlier(a)
                result, name = _add({}, value, -1), f"-({text})"
            case ["^", a, power]:
                value, text, stage, domain = earlier(a)
                _ask(type(power) is int and power >= 0, "a residual power must be whole")
                result, name = _power(value, power), f"({text})^{power}"
            case _:
                raise Refused("a partial residual has an unknown operation")
        known.append((result, name, stage, domain))
    result, name, stage, _ = known[-1]
    _ask(stage != plain, "a partial residual must use a partial derivative")
    _ask(run.same(result, goal), "a partial residual does not match the comparison")
    comparison = f"{name} {kind} 0"
    if names:
        definitions = ", ".join(f"operation {n + 1} = {names[n]}" for n in sorted(names))
        comparison += f", where {definitions}"
    return comparison


def _read_first_order(
    run: Run,
    given: Sequence[Claim],
    source: Polynomial,
    domain: Json,
    by: Json,
    point: Json,
    written_result: Json,
    entries: Json,
    proof: Json,
    signs: Json,
    *,
    source_domain: set[int],
    source_text: str | None,
) -> tuple[Polynomial, str, Polynomial, str]:
    """Replay the derivative and bind its axis before checking the specialized domain."""
    atoms = run.atoms
    _ask_unknowns(atoms, [by])
    _ask(point == "0", "first_order evaluates at zero")
    axis = atoms[by]
    _ask(
        (axis.above is None or axis.above < 0)
        and (axis.below is None or axis.below > 0)
        and (axis.range is None or axis.range[0] < 0 < axis.range[1]),
        "first_order needs zero in the interior of the axis bounds",
    )
    _ask(
        isinstance(domain, list) and all(type(n) is int and 0 <= n < len(atoms) for n in domain),
        "a first_order source has invalid domain atoms",
    )
    _ask(source_domain <= set(domain), "a first_order derivative must retain its source domain")
    _ask(isinstance(signs, list), "first_order root denominator signs must be a list")
    root_signs = [(_polynomial(of, len(atoms)), fact) for of, fact in signs]
    reach = _reachable(atoms, source, *(_atom(n) for n in domain), *(of for of, _ in root_signs))
    _ask(
        all(atoms[n].kind in (*_SMOOTH, "jet") for n in reach),
        "first_order needs a smooth formula in real unknowns",
    )
    needed: set[int] = set()
    rates = {by: _number(1)}
    derivative = _change(atoms, source, rates, needed)
    for n in sorted(set(domain) - _atoms_in(source)):
        if atoms[n].jet is not None:
            _change(atoms, _atom(n), rates, needed)
    reach |= _reachable(atoms, derivative, *(_atom(n) for n in needed))
    _ask(
        all(atoms[n].kind in (*_SMOOTH, "jet") for n in reach),
        "first_order needs a smooth formula in real unknowns",
    )
    compounds = sorted(n for n in reach if atoms[n].kind not in ("unknown", "pi"))

    local = Run(atoms, run.statements).go(proof)
    _allow(local, [claim for claim in given if by not in _reachable(atoms, claim[1])])
    _ask(
        isinstance(entries, list) and len(entries) == len(compounds),
        "first_order must specialize each compound and its domain",
    )
    replacements: dict[int, Polynomial] = {by: {}}

    def sign(fact: Json, expression: Polynomial, strict: bool) -> None:
        kind, shown = local.fact(fact)
        _ask(
            (kind == ">" or (not strict and kind == ">=")) and local.same(shown, expression),
            "a first_order domain must hold at zero",
        )
        _ask(by not in _reachable(atoms, shown), "a first_order domain proof depends on its axis")

    for n, entry in zip(compounds, entries, strict=True):
        atom = atoms[n]
        size = 4 if atom.kind == "root" else 3 if atom.kind == "log" else 2
        _ask(
            isinstance(entry, list)
            and len(entry) == size
            and type(entry[0]) is int
            and entry[0] == n,
            "a first_order specialization is for the wrong atom",
        )
        value = local.read(entry[1])
        _ask(by not in _reachable(atoms, value), "a first_order value still depends on its axis")
        argument = _put_atoms(atom.of, replacements, keep=True)
        if atom.jet is not None:
            lone = _lone_atom(value)
            _ask(
                lone is not None
                and atoms[lone].name == atom.name
                and atoms[lone].jet == atom.jet
                and all(
                    local.same(actual, _put_atoms(original, replacements, keep=True))
                    for actual, original in zip(atoms[lone].members, atom.members, strict=True)
                ),
                "a first_order field application does not match at zero",
            )
        elif atom.kind == "inverse":
            _ask(
                local.same(_times(value, argument), _number(1)),
                "a first_order denominator may be zero at zero",
            )
        elif atom.kind == "root":
            sign(entry[2], argument, True)
            sign(entry[3], value, False)
            _ask(local.same(_times(value, value), argument), "a first_order root does not match")
        else:
            if atom.kind == "log":
                sign(entry[2], argument, True)
            lone = _lone_atom(value)
            same_atom = (
                lone is not None
                and atoms[lone].kind == atom.kind
                and local.same(atoms[lone].of, argument)
            )
            if atom.kind in ("sin", "cos"):
                wave = {} if local.same(argument, {}) else argument
                matches = same_atom or local.same(
                    value, _wave_by_laws(atoms, atom.kind, wave, budget=10)
                )
            else:
                folded = (
                    atom.kind == "exp" and local.same(argument, {}) and value == _number(1)
                ) or (atom.kind == "log" and local.same(argument, _number(1)) and not value)
                matches = same_atom or folded
            _ask(matches, "a first_order compound does not match at zero")
        replacements[n] = value
    for of, fact in root_signs:
        sign(fact, _put_atoms(of, replacements, keep=True), True)
    result = local.read(written_result)
    _ask(by not in _reachable(atoms, result), "a first_order result still depends on its axis")
    _ask(
        local.same(result, _put_atoms(derivative, replacements, keep=True)),
        "the first_order result does not match at zero",
    )
    at_zero = _put_atoms(source, replacements, keep=True)
    _ask(_atoms_in(at_zero) <= local.exist, "the first_order source may have no value at zero")
    run.exist.update(_atoms_in(result) | _atoms_in(at_zero))
    source_text = _formula_in_words(atoms, source) if source_text is None else source_text
    text = f"first_order({source_text}, {axis.name})"
    defined = [_formula_in_words(atoms, _atom(n)) for n in sorted(set(domain))]
    positive = [_formula_in_words(atoms, of) for of, _ in root_signs]
    obligations = [
        *(f"{part} is defined" for part in defined),
        *(f"{part} > 0" for part in positive),
    ]
    if obligations:
        text += f" (at zero: {', '.join(obligations)})"
    return result, text, at_zero, source_text


def _matrix_rank_goals(
    atoms: Sequence[Atom], data: Json
) -> tuple[tuple[list[list[Polynomial]], int], list[Polynomial], set[int]]:
    """Rebuild the left-inverse and kernel identities without doing row reduction."""
    _ask(
        isinstance(data, dict)
        and set(data) == {"matrix", "pivots", "left_inverse", "null_vectors"},
        "a formula rank witness has four fields",
    )
    source = data["matrix"]
    _ask(isinstance(source, list) and bool(source), "a matrix has at least one row")
    height = len(source)
    _ask(isinstance(source[0], list) and bool(source[0]), "a matrix has at least one column")
    width = len(source[0])
    needed: set[int] = set()

    def matrix(raw: Json, rows: int, columns: int) -> list[list[Polynomial]]:
        _ask(isinstance(raw, list) and len(raw) == rows, "a rank witness has the right row count")
        result = []
        for row in raw:
            _ask(
                isinstance(row, list) and len(row) == columns,
                "a rank witness has the right column count",
            )
            formulas = [_polynomial(entry, len(atoms)) for entry in row]
            needed.update(atom for formula in formulas for atom in _atoms_in(formula))
            result.append(formulas)
        return result

    pivots = data["pivots"]
    _ask(
        isinstance(pivots, list)
        and len(pivots) <= height
        and all(type(j) is int and 0 <= j < width for j in pivots)
        and len(set(pivots)) == len(pivots),
        "the pivot columns are distinct valid indices",
    )
    rank = len(pivots)
    source = matrix(source, height, width)
    left = matrix(data["left_inverse"], rank, height)
    basis = matrix(data["null_vectors"], width - rank, width)
    free = [j for j in range(width) if j not in pivots]
    _ask(
        all(
            v[column] == _number(int(i == j))
            for i, v in enumerate(basis)
            for j, column in enumerate(free)
        ),
        "the null vectors have identity coordinates and are independent",
    )

    def dot(a: list[Polynomial], b: list[Polynomial]) -> Polynomial:
        total: Polynomial = {}
        for x, y in zip(a, b, strict=True):
            total = _add(total, _times(x, y))
        return total

    goals = [
        _add(dot(row, [values[column] for values in source]), _number(-int(i == j)))
        for i, row in enumerate(left)
        for j, column in enumerate(pivots)
    ]
    goals.extend(dot(row, v) for v in basis for row in source)
    return (source, rank), goals, needed


@dataclass(frozen=True)
class _LawFormula:
    name: str
    atoms: list[Atom]
    parameters: tuple[int, ...]
    range: list[Claim]
    claim: Claim | None


def _law_claim(data: Json, atoms: Sequence[Atom]) -> Claim:
    _ask(isinstance(data, list) and len(data) == 2 and data[0] in _KINDS, "a law needs a claim")
    return data[0], _polynomial(data[1], len(atoms))


def _law_proof(atoms: list[Atom], steps: Json, allowed: Sequence[Claim], goal: Claim) -> None:
    _ask(isinstance(steps, list), "a law proof is not written as its steps")
    run = Run(atoms, []).go(steps)
    _allow(run, allowed)
    _shows(run, *goal)


def _law_run(atoms: list[Atom], steps: Json, allowed: Sequence[Claim]) -> Run:
    _ask(isinstance(steps, list), "law placement steps must be a list")
    run = Run(atoms, []).go(steps)
    _allow(run, allowed)
    return run


def _law_applications(
    uses: Json, atoms: list[Atom], earlier: Sequence[_LawFormula], valid: Sequence[Claim]
) -> tuple[list[Claim], list[Claim], list[str]]:
    ranges: list[Claim] = []
    claims: list[Claim] = []
    words: list[str] = []
    for entry in uses:
        _ask(isinstance(entry, list) and len(entry) in (2, 4), "a law application needs bindings")
        number, binding = entry[:2]
        _ask(
            type(number) is int and 0 <= number < len(earlier), "a law may use only an earlier law"
        )
        law = earlier[number]
        _ask(
            isinstance(binding, list) and len(binding) == len(law.parameters),
            "a law application must bind every argument",
        )
        by = {
            atom: _polynomial(of, len(atoms))
            for atom, of in zip(law.parameters, binding, strict=True)
        }
        _ask(law.claim is not None, "a law without a symbolic declaration cannot be a premise")
        assert law.claim is not None
        if len(entry) == 4:
            into, steps = entry[2:]
            run = _law_run(atoms, steps, valid)
            template = Statement("numbers", law.atoms, [], [], [], [], [], {}, set())
            placed = Placed(run, template, into, law=True)
            _ask(
                all(placed.by[n] == run.read(raw) for n, raw in zip(by, binding, strict=True)),
                "a law placement changes its stated binding",
            )
            put = placed.put
        else:
            _ask(
                all(atom.kind == "unknown" for atom in law.atoms)
                and all(atoms[n].kind == "unknown" for f in by.values() for n in _atoms_in(f)),
                "an analytic law application needs a checked placement",
            )
            put = partial(_put_atoms, by=by)
        ranges.extend((kind, put(of)) for kind, of in law.range)
        kind, of = law.claim
        claims.append((kind, put(of)))
        arguments = ", ".join(_formula_in_words(atoms, value) for value in by.values())
        words.append(f"from law {law.name}({arguments})")
    return ranges, claims, words


def _law_theorem(
    entry: Json,
    atoms: list[Atom],
    valid: Sequence[Claim],
    theorems: Json,
    statements: list[Statement],
    rests: Sequence[frozenset[int]],
) -> tuple[Claim, list[str]]:
    _only(entry, ("theorem", "claim", "proof"), "a theorem premise has a field that is not read")
    index = entry["theorem"]
    _ask(type(index) is int and 0 <= index < len(theorems), "a law premise must name a theorem")
    theorem = theorems[index]
    steps = entry["proof"]
    _ask(
        isinstance(steps, list)
        and bool(steps)
        and isinstance(steps[-1], list)
        and len(steps[-1]) == 6
        and steps[-1][0] == "use",
        "a theorem premise needs a checked application",
    )
    number = steps[-1][1]
    _ask(
        type(number) is int and number in theorem["shows"],
        "a law premise must use its named theorem",
    )
    _ask(not any(rests[n] for n in theorem["shows"]), "a law premise theorem must be proved")
    cited = _Cited(statements)
    run = Run(atoms, cited).go(steps)
    _ask(cited.read == {number}, "a law theorem application may use only its named statement")
    _allow(run, valid)
    claim = _law_claim(entry["claim"], atoms)
    _shows(run, *claim)
    kind, of = claim
    return claim, [
        f"from theorem {theorem['name']}: " + "; ".join(in_words(statements[number])),
        f"as {_formula_in_words(atoms, of)} {kind} 0",
    ]


def _check_laws(
    data: Json,
    theorems: Json,
    statements: list[Statement],
    rests: Sequence[frozenset[int]],
    words: list[tuple[str, list[str]]],
) -> list[tuple[str, str]]:
    """Check each premise application, then the implication from those premises."""
    _ask(isinstance(data, list), "laws are not a list")
    earlier: list[_LawFormula] = []
    checked: list[tuple[str, str]] = []
    for one in data:
        _ask(isinstance(one, dict), "a law is not written as its fields")
        _only(
            one,
            (
                "name",
                "file",
                "standing",
                "source",
                "atoms",
                "parameters",
                "arguments",
                "caller_ranges",
                "range",
                "claim",
                "uses",
                "domains",
                "ranges",
                "proof",
            ),
            "a law has a field that is not read",
        )
        name, standing, source = one["name"], one["standing"], one["source"]
        _ask(_theorem_name(name), "a law name is not one plain name, as Python writes it")
        _ask(isinstance(one["file"], str) and isinstance(source, str), "a law source is not text")
        _ask(standing in ("core", "empirical", "derived"), "unknown law standing")
        atoms = _read_atoms(one["atoms"])
        _ask(
            all(
                atom.kind
                in (
                    "unknown",
                    "pi",
                    "sin",
                    "cos",
                    "exp",
                    "log",
                    "root",
                    "inverse",
                    *_ANALYTIC,
                    *_COMPLEX_GAMMA,
                )
                and atom.above is None
                and atom.below is None
                and atom.range is None
                for atom in atoms
            ),
            "law atoms must be unbounded unknowns or supported analytic atoms",
        )
        parameters = one["parameters"]
        _ask(
            isinstance(parameters, list)
            and all(type(n) is int for n in parameters)
            and sorted(parameters) == [n for n, atom in enumerate(atoms) if atom.kind == "unknown"],
            "law parameters must list each unknown exactly once",
        )
        valid = [_law_claim(condition, atoms) for condition in one["range"]]
        raw_claim = one["claim"]
        claim = _law_claim(raw_claim, atoms) if raw_claim is not None else None
        arguments = one.get("arguments", len(parameters))
        caller = one.get("caller_ranges", len(valid))
        _ask(
            type(arguments) is int
            and 0 <= arguments <= len(parameters)
            and type(caller) is int
            and 0 <= caller <= len(valid),
            "invalid law arity or caller range",
        )
        public = set(parameters[:arguments])
        if claim is None:
            _ask(not atoms and not valid, "a concrete declaration has no symbolic formulas")
        else:
            _ask(
                all(_unknowns(atoms, of) <= public for _, of in [claim, *valid[:caller]]),
                "a caller claim or range cannot depend on proof context",
            )
            _ask(
                all(_unknowns(atoms, of).isdisjoint(public) for _, of in valid[caller:]),
                "a proof context cannot constrain a public argument",
            )
        uses, range_proofs, proof = one["uses"], one["ranges"], one["proof"]
        _ask(
            all(isinstance(part, list) for part in (uses, range_proofs, proof)),
            "law proof fields must be lists",
        )
        if claim is not None and (
            any(atom.kind != "unknown" for atom in atoms) or "domains" in one
        ):
            domains = one.get("domains")
            _ask(
                isinstance(domains, list) and len(domains) == len(valid) + 1,
                "a law with analytic atoms needs domain proofs",
            )
            for steps, (_, of), allowed in zip(
                domains, [*valid, claim], [*(() for _ in valid), valid], strict=True
            ):
                _ask(
                    _atoms_in(of) <= _law_run(atoms, steps, allowed).exist,
                    "a law formula may have no value",
                )
        else:
            _ask("domains" not in one, "a concrete law has no domains")
        if standing == "derived":
            _ask(
                claim is not None and bool(uses) and source == "",
                "a derived law needs a claim and premises",
            )
            assert claim is not None
            ranges, premises, spoken = _law_applications(
                [entry for entry in uses if not isinstance(entry, dict)], atoms, earlier, valid
            )
            for entry in uses:
                if isinstance(entry, dict):
                    premise, describes = _law_theorem(
                        entry, atoms, valid, theorems, statements, rests
                    )
                    premises.append(premise)
                    spoken.extend(describes)
            _ask(len(range_proofs) == len(ranges), "each dependency range needs its own proof")
            for steps, needed in zip(range_proofs, ranges, strict=True):
                _law_proof(atoms, steps, valid, needed)
            _law_proof(atoms, proof, [*valid, *premises], claim)
            words.append(
                (
                    name,
                    [
                        *(f"given {_formula_in_words(atoms, of)} {kind} 0" for kind, of in valid),
                        *spoken,
                        *(
                            f"uses {_formula_in_words(atoms, _atom(n))}"
                            for n, atom in enumerate(atoms)
                            if atom.kind != "unknown"
                        ),
                        f"shows {_formula_in_words(atoms, claim[1])} {claim[0]} 0",
                    ],
                )
            )
        else:
            _ask(
                bool(source.strip())
                and not uses
                and not range_proofs
                and not proof
                and arguments == len(parameters)
                and caller == len(valid),
                "a core or empirical law needs a source and no proof",
            )
        earlier.append(_LawFormula(name, atoms, tuple(parameters), valid, claim))
        checked.append((name, standing))
    tables = chain((statement.atoms for statement in statements), (law.atoms for law in earlier))
    _ask(not _pi_twice(tables), "an unknown is named pi, and so is the angle")
    return checked


def _witness_bound_claims(atom: Atom, term: Polynomial) -> Iterable[Claim]:
    if atom.above is not None:
        yield ">", _add(term, _number(atom.above), -1)
    if atom.below is not None:
        yield ">", _add(_number(atom.below), term, -1)
    if atom.range is not None:
        low, high = atom.range
        yield ">=", _add(term, _number(low), -1)
        yield ">=", _add(_number(high), term, -1)


def _check_witness_terms(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Rebuild the substituted comparisons and check their proofs."""
    _ask(
        not any((s.start, s.throughout, s.goal, s.rates, s.fixed)),
        "a witness term is only about numbers",
    )
    _ask(len(s.always) == 1, "a witness term shows one claim")
    terms = s.witness_terms
    bound = terms.keys()
    used = {atom for _, of in [*s.given, *s.always] for atom in _atoms_in(of)}
    inputs = {atom for of in terms.values() for atom in _atoms_in(of)}
    _ask(bound <= used, "a witness binds an unknown outside the givens and claim")
    _ask(not bound & inputs, "a witness term depends on a bound unknown")
    _ask(
        all(s.atoms[n].kind in ("unknown", "whole") for n in used | inputs),
        "a witness term needs plain polynomial comparisons and terms",
    )

    def substituted(claim: Claim) -> Claim:
        kind, of = claim
        return kind, _put_atoms(of, terms, keep=True)

    assumptions, obligations = [], []
    for claim in s.given:
        if bound & set(_atoms_in(claim[1])):
            obligations.append(substituted(claim))
        else:
            assumptions.append(claim)
    for n, term in terms.items():
        atom = s.atoms[n]
        _ask(
            atom.kind != "whole"
            or (set(term) <= {()} and term.get((), Fraction(0)).denominator == 1),
            "a whole unknown needs a whole constant as its witness",
        )
        obligations.extend(_witness_bound_claims(atom, term))
    obligations.append(substituted(s.always[0]))
    _ask(len(data["proofs"]) == len(obligations), "each witness obligation needs a proof")
    for (kind, of), steps in zip(obligations, data["proofs"], strict=True):
        run = _run(s, steps, before)
        _ask(all(step[0] != "moving" for step in steps), "nothing moves here")
        _allow(run, assumptions)
        _shows(run, kind, of)


def _check_point(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Check an existential point or a refutation by exact rational evaluation."""
    if s.rule == "refutes":
        _ask(
            s.refuted is not None and 0 <= s.refuted < len(before),
            "a refutation names an earlier statement",
        )
        assert s.refuted is not None
        earlier = before.statement(s.refuted) if isinstance(before, _Cited) else before[s.refuted]
        _ask(
            earlier.rule in _UNIVERSAL_NUMBERS
            and earlier.given == s.given
            and earlier.always == s.always
            and all(
                0 <= atom < min(len(s.atoms), len(earlier.atoms))
                and s.atoms[atom] == earlier.atoms[atom]
                for atom in s.point_witness
            ),
            "a refutation names a different statement",
        )
    else:
        _ask(s.refuted is None, "only a refutation names another statement")
    _ask(
        not s.start and not s.throughout and not s.goal and not s.rates,
        "a point witness is only about numbers",
    )
    _ask(len(s.always) == 1, "a point witness says one claim")
    _ask(
        all(atom.kind in ("unknown", "whole") for atom in s.atoms),
        "a point witness uses an atom that is not rational",
    )
    used = {atom for kind, of in [*s.given, *s.always] for atom in _atoms_in(of)}
    _ask(set(s.point_witness) == used, "the witness gives each unknown a value, and no others")
    for number, case_value in s.point_witness.items():
        atom = s.atoms[number]
        _ask(_in_declared_bounds(atom, case_value), "the witness is outside a declared bound")
        _ask(
            atom.kind != "whole" or case_value.denominator == 1,
            "the witness must give a whole number",
        )

    def evaluate(of: Polynomial) -> Fraction:
        total = Fraction(0)
        for monomial, coefficient in of.items():
            term = coefficient
            for atom, power in monomial:
                term *= s.point_witness[atom] ** power
            total += term
        return total

    def holds(claim: Claim) -> bool:
        kind, of = claim
        number = evaluate(of)
        return {">": number > 0, ">=": number >= 0, "==": number == 0, "!=": number != 0}[kind]

    _ask(all(holds(claim) for claim in s.given), "the witness does not meet every given")
    actual = holds(s.always[0])
    _ask(actual is (s.rule == "there_is"), "the witness does not meet the claim")


def _other_side(claim: Claim) -> Claim:
    """What is true exactly where a claim is not, if all in it has a value."""
    kind, of = claim
    if kind in ("==", "!="):
        return ("!=" if kind == "==" else "==", of)
    return (">=" if kind == ">" else ">", _add({}, of, -1))


def _check_cases(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """One claim, shown twice: where the comparison `on` is true, and where it is not.

    Wherever what is given is true, one of the two is so, as long as the comparison has a value
    there. So a proof may take its side for true only once all in it was shown to have a value,
    from what is given. A proof that does not use its side shows the claim without it.
    """
    motion = (s.rates, s.fixed, s.start, s.throughout, s.goal)
    _ask(not any(motion), "what is said of numbers is not about a motion")
    _ask(len(s.always) == 1 and len(data["proofs"]) == 2, "one claim is shown on two sides")
    kind, of = data["on"]
    _ask(kind in _KINDS, "a claim is of no known kind")
    side = (kind, _polynomial(of, len(s.atoms)))
    for taken, steps in zip((side, _other_side(side)), data["proofs"], strict=True):
        run = _run(s, steps, before)
        _ask("moving" not in {step[0] for step in steps}, "nothing moves here")
        _allow(run, s.given, [taken])
        _shows(run, *s.always[0])


def _check_each_n(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """A claim from what is true for each n, with an n that is large enough.

    Let the unknowns outside `varies` meet `given`. Suppose that for each n there are numbers for
    those in `varies`, with `grows` at least as large as you like, that meet `each`. Each claim of
    `large` is `grows * a + b >= 0`, with `a` above 0 by `given` and `a` and `b` of unknowns that
    do not change with n. So `grows >= -b / a` is enough for it, and there are numbers with
    `grows` that large. These meet all of `given`, `each`, and `large`. Then the proofs, which
    take for true no more than that, show each claim of `always`, which is about no unknown that
    changes with n.

    Nothing here relies on how `grows` is made large: only that it is, for as large as you like.
    The same proofs give an implication at one set of values: `given`, `each`, and `large`
    together imply `always`. A "use" step can apply that implication directly.
    """
    motion = (s.rates, s.fixed, s.start, s.throughout, s.goal)
    _ask(not any(motion), "what is said of numbers is not about a motion")
    assert s.grows is not None
    changing = _unknowns(s.atoms, *(_atom(n) for n in s.varies))
    _ask(changing == s.varies, "an atom changes with n, and is not an unknown")
    _ask(
        not _unknowns(s.atoms, *(of for _, of in [*s.given, *s.always])) & s.varies,
        "what is given or shown is about a number that changes with n",
    )
    for kind, of in s.large:
        _ask(kind in (">", ">="), "`large` takes claims with > or >=")
        parts = _by_power(of, s.grows)
        _ask(set(parts) <= {0, 1}, "a claim of `large` is not of the first degree")
        slope, rest = parts.get(1, {}), parts.get(0, {})
        used = _atoms_in(slope) | _atoms_in(rest)
        _ask(
            all(s.atoms[a].kind == "unknown" for a in used) and not used & s.varies,
            "what a claim of `large` is about changes with n, apart from the one that grows",
        )
        _ask(
            (set(slope) <= {()} and slope.get((), Fraction(0)) > 0)
            or (bool(slope) and (">", slope) in s.given),
            "a number that grows needs to multiply what is given above zero",
        )
    _ask(len(data["proofs"]) == len(s.always), "each claim needs a proof")
    for (kind, goal), steps in zip(s.always, data["proofs"], strict=True):
        run = _run(s, steps, before)
        _ask("moving" not in {step[0] for step in steps}, "nothing moves here")
        _allow(run, [*s.given, *s.each, *s.large])
        _shows(run, kind, goal)


def _check_fixed(s: Statement, *followed: Polynomial) -> None:
    """In a formula whose change was worked out, what has no rate counted as fixed, so it has to be.

    So it has to be in the share of what lasts in proportion to itself, as that is added up over
    time: one that may be any number at each moment may grow without bound.

    Any other unknown without a rate was only used at one moment at a time. What is given, and each
    bound, is said of every moment. Neither may be about what moves, as a reader of `given` would
    take it to be about the start.
    """
    held = _unknowns(s.atoms, *(of for _, of in s.given)) | s.bounds
    _ask(not held & s.rates.keys(), "what is given is about something that moves")
    still = _unknowns(s.atoms, *followed) - s.rates.keys()
    _ask(still <= s.fixed, "an unknown has no rate, and is not said to be fixed")


def _check_lasts(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Two things, as in `lasts`, one more for each event, and that what is `>` keeps its value.

    1. While all of `start` that is `>` is true, each of the others does not fall.
    2. At the first moment at which one is only just true, if there is one, each that is `>` is
       still above zero. Either it follows from all of them with `>=`, or it changes in proportion
       to itself, as `_check_in_proportion` asks. Each may use those shown before it.
    3. If all of `start` is true just before an event, with all of its `when`, then all of `start`
       is true of what the event makes of the state.
    4. `values` has a proof for each claim of `start` that is `>`, in their order. It gives each
       atom of the claim a value, from `given`, `throughout`, and the claims with `>` before it,
       taken as true. One whose atoms have a value whatever is true needs no steps. And no integral
       in it whose value is not known moves, nor in a share.

    **Why 4 is needed.** Let T be the first moment at which a claim fails, or has no value. 2 shows
    them true at T. That says nothing of a moment later, unless each claim with `>` has a value
    then too, and changes without a jump: `1 + sqrt(-x^2) > 0` is true where x is 0, and has no
    value at any other x. By 4, the first claim with `>` has a value at every moment. Each atom has
    a value near T and is continuous there, as each kind is where it has one. So the claim is still
    above zero for a while after T. Then the next one has a value there, and so on. Then each with
    `>=` has a value just after T, and does not fall there, by 1. So all of them are true for a
    while after T, and there is no first moment at which one fails. No claim gives a value to itself
    or to one before it, so no two lean on each other. A claim with `>=` gives none, as it may hold
    at T only, as `-x^2 >= 0` does. The same holds from the start of each flight after an event.

    The rest of `always`, after `start`, follows at each moment from `start`, without its proofs.
    """
    lasting = s.start
    strict = [claim for claim in lasting if claim[0] == ">"]
    weak = [claim for claim in lasting if claim[0] == ">="]
    first = bool(lasting) and s.always[: len(lasting)] == lasting
    _ask(not s.goal and first, "it has to be so at first")
    _ask(len(strict) + len(weak) == len(lasting), "only > and >= can last")
    follows = s.always[len(lasting) :]
    proofs = data["proofs"]
    _ask(len(proofs) == len(s.always), "each claim needs a proof")
    always_so = [*s.given, *s.throughout]
    for n, ((_, goal), steps) in enumerate(zip(weak, proofs[: len(weak)], strict=True)):
        run = _run(s, steps, before)
        _allow(run, [*always_so, *strict, *weak[:n]])
        needed: set[int] = set()
        _shows(run, ">=", _change(s.atoms, goal, s.rates, needed), needed)
    # At the first moment at which one fails, if there is one. Those that only last until then may
    # have no value at it, so that has to be shown.
    waiting = strict[:]
    just = [(">=", goal) for _, goal in strict]
    shown: list[Claim] = []
    shares: list[Polynomial] = []
    for steps in proofs[len(weak) : len(lasting)]:
        if isinstance(steps, dict):
            claim, share = _check_in_proportion(s, steps, before, [*shown, *just, *weak])
            shares.append(share)
        else:
            run = _run(s, steps, before)
            _allow(run, always_so, [*shown, *just, *weak])
            claim = run.last()
        _ask(claim in waiting, "a proof shows something else")
        waiting.remove(claim)
        shown.append(claim)
    _ask(not waiting, "each claim needs a proof")
    _check_values(s, data, before, strict)
    for (kind, goal), steps in zip(follows, proofs[len(lasting) :], strict=True):
        run = _run(s, steps, before)
        _allow(run, [*always_so, *lasting])
        _shows(run, kind, goal)
    for event in data.get("events", []):
        _check_event(s, event, before)
    _check_fixed(s, *(goal for _, goal in lasting), *shares)


def _check_values(
    s: Statement, data: Json, before: Sequence[Statement], strict: Sequence[Claim]
) -> None:
    """Each claim with `>` has a value at every moment at which those before it are true.

    See 4 in `_check_lasts`. A file without `values` has no steps for any of them.
    """
    values = data.get("values", [[] for _ in strict])
    _ask(
        type(values) is list and len(values) == len(strict),
        "`values` has one proof for each claim with >",
    )
    always_so = [*s.given, *s.throughout]
    for n, ((_, goal), steps) in enumerate(zip(strict, values, strict=True)):
        _ask_held_still(s.atoms, s.rates, goal)
        run = _run(s, steps, before)
        _allow(run, [*always_so, *strict[:n]])
        _ask(
            all(atom in run.exist or _has_a_value(s.atoms, atom) for atom in _atoms_in(goal)),
            "`values` does not show that a claim with > has a value at every moment",
        )


def _check_in_proportion(
    s: Statement, data: Json, before: Sequence[Statement], then: Sequence[Claim]
) -> tuple[Claim, Polynomial]:
    """That `p > 0` lasts, as its change is at least g times p, with g the `share`. It gives both.

    - `rest`: while all of `start` is true, the change of p, less g times p, is not below zero.
    - `value`: g has a value where the claims of `start` are only just true. `then` is what may be
      taken for true there.

    Up to that moment, p times e to the minus the integral of g does not fall. And g has a value
    all the way and changes without a jump, so it is bounded, that integral is a number, and p is
    still above zero then. A g that has no value there, such as -1 / p, would let p reach 0, as for
    p' = -1. So would a g with an unknown in it that may be any number at each moment: p = (1 - t)^2
    has p' = -d p for d = 2 / (1 - t). So `_check_lasts` asks that each in g has a rate or is fixed.
    And so would an integral in g whose value is not known, and that moves: it may jump, and grow
    without bound. That p itself has a value at that moment, and just after it, is asked by 4 in
    `_check_lasts`, as for any claim with `>`.
    """
    _ask(type(data.get("lasts")) is list and len(data["lasts"]) == 2, "it says not what lasts")
    kind, p = data["lasts"][0], _polynomial(data["lasts"][1], len(s.atoms))
    _ask(kind == ">", "only what is above zero lasts in proportion to itself")
    share = _polynomial(data["share"], len(s.atoms))
    _ask_held_still(s.atoms, s.rates, share)
    always_so = [*s.given, *s.throughout]
    rest = _run(s, data["rest"], before)
    _allow(rest, [*always_so, *s.start])
    needed: set[int] = set()
    change = _change(s.atoms, p, s.rates, needed)
    _shows(rest, ">=", _add(change, _times(share, p), -1), needed | _atoms_in(share))
    value = _run(s, data["value"], before)
    _allow(value, always_so, then)
    _ask(_atoms_in(share) <= value.exist, "a share may have no value")
    return (kind, p), share


def _check_event(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """At the last moment of a flight, all that holds at each moment holds, and the event's `when`.

    So, if each claim of `start` is shown of what the event makes of that state, the next flight
    starts with all of them true, as the first one did.
    """
    n = len(s.atoms)
    steps = {atom: _polynomial(of, n) for atom, of in data["steps"]}
    _ask_unknowns(s.atoms, steps)
    _ask(bool(steps) and steps.keys() <= s.rates.keys(), "only what has a rate jumps at an event")
    when = [(kind, _polynomial(of, n)) for kind, of in data["when"]]
    _ask(all(kind in _KINDS for kind, _ in when), "a claim is of no known kind")
    _check_witness(
        s.atoms,
        [*s.given, *s.throughout, *s.start, *when],
        _read_given_witness(data.get("witness", [])),
        s.rates,
    )
    s.events.append((steps, when))
    proofs = data["proofs"]
    _ask(len(proofs) == len(s.start), "each claim needs a proof that the event keeps it")
    for (kind, goal), proof in zip(s.start, proofs, strict=True):
        run = _run(s, proof["steps"], before)
        _allow(run, [*s.given, *s.throughout, *s.start, *when])
        placed = Placed(run, s, proof["into"])
        for atom in _unknowns(s.atoms, goal):
            _ask(placed.by[atom] == steps.get(atom, _atom(atom)), "an event makes another state")
        needed = {atom for one in steps.values() for atom in _atoms_in(one)}
        _shows(run, kind, placed.put(goal), needed)


def _check_eventually(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Until the goal is met, the distance to it falls at a fixed rate, and it stays met."""
    _ask(
        len(s.goal) == 1 and not s.always and not s.start,
        "one goal eventually becomes true and stays true",
    )
    [(kind, goal)] = s.goal
    opposite = {"==": ("!=", goal), "!=": ("==", goal)}.get(
        kind, (_OPPOSITE.get(kind, ""), _add({}, goal, -1))
    )
    needed: set[int] = set()
    # The gap is the amount by which the goal is not yet met.
    # For f >= 0: gap = -f (positive when f < 0).
    # For f <= 0: gap = f (positive when f > 0).
    if kind == ">=" or kind == ">":
        gap = _add({}, goal, -1)  # -f
    elif kind == "<=" or kind == "<":
        gap = goal  # f
    else:
        _ask(False, f"eventually takes >=, <=, > or <, not {kind!r}")
    count, rate = (_polynomial(one, len(s.atoms)) for one in data["counts"])
    # The file names the distance it counts down, and it has to be the one the goal gives.
    _ask(not _add(count, gap, -1), "the distance to the goal is the one the goal gives")
    _ask(not _unknowns(s.atoms, rate) & s.rates.keys(), "the rate has to be fixed")
    # Falling alone is not enough (x' = -x never reaches 0): -change(gap) - rate >= 0, rate > 0.
    falls = _add(_add({}, _change(s.atoms, gap, s.rates, needed), -1), rate, -1)
    _ask(len(data["proofs"]) == 2, "two things have to be shown")
    for steps, (wanted, of), more in zip(
        data["proofs"],
        ((">", rate), (">=", falls)),
        (set(), needed),
        strict=True,
    ):
        run = _run(s, steps, before)
        _allow(run, [*s.given, *s.throughout], [opposite])
        _shows(run, wanted, of, more)
    _check_fixed(s, goal, rate)


def _check_happens(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Until the goal is met, what counts down is not below zero, and falls at a fixed rate."""
    _ask(len(s.goal) == 1 and not s.always and not s.start, "one goal comes true in the end")
    count, rate = (_polynomial(one, len(s.atoms)) for one in data["counts"])
    _ask(not _unknowns(s.atoms, rate) & s.rates.keys(), "the rate has to be fixed")
    [(kind, goal)] = s.goal
    opposite = {"==": ("!=", goal), "!=": ("==", goal)}.get(
        kind, (_OPPOSITE.get(kind, ""), _add({}, goal, -1))
    )
    needed: set[int] = set()
    falls = _add(_add({}, _change(s.atoms, count, s.rates, needed), -1), rate, -1)
    _ask(len(data["proofs"]) == 3, "three things have to be shown")
    # The second shows that the count has a value too, at every moment until the goal is met, as
    # each proof does for the formula it is about. The first is about the rate, and only about it.
    for steps, (wanted, of), more in zip(
        data["proofs"],
        ((">", rate), (">=", count), (">=", falls)),
        (set(), _atoms_in(count), needed),
        strict=True,
    ):
        run = _run(s, steps, before)
        _allow(run, [*s.given, *s.throughout], [opposite])
        _shows(run, wanted, of, more)
    _check_fixed(s, count, rate)


def _only_atom(one: Polynomial, what: str) -> int:
    """The atom of a formula that is one unknown and nothing else."""
    _ask(len(one) == 1, f"`{what}` is one unknown")
    [(monomial, number)] = one.items()
    _ask(number == 1 and len(monomial) == 1, f"`{what}` is one unknown")
    _ask(monomial[0][1] == 1, f"`{what}` is one unknown")
    return monomial[0][0]


def _integral_over_cycle(rate: Polynomial, cycle: int, upper: int) -> Polynomial:
    """Integrate a formula over `cycle`, from zero to `upper`.

    Each term `a q^n rest` gives `a/(n+1) upper^(n+1) rest`. It is worked out here, from the
    rates of the motion, and not read from anything the prover wrote down.
    """
    total: Polynomial = {}
    for monomial, number in rate.items():
        powers = dict(monomial)
        power = powers.pop(cycle, 0)
        powers[upper] = powers.get(upper, 0) + power + 1
        made = tuple(sorted((atom, each) for atom, each in powers.items() if each))
        total[made] = total.get(made, Fraction(0)) + number / (power + 1)
    return {monomial: number for monomial, number in total.items() if number}


def _check_returns(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """A formula is back where it began after a cycle, because its net change over one is zero.

    See `returns` in `prover_motions.py`. The cycle variable counts down to zero from `by` at
    rate -1, so the net change of the formula is the integral of its rate over that variable, from
    zero to `by`. Both the rate and the integral are worked out again here from the rates of the
    motion, so nothing rests on what the search found.
    """
    _ask(len(s.goal) == 2 and not s.always, "one formula comes back at the end of the cycle")
    cycle_end, (kind, goal) = s.goal
    _ask(kind == "==", "a formula that comes back is equal to what it was")
    cycle, by = (_polynomial(one, len(s.atoms)) for one in data["counts"])
    turning, length = _only_atom(cycle, "cycles"), _only_atom(by, "by")
    _ask(turning in s.rates, "the cycle variable has to change")
    _ask(s.rates[turning] == {(): Fraction(-1)}, "the cycle variable counts down at the rate -1")
    _ask(
        s.atoms[length].kind == "unknown" and length not in s.rates,
        "the cycle length is a fixed unknown",
    )
    _ask(turning != length, "the cycle variable is not its own length")
    _ask(
        s.start == [("==", _add(cycle, by, -1)), (">=", by), (kind, goal)],
        "the cycle starts at its length, with the goal equal to its starting value",
    )
    _ask(cycle_end == ("==", cycle), "the cycle ends at zero")
    needed: set[int] = set()
    rate = _change(s.atoms, goal, s.rates, needed)
    coefficients = _atoms_in(rate) - {turning}
    fixed_dependencies = _unknowns(s.atoms, *(_atom(atom) for atom in coefficients))
    _ask(turning not in fixed_dependencies, "the rate is a polynomial in the cycle variable")
    _ask(
        not any(s.rates.get(atom) for atom in fixed_dependencies),
        "the rate depends on another moving unknown",
    )
    _check_fixed(s, goal, by, rate)
    net = _integral_over_cycle(rate, turning, length)
    _ask(len(data["proofs"]) == 1, "one thing has to be shown")
    [steps] = data["proofs"]
    run = _run(s, steps, before)
    _allow(run, [*s.given, *s.throughout], [])
    _shows(run, "==", net, needed | _atoms_in(rate))


def _check_hits(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """A first hit: what starts below zero, and rises at a fixed rate, comes to zero.

    Three things are shown. While `level` is below zero, the rise is above zero, and `level`
    rises at least so fast. And `level` has a value at every moment, without taking it that it is
    below zero, so that it has no jump where it first is not. Then, if the motion goes on for
    `-level / rise` from the start, `level` is not below zero by then. The first moment at which it
    is not has `level` at zero, as it was below zero just before, and has no jump.

    With a clock, whose rate is exactly 1, and a deadline that never changes, `start` also has
    `level + rise * (deadline - clock) >= 0`. That makes `-level / rise` at most the time to the
    deadline, so `deadline - clock >= 0` is true at that moment too. The statement is made here
    from `counts` and `clocked`, and has to be the one that the file has.
    """
    n = len(s.atoms)
    _ask(
        bool(s.rates) and not s.always,
        "a first hit is about a motion, and it says nothing from then on",
    )
    level, rise = (_polynomial(one, n) for one in data["counts"])
    _ask(not _unknowns(s.atoms, rise) & s.rates.keys(), "the rate has to be fixed")
    unmet: Claim = (">", _add({}, level, -1))
    starts: list[Claim] = [unmet]
    goals: list[Claim] = [("==", level)]
    deadline: Polynomial = {}
    clocked = data["clocked"]
    if clocked is not None:
        _ask(type(clocked) is list and len(clocked) == 2, "a clock has a deadline")
        clock, deadline = (_polynomial(one, n) for one in clocked)
        ticks = _atoms_in(clock)
        _ask(len(ticks) == 1 and clock == _atom(next(iter(ticks))), "a clock is one unknown")
        (tick,) = ticks
        _ask(tick in s.rates, "a clock has a rate")
        _ask(_vanishes(s.atoms, _add(s.rates[tick], _number(1), -1)), "a clock has the rate 1")
        _ask(not _unknowns(s.atoms, deadline) & s.rates.keys(), "the deadline has to be fixed")
        left = _add(deadline, clock, -1)
        starts.append((">=", _add(level, _times(rise, left))))
        goals.append((">=", left))
    for said, shown in ((s.start, starts), (s.goal, goals)):
        _ask(
            len(said) == len(shown)
            and all(
                a[0] == b[0] and _vanishes(s.atoms, _add(a[1], b[1], -1))
                for a, b in zip(said, shown, strict=True)
            ),
            "a first hit says something else than it shows",
        )
    _ask(len(data["proofs"]) == 3, "three things have to be shown")
    needed: set[int] = set()
    rises = _add(_change(s.atoms, level, s.rates, needed), rise, -1)
    # The last proof may not take it for true that `level` is below zero: it has to hold at the hit.
    for steps, (wanted, of), taken, more in zip(
        data["proofs"],
        ((">", rise), (">=", rises), (">=", _times(level, level))),
        ([unmet], [unmet], []),
        (set(), needed, _atoms_in(level) | _atoms_in(deadline)),
        strict=True,
    ):
        run = _run(s, steps, before)
        _allow(run, [*s.given, *s.throughout], taken)
        _shows(run, wanted, of, more)
    _check_fixed(s, level, rise, deadline)


def _check_root(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """A formula that is rising has one root between two ends, if it is below zero at the first
    and not below zero at the last.

    The statement is: for every number of which `given` is true, there is a number `at`, with
    `start <= at <= end` and the formula zero at `at`, and no other number from `start` to `end`
    has the formula at zero. The statement is made here from the fields, and has to be the one that
    the file has. Five things are shown, each by a proof of its own:

    1. `start <= end`.
    2. The formula is not above zero at `start`.
    3. The formula is not below zero at `end`.
    4. `rise` is above zero.
    5. The formula less `rise` times `by` does not fall from `start` to `end`, by an `increases`
       step that this checks is of that very formula and of those ends.

    **Why that is enough.** By the step of 5, the formula has a value at each number from `start`
    to `end`, and a rate there, so it is continuous there. The rate of the formula less `rise`
    times `by` is not below zero at any point between, so the rate of the formula is at least
    `rise`. By 2 and 3 the formula goes from not above zero to not below zero, so by the
    intermediate value theorem it is zero at some `at` between. For two numbers x < y between the
    ends, the mean value theorem gives that the formula at y less that at x is at least `rise`
    times y - x, which by 4 is above zero. So there is no second root. The formula at `at` has a
    value, as `at` is between the ends.

    `at` and `by` are no number that anything else says a word of: not what is given, the ends, the
    rise, and, for `at`, not the formula. Else `at` would be any number, and the proofs say nothing
    of the number that `at` stands for. Nothing builds on a "root" statement, as the rule is not
    among those that other rules use.
    """
    n = len(s.atoms)
    _ask(not any((s.rates, s.fixed, s.start, s.throughout, s.always, s.limits)), "not for this")
    by, at = data["by"], data["at"]
    _ask_unknowns(s.atoms, [by, at])
    _ask(by != at, "the unknown that runs is not the root")
    _ask(s.atoms[by].above is None and s.atoms[at].above is None, "the root or runner has a bound")
    poly, low, high, rise = (_polynomial(data[word], n) for word in ("of", "low", "high", "rise"))
    _ask(_is_smooth(s.atoms, poly), "a root is only of a formula that has a rate")
    ends = _unknowns(s.atoms, low, high, rise)
    _ask(by not in ends and at not in ends, "an end or the rise is about the runner or the root")
    _ask(at not in _unknowns(s.atoms, poly), "the formula is about the root")
    _ask(
        not {by, at} & _unknowns(s.atoms, *(of for _, of in s.given)),
        "what is given is about the runner or the root",
    )
    place = _atom(at)
    wanted = [
        (">=", _add(place, low, -1)),
        (">=", _add(high, place, -1)),
        ("==", _at(s.atoms, poly, by, place)),
    ]
    _ask(
        len(s.goal) == 3
        and all(
            a[0] == b[0] and _vanishes(s.atoms, _add(a[1], b[1], -1))
            for a, b in zip(s.goal, wanted, strict=True)
        ),
        "a root says something else than it shows",
    )
    rising = _add(poly, _times(rise, _atom(by)), -1)
    at_low, at_high = _at(s.atoms, poly, by, low), _at(s.atoms, poly, by, high)
    gap = _add(_at(s.atoms, rising, by, high), _at(s.atoms, rising, by, low), -1)
    _ask(len(data["proofs"]) == 5, "five things have to be shown")
    for number, (steps, (kind, goal)) in enumerate(
        zip(
            data["proofs"],
            (
                (">=", _add(high, low, -1)),
                (">=", _add({}, at_low, -1)),
                (">=", at_high),
                (">", rise),
                (">=", gap),
            ),
            strict=True,
        )
    ):
        run = _run(s, steps, before)
        _allow(run, s.given)
        _shows(run, kind, goal)
        if number == 4:
            _ask(
                any(
                    done[0] == by
                    and run.same(done[1], low)
                    and run.same(done[2], high)
                    and run.same(done[3], rising)
                    for done in run.increased
                ),
                "nothing shows that the formula rises between the ends",
            )


def _check_settles(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """What never rises, and never passes a floor that is fixed, has a greatest floor L.

    1. The formula, less `bound`, is not below zero at any moment.
    2. Its change is not above zero at any moment.

    By 1 and as the real numbers have no gaps, there is an L, and L is at least `bound`. For a
    margin above zero, L and the margin together are no floor, so the formula is below that at some
    moment, and by 2 from then on. If `falls` is false, all of it is the other way round.

    The margin is any number, and L does not depend on it. So neither may be in anything that is
    taken for true, or in what they are said of.
    """
    n = len(s.atoms)
    margin, falls, bound = data["margin"], data["falls"], _polynomial(data["bound"], n)
    _ask(len(s.limits) == 1 and not s.start, "one formula settles at one number")
    [(limit, of)] = s.limits.items()
    _ask_unknowns(s.atoms, [margin])
    above = s.atoms[margin].above
    _ask(above is not None and above >= 0 and margin != limit, "a margin has to be above zero")
    _ask(type(falls) is bool, "it says not which way it goes")
    said = [of, bound, *s.rates.values(), *(one for _, one in [*s.given, *s.throughout])]
    inside = _unknowns(s.atoms, *said) | s.rates.keys()
    _ask(not {limit, margin} & inside, "a limit or a margin is not any number there")
    _ask(not _unknowns(s.atoms, bound) & s.rates.keys(), "the bound has to be fixed")
    way = 1 if falls else -1
    over = _add({}, _add(of, _atom(limit), -1), way)
    near = _add(_atom(margin), over, -1)
    beyond = _add({}, _add(_atom(limit), bound, -1), way)
    says = [(">", near), (">=", over), (">", near), (">=", beyond)]
    _ask(len(s.goal) == 1 and len(s.always) == 3, "it says something else")
    for (kind, shown), (wanted, formula) in zip([*s.goal, *s.always], says, strict=True):
        _ask(
            kind == wanted and _vanishes(s.atoms, _add(shown, formula, -1)), "it says another thing"
        )
    needed: set[int] = set()
    back = _add({}, _change(s.atoms, of, s.rates, needed), -way)
    gap = _add({}, _add(of, bound, -1), way)
    _ask(len(data["proofs"]) == 2, "two things have to be shown")
    for steps, goal, atoms in zip(
        data["proofs"], (gap, back), (_atoms_in(of) | _atoms_in(bound), needed), strict=True
    ):
        run = _run(s, steps, before)
        _allow(run, [*s.given, *s.throughout])
        _shows(run, ">=", goal, atoms)
    s.bounds.add(margin)
    _check_fixed(s, of, bound, _atom(limit), _atom(margin))


def _check_settles_at(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Every maximal forward solution stays in a compact box and tends to the named point.

    Replay `lasts` without any conditions on the evolution besides the autonomous polynomial
    rates. Its closed box bounds every moving coordinate, so local existence and uniqueness
    for smooth fields extends the solution to every finite forward time. Its omega-limit set
    is nonempty, compact and invariant. The Lyapunov polynomial decreases to a finite value
    and is constant at that value on the omega-limit set. Consequently its first derivative
    and each successive derivative vanish there. The checked zero conditions force every
    point of this set to be the named point. Compactness then gives convergence to that point.

    Each comparison of `at_limit` holds along the solution and defines a closed set, so it holds
    at the limit as well. No assertion about an exact finite time or a strict limiting inequality
    follows from this passage to the limit.
    """
    n = len(s.atoms)
    margin, order = data["margin"], data["order"]
    _ask_unknowns(s.atoms, [margin])
    atom = s.atoms[margin]
    _ask(
        atom.above == 0 and atom.below is None and atom.range is None,
        "the margin must range over every positive number",
    )
    _ask(type(order) is int and 0 <= order <= 4, "the derivative order must be from 0 through 4")
    _ask(bool(s.rates) and not s.throughout, "convergence needs an autonomous motion")
    box = {a: (_polynomial(lo, n), _polynomial(hi, n)) for a, lo, hi in data["box"]}
    point = {a: _polynomial(of, n) for a, of in data["point"]}
    _ask_unknowns(s.atoms, [*box, *point])
    _ask(
        box.keys() == point.keys() == s.rates.keys()
        and len(box) == len(data["box"])
        and len(point) == len(data["point"]),
        "the box and point must cover each moving coordinate exactly once",
    )
    formula = _polynomial(data["formula"], n)
    energy = _polynomial(data["lyapunov"], n)
    closed = [(kind, _polynomial(of, n)) for kind, of in data["at_limit"]]
    _ask(
        all(kind in (">=", "==") for kind, _ in closed), "only closed comparisons pass to the limit"
    )
    endpoints = [*point.values(), *(bound for pair in box.values() for bound in pair)]
    _ask(
        not {a for of in endpoints for a in _atoms_in(of)} & s.rates.keys(),
        "bounds and targets must be fixed",
    )
    polynomials = [
        *s.rates.values(),
        *endpoints,
        formula,
        energy,
        *(of for _, of in [*s.given, *s.start, *closed]),
    ]
    atoms = {a for of in polynomials for a in _atoms_in(of)}
    _ask_unknowns(s.atoms, atoms)
    _ask(margin not in atoms and margin not in s.rates, "the margin must be fresh")
    faces = [
        face
        for a in s.rates
        for face in ((">=", _add(_atom(a), box[a][0], -1)), (">=", _add(box[a][1], _atom(a), -1)))
    ]
    for steps in data["invariant"]:
        _only(steps, ("lasts", "share", "rest", "value"), "an invariant proof has an unread field")
    invariant = replace(s, rule="lasts", always=[*s.start, *faces, *closed], goal=[])
    _check_lasts(invariant, {"proofs": data["invariant"]}, before)
    s.bounds |= invariant.bounds

    def at_point(of: Polynomial) -> Polynomial:
        return _put_atoms(of, point, keep=True)

    rate = _change(s.atoms, energy, s.rates, set())
    decrease = (">=", _add({}, rate, -1))
    zeros = [("==", rate)]
    for _ in range(order):
        rate = _change(s.atoms, rate, s.rates, set())
        zeros.append(("==", rate))
    in_box = [*s.given, *faces]
    obligations = [
        *((("==", at_point(rate)), s.given) for rate in s.rates.values()),
        ((">=", _add(energy, at_point(energy), -1)), in_box),
        (decrease, in_box),
        *((("==", _add(_atom(a), point[a], -1)), [*in_box, *zeros]) for a in s.rates),
    ]
    _ask(len(data["proofs"]) == len(obligations), "each convergence claim needs a proof")
    for steps, ((kind, of), premises) in zip(data["proofs"], obligations, strict=True):
        run = _run(s, steps, before)
        _allow(run, premises)
        _shows(run, kind, of)
    delta = _add(formula, at_point(formula), -1)
    near = [(">", _add(_atom(margin), delta, sign)) for sign in (-1, 1)]
    _ask(
        s.goal == near and s.always == [*near, *((kind, at_point(of)) for kind, of in closed)],
        "it says something other than convergence to the named value",
    )
    s.bounds.add(margin)
    _check_fixed(s, *polynomials, _atom(margin))
    s.sure = True


def _check_no_closed_orbit(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """No path of the motion closes inside the region: Bendixson and Dulac, with Green's theorem.

    The statement has two rates, for two unknowns `x` and `y` that have no bound of their own, and
    a weight `B`. The region is `throughout`: each claim is `>` or `>=` and linear in `x` and `y`
    with only unknowns besides, so it is a half-plane and the region is convex. Nothing given is
    about `x` or `y`. Suppose that a path closed in the region. It bounds a patch, which is in the
    region as the region is convex. The field `(B p, B q)` is along the path wherever `(p, q)` is,
    so its flux out of the patch is zero. By Green's theorem that flux is the integral over the
    patch of the divergence, the slope of `B p` in `x` plus the slope of `B q` in `y`, which
    is above zero everywhere in the region, or below it everywhere, so the integral is not zero.
    That is a contradiction. It needs `B`, `p`, and `q` to be smooth, and `_is_smooth` takes only
    atoms that are, where they have a value. They are asked to have a value in the whole region.

    The divergence is worked out here from the formulas, and the one claim of `always` is it, or
    its opposite, above zero. One proof shows that claim from `given` and `throughout`, and that
    each atom of the three formulas and of the divergence has a value. `B` is not asked to be
    above zero: the path goes along `(p, q)`, so it goes along any multiple `(B p, B q)` too, and
    the flux of that is zero whatever `B` is.
    """
    _ask(not s.fixed and not s.start and not s.goal, "this is not about a moment")
    _ask(len(s.rates) == 2, "it needs the rates of two unknowns")
    x, y = sorted(s.rates)
    plane = {x, y}
    _ask(
        all(s.atoms[atom].kind == "unknown" and s.atoms[atom].above is None for atom in plane),
        "a place of the plane is an unknown with no bound of its own",
    )
    _ask(s.weight is not None, "it needs a weight")
    assert s.weight is not None
    for kind, of in s.throughout:
        _ask(kind in (">", ">="), "the region is made of half-planes")
        _ask(
            all(s.atoms[atom].kind == "unknown" for atom in _atoms_in(of)),
            "a half-plane is a formula in unknowns",
        )
        _ask(
            all(sum(p for atom, p in monomial if atom in plane) <= 1 for monomial in of),
            "the region is made of half-planes, so each claim is linear in the two places",
        )
    _ask(
        not _unknowns(s.atoms, *(of for _, of in s.given)) & plane,
        "what is given is about the places",
    )
    _ask(
        len(s.always) == 1 and s.always[0][0] == ">", "one claim says that the divergence is above"
    )
    formulas = (s.weight, *s.rates.values())
    _ask(
        all(_is_smooth(s.atoms, one) for one in formulas),
        "a weight and a rate are of unknowns, roots, one over, e, logs, and waves only",
    )
    needed = {atom for one in formulas for atom in _atoms_in(one)}
    spread: Polynomial = {}
    for place in (x, y):
        slope = _change(s.atoms, _times(s.weight, s.rates[place]), {place: _number(1)}, needed)
        spread = _add(spread, slope)
    proofs = data["proofs"]
    _ask(len(proofs) == 1, "one claim needs one proof")
    run = Run(s.atoms, before, set())
    run.go(proofs[0])
    s.bounds |= run.bounds
    _ask("moving" not in {step[0] for step in proofs[0]}, "nothing moves here")
    _allow(run, [*s.given, *s.throughout])
    goal = s.always[0][1]
    _ask(
        run.same(goal, spread) or run.same(goal, _times(_number(-1), spread)),
        "it is not the divergence",
    )
    _shows(run, ">", goal, needed)


def _check_repeats(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Each claim is so for what each unknown starts at, and is kept by one step of them all.

    A "use" step reuses the checked initial claim. It has only the premises of the initial
    proof, so it does not treat what is assumed at each step as a fact about ordinary numbers.
    """
    n = len(s.atoms)
    first = {atom: _polynomial(of, n) for atom, of in data["first"]}
    after = {atom: _polynomial(of, n) for atom, of in data["after"]}
    new = set(data["new"])
    _ask(first.keys() == after.keys() and not new & after.keys(), "each needs a start and a step")
    _ask_unknowns(s.atoms, {*new, *after})
    changing = new | after.keys()
    fixed = [*first.values(), *(of for _, of in s.given)]
    _ask(not _unknowns(s.atoms, *fixed) & changing, "what is fixed depends on what changes")
    _ask(not _unknowns(s.atoms, *(of for _, of in s.always)) & new, "a claim is about what is new")
    _ask(not s.rates and not s.start and not s.goal and bool(s.always), "it is not about a motion")
    s.steps, s.fresh = {atom: (first[atom], after[atom]) for atom in first}, new
    if "indexed" in data:
        _check_indexed(s, data["indexed"], first, after, new)
    proofs = data["proofs"]
    _ask(len(proofs) == 2 * len(s.always), "each claim needs two proofs")
    for number, proof in enumerate(proofs):
        begins = number < len(s.always)
        kind, goal = s.always[number % len(s.always)]
        run = _run(s, proof["steps"], before, "start" if begins else "step")
        _ask("moving" not in {step[0] for step in proof["steps"]}, "nothing moves here")
        _allow(run, s.given if begins else [*s.given, *s.always, *s.throughout])
        placed, values = Placed(run, s, proof["into"]), first if begins else after
        for atom in _unknowns(s.atoms, goal):
            _ask(placed.by[atom] == values.get(atom, _atom(atom)), "a step is another one")
        # All of them need a value, and not only those that this claim is about.
        result = placed.put(goal)
        _shows(run, kind, result, {a for one in values.values() for a in _atoms_in(one)})
        if begins:
            s.initial.append((kind, result))
    _ask(not s.bounds & after.keys(), "a bound is used of what changes")


def _check_indexed(
    s: Statement,
    data: Json,
    first: dict[int, Polynomial],
    after: dict[int, Polynomial],
    new: set[int],
) -> None:
    """Check that these induction states describe the claimed folds of arbitrary families."""
    _ask(
        isinstance(data, dict) and set(data) == {"position", "families", "folds"},
        "indexed induction needs a position, families, and folds",
    )
    position, families, folds = (data[key] for key in ("position", "families", "folds"))
    _ask(
        isinstance(families, list) and isinstance(folds, list) and bool(folds),
        "indexed induction needs a list of families and at least one fold",
    )
    _ask(not s.throughout, "indexed induction makes no assumptions at each step")
    used: set[int] = set()

    def bind(*numbers: int) -> None:
        _ask_unknowns(s.atoms, numbers)
        for number in numbers:
            atom = s.atoms[number]
            _ask(
                number not in used
                and atom.above is None
                and atom.below is None
                and atom.range is None,
                "indexed induction requires distinct, unrestricted unknowns",
            )
            used.add(number)

    bind(position)
    _ask(
        first.get(position) == {} and after.get(position) == _add(_atom(position), _number(1)),
        "the index starts at zero and advances by one",
    )
    current = {position}
    seeds: set[int] = set()
    fresh: set[int] = set()
    for row in families:
        _ask(
            isinstance(row, list) and len(row) == 3,
            "an indexed family needs a current, first and next value",
        )
        member, seed, following = row
        bind(member, seed, following)
        _ask(
            first.get(member) == _atom(seed) and after.get(member) == _atom(following),
            "an indexed family advances to an arbitrary next value",
        )
        current.add(member)
        seeds.add(seed)
        fresh.add(following)
    totals: set[int] = set()
    parsed = []
    for row in folds:
        _ask(
            isinstance(row, list) and len(row) == 3,
            "an indexed fold needs an operation, total and term",
        )
        kind, total, formula = row
        _ask(kind in ("sum", "product"), "an indexed fold is a sum or product")
        bind(total)
        totals.add(total)
        term = _polynomial(formula, len(s.atoms))
        _ask(
            all(s.atoms[atom].kind == "unknown" for atom in _atoms_in(term)),
            "an indexed term is a polynomial in ordinary unknowns",
        )
        if kind == "sum":
            empty, step = {}, _add(_atom(total), term)
        else:
            empty, step = _number(1), _times(_atom(total), term)
        _ask(
            first.get(total) == empty and after.get(total) == step,
            "an indexed fold must start empty and append its term",
        )
        parsed.append((kind, total, term))
    _ask(
        first.keys() == current | totals and new == fresh,
        "indexed induction has only its position, families, and fold states",
    )
    hidden = seeds | fresh
    _ask(
        not any(_atoms_in(term) & (hidden | totals) for _, _, term in parsed),
        "indexed terms cannot depend on fold totals or hidden family values",
    )
    _ask(
        not _unknowns(s.atoms, *(of for _, of in [*s.given, *s.always])) & hidden,
        "an indexed claim cannot use hidden family values",
    )
    s.indexed = position, sorted(current - {position}), parsed


def _carried(s: Statement, followed: set[int]) -> bool:
    """Whether each unknown that moves here is sure to go on up to the goal of one link.

    `followed` holds target coordinates mapped directly from source coordinates with a rate.
    The source shows that those coordinates continue to the goal. On their common interval,
    the joined proof equates their rates, so uniqueness identifies their paths. Their ambient
    rates must be polynomials in moving or fixed coordinates: an equality of rates on their
    common domain does not rule out a division that loses its value before the source goal.

    Any other unknown here is carried if its rate is a polynomial of plain unknowns each of which
    is carried or fixed, and which has no atom of itself in it: no root, no division, no `exp`, no
    unknown that has no rate and is not fixed. It is then the integral of a continuous function
    of time, over a finite time, so it has a value up to the goal. The sums are closed in steps, so
    an unknown that leans on another that is not carried is not carried either, nor two that lean
    on each other.

    If one is left over, it may end the motion first, as `w' = w^2` from 1 does at the moment
    `w = 1 / (1 - t)` has no value. It is not shown here that it does not, and "no" is the safe
    answer: `w' = w` goes on for ever, and is still left over.
    """
    carried = followed & s.rates.keys()
    state_and_parameters = s.rates.keys() | s.fixed
    if any(not _atoms_in(s.rates[atom]) <= state_and_parameters for atom in carried):
        return False
    more = True
    while more:
        more = False
        for atom, rate in s.rates.items():
            # Carried and fixed are unknowns, so a root or a division in the rate is not among
            # them. An unknown that is not carried yet is not among them either: that is what
            # keeps out its own rate, and two that lean on each other.
            if atom not in carried and _atoms_in(rate) <= carried | s.fixed:
                carried.add(atom)
                more = True
    return carried >= s.rates.keys()


def _common_starting_claims(s: Statement) -> list[Claim]:
    """What every ending of a method says from the start, without its chosen numbers."""
    common: list[Claim] = []
    names = s.fixed | s.rates.keys()
    for number, ending in enumerate(s.endings):
        here = [
            (kind, of)
            for part in ending.says
            if not part.goal
            for kind, of in part.always
            if _unknowns(s.atoms, of) <= names
        ]
        if number == 0:
            for claim in here:
                if claim not in common:
                    common.append(claim)
        else:
            common = [claim for claim in common if claim in here]
    return common


def _check_joined(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Statements about this motion, one after another. See `joined`.

    `ever` holds what is true from the moment that has been reached on, and `now` what is true at
    that moment. What other statements say may have no value here until that is shown.

    `sure` is set at the end. The goal comes, and the motion does not end first, if each link that
    waits for a goal has that goal sure, there is nothing in `throughout`, and each such link
    carries each unknown that moves here (`_carried` says what that takes). Nothing is refused
    for it: only the words change.

    What is taken for true of a limit does not count until a statement has shown that there is one.
    `settled` holds those that are there, each for the formula that settles at it.

    A method only answers for rational starts. With constant rational parameters and its start
    shown, a claim that holds from the start in every ending is true from the current moment on.
    """
    whole = [*s.given, *s.throughout]
    ever: list[Claim] = []
    begun: list[Claim] = list(s.start)
    now: list[Claim] = []
    followed: list[Polynomial] = []
    waits = False
    sure = True
    settled: dict[int, Polynomial] = {}
    advanced = False

    def at(steps: Json, moment: bool) -> Run:
        run = _run(s, steps, before)
        early = s.limits.keys() - settled.keys()
        taken = [*whole, *(begun if moment else [])]
        taken = [claim for claim in taken if not _unknowns(s.atoms, claim[1]) & early]
        _allow(run, taken, [*ever, *(now if moment else [])])
        return run

    for link in data["links"]:
        number = link["statement"]
        _ask(type(number) is int and 0 <= number < len(before), "no such statement yet")
        other = before[number]
        _ask(other.section is None, "an existential return cannot be used for every start")
        _ask(
            other.rule in (*_MOTIONS, "encloses", "comes_back", "tells"),
            "it is not about a motion",
        )
        run = at(link["fits"], False)
        placed = Placed(run, other, link["into"])
        always = other.always
        if other.rule == "tells":
            always = _common_starting_claims(other)
            _ask(bool(always), "the endings share no claim from the start")
            _ask(
                all(set(placed.put(_atom(atom))) <= {()} for atom in other.fixed),
                "the method needs exact rational constants",
            )
        changes = dict(link["changes"])
        following: set[int] = set()  # What this link follows as it is: see `_carried`.
        for atom in {*other.rates, *other.fixed}:
            value = placed.put(_atom(atom))
            followed.append(value)
            if atom in other.rates:
                following |= {one for one in _atoms_in(value) if value == _atom(one)}
            needed: set[int] = set()
            change = _change(s.atoms, value, s.rates, needed)
            gap = _add(change, placed.put(other.rates.get(atom, {})), -1)
            _ask(needed | _atoms_in(gap) <= run.exist, "a rate may have no value")
            if not _vanishes(s.atoms, gap):
                kind, shown = run.fact(changes.get(atom, -1))
                _ask(kind == "==" and run.same(shown, gap), "something moves in another way")
        placed.ask_for(other.given, link["given"])
        placed.ask_for(other.throughout, link["throughout"])
        placed.ask_for_bounds(link["bounds"])
        placed.ask_for(other.start, link["start"], at(link["begins"], True))
        says: dict[str, list[Claim]] = {}
        for word, claims in (("goal", other.goal), ("always", always)):
            says[word] = [(kind, _polynomial(of, len(s.atoms))) for kind, of in link[word]]
            _ask(len(says[word]) == len(claims), "it says something else")
            for (kind, here), (known, of) in zip(says[word], claims, strict=True):
                _ask(kind == known and run.same(here, placed.put(of)), "it says something else")
        for atom, formula in other.limits.items():
            here, value = placed.put(formula), placed.put(_atom(atom))
            limit = max(_atoms_in(value), default=-1)
            _ask(value == _atom(limit) and limit in s.limits, "a limit is not any number")
            early = s.limits.keys() - settled.keys()
            _ask(not _unknowns(s.atoms, here) & early, "a limit is told from one that comes later")
            known = s.limits[limit]
            _ask(_atoms_in(known) <= run.exist, "what settles may have no value")
            _ask(run.same(here, known), "a limit is where something else settles")
            settled[limit] = known
        if other.rule == "encloses":
            _ask(not advanced, "an enclosure has to start at the exact start of the joined motion")
            # `always` is proved on the closed time interval, so it holds at the endpoint. It
            # cannot be carried past that point. The exact endpoint facts are available only to
            # the next link's start checks.
            begun, now = [], [*says["goal"], *says["always"]]
            waits = advanced = True
            sure = sure and other.sure and _carried(s, following)
            continue
        if other.goal and not other.at_once:
            begun, now, waits = [], [], True
            advanced = True
            # The motion gets to the moment that this waits for only if it gets to each of them,
            # and if each unknown here goes on as long: each link has to show that by itself.
            sure = sure and other.sure and _carried(s, following)
        now += says["goal"]
        ever += says["always"]
    # If it does not say so, `always` would be read as true from the first moment on.
    _ask([*settled] == [*s.limits], "nothing shows that there is such a limit")
    later = bool(s.goal) and not s.at_once
    _ask(waits == later, "it has to say what it waits for, and to wait for what it says")
    proofs = data["proofs"]
    _ask(len(proofs) == len(s.always) + len(s.goal), "each claim needs a proof")
    for number, ((kind, wanted), steps) in enumerate(
        zip([*s.always, *s.goal], proofs, strict=True)
    ):
        _shows(at(steps, number >= len(s.always)), kind, wanted)
    _check_fixed(s, *followed)
    # A claim at every moment may stop being true first, and the motion ends there. What is given
    # is about nothing that moves (`_check_fixed`), so it cannot. Nor can an unknown that no link
    # follows: `_carried` asks for each link.
    s.sure = waits and sure and not s.throughout


# --- Methods. ---


_OTHER_WAY = {"==": "!=", "!=": "==", **_OPPOSITE}


def _not(claim: Claim) -> Claim:
    """What is true of numbers exactly where a claim is not."""
    kind, of = claim
    return _OTHER_WAY[kind], of if kind in ("==", "!=") else _add({}, of, -1)


@dataclass
class _Method:
    """A method as it is gone through: what it keeps in mind, and what is known at each step."""

    s: Statement
    before: Sequence[Statement]
    known: set[int]
    """The exact numbers of the start, and those that the method keeps."""
    keeps: list[Claim]
    starts: dict[int, Polynomial]
    count: tuple[Polynomial, Polynomial] | None = None
    """What counts down with each step, and by how much at least."""

    def about(self, steps: Json, facts: Sequence[Claim]) -> Run:
        """A proof about exact numbers. No motion is at hand, so it gives nothing a value."""
        run = Run(self.s.atoms, self.before)
        run.go(steps)
        _allow(run, facts)
        self.s.bounds |= run.bounds
        return run

    def computes(self, names: set[int], *formulas: Polynomial) -> None:
        """Only what adds, subtracts, multiplies, and divides these numbers can be worked out."""
        for atom in _reachable(self.s.atoms, *formulas):
            kind = self.s.atoms[atom].kind
            _ask(
                kind == "inverse" or (kind == "unknown" and atom in names),
                "a method works only with sums, products, and divisions of the numbers that it has",
            )

    def have_values(self, steps: Json, facts: Sequence[Claim], *formulas: Polynomial) -> None:
        """Everything in these formulas has a value."""
        run = self.about(steps, facts)
        _ask(all(_atoms_in(one) <= run.exist for one in formulas), "a method divides by zero")

    def put_in(
        self, proof: Json, facts: Sequence[Claim], to: Mapping[int, Polynomial], of: Polynomial
    ) -> tuple[Run, Polynomial, set[int]]:
        """A proof, with a formula in which each number in `to` is what it says there.

        It gives the proof, the formula after that, and the atoms that have to have a value too.
        """
        _only(proof, ("into", "steps"), "a proof has a field that is not read")
        run = self.about(proof["steps"], facts)
        placed = Placed(run, self.s, proof["into"])
        for atom in _unknowns(self.s.atoms, of):
            _ask(placed.by[atom] == to.get(atom, _atom(atom)), "a step is another one")
        return run, placed.put(of), {atom for one in to.values() for atom in _atoms_in(one)}

    def keeps_all(self, proofs: Json, facts: Sequence[Claim], to: Mapping[int, Polynomial]) -> None:
        """Each claim in `keeps` is true once each number in `to` is what it says there."""
        _ask(len(proofs) == len(self.keeps), "each claim that is kept needs a proof")
        for (kind, of), proof in zip(self.keeps, proofs, strict=True):
            run, after, needed = self.put_in(proof, facts, to, of)
            _shows(run, kind, after, needed)

    def go(self, node: Json, path: list[Claim]) -> None:
        """One place in the method, and all that can follow. `path` is what was answered so far."""
        facts = [*self.s.given, *self.keeps, *path]
        _ask(isinstance(node, dict), "a step of a method is not written as its fields")
        if "ask" in node:
            _only(node, ("ask", "value", "yes", "no"), "a question has a field that is not read")
            kind, of = node["ask"]
            _ask(kind in _KINDS, "a claim is of no known kind")
            claim = (kind, _polynomial(of, len(self.s.atoms)))
            self.computes(self.known, claim[1])
            self.have_values(node["value"], facts, claim[1])
            self.go(node["yes"], [*path, claim])
            self.go(node["no"], [*path, _not(claim)])
        elif "go_on" in node:
            self._go_on(node, facts)
        elif "statement" in node:
            self._go_by(node, facts)
        else:
            self._say(node, facts)

    def _go_on(self, node: Json, facts: list[Claim]) -> None:
        """The method changes what it keeps in mind, and begins again at the top."""
        fields = ("go_on", "value", "keeps", "count", "falls")
        _only(node, fields, "a step of a method has a field that is not read")
        to = {atom: _polynomial(of, len(self.s.atoms)) for atom, of in node["go_on"]}
        _ask(len(to) == len(node["go_on"]), "a step changes a number twice")
        _ask(bool(to) and to.keys() <= self.starts.keys(), "a step changes what it may not")
        self.computes(self.known, *to.values())
        self.have_values(node["value"], facts, *to.values())
        self.keeps_all(node["keeps"], facts, to)
        _ask(self.count is not None, "nothing says that the method stops")
        assert self.count is not None
        count, least = self.count
        _shows(self.about(node["count"], facts), ">=", count, _atoms_in(count))
        run, after, needed = self.put_in(node["falls"], facts, to, count)
        _shows(run, ">=", _add(_add(count, after, -1), least, -1), needed | _atoms_in(count))

    def _go_by(self, node: Json, facts: list[Claim]) -> None:
        """The method goes by that of a statement before it, about the same motion and start.

        That one is a method for all exact numbers of which what it was given is true. So it is
        enough that this is true here. Each of its endings has to be one of those here, word for
        word, so what it answers is an answer here. Formulas are compared by the names in them, and
        a name is one unknown in each statement.
        """
        fields = ("statement", "into", "given", "bounds", "steps")
        _only(node, fields, "a step of a method has a field that is not read")
        s, number = self.s, node["statement"]
        _ask(type(number) is int and 0 <= number < len(self.before), "no such statement yet")
        other = self.before[number]
        _ask(other.rule == "tells", "only a method can go on for another")
        _ask(_moves_alike(other) == _moves_alike(s), "that method is for another motion")
        here = [_ending_key(s.atoms, ending) for ending in s.endings]
        there = [_ending_key(other.atoms, ending) for ending in other.endings]
        _ask(all(one in here for one in there), "that method gives an answer that is not one here")
        run = self.about(node["steps"], facts)
        placed = Placed(run, other, node["into"])
        for atom in _unknowns(other.atoms, *(of for _, of in other.given)) | other.bounds:
            value = placed.by[atom]
            _ask(
                value is not None and _same_atom(run, other, atom, value),
                "an exact number of the start stands for another one",
            )
        placed.ask_for(other.given, node["given"])
        placed.ask_for_bounds(node["bounds"])

    def _say(self, node: Json, facts: list[Claim]) -> None:
        """The method stops with an answer, and what that says is shown of the motion."""
        _only(node, ("say", "some", "value", "says"), "an answer has a field that is not read")
        s, which = self.s, node["say"]
        _ask(type(which) is int and 0 <= which < len(s.endings), "there is no such ending")
        ending = s.endings[which]
        chosen = {atom: _polynomial(of, len(s.atoms)) for atom, of, _ in node["some"]}
        _ask(len(chosen) == len(node["some"]), "a number of an ending is chosen twice")
        _ask(chosen.keys() == ending.some, "an ending needs a number that is not chosen")
        _ask(
            _unknowns(s.atoms, *chosen.values()) <= self.known,
            "a number of an ending is chosen from what is not known by then",
        )
        # That each is the number that was chosen for it, as the proofs below write it: it less that
        # number, perhaps as one fraction. Where both have a value they are the same formula.
        named = [("==", _polynomial(less, len(s.atoms))) for _, _, less in node["some"]]
        for (atom, of), (_, less) in zip(chosen.items(), named, strict=True):
            gap = _add(less, _add(_atom(atom), of, -1), -1)
            _ask(_vanishes(s.atoms, gap), "a number of an ending is another one in its proof")
        self.have_values(node["value"], facts, *chosen.values(), *(less for _, less in named))
        _ask(len(node["says"]) == len(ending.says), "each thing that an ending says needs a proof")
        for part, proof in zip(ending.says, node["says"], strict=True):
            _only(
                proof,
                ("at_once", "limits", "links", "proofs"),
                "a proof has a field that is not read",
            )
            for link in proof["links"]:
                _only(link, _PARTS["joined"][1], "a link has a field that is not read")
            _ask(type(proof["at_once"]) is bool, "a moment is neither the first nor a later one")
            fixed = self.known | ending.some | part.each
            limits = {atom: _polynomial(of, len(s.atoms)) for atom, of in proof["limits"]}
            _ask_unknowns(s.atoms, limits)
            _ask(len(limits) == len(proof["limits"]), "one unknown stands for two limits")
            _ask(not limits.keys() & (fixed | s.rates.keys()), "a limit is not any number")
            _ask(all(s.atoms[n].above is None for n in limits), "a limit has a bound")
            one = Statement(
                "joined",
                s.atoms,
                given=[*facts, *named],
                always=part.always,
                start=s.start,
                throughout=[],
                goal=part.goal,
                rates=s.rates,
                fixed=fixed | limits.keys(),
                at_once=proof["at_once"],
                limits=limits,
            )
            _check_joined(one, proof, self.before)
            s.bounds |= one.bounds


def _claim_keys(atoms: Sequence[Atom], claims: Iterable[Claim]) -> list[Key]:
    """Claims in a form that says whether another statement has the same ones."""
    return [(kind, _formula_key(atoms, of)) for kind, of in claims]


def _moves_alike(s: Statement) -> tuple[dict[str, Key], set[Key]]:
    """How a motion goes and where it begins, by the names of its unknowns."""
    rates = {s.atoms[atom].name: _formula_key(s.atoms, rate) for atom, rate in s.rates.items()}
    return rates, set(_claim_keys(s.atoms, s.start))


def _ending_key(atoms: Sequence[Atom], ending: Ending) -> Key:
    """What an ending says, and what it is called."""

    def names(found: Iterable[int]) -> Key:
        return tuple(sorted(atoms[atom].name for atom in found))

    says = [
        (names(part.each), *([tuple(_claim_keys(atoms, one)) for one in (part.goal, part.always)]))
        for part in ending.says
    ]
    return ending.name, names(ending.some), tuple(says)


def _check_tells(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """One method that stops for each start, and gives an ending that is then true.

    **What a method is.** It keeps some numbers in mind, which `starts` makes from the exact numbers
    of the start. Then it goes down a tree. At `ask` it asks whether a comparison is true, and takes
    one of two ways. At `go_on` it makes new numbers of those that it has, all at once, and begins
    again at the top. At `statement` it does what the method of a statement before it does, and
    gives what that one gives. At `say` it stops and gives an ending. All that it works out is a
    sum, a product, or a division of numbers that it has. So if it begins with fractions it has only
    fractions, and each of its steps can be carried out exactly. Fractions and these steps are
    enough for any computation, so "there is a method" says that a program can do it.

    **What is asked here.**

    1. `starts` has a value wherever `given` is true, and then so does each formula of the tree that
       the method gets to. So no step divides by zero.
    2. `keeps` is true of the first numbers, and of the numbers after each `go_on`, if it was true
       before. This is proof by induction, so it is true whenever the method is at the top.
    3. At each `go_on` the first formula of `count` is at least zero, and the step makes it less by
       the second one at least. That one is made of the exact numbers of the start alone, so it does
       not change, and it is above zero.
    4. At each `say`, `given`, `keeps`, and all that was answered on the way are true of the numbers
       that the method has by then. With that, all that the ending says is shown of the motion, as
       `_check_joined` asks for any theorem about it.
    5. At each `statement`, what that one was given follows from what is known of the numbers of the
       start by then. It is for the same motion from the same start, and gives no other answers.

    **Why that is enough.** Take fractions of which `given` is true. By 1 and 2 the method never has
    to stop for want of a value. By 3 it takes no more steps than `count` at first, divided by how
    much it falls, and one more. So it gets to a `say`, or to another method, which stops and is
    right. At a `say` the numbers that it has are numbers like any others, so 4 holds for them.
    That says it of every motion from the start, so also of this one. And what the ending chooses
    for `some` is made of numbers that are there before any in `each` is chosen, as nothing that is
    taken for true in 4 is about one in `each`.

    A proof about the numbers is made without a motion. The method has to stop also for a start at
    which a rate has no value, and where nothing moves then.
    """
    method, n = data["method"], len(s.atoms)
    fields = ("starts", "value", "keeps", "first", "count", "sure", "tree")
    _ask(isinstance(method, dict), "there is no method")
    _only(method, fields, "a method has a field that is not read")
    starts = {atom: _polynomial(of, n) for atom, of in method["starts"]}
    _ask_unknowns(s.atoms, starts)
    _ask(len(starts) == len(method["starts"]), "a method keeps one number twice")
    spoken = s.rates.keys() | s.fixed
    for ending in s.endings:
        spoken |= ending.some.union(*(part.each for part in ending.says))
    _ask(not starts.keys() & spoken, "a method keeps a number that stands for another")
    _ask(all(s.atoms[atom].above is None for atom in starts), "what a method keeps has a bound")
    known = s.fixed | starts.keys()
    keeps = [(kind, _polynomial(of, n)) for kind, of in method["keeps"]]
    _ask(all(kind in _KINDS for kind, _ in keeps), "a claim is of no known kind")
    _ask(_unknowns(s.atoms, *(of for _, of in keeps)) <= known, "a method keeps what it has not")
    one = _Method(s, before, known, keeps, starts)
    one.computes(s.fixed, *starts.values())
    one.have_values(method["value"], s.given, *starts.values())
    one.keeps_all(method["first"], s.given, starts)
    if method["count"] is not None:
        count, least = (_polynomial(of, n) for of in method["count"])
        _ask(_unknowns(s.atoms, count) <= known, "a count is made of what the method has not")
        _ask(_unknowns(s.atoms, least) <= s.fixed, "how much a count falls has to be fixed")
        _shows(one.about(method["sure"], s.given), ">", least)
        one.count = count, least
    else:
        _ask(not method["sure"], "a proof is about nothing")
    one.go(method["tree"], [])
    _ask(s.bounds <= s.fixed, "a bound is used of what is not fixed")


# --- Motions that go round. ---


def _moved(a: Polynomial, to: Mapping[int, int]) -> Polynomial:
    """A polynomial with other numbers for its atoms."""
    found: Polynomial = {}
    for monomial, number in a.items():
        _ask(all(atom in to for atom, _ in monomial), "it builds on what is not a plain unknown")
        found[tuple(sorted((to[atom], power) for atom, power in monomial))] = number
    return found


def _says(claims: Sequence[Claim], kind: str, of: Polynomial) -> bool:
    """Whether one of the claims is this one. `a == 0` and `-a == 0` are one claim."""
    sides = [of, _add({}, of, -1)] if kind == "==" else [of]
    return any(known == kind and here in sides for known, here in claims)


_HANDED_FIRST = ("reaches", "emerges")
"""The rules of the statement that a hand-over begins with. Its `given` and `start` are read as
about what does not move in it, which a "handover" could not say of each of its stages."""
_HANDED_SECOND = ("reaches", "handover")
"""The rules of the statement that a hand-over goes on with, from a state that it names."""


def _handed_claims(
    s: Statement, other: Statement, into: Json, claims: Iterable[Claim]
) -> list[Claim]:
    """Claims of another statement, in the atoms of this one. Each atom is a plain unknown."""
    found: list[Claim] = []
    for kind, of in claims:
        put: Polynomial = {}
        for monomial, number in of.items():
            pairs = []
            for atom, power in monomial:
                here = into[atom]
                _ask(type(here) is int and 0 <= here < len(s.atoms), "a hand-over has no such atom")
                one, there = other.atoms[atom], s.atoms[here]
                _ask(
                    one.kind == "unknown" and there.kind == "unknown",
                    "a hand-over reads only plain unknowns",
                )
                _ask(
                    (one.name, one.above, one.below, one.range)
                    == (there.name, there.above, there.below, there.range),
                    "an unknown is not the same unknown, with the same bounds, in both",
                )
                pairs.append((here, power))
            monomial_here = tuple(sorted(pairs))
            put[monomial_here] = put.get(monomial_here, Fraction(0)) + number
        found.append((kind, {m: n for m, n in put.items() if n}))
    return found


def _follows_from_one(fact: Claim, claim: Claim) -> bool:
    """Whether a claim follows from one fact: it is a positive multiple of it, and a number more.

    With C = mu F + kappa: F > 0 gives C > kappa, F >= 0 gives C >= kappa, and F == 0 gives
    C == kappa, whatever mu is but zero. Nothing is searched for, and no other fact is combined.
    """
    fact_kind, rest = fact
    kind, of = claim
    leading = sorted(m for m in rest if m)
    if not leading:
        return False
    mu = of.get(leading[0], Fraction(0)) / rest[leading[0]]
    if mu == 0:
        return False
    remainder = _add(of, rest, -mu)
    if any(monomial for monomial in remainder):
        return False
    kappa = remainder.get((), Fraction(0))
    if fact_kind == "==":
        return {"==": kappa == 0, ">": kappa > 0, ">=": kappa >= 0, "!=": kappa != 0}[kind]
    if fact_kind == "!=":
        return kind == "!=" and kappa == 0
    if mu < 0:
        return False
    if kind == ">":
        return kappa > 0 or (fact_kind == ">" and kappa >= 0)
    return kind == ">=" and kappa >= 0


def _check_handover(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Two motions, the second beginning where the first reached its goal. See `handed_over`.

    The two have rates of their own and this has none. Their claims are put into the atoms of this
    statement, which are plain unknowns that are the same in both: by name and by bound. At the
    moment of the hand-over the first has met its `goal`, and what it has `given` or at `start`
    about unknowns that do not move in it is still so. Each claim that the second takes for its
    `start`, and each that it is `given`, has to follow from one of those facts (see
    `_follows_from_one`), or else be a `given` about unknowns that the first has nothing to do
    with: it is then taken as given here too. So there is a state at the moment of the hand-over
    from which the second's motions are all followed, and each reaches its goal, as the second
    says. Both have to be sure of their goals, as the motion would otherwise end first, and
    neither has what is taken for true at every moment (`throughout`). Nothing is said of the
    hand-over being the first moment at which the goal of the first is met, as `reaches` does not
    say that either.
    """
    _ask(
        not (s.rates or s.fixed or s.limits or s.always or s.throughout or s.at_once),
        "not for this",
    )
    links = data["links"]
    _ask(isinstance(links, list) and len(links) == 2, "a hand-over is of two statements")
    placed: list[tuple[Statement, Json]] = []
    for link, allowed in zip(links, (_HANDED_FIRST, _HANDED_SECOND), strict=True):
        number = link["statement"]
        _ask(type(number) is int and 0 <= number < len(before), "no such statement yet")
        other = before[number]
        _ask(other.rule in allowed, "a hand-over takes these motions, in this order only")
        _ask(
            other.sure and not other.throughout,
            "a hand-over takes a motion that does not end first",
        )
        into = link["into"]
        _ask(
            isinstance(into, list) and len(into) == len(other.atoms),
            "a hand-over says where each atom of a statement goes",
        )
        used = [here for here in into if here is not None]
        _ask(len(set(used)) == len(used), "two atoms of a statement go to one")
        placed.append((other, into))
    (first, first_into), (second, second_into) = placed
    moving = first.rates.keys()
    fixed_claims = [
        claim
        for claim in [*first.given, *first.start]
        if not _unknowns(first.atoms, claim[1]) & moving
    ]
    there = [
        *_handed_claims(s, first, first_into, first.goal),
        *_handed_claims(s, first, first_into, fixed_claims),
    ]
    names = {one.name for one in first.atoms if one.kind == "unknown"}
    carried: list[Claim] = []
    for word, claims in (("start", second.start), ("given", second.given)):
        for original, claim in zip(
            claims, _handed_claims(s, second, second_into, claims), strict=True
        ):
            if any(_follows_from_one(fact, claim) for fact in there):
                continue
            about = {second.atoms[atom].name for atom in _unknowns(second.atoms, original[1])}
            _ask(
                word == "given" and not about & names,
                f"the second motion needs a claim of its {word} that nothing in the first gives",
            )
            carried.append(claim)
    _ask(
        s.start == _handed_claims(s, first, first_into, first.start),
        "the start is not that of the first",
    )
    _ask(
        s.given == [*_handed_claims(s, first, first_into, first.given), *carried],
        "what is given is not what the first gives, and what the second needs apart from it",
    )
    _ask(
        s.goal == _handed_claims(s, second, second_into, second.goal),
        "the goal is not that of the second",
    )
    for when, (other, _) in zip(("first", "after the hand-over"), placed, strict=True):
        s.handed += [
            f"{when}, {other.atoms[atom].name} changes at the rate "
            f"{_formula_in_words(other.atoms, rate)}"
            for atom, rate in sorted(other.rates.items())
        ]
    s.sure = True


def _check_comes_back(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """A motion that is back where it began goes round for ever. See `comes_back` in `joins.py`.

    `back` is the number of an earlier statement about this motion, which says that at a later
    moment all of `goal` is true. Nothing is searched for and no proof is read here: this rule
    asks that both speak of one motion, and that `goal` says what is needed.

    1. **It builds on that statement as it is.** Each unknown here is the one by that name there,
       with the same bound. The rates and what is fixed are the same. All that it takes for true
       there is taken for true here, and `goal` here has nothing that it does not show there.
    2. **The moment is a later one.** A clock changes at the rate 1, is 0 at the start, and above 0
       by `goal`. So that moment is not the first. Nothing in `throughout` is about a clock: what
       is so at every moment is then so one turn later too.
    3. **Everything else is back.** No rate has a clock in it, and each unknown in a rate has a
       rate itself or is fixed. So the other unknowns move by rates in themselves and in what never
       changes, and nothing pushes them from outside. Each begins at a formula of what is fixed,
       and `goal` says that it is that again.

    **Why that is enough.** Say that some motion gets to that moment, T after the start. If none
    does, this says nothing, as the statement that it builds on does. The motion from T on, with the
    clock set back by T, obeys the same rates, as none of them has a clock in it, and begins where
    the motion began. The rates are polynomials, so they change by at most a fixed multiple of
    how far two states are apart, near any state. Then two motions from one start are the same for
    as long as both go on (Picard and Lindelof). So at each moment m from T on, the unknowns that
    come back are what they were at m - T. The piece from the start to T, laid end to end again
    and again, obeys the rates too, also where two pieces meet. That is a motion from the start
    that never ends, and by the same theorem any other is a part of it. A clock adds nothing to
    this: it is the time, and it never ends.

    What this trusts beside the statement that it builds on: that theorem of Picard and Lindelof.
    """
    number = data.get("back")
    _ask(type(number) is int and 0 <= number < len(before), "no such statement yet")
    other = before[number]
    if other.rule == "periodic_orbit":
        _check_periodic_continuation(s, other)
        return
    waits = other.rule in _MOTIONS and bool(other.goal) and not other.at_once
    _ask(waits, "it builds on nothing that is so at a later moment")
    _ask(not other.limits and not other.events, "it builds on what settles, or jumps")
    lone = not (s.always or s.limits or s.at_once or s.events or s.steps or s.each or s.large)
    _ask(lone, "it says only what is so at the later moment, and that it goes round")
    _ask(
        all(atom.kind == "unknown" for atom in s.atoms),
        "a motion goes round by this rule only if all that is said of it is of plain unknowns",
    )
    here = {atom.name: n for n, atom in enumerate(s.atoms)}
    to: dict[int, int] = {}
    for there, atom in enumerate(other.atoms):
        if atom.kind == "unknown" and atom.name in here:
            _ask(s.atoms[here[atom.name]] == atom, "an unknown is not the one that it builds on")
            to[there] = here[atom.name]
    _ask(len(to) == len(s.atoms), "an unknown is not the one that it builds on")
    same = "it is about another motion than what it builds on"
    _ask(all(atom in to for atom in (*other.rates, *other.fixed)), same)
    _ask({to[atom]: _moved(rate, to) for atom, rate in other.rates.items()} == s.rates, same)
    _ask({to[atom] for atom in other.fixed} == s.fixed, same)
    less = "it takes less for true than what it builds on"
    for needed, taken in (
        (other.given, s.given),
        (other.throughout, s.throughout),
        (other.start, s.start),
    ):
        _ask(all(_says(taken, kind, _moved(of, to)) for kind, of in needed), less)
    _ask(all(atom in to for atom in other.bounds), less)
    s.bounds |= {to[atom] for atom in other.bounds}
    shown = [(kind, _moved(of, to)) for kind, of in other.goal]
    _ask(
        all(_says(shown, kind, of) for kind, of in s.goal),
        "it says more of the later moment than what it builds on",
    )
    # One that may be another number at each moment would push the motion from outside. Then the
    # same place at a later time is another start.
    said = [of for _, of in (*s.given, *s.throughout, *s.start, *s.goal)]
    _ask(
        _atoms_in_all(*said, *s.rates.values()) <= s.rates.keys() | s.fixed,
        "an unknown has no rate, and is not said to be fixed",
    )
    held = _atoms_in_all(*(of for _, of in s.given)) | s.bounds
    _ask(not held & s.rates.keys(), "what is given is about something that moves")
    clocks = _clocks(s)
    # A clock never comes back. What is taken as true of it at every moment is not true of a
    # motion that goes on for ever, or is said of nothing.
    timed = _atoms_in_all(*(of for _, of in s.throughout)) & clocks
    _ask(not timed, "what is so at every moment is about a clock")
    for atom in s.rates.keys() - clocks:
        _ask(_is_back(s, atom), f"{s.atoms[atom].name} is not said to be back where it began")
    _ask(bool(clocks), "no clock says that the moment is a later one")
    # It gets to that moment if the statement that it builds on says so. Then it goes round.
    s.sure = other.sure and not s.throughout


def _atoms_in_all(*formulas: Polynomial) -> set[int]:
    return {atom for one in formulas for atom in _atoms_in(one)}


def _clocks(s: Statement) -> set[int]:
    """The unknowns that only tell the time: see `_check_comes_back`."""
    found = set()
    for atom, rate in s.rates.items():
        others = _atoms_in_all(*(of for one, of in s.rates.items() if one != atom))
        if (
            rate == _number(1)
            and atom not in others
            and _says(s.start, "==", _atom(atom))
            and _says(s.goal, ">", _atom(atom))
        ):
            found.add(atom)
    return found


def _is_back(s: Statement, atom: int) -> bool:
    """Whether `start` says where this unknown begins, and `goal` says that it is there again."""
    alone = ((atom, 1),)
    for kind, of in s.start:
        rest = {monomial: number for monomial, number in of.items() if monomial != alone}
        if kind == "==" and alone in of and _atoms_in(rest) <= s.fixed and _says(s.goal, "==", of):
            return True
    return False


# --- Motions that are followed. ---


@dataclass(frozen=True)
class Tube:
    """A polynomial in s0 = time, from 0 to 1 in each step, and s1, s2, ..., each from -1 to 1.

    It stands for every number that is at most `off` away from its value. All are whole numbers of
    a small unit, 1 / `one`, and whatever is rounded or left out is added to `off`.
    """

    terms: dict[tuple[int, ...], int]
    off: int
    one: int

    def plus(self, other: Tube, scale: int = 1) -> Tube:
        """The sum, with the other taken a whole number of times."""
        total = dict(self.terms)
        for powers, number in other.terms.items():
            total[powers] = total.get(powers, 0) + scale * number
        return Tube(total, self.off + abs(scale) * other.off, self.one)

    def times(self, other: Tube, most: Sequence[int]) -> Tube:
        """The product. `most` has the highest power of time, and the highest degree of a term.

        Its third number is how many of s1, s2, ... count once for each power. Those after them are
        for small errors. They count as the highest degree, so that they stay alone in a term.
        """
        exact: dict[tuple[int, ...], int] = {}
        off = self.off * other.size() + other.off * self.size() + self.off * other.off
        ours, theirs = self._sorted(most), other._sorted(most)
        for (time, degree), (some, large) in ours.items():
            for (later, more), (others, wide) in theirs.items():
                if time + later > most[0] or degree + more > most[1]:
                    off += large * wide  # All of these products are left out.
                    continue
                for one, p in some:
                    for two, q in others:
                        powers = tuple(map(int.__add__, one, two, strict=True))
                        exact[powers] = exact.get(powers, 0) + p * q
        # Each is rounded down, which leaves out less than 1.
        terms = {powers: number // self.one for powers, number in exact.items()}
        return Tube(terms, -(-off // self.one) + len(exact), self.one)

    def _sorted(
        self, most: Sequence[int]
    ) -> dict[tuple[int, int], tuple[list[tuple[tuple[int, ...], int]], int]]:
        """The terms for each power of time and degree, with the sum of their sizes."""
        found: dict[tuple[int, int], tuple[list[tuple[tuple[int, ...], int]], int]] = {}
        first = 1 + most[2]
        for powers, number in self.terms.items():
            if number:
                key = (powers[0], sum(powers[1:first]) + most[1] * sum(powers[first:]))
                terms, size = found.get(key, ([], 0))
                terms.append((powers, number))
                found[key] = (terms, size + abs(number))
        return found

    def size(self) -> int:
        """At least the size of the polynomial, without `off`, as no power is above 1."""
        return sum(map(abs, self.terms.values()))

    def least(self) -> int:
        """No number that it stands for is below this. An even power of s1, ... is not below 0."""
        low = -self.off
        for powers, number in self.terms.items():
            even = all(power % 2 == 0 for power in powers[1:])
            low += 0 if even and number > 0 and any(powers) else number if even else -abs(number)
        return low

    def at(self, time: int) -> Tube:
        """The same at the start of the step, or at its end."""
        total: dict[tuple[int, ...], int] = {}
        for powers, number in self.terms.items():
            if time or not powers[0]:
                rest = (0, *powers[1:])
                total[rest] = total.get(rest, 0) + number
        return Tube(total, self.off, self.one)

    def when(self, time: Tube, most: Sequence[int]) -> Tube:
        """The same at a time that depends on s1, s2, ..., and is from 0 to 1 for all of them."""
        powers_of: dict[int, dict[tuple[int, ...], int]] = {}
        for powers, number in self.terms.items():
            powers_of.setdefault(powers[0], {})[(0, *powers[1:])] = number
        total = Tube({(0,) * len(_any(time)): 0}, 0, self.one)
        for power in range(max(powers_of), -1, -1):
            total = total.times(time, most).plus(Tube(powers_of.get(power, {}), 0, self.one))
        return Tube(total.terms, total.off + self.off, self.one)

    def slope(self) -> Tube:
        """How fast the polynomial changes with time, without `off`."""
        terms = {(p[0] - 1, *p[1:]): p[0] * number for p, number in self.terms.items() if p[0]}
        return Tube(terms, 0, self.one)


def _value(
    formula: Polynomial,
    tubes: Sequence[Tube],
    most: Sequence[int],
    made: dict[tuple[int, ...], Tube] | None = None,
) -> Tube:
    """A formula, for what each atom can be. `made` keeps the products of these same tubes."""
    made = {} if made is None else made
    one = tubes[0].one
    nothing = (0,) * len(next(iter(tubes[0].terms)))
    total = Tube({nothing: 0}, 0, one)
    for monomial, number in formula.items():
        part = Tube({nothing: one}, 0, one)
        atoms = tuple(atom for atom, power in monomial for _ in range(power))
        for n, atom in enumerate(atoms):
            if atoms[: n + 1] not in made:
                made[atoms[: n + 1]] = part.times(tubes[atom], most) if n else tubes[atom]
            part = made[atoms[: n + 1]]
        # Times p / q: each term is rounded down, and so is off by less than 1.
        p, q = number.numerator, number.denominator
        terms = {powers: n * p // q for powers, n in part.terms.items()}
        total = total.plus(Tube(terms, -(-part.off * abs(p) // q) + len(terms), one))
    return total


def _read_tubes(data: Json, one: int, many: int, atoms: int, most: Sequence[int]) -> list[Tube]:
    tubes = []
    for terms, off in data:
        found: dict[tuple[int, ...], int] = {(0,) * (many + 1): 0}
        for powers, number in terms:
            good = len(powers) == many + 1 and all(type(p) is int and p >= 0 for p in powers)
            _ask(good, "a power is not a whole number")
            _ask(powers[0] <= most[0], "a time power is above the declared order")
            _ask(tuple(powers) not in found or not any(powers), "a term is there twice")
            _ask(type(number) is int, "a tube is inexact")
            found[tuple(powers)] = number
        _ask(type(off) is int and off >= 0, "a tube is narrower than nothing")
        tubes.append(Tube(found, off, one))
    _ask(len(tubes) == atoms, "each atom needs a tube")
    return tubes


def _check_reaches(
    s: Statement, data: Json, before: Sequence[Statement], *, divergence: Polynomial | None = None
) -> None:
    """Follow every motion that starts in a box, in steps of time.

    Each atom, including roots, reciprocals, exponentials, and logs, changes at a rate
    that is a polynomial in the atoms. Each step has a polynomial P for each, and a width.

    **Why a step is right.** Let d be how far an atom is from its P, at most `off` at the start of
    the step. For all numbers within `off + grow` of their polynomials, the rate of d is shown to be
    below `grow`, with time from 0 to 1. Take the last time until which each d was at most `off +
    grow * time`. If it is before 1, all are below `off + grow` there, and so for a little longer.
    But then no d can have grown faster than allowed, so it was not the last time. And as all stay
    in bounds, the motion does not end, and what is divided by does not get to 0. Nor does a root
    that changes, as `_change` asks for one over it, and that is one of the atoms too.

    A step begins in the tubes with which the one before it ended, or in others that hold them. See
    `_turned` for those.
    """
    _ask(not s.always and not s.throughout and bool(s.goal) and bool(s.rates), "it needs a goal")
    many, most, bits = data["many"], data["most"], data["bits"]
    whole = all(type(number) is int and 0 <= number <= 10_000 for number in (many, *most, bits))
    _ask(whole and len(most) == 3 and most[2] <= many, "the size of the tubes is not given")
    one = 1 << bits
    n = len(s.atoms)
    _ask(
        all(what.kind in ("unknown", "root", "inverse", "exp", "log") for what in s.atoms),
        "a reach has no whole number, exact angle, or wave",
    )
    unknowns = {atom for atom, what in enumerate(s.atoms) if what.kind == "unknown"}
    _ask(unknowns <= s.rates.keys() | s.fixed, "an unknown has no rate, and is not fixed")
    _ask(not _unknowns(s.atoms, *(of for _, of in s.given)) & s.rates.keys(), "it moves")
    changes = [_change(s.atoms, _atom(atom), s.rates, set()) for atom in range(n)]
    close = _read_gaps(s, data, changes)
    ready: list[Tube] | None = None
    tubes: list[Tube] = []
    elapsed = lasting = Fraction(0)
    integrated = (Fraction(0), Fraction(0))
    _ask(
        isinstance(data["steps"], (list, _StreamSteps)) and bool(data["steps"]),
        "there are no steps",
    )
    for step in data["steps"]:
        if divergence is not None and ready is not None:
            integrated = _interval_sum(
                integrated, _scaled(_tube_bounds(_value(divergence, tubes, most)), lasting)
            )
            elapsed += lasting
        tubes = _read_tubes(step["tubes"], one, many, n, most)
        starts = [tube.at(0) for tube in tubes]
        if ready is None:
            _check_start(s, starts, close, most)
            if s.section is not None:
                axis, level, lower_bound, upper_bound = s.section
                center = (lower_bound + upper_bound) / 2
                for state, point in ((axis, level), (1 - axis, center)):
                    tube = starts[state]
                    constant = tube.terms.get((0,) * (many + 1), 0)
                    _ask(
                        abs(point * one - constant) <= tube.off,
                        "the section center is not covered at zero initial coordinates",
                    )
        elif "turned" in step:
            _turned(s, ready, starts, step["turned"], close, most)
        else:
            for old, new in zip(ready, starts, strict=True):
                gap = old.plus(Tube(new.terms, 0, one), -1)
                _ask(gap.size() + gap.off <= new.off, "a step does not begin where one ended")
        lasting, grow = _fraction(step["time"], "a time is not an exact number"), step["grow"]
        _ask(lasting > 0 and len(grow) == n, "a step takes no time")
        _ask(all(type(more) is int and more >= 0 for more in grow), "a tube may not get narrower")
        wide = [Tube(t.terms, t.off + more, one) for t, more in zip(tubes, grow, strict=True)]
        made: dict[tuple[int, ...], Tube] = {}
        around = close.beside(wide, most)
        _check_log_tubes(s.atoms, close.of, around, most)
        for change, tube, more in zip(close.changes, tubes, grow, strict=True):
            rate = _times(_number(lasting), change)
            if rate or any(powers[0] and number for powers, number in tube.terms.items()):
                gap = _value(rate, around, most, made).plus(tube.slope(), -1)
                _ask(gap.size() + gap.off < more, "a motion may leave its tube")
        tubes = wide
        ready = [tube.at(1) for tube in wide]
    assert ready is not None
    crossed = [of for kind, of in s.goal if kind == "=="]
    _ask(len(crossed) <= 1, "only one equality can be waited for")
    _ask(bool(crossed) == ("when" in data), "an equality needs a time at which it comes true")
    if crossed:
        # In the last step, for each motion by itself: it is below 0 at `when` - off, and above at
        # `when` + off, or the other way round. So it is 0 in between, as it does not jump.
        [when] = _read_tubes([data["when"]], one, many, 1, most)
        nothing = (0,) * (many + 1)
        _ask(not any(powers[0] for powers in when.terms), "a time depends on itself")
        until = Tube({nothing: one}, 0, one).plus(when, -1)
        _ask(when.least() >= 0 and until.least() >= 0, "a time is not in the last step")
        sides = []
        for more in (-when.off, when.off):
            time = Tube({nothing: more}, 0, one).plus(Tube(when.terms, 0, one))
            value = _value(crossed[0], [tube.when(time, most) for tube in tubes], most)
            sides.append((value.least() > 0, Tube({}, 0, one).plus(value, -1).least() > 0))
        [(high, low), (higher, lower)] = sides
        _ask((low and higher) or (high and lower), "it may not be crossed")
        ready = [tube.when(when, most) for tube in tubes]
        if divergence is not None:
            _check_return_fixed_point(
                s, tubes, when, most, lasting, elapsed, integrated, divergence
            )
    for kind, of in s.goal:
        if kind != "==":
            least = _value(of, ready, most).least()
            _ask(kind != "!=" and (least > 0 or (kind == ">=" and least == 0)), "it may miss")
    # Each motion stays in its tubes up to that moment, so it does not end before it. Nothing is
    # said of every moment, and what is given is about nothing that moves, so nothing else ends it.
    s.sure = divergence is None


def _check_periodic_orbit(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """Reuse reachability replay on the section, then validate a fixed point of its return."""
    _ask(
        len(s.atoms) == len(s.rates) == 2
        and all(
            a.kind == "unknown" and a.above is None and a.below is None and a.range is None
            for a in s.atoms
        )
        and not (s.fixed or s.given or s.always or s.throughout),
        "a periodic orbit needs two unbounded states and autonomous polynomial rates",
    )
    section = data["section"]
    _ask(isinstance(section, list) and len(section) == 4, "a section needs four fields")
    axis, *written = section
    _ask(type(axis) is int and axis in s.rates, "no such section axis")
    level, low, high = [_fraction(n, "a section number is not exact") for n in written]
    _ask(low < high, "the section interval must have positive width")
    along = 1 - axis
    face = _add(_atom(axis), _number(level), -1)
    starts = (
        ("==", face),
        (">=", _add(_atom(along), _number(low), -1)),
        (">=", _add(_number(high), _atom(along), -1)),
    )
    _ask(
        len(s.start) == len(starts) and all(_says(s.start, kind, of) for kind, of in starts),
        "the start differs from the section interval",
    )
    _ask(
        len(s.goal) == 2
        and _says(s.goal, "==", face)
        and (_says(s.goal, ">", s.rates[axis]) or _says(s.goal, ">", _add({}, s.rates[axis], -1))),
        "a return needs the same section and a crossing direction",
    )
    s.section = axis, level, low, high
    divergence = _add(_derivative(s.rates[axis], axis), _derivative(s.rates[along], along))
    _check_reaches(s, data, before, divergence=divergence)


def _tube_bounds(tube: Tube) -> Interval:
    return Fraction(tube.least(), tube.one), Fraction(
        -Tube({}, 0, tube.one).plus(tube, -1).least(), tube.one
    )


def _zero_initial_places(tube: Tube, places: int) -> Tube:
    terms = {p: n for p, n in tube.terms.items() if not any(p[1 : 1 + places])}
    # A zero polynomial still needs its coordinate count in Tube.when.
    return Tube(terms or {(0,) * len(_any(tube)): 0}, tube.off, tube.one)


def _interval_sum(a: Interval, b: Interval) -> Interval:
    return a[0] + b[0], a[1] + b[1]


def _check_return_fixed_point(
    s: Statement,
    tubes: Sequence[Tube],
    when: Tube,
    most: Sequence[int],
    lasting: Fraction,
    elapsed: Fraction,
    integrated: Interval,
    divergence: Polynomial,
) -> None:
    """A transverse crossing defines a smooth map on the interval, with one fixed point inside.

    At either end of the flight the determinant of (field, section tangent) is the normal
    rate. Flow transports the field to itself and scales determinants by exp(integral div).
    Projecting the transported tangent back onto the section adds a multiple of the field,
    preserving that determinant. Their quotient therefore gives the scalar map derivative.
    """
    assert s.section is not None
    axis, level, low, high = s.section
    along = 1 - axis
    # The original coordinates remain fixed when the step changes its error coordinates.
    # They are zero for the center flight, as checked at the initial step.
    center_tube = _zero_initial_places(tubes[along], most[2])
    center_when = _zero_initial_places(when, most[2])
    end = _tube_bounds(center_tube.when(center_when, most))
    last = _scaled(_tube_bounds(when), lasting)
    _ask(elapsed + last[0] > 0, "the crossing may be at the start")
    normal = s.rates[axis]
    if not _says(s.goal, ">", normal):
        normal = _add({}, normal, -1)
    speed = _value(normal, tubes, most)
    _ask(speed.least() > 0, "the final step is not transverse to the section")
    incoming = _interval_of(normal, {axis: (level, level), along: (low, high)})
    _ask(incoming[0] > 0, "the initial section is not transverse in that direction")
    integrated = _interval_sum(
        integrated, _times_interval(_tube_bounds(_value(divergence, tubes, most)), last)
    )
    multiplier = _exp_point(integrated[0], when.one)[0], _exp_point(integrated[1], when.one)[1]
    a, b = _tube_bounds(speed)
    derivative = _times_interval(_times_interval(multiplier, incoming), (1 / b, 1 / a))
    residual = (derivative[0] - 1, derivative[1] - 1)
    _ask(sum(residual) != 0, "there is no inverse for the middle residual slope")
    inverse = Fraction(2) / sum(residual)
    center, radius = (low + high) / 2, (high - low) / 2
    offset = _scaled((end[0] - center, end[1] - center), -inverse)
    slope = _interval_sum((Fraction(1), Fraction(1)), _scaled(residual, -inverse))
    image = _interval_sum(offset, _times_interval(slope, (-radius, radius)))
    _ask(-radius < image[0] <= image[1] < radius, "the Krawczyk interval does not fit inside")


def _check_periodic_continuation(s: Statement, other: Statement) -> None:
    """Extend the existential return by repeating its autonomous polynomial flight."""
    assert other.section is not None
    _ask(
        not (s.given or s.start or s.throughout or s.always or s.goal or s.fixed),
        "a periodic return supplies only the existence of a motion going round",
    )
    here = {atom.name: n for n, atom in enumerate(s.atoms)}
    _ask(len(here) == len(other.atoms) == len(s.atoms), "it is about another motion")
    to = {n: here[atom.name] for n, atom in enumerate(other.atoms) if atom.name in here}
    _ask(
        len(to) == len(here)
        and all(other.atoms[n] == s.atoms[m] for n, m in to.items())
        and {to[n]: _moved(rate, to) for n, rate in other.rates.items()} == s.rates,
        "it is about another motion",
    )
    axis, level, low, high = other.section
    s.section = to[axis], level, low, high


@dataclass(frozen=True)
class _Gaps:
    """Sums of unknowns, such as x - y, and the formulas of a motion as written with them.

    Two things that are close have a small gap between two places that are not small. In a product
    of tubes, what is left out and what is rounded is as large as the places are, and that of x^2,
    - 2 x y, and y^2 adds up. The tube of x - y is found first, and there x and y cancel. Its square
    is then as small as it should be.

    **Why this is right.** A gap is a number that the unknowns make, so it is in the tube that their
    tubes give. And a formula with gaps in it is the one it stands for, as putting each gap back
    gives the same polynomial.
    """

    each: list[Polynomial]
    changes: list[Polynomial]
    """How fast each atom changes, where a gap is numbered after all atoms."""
    of: list[Polynomial]
    """What each root is of, and what each one over something is over."""

    def beside(self, tubes: Sequence[Tube], most: Sequence[int]) -> list[Tube]:
        """The tubes of all atoms, and after them that of each gap."""
        return [*tubes, *(_value(gap, tubes, most) for gap in self.each)]

    def made_of(self, atom: int) -> set[int]:
        """All atoms that have to be known first, also those in a gap."""
        first = len(self.of)
        found = _atoms_in(self.of[atom])
        return {one for one in found if one < first}.union(
            *(_atoms_in(self.each[one - first]) for one in found if one >= first)
        )


def _read_gaps(s: Statement, data: Json, changes: list[Polynomial]) -> _Gaps:
    """The gaps of a certificate, if it has any, and the formulas that it writes with them."""
    n, of = len(s.atoms), [what.of for what in s.atoms]
    if "gaps" not in data:
        return _Gaps([], changes, of)
    each = [_polynomial(one, n) for one in data["gaps"]["each"]]
    for gap in each:
        _ask(all(s.atoms[a].kind == "unknown" for a in _atoms_in(gap)), "a gap is of unknowns only")
    back = {n + at: gap for at, gap in enumerate(each)}

    def read(written: Json, meant: list[Polynomial]) -> list[Polynomial]:
        found = [_polynomial(one, n + len(each)) for one in written]
        _ask(len(found) == n, "each atom needs a formula")
        for one, known in zip(found, meant, strict=True):
            _ask(_put_atoms(one, back, keep=True) == known, "a gap does not stand for what it is")
        return found

    return _Gaps(each, read(data["gaps"]["rates"], changes), read(data["gaps"]["of"], of))


def _turned(
    s: Statement,
    old: Sequence[Tube],
    new: Sequence[Tube],
    back: Json,
    close: _Gaps,
    most: Sequence[int],
) -> None:
    """Whether new tubes hold all that old ones do, with new errors e1, e2, ... in place of the old.

    These are the last of s1, s2, ..., one for each unknown x that moves. In its new tube, x is A
    + the sum of B e, with numbers B and with no e in A. Any numbers C are given in `back`. Let w be
    x - A, which the old tube knows, and take for e the sum of C w. Two things are left to show:

    - Each e is from -1 to 1.
    - x is as near to A + B e as its tube says. That is w - B C w, so it is small if C undoes B.

    Each derived atom then needs a fresh bound, as at the start.
    """
    one, first = old[0].one, 1 + most[2]
    moving = sorted(s.rates)
    _ask(
        len(back) == len(moving) == len(_any(old[0])) - first, "there is no error for each unknown"
    )
    _ask(all(len(row) == len(moving) for row in back), "a number is missing")
    _ask(all(type(number) is int for row in back for number in row), "a number is inexact")
    left: list[Tube] = []
    times: list[list[int]] = []
    for atom, (tube, what) in enumerate(zip(new, s.atoms, strict=True)):
        plain = {powers: number for powers, number in tube.terms.items() if not any(powers[first:])}
        if what.kind != "unknown":
            continue
        gap = old[atom].plus(Tube(plain, 0, one), -1)
        rest = {powers: number for powers, number in tube.terms.items() if powers not in plain}
        if atom in s.rates:
            _ask(all(sum(powers) == 1 for powers in rest), "an error is not alone")
            alone = [
                tuple(int(n == at) for n in range(len(_any(tube))))
                for at in range(first, first + len(moving))
            ]
            times.append([rest.get(powers, 0) for powers in alone])
            left.append(gap)
        else:
            _ask(not rest, "what never changes has no error that turns")
            _ask(gap.size() + gap.off <= tube.off, "a step does not begin where one ended")
    for row in back:
        error = Tube({}, 0, one)
        for number, gap in zip(row, left, strict=True):
            error = error.plus(gap, number)
        _ask(error.size() + error.off <= one * one, "an error is more than 1")
    for at, atom in enumerate(moving):
        missed = 0
        for n, gap in enumerate(left):
            # What B C is off from 1 here, or from 0.
            product = sum(b * row[n] for b, row in zip(times[at], back, strict=True))
            missed += abs(one * one * (at == n) - product) * (gap.size() + gap.off)
        _ask(missed <= new[atom].off * one * one, "a tube does not hold the one before it")
    beside = close.beside(new, most)
    for atom, what in enumerate(s.atoms):
        _ask(what.kind in ("unknown", "root", "inverse", "exp", "log"), "a reach has no wave")
        if what.kind != "unknown":
            _solves(what.kind, close.of[atom], new[atom], beside, most)


def _check_log_tubes(
    atoms: Sequence[Atom],
    formulas: Sequence[Polynomial],
    tubes: Sequence[Tube],
    most: Sequence[int],
) -> None:
    for atom, of in zip(atoms, formulas, strict=True):
        if atom.kind == "log":
            _ask(_value(of, tubes, most).least() > 0, "a log argument may be zero or negative")


def _dyadic_interval(low: Fraction, high: Fraction, one: int) -> Interval:
    return Fraction(floor(low * one), one), Fraction(ceil(high * one), one)


def _exp_point(x: Fraction, one: int) -> Interval:
    """Enclose exp(x) using its positive Taylor series on [0, 1/2], then square."""
    _ask(x <= 1024, "an exponential argument is too large to follow")
    if x <= -one.bit_length():
        # e > 2, so this is smaller than one grid unit.
        return Fraction(0), Fraction(1, one)
    y = abs(x)
    shifts = max(0, y.numerator.bit_length() - y.denominator.bit_length() + 2)
    y /= 1 << shifts
    fine = one << (shifts + 8)
    a, b = _dyadic_interval(y, y, fine)
    low = high = term_low = term_high = Fraction(1)
    n = 0
    while term_high > Fraction(1, fine):
        n += 1
        term_low, term_high = _dyadic_interval(term_low * a / n, term_high * b / n, fine)
        low, high = low + term_low, high + term_high
    # The next term and the rest sum to at most the last term: b <= 1/2.
    high += term_high
    for _ in range(shifts):
        low, high = _dyadic_interval(low * low, high * high, fine)
    if x < 0:
        low, high = 1 / high, 1 / low
    return _dyadic_interval(low, high, one)


def _log_unit(x: Fraction, one: int) -> Interval:
    """Enclose log(x) for 1 <= x <= 2 by the odd series in (x - 1)/(x + 1)."""
    z = (x - 1) / (x + 1)
    a, b = _dyadic_interval(z, z, one)
    low = high = Fraction(0)
    power_low, power_high = a, b
    n = 1
    while power_high > Fraction(1, one):
        low, high = low + 2 * power_low / n, high + 2 * power_high / n
        power_low, power_high = _dyadic_interval(power_low * a * a, power_high * b * b, one)
        n += 2
    # b <= 1/2, so 2 times the first omitted power times 4/3 bounds the tail.
    return low, high + 3 * power_high


def _log_point(x: Fraction, one: int) -> Interval:
    """Enclose log(x) by scaling to [1, 2] and bounding log(2) by the same series."""
    _ask(x > 0, "a log argument may be zero or negative")
    shift = x.numerator.bit_length() - x.denominator.bit_length()
    y = x / (1 << shift) if shift >= 0 else x * (1 << -shift)
    if y < 1:
        shift, y = shift - 1, 2 * y
    fine = one << (abs(shift).bit_length() + 8)
    low, high = _log_unit(y, fine)
    if shift:
        a, b = _scaled(_log_unit(Fraction(2), fine), Fraction(shift))
        low, high = low + a, high + b
    return _dyadic_interval(low, high, one)


def _elementary_tube(kind: str, of: Tube, most: Sequence[int]) -> Tube:
    """Compose a tube with exp or log using Taylor at its polynomial's constant term.

    The argument's width propagates through tube arithmetic. Ignored powers, coefficient
    intervals and rounding add to the width, as does a Lagrange bound on the Taylor tail.
    """
    one = of.one
    zero = (0,) * len(_any(of))
    middle = Fraction(of.terms.get(zero, 0), one)
    delta = of.plus(Tube({zero: -of.terms.get(zero, 0)}, 0, one))
    low = min(middle, Fraction(of.least(), one))
    high = max(middle, Fraction(-Tube({}, 0, one).plus(of, -1).least(), one))
    radius = max(middle - low, high - middle)
    degree = min(most[1], 10)
    if kind == "exp":
        at = _exp_point(middle, one)
        coefficients = [_scaled(at, Fraction(1, factorial(n))) for n in range(degree + 1)]
        tail = _exp_point(high, one)[1] * radius ** (degree + 1) / factorial(degree + 1)
    else:
        _ask(low > 0, "a log argument may be zero or negative")
        # On a positive interval the log is increasing. A constant model is tighter when
        # the Taylor tail around the polynomial's center covers the entire range many times.
        if radius >= low:
            a, b = _log_point(low, one)[0], _log_point(high, one)[1]
            center = round((a + b) * one / 2)
            return Tube({zero: center}, ceil(max(center - a * one, b * one - center)), one)
        coefficients = [_log_point(middle, one)]
        for n in range(1, degree + 1):
            c = Fraction((-1) ** (n - 1), n) / middle**n
            coefficients.append((c, c))
        tail = (radius / low) ** (degree + 1) / (degree + 1)
    result = Tube({zero: 0}, 0, one)
    for a, b in reversed(coefficients):
        center = round((a + b) * one / 2)
        width = ceil(max(center - a * one, b * one - center))
        result = result.times(delta, most).plus(Tube({zero: center}, width, one))
    return Tube(result.terms, result.off + ceil(tail * one), one)


def _solves(
    kind: str, formula: Polynomial, tube: Tube, tubes: Sequence[Tube], most: Sequence[int]
) -> None:
    """Whether the tube of a derived atom holds it, if the others are right.

    It has to solve its equation nearly, and then is near the right number: for i = 1 / D and a
    guess g, |i - g| is |1 - g D| / |D|. For r = sqrt(p) and a guess g > 0, |r - g| is |p - g^2|
    over r + g.
    """
    one = tube.one
    guess, of = Tube(tube.terms, 0, one), _value(formula, tubes, most)
    if kind in ("exp", "log"):
        gap = _elementary_tube(kind, of, most).plus(guess, -1)
        _ask(gap.size() + gap.off <= tube.off, "a tube misses what it is for")
        return
    _ask(kind in ("root", "inverse"), "an unsupported atom has a tube")
    if kind == "inverse":
        below = max(of.least(), Tube({}, 0, one).plus(of, -1).least())
        gap = guess.times(of, most).plus(Tube({(0,) * len(_any(tube)): one}, 0, one), -1)
    else:
        below = guess.least()
        _ask(of.least() >= 0, "a root may be of a number below zero")
        gap = guess.times(guess, most).plus(of, -1)
    _ask(below > 0, "a formula may have no value")
    _ask((gap.size() + gap.off) * one <= tube.off * below, "a tube misses what it is for")


def _check_start(s: Statement, tubes: Sequence[Tube], close: _Gaps, most: Sequence[int]) -> None:
    """Whether the tubes hold all that the start allows.

    Each unknown is between two numbers, with an s of its own for where, or is said to be equal to a
    formula in others. See `_solves` for derived atoms.
    """
    known = [*s.given, *s.start]
    beside = close.beside(tubes, most)
    taken: set[int] = set()
    settled: set[int] = set()
    waiting = [atom for atom, what in enumerate(s.atoms)]
    while waiting:
        left = []
        for atom in waiting:
            what, tube = s.atoms[atom], tubes[atom]
            _ask(what.kind in ("unknown", "root", "inverse", "exp", "log"), "a reach has no wave")
            if what.kind != "unknown":
                if not close.made_of(atom) <= settled:
                    left.append(atom)
                    continue
                _solves(what.kind, close.of[atom], tube, beside, most)
            elif not _starts_at(atom, known, tubes, settled, taken, most):
                left.append(atom)
                continue
            settled.add(atom)
        _ask(len(left) < len(waiting), "nothing says where an unknown starts")
        waiting = left


def _any(tube: Tube) -> tuple[int, ...]:
    return next(iter(tube.terms))


def _starts_at(
    atom: int,
    known: Sequence[Claim],
    tubes: Sequence[Tube],
    settled: set[int],
    taken: set[int],
    most: Sequence[int],
) -> bool:
    """Whether what is known of the start puts an unknown in its tube."""
    tube, alone = tubes[atom], ((atom, 1),)
    low: list[Fraction] = []
    high: list[Fraction] = []
    for kind, of in known:
        times = of.get(alone, Fraction(0))
        rest = (
            {monomial: -number / times for monomial, number in of.items() if monomial != alone}
            if times
            else {}
        )
        if not times or atom in _atoms_in(rest):
            continue
        if kind == "==" and _atoms_in(rest) and _atoms_in(rest) <= settled:
            gap = _value(rest, tubes, most).plus(Tube(tube.terms, 0, tube.one), -1)
            if gap.size() + gap.off <= tube.off:
                return True
        if not _atoms_in(rest) and kind != "!=":
            number = rest.get((), Fraction(0))
            low += [number] if kind == "==" or times > 0 else []
            high += [number] if kind == "==" or times < 0 else []
    if not low or not high:
        return False
    least, largest = max(low) * tube.one, min(high) * tube.one
    used = [powers for powers, number in tube.terms.items() if number and any(powers)]
    middle = sum(number for powers, number in tube.terms.items() if not any(powers))
    wide = 0
    if used:
        # middle + wide s, where no other unknown has this s.
        _ask(len(used) == 1 and sum(used[0]) == 1 and not used[0][0], "a start is not a box")
        at = used[0].index(1)
        _ask(at not in taken, "two unknowns start at places that depend on each other")
        taken.add(at)
        wide = abs(tube.terms[used[0]])
    inside = middle - wide - tube.off <= least and largest <= middle + wide + tube.off
    _ask(inside, "a tube does not hold all of the start")
    return True


# --- A motion enclosed in boxes. ---

_MOST_POWER = 64
Interval = tuple[Fraction, Fraction]


def _fraction(text: Json, why: str) -> Fraction:
    """An exact number, written as a whole number or a fraction of two. Nothing else is read."""
    _ask(isinstance(text, str) and re.fullmatch(r"-?[0-9]+(/[0-9]+)?", text) is not None, why)
    _ask(not text.endswith("/0"), why)
    return Fraction(text)


def _rational_log_bounds(x: Fraction) -> Interval:
    """Enclose the log of a positive rational using log(x) = log(m) + k log(2)."""
    if x == 1:
        return Fraction(0), Fraction(0)
    k = x.numerator.bit_length() - x.denominator.bit_length()
    reduced = x * Fraction(2) ** -k
    if reduced < 1:
        reduced *= 2
        k -= 1
    low, high = _log_series_bounds(reduced)
    two_low, two_high = _log_series_bounds(Fraction(2))
    return (
        low + k * (two_low if k >= 0 else two_high),
        high + k * (two_high if k >= 0 else two_low),
    )


def _log_series_bounds(argument: Fraction) -> Interval:
    """Enclose log of a rational from 1 to 2, via the series for twice atanh(z)."""
    scale = 2**160
    z = (argument - 1) / (argument + 1)
    power = int(z * scale)
    square = int(z**2 * scale)
    total = 0
    for n in range(48):
        total += power // (2 * n + 1)
        power = power * square // scale
    # 0 <= z <= 1/3. Each power loses less than 3 units: the previous loss is
    # divided by at least 9, and rounding the square and product costs less than 2.
    # The term division loses less than one more unit. The geometric tail of
    # twice the series is at most 2 * (1/3)^97 / (1 - 1/9) < 2^-151.
    return Fraction(2 * total, scale), Fraction(2 * total + 2 * 48 * 4 + 512, scale)


def _scaled(a: Interval, number: Fraction) -> Interval:
    one, two = a[0] * number, a[1] * number
    return (min(one, two), max(one, two))


def _times_interval(a: Interval, b: Interval) -> Interval:
    products = [x * y for x in a for y in b]
    return (min(products), max(products))


def _power_interval(a: Interval, power: int) -> Interval:
    """All powers that a number in the interval may have, as tight as an interval can be."""
    low, high = a[0] ** power, a[1] ** power
    if power % 2 == 0 and a[0] < 0 < a[1]:
        return (Fraction(0), max(low, high))
    if power % 2 == 0 and a[1] <= 0:
        return (high, low)
    return (low, high)


def _interval_of(
    a: Polynomial, box: dict[int, Interval], *, most_power: int | None = _MOST_POWER
) -> Interval:
    """An interval that holds the formula at every point of the box. It may be wider than needed."""
    low = high = Fraction(0)
    for monomial, number in a.items():
        part: Interval = (Fraction(1), Fraction(1))
        for atom, power in monomial:
            _ask(most_power is None or power <= most_power, "a power is too high to be followed")
            part = _times_interval(part, _power_interval(box[atom], power))
        part = _scaled(part, number)
        low, high = low + part[0], high + part[1]
    return (low, high)


def _derivative(a: Polynomial, atom: int) -> Polynomial:
    found: Polynomial = {}
    for monomial, number in a.items():
        powers = dict(monomial)
        power = powers.get(atom, 0)
        if power:
            powers[atom] = power - 1
            rest = tuple(sorted((n, p) for n, p in powers.items() if p))
            found[rest] = found.get(rest, Fraction(0)) + number * power
    return {monomial: number for monomial, number in found.items() if number}


def _flow_derivatives(
    atoms: Sequence[Atom], rates: dict[int, Polynomial]
) -> tuple[dict[int, dict[int, Polynomial]], dict[int, Polynomial]]:
    """The Jacobian and the derivative of each rate along the solution."""
    partials = {
        n: {k: _change(atoms, rate, {k: _number(1)}, set()) for k in rates}
        for n, rate in rates.items()
    }
    second = {n: _change(atoms, rate, rates, set()) for n, rate in rates.items()}
    return partials, second


def _flow_box(atoms: Sequence[Atom], box: dict[int, Interval]) -> dict[int, Interval]:
    """Extend a state box with independent bounds on its derived atoms."""
    found = dict(box)
    for n, atom in enumerate(atoms):
        if atom.kind == "unknown":
            continue
        low, high = _interval_of(atom.of, found, most_power=_MOST_POWER)
        if atom.kind == "inverse":
            _ask(low > 0 or high < 0, "a denominator may be zero")
            found[n] = (1 / high, 1 / low)
        else:
            _ask(atom.kind in ("exp", "log"), "a rate uses an unsupported function")
            point = _exp_point if atom.kind == "exp" else _log_point
            found[n] = (point(low, 1 << 96)[0], point(high, 1 << 96)[1])
    return found


def _check_encloses(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """A motion from an exact start, in boxes that are shown to hold it: Picard and Lindelof.

    Every state variable begins at one exact number. Rates are smooth where their exp, log and
    reciprocal atoms have values. Each step has a time h above 0 and a box B, with a part for
    each unknown that changes. Derived atoms must be defined throughout B. Let S be where the
    step begins: the exact start for the first step, and the previous step's end after that.
    Let F hold each rate at every point of B, and L be the greatest,
    over the unknowns, of the sum over the unknowns that change of the largest size of the slope of
    its rate in that one, as far as B goes. All of it is worked out here, with whole numbers, by
    intervals. The checker asks:

    1. S is in B.
    2. For each unknown, S plus h times F, and S itself, are in B. So the map that takes a path x
       in B to `y + integral of the rates of x`, from 0 to t, takes it to a path in B, for each
       place y in S and each t from 0 to h.
    3. h L is below 1. Each rate is smooth on B, so by the mean value theorem it
       changes by at most L times the largest change of a place. So that map shrinks the distance
       between paths, in the largest distance of a place, by h L, and by Banach it has one fixed
       path. That path is a solution from y that is in B for all of the step.
    4. The rates are smooth on their domain, so two solutions that meet are one from there on,
       and no other solution begins at y. The solutions of the steps join, as each step ends
       in the S of the next. So there is one solution from the start, for the sum of the times,
       which has to be
       the `time` that is said. At the end of a step it is in S plus h F, and in B: that is its end.

    `goal` is each claim true of the last end, and `always` each claim true of all of the boxes
    together, each as far as an interval for its formula shows. Nothing is said of the time
    between, or of the place at it, but that it is in the box of its step. `joined` may use an
    enclosure as its first temporal link: its `goal` and `always` are known at the certified
    endpoint, but `always` is not carried beyond that endpoint.
    """
    _ask(not (s.given or s.throughout or s.limits or s.each or s.large or s.varies), "not for this")
    _ask(
        all(a.kind in ("unknown", "inverse", "exp", "log") for a in s.atoms),
        "a rate uses an unsupported function",
    )
    unknowns = {n for n, atom in enumerate(s.atoms) if atom.kind == "unknown"}
    moving = sorted(s.rates)
    _ask(
        all(
            s.atoms[atom].above is None
            and s.atoms[atom].below is None
            and s.atoms[atom].range is None
            for atom in moving
        ),
        "a moving unknown has no bound of its own",
    )
    _ask(bool(moving), "nothing moves")
    _ask(unknowns == s.fixed | s.rates.keys(), "an unknown has no rate or start")
    value = _starts(s)
    for atom in s.fixed:
        one = s.atoms[atom]
        start = value[atom]
        _ask(one.above is None or start > one.above, "a fixed start is not above its bound")
        _ask(one.below is None or start < one.below, "a fixed start is not below its bound")
        _ask(
            one.range is None or one.range[0] <= start <= one.range[1],
            "a fixed start is outside its range",
        )
    for polynomial in [*s.rates.values(), *(of for _, of in [*s.goal, *s.always])]:
        _ask(all(p <= _MOST_POWER for m in polynomial for _, p in m), "a power is too high")
    _ask(all(kind in (">", ">=") for kind, _ in [*s.goal, *s.always]), "a claim is not a bound")
    _ask(
        all(_atoms_in(of) <= unknowns for _, of in [*s.goal, *s.always]),
        "a bound needs a polynomial",
    )
    steps = data["steps"]
    _ask(isinstance(steps, (list, _StreamSteps)) and bool(steps), "there are no steps")
    partials, second = _flow_derivatives(s.atoms, s.rates)
    place: dict[int, Interval] = {atom: (value[atom], value[atom]) for atom in value}
    hull = dict(place)
    elapsed = Fraction(0)
    for step in steps:
        h = _fraction(step["time"], "a time is not an exact number")
        _ask(h > 0, "a step does not take time")
        corners = step["box"]
        _ask(isinstance(corners, list) and len(corners) == len(moving), "a box is of other size")
        box = dict(place)
        for atom, pair in zip(moving, corners, strict=True):
            _ask(isinstance(pair, list) and len(pair) == 2, "a part of a box is not two numbers")
            low = _fraction(pair[0], "a bound is not an exact number")
            high = _fraction(pair[1], "a bound is not an exact number")
            _ask(low <= high, "a box has its ends the wrong way round")
            box[atom] = (low, high)
        extended = _flow_box(s.atoms, box)
        rates = {atom: _interval_of(s.rates[atom], extended) for atom in moving}
        for atom in moving:
            low, high = place[atom]
            _ask(box[atom][0] <= low and high <= box[atom][1], "a step does not begin in its box")
            _ask(
                low + h * min(Fraction(0), rates[atom][0]) >= box[atom][0]
                and high + h * max(Fraction(0), rates[atom][1]) <= box[atom][1],
                "a path may leave the box in a step",
            )
        most = max(
            sum(
                max(abs(end) for end in _interval_of(partials[one][other], extended))
                for other in moving
            )
            for one in moving
        )
        _ask(h * most < 1, "the step is too long for the law to be followed with the box")
        worked = _end_of_step(s.rates, second, place, box, rates, h, atoms=s.atoms)
        _ask(worked is not None, "a step ends in no place")
        assert worked is not None
        ends = step["end"]
        _ask(isinstance(ends, list) and len(ends) == len(moving), "an end is of other size")
        end = dict(place)
        for atom, pair in zip(moving, ends, strict=True):
            _ask(isinstance(pair, list) and len(pair) == 2, "a part of an end is not two numbers")
            low = _fraction(pair[0], "a bound is not an exact number")
            high = _fraction(pair[1], "a bound is not an exact number")
            _ask(low <= worked[atom][0] and worked[atom][1] <= high, "an end is too narrow")
            end[atom] = (low, high)
        for atom in moving:
            hull[atom] = (min(hull[atom][0], box[atom][0]), max(hull[atom][1], box[atom][1]))
        place, elapsed = end, elapsed + h
    _ask(elapsed == s.time, "the steps take another time than the one that is said")
    for claims, where in ((s.goal, place), (s.always, hull)):
        for kind, of in claims:
            low = _interval_of(of, where)[0]
            _ask(low > 0 or (kind == ">=" and low >= 0), "a claim is not shown by the boxes")
    s.sure = True


def _end_of_step(
    rates: dict[int, Polynomial],
    second: dict[int, Polynomial],
    place: dict[int, Interval],
    box: dict[int, Interval],
    speeds: dict[int, Interval],
    h: Fraction,
    *,
    atoms: Sequence[Atom] = (),
) -> dict[int, Interval] | None:
    """Where a step ends, if it begins in `place` and the path is in `box`. None if nowhere.

    Say x is the path and y its place at the start, in `place`. Then x(h) is y plus h times what x
    changes by, on average. That is in y plus h times `speeds`, which hold the rates in all of
    `box`. And x(h) is y + h x'(0) + (the integral from 0 to h of (h - s) x''(s) ds) by Taylor,
    where x'(0) is the rate at y, and x'' is the change of the rate along the path, which is in
    `box` as well. The integral of h - s is h^2 / 2. So x(h) is in y + h (the rate at y) + h^2 / 2
    times the change. Each is shown by an interval, and x(h) is in all of them and in `box`.
    """
    end = dict(place)
    initial, extended = _flow_box(atoms, place), _flow_box(atoms, box)
    for atom in rates:
        low = max(box[atom][0], place[atom][0] + h * speeds[atom][0])
        high = min(box[atom][1], place[atom][1] + h * speeds[atom][1])
        here = _interval_of(rates[atom], initial)
        bend = _interval_of(second[atom], extended)
        low = max(low, place[atom][0] + h * here[0] + h * h / 2 * bend[0])
        high = min(high, place[atom][1] + h * here[1] + h * h / 2 * bend[1])
        if low > high:
            return None
        end[atom] = (low, high)
    return end


def _starts(s: Statement) -> dict[int, Fraction]:
    """The number at which each unknown begins. All of `start` has to say that, and nothing more."""
    found: dict[int, Fraction] = {}
    for kind, of in s.start:
        atoms = _atoms_in(of)
        _ask(kind == "==" and len(atoms) == 1, "the start is not one number for each unknown")
        [atom] = atoms
        alone = ((atom, 1),)
        _ask(set(of) <= {(), alone}, "the start is not one number for each unknown")
        _ask(atom not in found, "an unknown begins at two numbers")
        found[atom] = -of.get((), Fraction(0)) / of[alone]
    _ask(
        found.keys() == {n for n, atom in enumerate(s.atoms) if atom.kind == "unknown"},
        "an unknown has no start",
    )
    return found


# --- A motion that is regular at a singular point. ---


def _read_emergence(data: Json, atoms: Sequence[Atom]) -> Emergence:
    """Read the clock, the series, the boxes, and the remainders of an "emerges" statement."""
    n = len(atoms)

    def atom_of(number: Json) -> int:
        _ask(type(number) is int and 0 <= number < n, "there is no such unknown")
        _ask(atoms[number].kind == "unknown", "only an unknown moves or is a remainder")
        return int(number)

    clock = atom_of(data.get("clock"))
    until = _fraction(data.get("until"), "the end is not an exact number")
    _ask(until > 0, "the clock does not go above 0")
    pairs = data.get("series")
    _ask(isinstance(pairs, list), "the series are not a list")
    series: dict[int, Polynomial] = {}
    for pair in pairs:
        _ask(isinstance(pair, list) and len(pair) == 2, "a series is an unknown and a formula")
        atom = atom_of(pair[0])
        _ask(atom not in series, "an unknown has two series")
        series[atom] = _polynomial(pair[1], n)
    errors = data.get("errors")
    _ask(isinstance(errors, list), "the errors are not a list")
    orders: dict[int, int] = {}
    boxes: dict[int, tuple[Fraction, Fraction]] = {}
    for one in errors:
        _ask(isinstance(one, list) and len(one) == 4, "an error has an unknown, order, and box")
        atom = atom_of(one[0])
        _ask(atom not in orders, "an unknown has two errors")
        _ask(type(one[1]) is int and 1 <= one[1] <= 1000, "an order is a whole number")
        low = _fraction(one[2], "a bound is not an exact number")
        high = _fraction(one[3], "a bound is not an exact number")
        _ask(low < high, "a box has no width, or its ends are the wrong way round")
        orders[atom], boxes[atom] = one[1], (low, high)
    remainders: dict[int, int] = {}
    for pair in data.get("remainders", []):
        _ask(isinstance(pair, list) and len(pair) == 2, "a remainder is two unknowns")
        moved = atom_of(pair[0])
        _ask(moved not in remainders, "an unknown has two remainders")
        remainders[moved] = atom_of(pair[1])
    return Emergence(clock, until, series, orders, boxes, remainders)


def _lowest(a: Polynomial, atom: int) -> int:
    """The lowest power of an atom in a polynomial that is not 0."""
    return min(dict(monomial).get(atom, 0) for monomial in a)


def _lifted(a: Polynomial, atom: int, power: int) -> Polynomial:
    """A polynomial divided by a power of an atom that every term has."""
    found: Polynomial = {}
    for monomial, number in a.items():
        powers = dict(monomial)
        powers[atom] = powers.get(atom, 0) - power
        found[tuple(sorted((x, p) for x, p in powers.items() if p))] = number
    return found


def _put_in(a: Polynomial, to: Mapping[int, Polynomial]) -> Polynomial:
    """A polynomial with a formula for some of its atoms, all put in at once."""
    total: Polynomial = {}
    for monomial, number in a.items():
        term = _number(number)
        rest = []
        for atom, power in monomial:
            if atom in to:
                term = _times(term, _power(to[atom], power))
            else:
                rest.append((atom, power))
        total = _add(total, _times(term, {tuple(rest): Fraction(1)}))
    return total


def _over_one_denominator(
    atoms: Sequence[Atom], a: Polynomial, to: Mapping[int, Polynomial]
) -> tuple[Polynomial, list[tuple[Polynomial, int]]]:
    """A formula with each atom in `to` put in, as a polynomial over a product of powers.

    The atoms that are one over a polynomial are taken out: with D = the polynomial of each, and
    J the highest power of its atom that the formula has, the formula is the first polynomial
    divided by the product of the powers D^J that come second. Each D has `to` put into it.
    """
    inverse = sorted(atom for atom in _atoms_in(a) if atoms[atom].kind == "inverse")
    for atom in inverse:
        _ask(
            all(atoms[x].kind == "unknown" for x in _atoms_in(atoms[atom].of)),
            "a denominator is of plain unknowns",
        )
    most = {atom: max(dict(monomial).get(atom, 0) for monomial in a) for atom in inverse}
    bottoms = {atom: _put_in(atoms[atom].of, to) for atom in inverse}
    _ask(all(bottoms.values()), "a denominator is 0")
    top: Polynomial = {}
    for monomial, number in a.items():
        powers = dict(monomial)
        term = _put_in({tuple((x, p) for x, p in monomial if x not in most): number}, to)
        for atom in inverse:
            term = _times(term, _power(bottoms[atom], most[atom] - powers.get(atom, 0)))
        top = _add(top, term)
    return top, [(bottoms[atom], most[atom]) for atom in inverse]


def _centred(a: Polynomial, box: Mapping[int, Interval], keep: Container[int] = ()) -> Interval:
    """An interval that holds a polynomial on a box, with each wide side taken about its middle.

    A number between two ends is its middle plus a number from minus to plus half the width. The
    polynomial is worked out again so, so that what a number makes of itself cancels before it is
    bounded, as 2x - 2x does, and the width that is left is the one that the formula really has.
    """
    moved: dict[int, Polynomial] = {}
    narrow: dict[int, Interval] = {}
    for atom, (low, high) in box.items():
        if atom in keep or low == high:
            narrow[atom] = (low, high)
        else:
            moved[atom] = _add(_number((low + high) / 2), _atom(atom))
            narrow[atom] = ((low - high) / 2, (high - low) / 2)
    return _interval_of(_put_in(a, moved), narrow, most_power=None)


def _pulled(
    atoms: Sequence[Atom],
    a: Polynomial,
    to: Mapping[int, Polynomial],
    clock: int,
    box: Mapping[int, Interval],
    minus: Polynomial | None = None,
) -> tuple[int | None, Interval]:
    """A formula, less a polynomial, as a power of the clock times a number in an interval.

    `to` is put into the formula first. The power is the lowest one that the top of the fraction
    has, less those of its denominators. The interval holds what is left, at each point of the box,
    where the clock goes from 0. It is the power None, with the interval 0, if there is nothing
    left. A denominator that may be 0 after its power of the clock is taken out is refused.
    """
    top, bottoms = _over_one_denominator(atoms, a, to)
    if minus is not None:
        whole = _number(1)
        for bottom, power in bottoms:
            whole = _times(whole, _power(bottom, power))
        top = _add(top, _times(minus, whole), -1)
    if not top:
        return None, (Fraction(0), Fraction(0))
    low = _lowest(top, clock)
    below: Interval = (Fraction(1), Fraction(1))
    for bottom, power in bottoms:
        least = _lowest(bottom, clock)
        low -= power * least
        lifted = _centred(_lifted(bottom, clock, least), box, (clock,))
        below = _times_interval(below, _power_interval(lifted, power))
    _ask(below[0] > 0 or below[1] < 0, "a denominator may be 0 near the singular point")
    above = _centred(_lifted(top, clock, _lowest(top, clock)), box, (clock,))
    return low, _times_interval(above, (1 / below[1], 1 / below[0]))


def _bounds_of_numbers(
    atoms: Sequence[Atom], given: Sequence[Claim], numbers: Iterable[int]
) -> dict[int, Interval]:
    """The ends between which each unknown that never changes is, as the givens say plainly."""
    wanted = set(numbers)
    low: dict[int, Fraction] = {}
    high: dict[int, Fraction] = {}
    for atom in wanted:
        one = atoms[atom]
        if one.above is not None:
            low[atom] = max(low.get(atom, one.above), one.above)
        if one.below is not None:
            high[atom] = min(high.get(atom, one.below), one.below)
        if one.range is not None:
            low[atom] = max(low.get(atom, one.range[0]), one.range[0])
            high[atom] = min(high.get(atom, one.range[1]), one.range[1])
    for kind, of in given:
        names = _atoms_in(of)
        if len(names) != 1:
            continue
        [atom] = names
        alone = ((atom, 1),)
        if atom not in wanted or not set(of) <= {(), alone} or alone not in of:
            continue
        value = -of.get((), Fraction(0)) / of[alone]
        if kind == "==" or (kind in (">", ">=") and of[alone] > 0):
            low[atom] = max(low.get(atom, value), value)
        if kind == "==" or (kind in (">", ">=") and of[alone] < 0):
            high[atom] = min(high.get(atom, value), value)
    _ask(low.keys() >= wanted and high.keys() >= wanted, "a number has no two ends")
    return {atom: (low[atom], high[atom]) for atom in wanted}


@dataclass
class Emerged:
    """What the series and boxes of a motion come to when they are put into its rates."""

    images: dict[int, tuple[int | None, Interval]]
    """For each unknown that moves: the power of the clock that its rate leaves over, and the
    interval that holds the rest."""
    slopes: dict[tuple[int, int], tuple[int, Fraction]]
    """For each pair of unknowns that move: the power of the clock in how much the rate of one
    changes with the other, and the greatest size of the rest."""


def _emerged(
    atoms: Sequence[Atom],
    rates: Mapping[int, Polynomial],
    e: Emergence,
    numbers: Mapping[int, Interval],
) -> Emerged:
    """Put each series and its box into the rates, and bound what is left, as `_check_emerges` says.

    A number z that moves is its series plus c^order times a number `u` in its box, where c is
    the clock, so the atom of z stands for u from here on. Put into a rate, and less the rate of
    the series, what is left is c^p times a number in an interval. The same is done to how much
    each rate changes with each other unknown, which is c^s times a number.
    """
    moving = sorted(e.series)
    to = {
        z: _add(e.series[z], _times({((e.clock, e.orders[z]),): Fraction(1)}, _atom(z)))
        for z in moving
    }
    box: dict[int, Interval] = {e.clock: (Fraction(0), e.until), **numbers}
    box.update({z: e.boxes[z] for z in moving})
    images: dict[int, tuple[int | None, Interval]] = {}
    slopes: dict[tuple[int, int], tuple[int, Fraction]] = {}
    for z in moving:
        speed = _derivative(e.series[z], e.clock)
        images[z] = _pulled(atoms, rates[z], to, e.clock, box, speed)
        for other in moving:
            change = _change(atoms, rates[z], {other: _number(1)}, set())
            if not change:
                continue
            power, size = _pulled(atoms, change, to, e.clock, box)
            if power is not None:
                slopes[z, other] = (power, max(abs(size[0]), abs(size[1])))
    return Emerged(images, slopes)


def _end_of_emergence(e: Emergence, found: Emerged) -> dict[int, Interval]:
    """What is left of each number over its series at the end: `until^(p + 1) / (p + 1)` times
    the interval of what is left of its rate, if that is c^p times it."""
    ends: dict[int, Interval] = {}
    for z, (power, size) in found.images.items():
        if power is None:
            ends[z] = (Fraction(0), Fraction(0))
        else:
            scale = e.until ** (power + 1) / (power + 1)
            ends[z] = (scale * size[0], scale * size[1])
    return ends


def _check_emerges(s: Statement, data: Json, before: Sequence[Statement]) -> None:
    """The one motion that is regular at a singular point, by a contraction on what is left over.

    The clock c begins at 0, where some rate has a denominator that is 0. Each other unknown z that
    moves is written z = M + c^j u, where M is the series that the statement gives, j its order,
    and u a function that has a box [a, b] to be in. Where c is above 0 the rates are those of the
    motion, so z solves them if and only if u is a fixed point of

        (T u)(c) = c^(-j) times the integral from 0 to c of (rate of z at M + s^j u) - M'(s) ds.

    The checker puts M + c^j u into each rate, less M', and works out each denominator and
    numerator as polynomials. `_pulled` takes the lowest power c^p out of both, and bounds what is
    left over the box with an interval, which is where c is from 0 to `until`, each number that
    never changes is in the box that its givens give it, and each u in its box. What it bounds does
    not have a denominator that is 0. The rest are asks, with c^p times R standing for the
    integrand, and h = p + 1 - j:

    1. h is not below 0. Then (T u)(c) is c^h / (p + 1) times a number of the hull of R, and so is
       in the box for each c, if the hull of 0 and `until`^h / (p + 1) times R is. So T takes paths
       in the boxes to paths in them, and is continuous at 0, where it is R(0, u(0)) / (p + 1) if
       h is 0 and 0 if h is above 0.
    2. The slopes. How much the rate of z changes with another number w is c^s times a number of
       size at most S, so the part of (T u) that is from w changes at most c^(s + k + 1 - j) S / (s
       + k + 1) times the greatest distance of u_w, where k is the order of w. That needs s + k + 1
       above 0 and, so that it grows with c, s + k + 1 - j not below 0. The sum of those over w,
       each times the size of the box of w, must be below the size of the box of z, for each z. So
       T shrinks distances, in the norm of the greatest distance of each u_z divided by the size
       of its box, and by Banach it has one fixed point, which is in the boxes.
    3. That fixed point gives z = M + c^j u on the whole of the clock, from 0. It solves the rates
       where c is above 0 and is regular at 0, with the series as its place there. And it is the
       one motion that has each z in its box, as T has one fixed point there.

    At the end, u is in T u, so z is its series plus what is left, which is only as wide as
    `until^(p + 1) / (p + 1)` times the interval of R. The claims of `goal` are shown at the
    moment `until` from that, each number that never changes in its box, and the unknowns that
    stand for what is left in `remainders` as those intervals.
    """
    e = s.emergence
    assert e is not None
    _ask(
        not (s.throughout or s.always or s.limits or s.each or s.large or s.varies), "not for this"
    )
    _ask(
        all(a.kind in ("unknown", "inverse") for a in s.atoms),
        "a rate uses something that cannot be followed from a singular point",
    )
    clock, moving = e.clock, s.rates.keys() - {e.clock}
    _ask(s.rates.get(clock) == _number(1), "the clock does not change at the rate 1")
    _ask(bool(moving), "nothing but the clock moves")
    _ask(e.series.keys() == moving and e.orders.keys() == moving, "an unknown has no series")
    for atom in e.remainders:
        _ask(atom in moving, "a remainder is of an unknown that moves")
    leftover = set(e.remainders.values())
    _ask(len(leftover) == len(e.remainders), "two unknowns have one remainder")
    _ask(not leftover & s.rates.keys(), "a remainder is something that moves")
    numbers = (s.fixed | _unknowns(s.atoms, *s.rates.values())) - s.rates.keys() - leftover
    _ask(
        _unknowns(s.atoms, *s.rates.values()) <= s.rates.keys() | numbers,
        "a rate is of an unknown that is neither fixed nor moving",
    )
    for atom in moving:
        _ask(
            _unknowns(s.atoms, e.series[atom]) <= {clock} | numbers,
            "a series is of the clock and of what never changes",
        )
        _ask(
            s.atoms[atom].above is None
            and s.atoms[atom].below is None
            and s.atoms[atom].range is None,
            "a moving unknown has no bound of its own",
        )
    _ask(
        all(kind in (">", ">=", "==") for kind, _ in s.goal) and bool(s.goal),
        "a goal is a bound or an equality",
    )
    # Where it begins: the clock at 0, and each unknown at its series there.
    wanted = [_atom(clock)]
    for atom in sorted(moving):
        wanted.append(_add(_atom(atom), _put_in(e.series[atom], {clock: {}}), -1))
    stated = [of for kind, of in s.start if kind == "=="]
    _ask(len(stated) == len(s.start) == len(wanted), "it begins in another place")
    for of in wanted:
        _ask(
            of in stated or _add({}, of, -1) in stated,
            "it begins in another place than the series says",
        )
    box = _bounds_of_numbers(s.atoms, s.given, sorted(numbers))
    found = _emerged(s.atoms, s.rates, e, box)
    _ask_emerged(e, found)
    ends = _end_of_emergence(e, found)
    # The end: each number is its series at the clock `until`, and what is left of it.
    at_end: dict[int, Polynomial] = {clock: _number(e.until)}
    last: dict[int, Interval] = {}
    for z in moving:
        series = _put_in(e.series[z], {clock: _number(e.until)})
        name = e.remainders.get(z, z)
        at_end[z] = _add(series, _atom(name))
        last[name] = ends[z]
    where = {**box, **last}
    for kind, of in s.goal:
        _ask(
            all(s.atoms[atom].kind == "unknown" for atom in _atoms_in(of)),
            "a claim of the goal is of plain unknowns",
        )
        shown = _put_in(of, at_end)
        _ask(_atoms_in(shown) <= where.keys(), "a claim is of an unknown with no bounds")
        if kind == "==":
            _ask(not shown, "an equality of the goal is not shown")
        else:
            low = _centred(shown, where)[0]
            _ask(low > 0 or (kind == ">=" and low >= 0), "a claim is not shown by the boxes")
    s.sure = True


def _ask_emerged(e: Emergence, found: Emerged) -> None:
    """Asks 1 and 2 of `_check_emerges`: the boxes are mapped into themselves, and shrunk."""
    moving = sorted(e.series)
    sizes = {z: max(abs(e.boxes[z][0]), abs(e.boxes[z][1])) for z in moving}
    for z in moving:
        low, high = e.boxes[z]
        power, size = found.images[z]
        reach = (Fraction(0), Fraction(0))
        if power is not None:
            h = power + 1 - e.orders[z]
            _ask(h >= 0, "the series is too short: what is left of its rate is of too low a power")
            scale = e.until**h / (power + 1)
            reach = (scale * size[0], scale * size[1])
            if h > 0:
                reach = (min(reach[0], Fraction(0)), max(reach[1], Fraction(0)))
        _ask(low <= reach[0] and reach[1] <= high, "a path may leave its box")
    for z in moving:
        total = Fraction(0)
        for w in moving:
            if (z, w) not in found.slopes:
                continue
            power, size_of_slope = found.slopes[z, w]
            need = power + e.orders[w] + 1
            _ask(need > 0, "a rate changes too fast with another number near the singular point")
            _ask(
                need - e.orders[z] >= 0,
                "the series is too short: a rate changes with another number at too low a power",
            )
            total += e.until ** (need - e.orders[z]) * size_of_slope / need * sizes[w]
        _ask(total < sizes[z], "the map of paths does not shrink distances")


# --- In words. ---


def _shown_name(name: str) -> str:
    """A name as a formula shows it: in brackets if it is more than one word, as it is a factor."""
    return f"({name})" if " " in name else name


def _formula_in_words(atoms: Sequence[Atom], a: Polynomial) -> str:
    """A polynomial as it would be written in a program."""

    def name(atom: int, power: int) -> str:
        one = atoms[atom]
        inside = _formula_in_words(atoms, one.of)
        if one.kind == "integral" and one.wave and one.by is not None:
            ends = [
                _formula_in_words(atoms, f) for f in (*one.at_from.values(), *one.at_to.values())
            ]
            parameter = atoms[one.by].name
            word = (
                f"integral(({_formula_in_words(atoms, one.factor)}) * |{one.wave}({parameter})|, "
                f"{parameter}, from {ends[0]} to {ends[1]})"
            )
        elif one.kind in ("integral", "open"):
            assert one.by is not None
            by = _formula_in_words(atoms, _atom(one.by))
            start = _formula_in_words(atoms, one.at_from.get(one.by, {}))
            end = (
                _formula_in_words(atoms, one.at_to.get(one.by, {}))
                if one.at_to or one.kind == "open"
                else "positive infinity"
            )
            word = "open_integral" if one.kind == "open" else "integral"
            word += f"({inside} d{by} from {start} to {end}{_path_in_words(atoms, one)})"
        elif one.jet is not None:
            jet = one.jet
            args = ", ".join(_formula_in_words(atoms, arg) for arg in one.members)
            word = f"{_shown_name(one.name)}({args})"
            counts = ", ".join(
                f"{atoms[axis].name}={count}"
                for (axis, _), count in zip(jet.coordinates, jet.index, strict=True)
                if count
            )
            if counts:
                word += f" [jet {counts}]"
        elif one.kind == "box_root":
            word = _shown_name(one.name)
        elif one.kind == "least":
            word = "least(" + ", ".join(_formula_in_words(atoms, m) for m in one.members) + ")"
        elif one.kind == "pi":
            word = "pi"
        elif one.kind == "whole":
            word = _shown_name(one.name)
        elif one.kind == "whole_turn":
            word = f"whole_turn({inside})"
        elif one.kind in _COMPLEX_GAMMA:
            args = ", ".join(_formula_in_words(atoms, arg) for arg in one.members)
            mode = ", abel=True" if one.abel else ""
            word = f"{one.kind}({args}{mode})"
        elif one.kind in ("sin", "cos", "exp", "log", *_ANALYTIC):
            word = f"{one.kind}({inside})"
        else:
            word = {
                "unknown": _shown_name(one.name),
                "whole": _shown_name(one.name),
                "floor": f"floor({inside})",
                "root": f"sqrt({inside})",
                "inverse": f"(1 / ({inside}))",
            }[one.kind]
        return word + (f"**{power}" if power > 1 else "")

    text = ""
    for monomial, number in sorted(a.items(), key=lambda term: (not term[0], term[0])):
        parts = [name(atom, power) for atom, power in monomial]
        if abs(number) != 1 or not parts:
            size = abs(number)
            parts.insert(0, f"({size})" if size.denominator > 1 and parts else str(size))
        sign = ("-" if number < 0 else "") if not text else (" - " if number < 0 else " + ")
        text += sign + " * ".join(parts)
    return text or "0"


def _by_parts(one: Atom) -> bool:
    """Whether an integral is by parts: open, or one that closes an open one."""
    return one.kind == "open" or (one.kind == "integral" and one.against is not None)


def _path_in_words(atoms: Sequence[Atom], one: Atom) -> str:
    """For an integral by parts, how each unknown that changes along it goes, and else nothing.

    Its value depends on those ends, and two that differ only there would print the same.
    """
    if not _by_parts(one):
        return ""
    paths = [
        f"{atoms[atom].name} goes from {_formula_in_words(atoms, one.at_from[atom])} to "
        f"{_formula_in_words(atoms, one.at_to[atom])} at the rate "
        f"{_formula_in_words(atoms, rate)}"
        for atom, rate in sorted(one.rates.items())
        if atom != one.by
    ]
    return ", as " + " and ".join(paths) if paths else ""


def _free(atoms: Sequence[Atom], *formulas: Polynomial) -> set[int]:
    """The unknowns that the words of some formulas name, but not as a name inside an integral.

    The parameter of an integral is such a name, and so are, in one by parts, what changes along
    it and the rate of each. Each stands for a number at each point of the integral.
    """
    found: set[int] = set()
    for atom in _atoms_in_all(*formulas):
        one = atoms[atom]
        if one.kind in ("unknown", "whole"):
            found.add(atom)
        elif one.kind in ("integral", "open"):
            assert one.by is not None
            inside = [one.of, one.factor]
            bound = {one.by}
            if _by_parts(one):
                inside += one.rates.values()
                bound |= one.rates.keys() | _atoms_in_all(*one.rates.values())
            found |= _free(atoms, *inside) - bound
            found |= _free(atoms, *one.at_from.values(), *one.at_to.values())
        elif one.kind in ("least", *_COMPLEX_GAMMA, "jet"):
            found |= _free(atoms, *one.members)
        else:
            found |= _free(atoms, one.of)
    return found


def in_words(s: Statement) -> list[str]:
    """What a statement says, made from the formulas that were checked and from nothing else."""
    if s.explicit_words:
        return s.explicit_words

    def claims(found: Sequence[Claim]) -> str:
        texts = [f"{_formula_in_words(s.atoms, of)} {kind} 0" for kind, of in found]
        return " and ".join(dict.fromkeys(texts))

    if s.rule == "there_is_by":
        terms = s.witness_terms
        choices = ", ".join(
            f"{s.atoms[n].name} = {_formula_in_words(s.atoms, of)}" for n, of in terms.items()
        )
        assumptions: list[Claim] = []
        requirements: list[Claim] = []
        for claim in s.given:
            target = requirements if terms.keys() & set(_atoms_in(claim[1])) else assumptions
            target.append(claim)
        used = {n for _, of in [*s.given, *s.always] for n in _atoms_in(of)}
        used |= {n for of in terms.values() for n in _atoms_in(of)}
        for n in sorted(used):
            target = requirements if n in terms else assumptions
            target.extend(_witness_bound_claims(s.atoms[n], _atom(n)))
        requirements += s.always
        whole = [s.atoms[n].name for n in sorted(used) if s.atoms[n].kind == "whole"]
        lines = [f"whole numbers: {', '.join(whole)}"] if whole else []
        if assumptions:
            lines.append(f"given: {claims(assumptions)}")
        lines.append(
            f"there are values for {', '.join(s.atoms[n].name for n in terms)} with "
            f"{claims(requirements)}"
        )
        return [*lines, f"witness: {choices}"]

    if s.rule in ("there_is", "refutes"):
        assignments = ", ".join(f"{s.atoms[n].name} = {v}" for n, v in s.point_witness.items())
        givens = [f"the point meets: {claims(s.given)}"] if s.given else []
        result = "holds" if s.rule == "there_is" else "fails"
        return [f"at the point {assignments}", *givens, f"{claims(s.always)} {result}"]

    def names(found: Iterable[int]) -> str:
        return ", ".join(s.atoms[atom].name for atom in sorted(found))

    lines = []
    fields = {one.name: one.jet for one in s.atoms if one.jet is not None}
    for name, jet in fields.items():
        coordinates = ", ".join(s.atoms[axis].name for axis, _ in jet.coordinates)
        lines.append(f"field {_shown_name(name)} of ({coordinates}) through order {jet.order}")
    whole = [one.name for one in s.atoms if one.kind == "whole"]
    if whole:
        # Without this line a claim about a whole number reads as a claim about every real number.
        lines.append(
            f"{', '.join(whole)} {'is a whole number' if len(whole) == 1 else 'are whole numbers'}"
        )
    lines += [
        f"{s.atoms[atom].name} changes at the rate {_formula_in_words(s.atoms, rate)}"
        for atom, rate in sorted(s.rates.items())
    ]
    lines += s.handed
    if s.section is not None:
        axis, level, low, high = s.section
        along = 1 - axis
        result = "goes round for ever" if s.rule == "comes_back" else "returns to its exact start"
        return [
            *lines,
            f"a nonconstant motion from {s.atoms[axis].name} = {level} and "
            f"{low} < {s.atoms[along].name} < {high} {result}",
        ]
    said = [*s.rates.values(), *s.limits.values(), *([s.weight] if s.weight is not None else [])]
    said += [of for _, of in [*s.given, *s.always, *s.start, *s.throughout, *s.goal]]
    said += [of for _, of in [*s.each, *s.large]]
    said += [of for steps, when in s.events for of in [*steps.values(), *(f for _, f in when)]]
    said += [of for pair in s.steps.values() for of in pair]
    said += [of for one in s.endings for part in one.says for _, of in [*part.goal, *part.always]]
    said += [_atom(atom) for atom in s.bounds]
    if s.matrix_rank is not None:
        source, _ = s.matrix_rank
        said += [entry for row in source for entry in row]
    # What never changes is said only of a name that stands for one number in what is printed.
    still = (s.fixed - s.limits.keys()) & _free(s.atoms, *said)
    if still and s.rule == "tells":
        lines.append(
            f"{names(still)} "
            + (
                "is an exact number, a fraction such as 3/7, and never changes"
                if len(still) == 1
                else "are exact numbers, fractions such as 3/7, and never change"
            )
        )
    elif still:
        lines.append(f"{names(still)} never change" + ("s" if len(still) == 1 else ""))
    for atom, of in s.limits.items():
        lines.append(f"{s.atoms[atom].name} is where {_formula_in_words(s.atoms, of)} settles")
    if s.grows is not None:
        lines.append(
            f"{names(s.varies - {s.grows})}{', ' if s.varies - {s.grows} else ''}and "
            f"{s.atoms[s.grows].name} may be other numbers for each n, and "
            f"{s.atoms[s.grows].name} grows past every number"
        )
        lines.append(f"for each n: {claims(s.each)}")
        lines.append(f"for n large enough: {claims(s.large)}")
    if s.indexed is not None:
        position, members, folds = s.indexed
        length = s.atoms[position].name
        if members:
            lines.append(f"{names(members)} are the indexed family values at {length}")
        for kind, total, term in folds:
            lines.append(
                f"{s.atoms[total].name} is the {kind} of {_formula_in_words(s.atoms, term)}"
                f" over indices from 0 up to {length} (exclusive)"
            )
    for number, (first, after) in sorted(s.steps.items()):
        lines.append(
            f"{s.atoms[number].name} starts at {_formula_in_words(s.atoms, first)}, and each step"
            f" makes it {_formula_in_words(s.atoms, after)}"
        )
    if s.fresh:
        lines.append(f"each step has another {names(s.fresh)}")
    for steps, when in s.events:
        made = [
            f"{s.atoms[atom].name} becomes {_formula_in_words(s.atoms, of)}"
            for atom, of in sorted(steps.items())
        ]
        before = f", if {claims(when)} just before it" if when else ""
        lines.append(f"at each event{before}: {', '.join(made)}")
    # A bound is taken for true as what is given is, so it is said also where no proof used it. Two
    # proofs of one statement then read the same. One on the start of what moves says nothing later.
    moves = s.rates.keys() | s.steps.keys() | {atom for steps, _ in s.events for atom in steps}
    held = {atom for atom in _free(s.atoms, *said) - moves if s.atoms[atom].above is not None}
    above = [
        (">", _add(_atom(atom), _number(s.atoms[atom].above or 0), -1))
        for atom in sorted(s.bounds | held)
    ]
    # A later moment comes only if the motion does not end first, unless that was shown.
    unless = "" if s.sure else ", unless the motion ends first"
    waits = bool(s.goal) and not s.at_once
    if s.rule == "no_closed_orbit" and s.weight is not None:
        lines.append(f"both rates are weighed by {_formula_in_words(s.atoms, s.weight)}")
    words = {
        "no_closed_orbit": "so, no path closes in the region, as their divergence, or minus it, is",
        "numbers": "so",
        "partials": "so",
        "cases": "so",
        "each_n": "so",
        "repeats": "so, after any number of steps",
        "lasts": "so, from then on",
        "settles": "so, from that moment on",
        "settles_at": "so, from that moment on",
        "eventually": "so, from that moment on",
        "joined": "so, from that moment on" if waits else "so, from then on",
    }
    encloses = s.rule == "encloses"
    if encloses:
        lines.append(f"there is one motion from the start, and it goes on for the time {s.time}")
        goal = f"so, at the moment {s.time}"
    elif s.rule == "emerges" and s.emergence is not None:
        e = s.emergence
        clock = s.atoms[e.clock].name
        for atom in sorted(e.series):
            low, high = e.boxes[atom]
            lines.append(
                f"{s.atoms[atom].name} is {_formula_in_words(s.atoms, e.series[atom])} plus "
                f"{clock}^{e.orders[atom]} times a number from {low} to {high}, "
                f"for {clock} from 0 to {e.until}"
            )
        lines.append(
            f"there is one motion with that, it is regular where {clock} is 0, and it goes on "
            f"until {clock} is {e.until}"
        )
        for atom, rest in sorted(e.remainders.items()):
            lines.append(
                f"{s.atoms[rest].name} is what is left of {s.atoms[atom].name} over its series, "
                f"at the moment {e.until}"
            )
        goal = f"so, at the moment {e.until}"
    elif s.rule == "root":
        goal = f"so, there is exactly one number {s.atoms[s.root_at].name} with"
    elif s.at_once:
        goal = "so, at that moment too"
    elif s.rule == "comes_back":
        # Its goal says that a clock is above 0, at which it was at first.
        goal = f"so, at some later moment{unless}"
    elif s.rule == "handover":
        goal = f"so, after the hand-over, at a later moment{unless}"
    else:
        goal = f"so, at the start or later{unless}"
    for word, found in (
        ("given", [*s.given, *above]),
        (
            "at every step"
            if s.rule == "repeats"
            else "at every place"
            if s.rule == "no_closed_orbit"
            else "at every moment",
            s.throughout,
        ),
        ("at first", s.start),
        (goal, s.goal),
        (
            f"so, at every moment up to {s.time}" if encloses else words.get(s.rule, "so"),
            s.always if s.matrix_rank is None else [],
        ),
    ):
        if word == goal and s.rule == "settles_at":
            lines.append("the unique forward solution from each such start continues for all time")
        if found:
            text = (
                " and ".join(s.partial_words)
                if found is s.always and s.partial_words
                else claims(found)
            )
            if word == "given" and s.given_words:
                text = " and ".join([*s.given_words, *([claims(above)] if above else [])])
            lines.append(f"{word}: {text}")
    if s.matrix_rank is not None:
        source, rank = s.matrix_rank
        rows = [", ".join(_formula_in_words(s.atoms, entry) for entry in row) for row in source]
        matrix = ", ".join(f"[{row}]" for row in rows)
        lines.append(f"so, matrix({matrix}) has rank {rank}")
    if s.rule == "tells":
        lines.append(
            "there is one method of exact steps, the same for every such start, that always stops"
            " and gives one of these answers, which is then true of each motion from that start"
        )
        for ending in s.endings:
            some = ""
            if len(ending.some) == 1:
                some = f"there is a number {names(ending.some)} with which "
            elif ending.some:
                some = f"there are numbers {names(ending.some)} with which "
            lines.append(f"the answer '{ending.name}' says that {some}all of this is so")
            for part in ending.says:
                each = " and ".join(sorted(s.atoms[n].name for n in part.each))
                several = len(part.each) > 1
                every = f"for all numbers {each}" if several else f"for each number {each}"
                if part.goal:
                    # The moment is another one for another N, so neither line may say one for all.
                    moment = f"{every} there is a moment, " if part.each else ""
                    lines.append(
                        f"{moment}at the start or later, unless the motion ends first: "
                        f"{claims(part.goal)}"
                    )
                if part.always and part.goal:
                    those = f", for {'those' if several else 'that'} {each}" if part.each else ""
                    lines.append(f"from that moment on{those}: {claims(part.always)}")
                elif part.always:
                    before = f"{every}, " if part.each else ""
                    lines.append(f"{before}from the start on: {claims(part.always)}")
    if s.rule == "comes_back":
        clocks = _clocks(s)
        back = [s.atoms[atom].name for atom in sorted(s.rates.keys() - clocks)]
        clock = names(clocks)
        lines.append(
            f"{'so,' if s.sure else 'if it gets there, then'} from that moment on: "
            f"{' and '.join(back)} "
            f"{'is what it was' if len(back) == 1 else 'are what they were'} one turn before, "
            f"where a turn is as long as it took to that moment by the clock {clock}"
        )
        lines.append(
            f"and {'then' if s.sure else 'if it gets there,'} nothing ends it: one motion from that"
            " start goes on for ever"
        )
    return lines


# --- Finite graphs. ---


_FiniteState = tuple[bool, ...]


def check_state_certificate(data: object) -> bool:
    """Check a Boolean graph's reachable states and strongly connected components."""
    try:
        _check_state_graph(data)
    except Refused, CycleError:
        return False
    return True


def check_markov_certificate(data: object) -> bool:
    """Check finite Markov equations or a finite-state projection flux bound exactly."""
    try:
        _check_markov_certificate(data)
    except Refused, CycleError, TypeError, ValueError, ZeroDivisionError:
        return False
    return True


def check_rank_certificate(data: object) -> bool:
    """Check an exact rational matrix rank from a nonzero minor and a kernel basis."""
    try:
        _check_rank_certificate(data)
    except Refused, TypeError, ValueError, KeyError, IndexError, ZeroDivisionError:
        return False
    return True


def _check_rank_certificate(data: object) -> None:
    """Replay both bounds on rank using the supplied minor and independent kernel vectors."""
    fields = {
        "kind",
        "matrix",
        "rank",
        "minor_rows",
        "minor_columns",
        "null_vectors",
        "free_columns",
    }
    _ask(isinstance(data, dict) and set(data) == fields, "a rank certificate has seven fields")
    assert isinstance(data, dict)
    _ask(data["kind"] == "rational_matrix_rank", "the rank certificate has a known kind")
    raw_matrix = data["matrix"]
    _ask(
        isinstance(raw_matrix, list) and 1 <= len(raw_matrix) <= 32,
        "a rank certificate has 1 to 32 rows",
    )
    assert isinstance(raw_matrix, list)
    _ask(
        all(isinstance(row, list) and 1 <= len(row) <= 32 for row in raw_matrix),
        "a rank certificate has 1 to 32 columns",
    )
    assert all(isinstance(row, list) for row in raw_matrix)
    columns = len(raw_matrix[0])
    _ask(all(len(row) == columns for row in raw_matrix), "a rank certificate matrix is rectangular")
    matrix = [
        [_fraction(entry, "matrix entries are exact rationals") for entry in row]
        for row in raw_matrix
    ]
    rows = len(matrix)
    rank = data["rank"]
    _ask(type(rank) is int and 0 <= rank <= min(rows, columns), "the claimed rank fits the matrix")
    _ask(rank <= 32, "a rank certificate has rank at most 32")
    minor_rows = data["minor_rows"]
    minor_columns = data["minor_columns"]
    _ask(
        isinstance(minor_rows, list)
        and len(minor_rows) == rank
        and all(type(index) is int and 0 <= index < rows for index in minor_rows)
        and len(set(minor_rows)) == rank,
        "the minor has distinct valid row indices",
    )
    _ask(
        isinstance(minor_columns, list)
        and len(minor_columns) == rank
        and all(type(index) is int and 0 <= index < columns for index in minor_columns)
        and len(set(minor_columns)) == rank,
        "the minor has distinct valid column indices",
    )
    assert isinstance(minor_rows, list) and isinstance(minor_columns, list)
    minor = [[matrix[row][column] for column in minor_columns] for row in minor_rows]
    _ask(rank == 0 or _determinant(minor) != 0, "the supplied rank minor is nonzero")

    null_vectors = data["null_vectors"]
    _ask(
        isinstance(null_vectors, list) and len(null_vectors) == columns - rank,
        "there are columns minus rank independent null vectors",
    )
    assert isinstance(null_vectors, list)
    vectors = [_read_rational_list(vector, columns, "a null vector") for vector in null_vectors]
    _ask(
        all(
            all(
                sum((entry * value for entry, value in zip(row, vector, strict=True)), Fraction())
                == 0
                for row in matrix
            )
            for vector in vectors
        ),
        "each supplied vector is in the matrix null space",
    )
    free_columns = data["free_columns"]
    _ask(
        isinstance(free_columns, list)
        and len(free_columns) == columns - rank
        and all(type(index) is int and 0 <= index < columns for index in free_columns)
        and len(set(free_columns)) == len(free_columns),
        "the identity witness has distinct valid free coordinates",
    )
    assert isinstance(free_columns, list)
    _ask(
        all(
            vectors[basis][coordinate] == int(basis == position)
            for position, coordinate in enumerate(free_columns)
            for basis in range(len(vectors))
        ),
        "the null vectors have identity coordinates and are independent",
    )


def check_partial_derivative_certificate(data: object) -> bool:
    """Replay an exact formal partial derivative of one rational polynomial."""
    try:
        _check_partial_derivative_certificate(data)
    except Refused, TypeError, ValueError, KeyError, IndexError, ZeroDivisionError:
        return False
    return True


def _check_partial_derivative_certificate(data: object) -> None:
    """Check the source, ordered variable names, selected axis, and derivative polynomial."""
    fields = {"kind", "variables", "axis", "source", "derivative"}
    _ask(
        isinstance(data, dict) and set(data) == fields,
        "a partial derivative record has five fields",
    )
    assert isinstance(data, dict)
    _ask(data["kind"] == "polynomial_partial_derivative", "the derivative record has a known kind")
    variables = data["variables"]
    _ask(
        isinstance(variables, list) and 1 <= len(variables) <= 4096,
        "a partial derivative has 1 to 4096 ordered variables",
    )
    assert isinstance(variables, list)
    _ask(all(_plain_name(name) for name in variables), "each variable is a plain name")
    _ask(len(set(variables)) == len(variables), "the ordered variable names are distinct")
    axis = data["axis"]
    _ask(
        type(axis) is int and 0 <= axis < len(variables),
        "the derivative axis is a valid variable index",
    )
    source = _polynomial(data["source"], len(variables))
    derivative = _polynomial(data["derivative"], len(variables))
    _ask(
        derivative == _partial_derivative(source, axis),
        "the recorded polynomial is the selected partial derivative",
    )


def _read_rationals(data: object, what: str) -> tuple[Fraction, ...]:
    _ask(isinstance(data, list), f"{what} is a list")
    assert isinstance(data, list)
    values: list[Fraction] = []
    for value in data:
        _ask(isinstance(value, str), f"each {what} value is written as a rational")
        assert isinstance(value, str)
        exact = Fraction(value)
        _ask(str(exact) == value, f"each {what} value is in reduced form")
        values.append(exact)
    return tuple(values)


def _check_markov_certificate(data: object) -> None:
    """Check a finite Markov solution or a finite-state projection flux bound."""
    if isinstance(data, dict) and data.get("kind") == "finite_state_projection":
        _check_finite_state_projection_certificate(data)
        return
    fields = {"kind", "transition", "targets", "values"}
    _ask(isinstance(data, dict) and set(data) == fields, "a Markov certificate has four fields")
    assert isinstance(data, dict)
    _ask(
        data["kind"] in ("absorption", "hitting_time", "stationary"),
        "the Markov claim has a known kind",
    )
    raw_rows = data["transition"]
    _ask(isinstance(raw_rows, list) and 1 <= len(raw_rows) <= 4096, "a chain has 1 to 4096 states")
    assert isinstance(raw_rows, list)
    rows: list[tuple[Fraction, ...]] = []
    for raw in raw_rows:
        values = _read_rationals(raw, "transition row")
        _ask(len(values) == len(raw_rows), "the transition matrix is square")
        _ask(all(value >= 0 for value in values), "transition probabilities are nonnegative")
        _ask(sum(values, Fraction()) == 1, "each transition row sums to one")
        rows.append(values)
    targets = data["targets"]
    _ask(isinstance(targets, list), "a Markov claim has a target list")
    assert isinstance(targets, list)
    _ask(
        (data["kind"] == "stationary" and not targets)
        or (data["kind"] != "stationary" and bool(targets)),
        "stationarity has no targets; other Markov claims have targets",
    )
    _ask(
        all(type(target) is int and 0 <= target < len(rows) for target in targets)
        and len(set(targets)) == len(targets),
        "targets are distinct valid state indices",
    )
    boundary = set(targets)
    values = _read_rationals(data["values"], "solution")
    _ask(len(values) == len(rows), "the solution has one value per state")
    if data["kind"] == "stationary":
        _ask(all(value >= 0 for value in values), "stationary probabilities are nonnegative")
        _ask(sum(values, Fraction()) == 1, "stationary probabilities sum to one")
        _ask(
            all(
                values[target]
                == sum(
                    (values[state] * rows[state][target] for state in range(len(rows))), Fraction()
                )
                for target in range(len(rows))
            ),
            "the distribution is unchanged by one transition",
        )
        return
    reached = set(boundary)
    while True:
        grown = {
            state
            for state, row in enumerate(rows)
            if state not in reached
            and any(p > 0 and target in reached for target, p in enumerate(row))
        }
        if not grown:
            break
        reached.update(grown)
    if data["kind"] == "absorption":
        _ask(
            all(values[state] == 0 for state in set(range(len(rows))) - reached),
            "states that cannot reach a target have zero absorption probability",
        )
        _ask(
            all(Fraction(0) <= value <= 1 for value in values),
            "absorption probabilities are between zero and one",
        )
        _ask(
            all(values[state] == 1 for state in boundary),
            "target states have absorption probability one",
        )
        _ask(
            all(
                values[state]
                == sum((p * values[target] for target, p in enumerate(row)), Fraction())
                for state, row in enumerate(rows)
                if state not in boundary
            ),
            "absorption probabilities satisfy the first-step equations",
        )
    else:
        _ask(
            reached == set(range(len(rows))),
            "every state can reach a target with positive probability",
        )
        _ask(all(value >= 0 for value in values), "expected hitting times are nonnegative")
        _ask(all(values[state] == 0 for state in boundary), "target states have hitting time zero")
        _ask(
            all(
                values[state]
                == 1 + sum((p * values[target] for target, p in enumerate(row)), Fraction())
                for state, row in enumerate(rows)
                if state not in boundary
            ),
            "expected hitting times satisfy the first-step equations",
        )


def _check_finite_state_projection_certificate(data: dict[object, object]) -> None:
    """Check a supplied outward-rate premise and its exact integrated flux bound."""
    fields = {"kind", "outward_rates", "initial", "duration", "bound"}
    _ask(set(data) == fields, "a finite-state projection certificate has five fields")
    rates = _read_rationals(data["outward_rates"], "outward rate bounds")
    _ask(1 <= len(rates) <= 4096, "a projection certificate has 1 to 4096 retained states")
    _ask(all(rate >= 0 for rate in rates), "outward rate bounds are nonnegative")
    initial = _read_rationals(data["initial"], "initial distribution")
    _ask(len(initial) == len(rates), "the initial distribution matches the retained states")
    _ask(all(value >= 0 for value in initial), "initial probabilities are nonnegative")
    _ask(sum(initial, Fraction()) == 1, "initial probabilities sum to one")
    duration = _fraction(data["duration"], "duration")
    _ask(duration >= 0, "duration is nonnegative")
    bound = _fraction(data["bound"], "bound")
    _ask(bound == min(Fraction(1), max(rates) * duration), "the outward flux bound is exact")


def _state_bits(data: object) -> _FiniteState:
    """Read a bounded list of Boolean state coordinates from the file."""
    _ask(
        isinstance(data, list) and 1 <= len(data) <= 64 and all(type(bit) is bool for bit in data),
        "a state has from one to 64 Boolean coordinates",
    )
    assert isinstance(data, list)
    return tuple(data)


def _graph_visit(
    graph: Mapping[_FiniteState, set[_FiniteState]],
    starts: set[_FiniteState],
    within: set[_FiniteState],
) -> set[_FiniteState]:
    """Every vertex reached by following the permitted edges."""
    found = starts.copy()
    waiting = list(starts)
    while waiting:
        neighbors = (graph[waiting.pop()] & within) - found
        found.update(neighbors)
        waiting.extend(neighbors)
    return found


def _check_state_graph(data: Json) -> tuple[set[_FiniteState], set[frozenset[_FiniteState]]]:
    """Check complete reachability and an SCC partition from independently verified criteria."""
    words = {"states", "transitions", "starts", "reachable", "components", "asynchronous"}
    _ask(isinstance(data, dict) and set(data) == words, "a finite graph has a complete state table")
    _ask(type(data["asynchronous"]) is bool, "a graph is asynchronous or synchronous")
    for name in words - {"asynchronous"}:
        _ask(isinstance(data[name], list), f"{name!r} has to be a list")
    _ask(1 <= len(data["states"]) <= 4096, "a graph has from one to 4096 states")
    states = {_state_bits(state) for state in data["states"]}
    _ask(len(states) == len(data["states"]), "a state is listed twice")
    _ask(
        len({len(state) for state in states}) == 1, "all states have the same number of coordinates"
    )
    starts = {_state_bits(state) for state in data["starts"]}
    _ask(starts <= states and len(starts) == len(data["starts"]), "each start names one state")
    forward: dict[_FiniteState, set[_FiniteState]] = {state: set() for state in states}
    reverse: dict[_FiniteState, set[_FiniteState]] = {state: set() for state in states}
    for pair in data["transitions"]:
        _ask(isinstance(pair, list) and len(pair) == 2, "a transition joins two states")
        left, right = (_state_bits(state) for state in pair)
        _ask(left in states and right in states, "a transition names an unknown state")
        _ask(right not in forward[left], "a transition is listed twice")
        if data["asynchronous"]:
            _ask(
                sum(a != b for a, b in zip(left, right, strict=True)) <= 1,
                "an asynchronous step changes at most one coordinate",
            )
        forward[left].add(right)
        reverse[right].add(left)
    reachable = _graph_visit(forward, starts, states)
    recorded = {_state_bits(state) for state in data["reachable"]}
    _ask(
        reachable == recorded and len(recorded) == len(data["reachable"]),
        "the written reachable states disagree with the transitions",
    )

    membership: dict[_FiniteState, int] = {}
    parts: list[set[_FiniteState]] = []
    for index, listed in enumerate(data["components"]):
        _ask(isinstance(listed, list) and bool(listed), "every component has states")
        part = {_state_bits(state) for state in listed}
        _ask(
            len(part) == len(listed) and part <= states and not part & membership.keys(),
            "a component partition lists each state exactly once",
        )
        representative = {next(iter(part))}
        _ask(
            _graph_visit(forward, representative, part)
            == _graph_visit(reverse, representative, part)
            == part,
            "each component is connected in both directions",
        )
        membership.update(dict.fromkeys(part, index))
        parts.append(part)
    _ask(membership.keys() == states, "the components must cover every state")
    ordered = TopologicalSorter[int]()
    attractors = []
    for index, part in enumerate(parts):
        outgoing = {membership[target] for state in part for target in forward[state] - part}
        ordered.add(index, *outgoing)
        if not outgoing:
            attractors.append(frozenset(part))
    ordered.prepare()  # Any cycle means its components should have been one component.
    return reachable, set(attractors)


_CODONS = tuple(a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG")
"""The 64 codons in the order of the NCBI tables of genetic codes: TTT, TTC, TTA, ..., GGG."""


def _check_gene_reaction(data: object) -> tuple[list[str], list[str]]:
    """Replay translation and a Boolean rule using the cited assignments as premises.

    The words name every premise: the code, letter by letter, its start codons, each coding
    sequence and protein, the organism, the reaction, and each citation."""
    fields = {"reaction", "organism", "code", "starts", "genes", "rule", "enabled"}
    _ask(isinstance(data, dict) and set(data) == fields, "write all gene reaction fields")
    assert isinstance(data, dict)
    reaction = _quoted(data["reaction"], "reaction")
    organism = _quoted(data["organism"], "organism")
    amino = set("ACDEFGHIKLMNPQRSTVWY")
    code, starts = data["code"], data["starts"]
    _ask(
        isinstance(code, dict)
        and set(code) == set(_CODONS)
        and all(isinstance(letter, str) and letter in amino | {"*"} for letter in code.values()),
        "give one amino acid or stop for each DNA codon",
    )
    _ask(
        isinstance(starts, list)
        and bool(starts)
        and len(set(starts)) == len(starts)
        and all(isinstance(c, str) and c in code and code[c] != "*" for c in starts),
        "give the start codons of the code, each once",
    )
    genes, rule, enabled = data["genes"], data["rule"], data["enabled"]
    _ask(isinstance(genes, dict), "give the named genes and their cited proteins")
    _ask(
        isinstance(rule, list)
        and bool(rule)
        and all(
            isinstance(part, list)
            and bool(part)
            and all(isinstance(gene, str) and gene.strip() and gene in genes for gene in part)
            for part in rule
        ),
        "give nonempty alternatives of genes with a cited function",
    )
    _ask(
        set(genes) == {gene for part in rule for gene in part}, "give exactly the genes in the rule"
    )
    letters = "".join(code[codon] for codon in _CODONS)
    cited, present = [], set()
    steps = [
        f"given: the genetic code {letters}, one letter per codon from TTT to GGG in NCBI order "
        f"(bases T, C, A, G), with start codons {', '.join(sorted(starts))}"
    ]
    for gene, entry in genes.items():
        name = _quoted(gene, "gene name")
        _ask(isinstance(entry, list) and len(entry) == 3, "give RNA or DNA, protein and citation")
        bases, chain, citation = entry
        _ask(isinstance(chain, str) and bool(chain) and set(chain) <= amino, "give a protein")
        source = _quoted(citation, "citation of each protein's function")
        cited.append(
            f"cited: {organism}, the {name} protein {chain} catalyses {reaction} ({source})"
        )
        if bases is None:
            steps.append(f"given: {name} is absent")
            continue
        _ask(
            isinstance(bases, str)
            and len(bases) >= 6
            and len(bases) % 3 == 0
            and (set(bases) <= set("ACGT") or set(bases) <= set("ACGU")),
            "each present gene needs a whole DNA or RNA coding sequence",
        )
        triplets = re.findall("...", bases.replace("U", "T"))
        translated = [code[codon] for codon in triplets]
        _ask(
            triplets[0] in starts and translated[-1] == "*" and "*" not in translated[:-1],
            "each coding sequence needs a start and only a final stop",
        )
        _ask("M" + "".join(translated[1:-1]) == chain, "translation differs from the cited protein")
        present.add(gene)
        steps.append(
            f"exact translation: the {name} coding sequence {bases} spells its cited protein"
        )
    _ask(
        type(enabled) is bool and enabled == any(present.issuperset(part) for part in rule),
        "the Boolean gene rule gives a different result",
    )
    formula = " or ".join("(" + " and ".join(map(repr, part)) + ")" for part in rule)
    steps.append(f"given: the reaction uses the gene rule {formula}")
    status = "enabled" if enabled else "disabled"
    steps.append(f"exact Boolean rule: {formula} makes {reaction} {status} in the model")
    return cited, steps


def _check_gene_reaction_statement(s: Statement, data: Json, _before: Sequence[Statement]) -> None:
    """Check a translation and gene rule without consulting the library or a database."""
    _ask(
        not any((s.atoms, s.given, s.start, s.throughout, s.goal, s.always, s.rates, s.fixed)),
        "a gene reaction claim uses its explicit data alone",
    )
    cited, steps = _check_gene_reaction(data["gene_reaction"])
    s.explicit_words = [*cited, *steps]


def _check_finite_statement(s: Statement, data: Json, _before: Sequence[Statement]) -> None:
    """Check a claim in one fixed graph, with its entire state space and transitions."""
    _ask(
        not any((s.atoms, s.given, s.start, s.throughout, s.goal, s.always, s.rates, s.fixed)),
        "a finite graph claim uses the explicit graph alone",
    )
    graph = data["graph"]
    reachable, attractors = _check_state_graph(graph)
    states = {_state_bits(state) for state in graph["states"]}
    starts = {_state_bits(state) for state in graph["starts"]}

    def bits(state: _FiniteState) -> str:
        return "".join("1" if value else "0" for value in state)

    def table(states: Iterable[_FiniteState]) -> str:
        return "{" + ", ".join(bits(state) for state in sorted(states)) + "}"

    match data["finite_claim"]:
        case ["reachable" | "unreachable" as kind, target]:
            target = _state_bits(target)
            _ask(bool(starts), "a reachability claim needs starting states")
            _ask(target in states, "the target must be in the state table")
            is_reached = kind == "reachable"
            _ask((target in reachable) == is_reached, "the claim contradicts the reachable states")
            verb = "can" if is_reached else "cannot"
            conclusion = f"{bits(target)} {verb} be reached from {table(starts)}"
        case ["invariant", list() as allowed]:
            accepted = {_state_bits(state) for state in allowed}
            _ask(len(accepted) == len(allowed) and accepted <= states, "the predicate lists states")
            _ask(starts == states and states <= accepted, "the predicate is false in a state")
            conclusion = f"every state satisfies the predicate with true states {table(accepted)}"
        case ["attractors", list() as claimed]:
            _ask(
                all(isinstance(part, list) and part for part in claimed), "an attractor has states"
            )
            parts = {frozenset(_state_bits(state) for state in part) for part in claimed}
            _ask(
                parts == attractors and len(parts) == len(claimed), "the terminal components differ"
            )
            shown = ", ".join(sorted(table(part) for part in attractors))
            conclusion = f"the attractors are {shown}"
        case _:
            raise Refused("there is no such claim about a finite graph")
    edges = sorted(
        f"{bits(_state_bits(a))} -> {bits(_state_bits(b))}" for a, b in graph["transitions"]
    )
    mode = "asynchronous" if graph["asynchronous"] else "synchronous"
    s.explicit_words = [
        f"{mode} states: {table(states)}",
        f"transitions: {', '.join(edges) if edges else 'none'}",
        conclusion,
    ]


# --- Files. ---


def _pi_twice(tables: Iterable[Sequence[Atom]]) -> bool:
    """Whether an unknown is named pi in a file that has the angle pi. The two print the same."""
    atoms = list(chain.from_iterable(tables))
    named = any(atom.kind in ("unknown", "whole") and atom.name == "pi" for atom in atoms)
    return named and any(atom.kind == "pi" for atom in atoms)


@dataclass
class Checked:
    """What came of checking a file."""

    problems: list[str] = field(default_factory=list)
    """What is wrong. All of it holds if there is nothing here."""
    theorems: list[tuple[str, list[list[str]]]] = field(default_factory=list)
    """Each theorem by its name, with what it shows, in words. Each rests on no open statement:
    all that it says is shown, for every case."""
    resting: list[tuple[str, list[list[str]], list[tuple[str, str, list[str]]]]] = field(
        default_factory=list
    )
    """Each theorem that rests on an open statement, by its name, with what it says, in words, and
    each open statement that it rests on: the theorem that states it ("" if none does), what is
    still to be shown, and the statement in words. What it says holds if every one of those does.
    It is not among `theorems`."""
    rests: list[bool] = field(default_factory=list)
    laws: list[tuple[str, str]] = field(default_factory=list)
    law_words: list[tuple[str, list[str]]] = field(default_factory=list)
    """Each derived law and the checked words of its premises and conclusion."""
    """For each theorem of the file, in its order, whether it rests on an open statement: so the
    file's theorems that are in `theorems`, and those in `resting`, are known one by one."""
    reused: bool = False


class _Cited(Sequence["Statement"]):
    """The statements before one, which notes each that its proof reads.

    A proof imports a premise by indexing this sequence. A refutation reads the statement it is
    disproving by `statement`, which does not take that claim as a premise.
    """

    def __init__(self, statements: Sequence[Statement]) -> None:
        """Begin with nothing read."""
        self.statements = statements
        self.read: set[int] = set()

    def __len__(self) -> int:
        return len(self.statements)

    def __getitem__(self, number: Any) -> Any:
        _ask(type(number) is int, "a statement is named by its number")
        found = self.statement(number)
        self.read.add(number % len(self.statements))
        return found

    def statement(self, number: int) -> Statement:
        """Read a statement to identify its terms without assuming that they hold."""
        return self.statements[number]


def check(data: Json) -> Checked:
    """Check all statements of a file, in order."""
    checked = Checked()
    problems = checked.problems
    try:
        _only(
            data,
            ("format", "theorems", "statements", "laws"),
            "the file has a field that is not read",
        )
        _ask(data["format"] == FORMAT, "this is written in another format")
        statements: list[Statement] = []
        # A name is printed, also in what is wrong, so it is read before anything is printed.
        for one in data["theorems"]:
            _ask(isinstance(one, dict), "a theorem is not written as its fields")
            _only(one, ("name", "file", "shows"), "a theorem has a field that is not read")
            name = one["name"]
            _ask(
                _theorem_name(name),
                "the name of a theorem is not one plain name, as Python writes it",
            )
            _ask(isinstance(one.get("file", ""), str), "the file of a theorem is not a text")
        names = {n: one["name"] for one in data["theorems"] for n in one["shows"]}
        # The open statements that each statement rests on, by their numbers: itself, if it is
        # open; otherwise those that each statement which its proof read rests on.
        rests: list[frozenset[int]] = []
        for number, one in enumerate(data["statements"]):
            rest: frozenset[int] = frozenset()
            try:
                statement = _read_statement(one)
                if statement.open:
                    _check_open(statement)
                    rest = frozenset({number})
                else:
                    cited = _Cited(statements)
                    _check(statement, one, cited)
                    rest = frozenset().union(*(rests[n] for n in cited.read))
                claims = {field: getattr(statement, field) for field in _CLAIM_FIELDS}
                if statement.rule == "each_n":
                    claims.update(each=statement.each, large=statement.large)
                _ask("construction" in one, "a claim is missing its construction")
                statement.bounds |= _read_construction(
                    statement.atoms,
                    one["construction"],
                    claims,
                    variable_inverses=statement.rule in ("numbers", "partials"),
                )
            except Exception as error:  # A file that cannot be read is refused, whatever is wrong.
                why = error if isinstance(error, Refused) else f"it cannot be read: {error!r}"
                problems.append(f"{names.get(number, 'a step')}: {why}")
                # Others may build on it.
                statement = Statement("refused", [], [], [], [], [], [], {}, set())
            statements.append(statement)
            rests.append(rest)
        _ask(
            not _pi_twice(statement.atoms for statement in statements),
            "an unknown is named pi, and so is the angle",
        )
        for one in data["theorems"]:
            known = all(type(n) is int and 0 <= n < len(statements) for n in one["shows"])
            _ask(known and bool(one["shows"]), f"{one['name']} shows nothing")
            if not problems:
                shown = [in_words(statements[n]) for n in one["shows"]]
                rest = frozenset().union(*(rests[n] for n in one["shows"]))
                checked.rests.append(bool(rest))
                if rest:
                    opened = [
                        (names.get(n, ""), statements[n].open, in_words(statements[n]))
                        for n in sorted(rest)
                    ]
                    checked.resting.append((one["name"], shown, opened))
                else:
                    checked.theorems.append((one["name"], shown))
        if "laws" in data and not problems:
            checked.laws = _check_laws(
                data["laws"], data["theorems"], statements, rests, checked.law_words
            )
    except Exception as error:
        why = error if isinstance(error, Refused) else f"the file cannot be read: {error!r}"
        problems.append(str(why))
    return checked


# --- A multidimensional polynomial root in a box. ---


def check_krawczyk_certificate(data: object) -> bool:
    """Independently check that an exact Krawczyk image lies strictly inside its box."""
    try:
        _check_krawczyk_certificate(data)
    except Refused, TypeError, ValueError, KeyError, ZeroDivisionError:
        return False
    return True


def _check_krawczyk_certificate(data: object) -> _CheckedBox:
    """Check a strict Krawczyk inclusion by exact interval arithmetic.

    The image encloses the preconditioned Newton map. Each centered offset is symmetric, so
    the image radius in a row is the sum of the absolute bounds on the derivative entries
    times the corresponding box radii. Strict inclusion makes this sum smaller than that
    row's box radius. The map is therefore a contraction in the weighted maximum norm and
    has one fixed point inside the box. Nonsingularity makes it a zero of the system.
    """
    words = {"polynomials", "box", "preconditioner"}
    _ask(isinstance(data, dict) and set(data) == words, "a Krawczyk witness has three fields")
    assert isinstance(data, dict)
    raw_polynomials, raw_box, raw_preconditioner = (
        data["polynomials"],
        data["box"],
        data["preconditioner"],
    )
    _ask(isinstance(raw_polynomials, list), "the equations are listed")
    assert isinstance(raw_polynomials, list)
    size = len(raw_polynomials)
    _ask(1 <= size <= 6, "a root system has 1 to 6 equations")
    _ask(
        isinstance(raw_box, list) and len(raw_box) == size, "the box has one interval per variable"
    )
    _ask(
        isinstance(raw_preconditioner, list) and len(raw_preconditioner) == size,
        "the preconditioner is square",
    )
    assert isinstance(raw_box, list) and isinstance(raw_preconditioner, list)
    polynomials = [_read_box_polynomial(raw, size) for raw in raw_polynomials]
    box: list[Interval] = []
    for raw in raw_box:
        _ask(isinstance(raw, list) and len(raw) == 2, "each box interval has two ends")
        assert isinstance(raw, list)
        low, high = (_fraction(value, "box ends are exact rational numbers") for value in raw)
        _ask(low < high, "each box interval has positive width")
        box.append((low, high))
    preconditioner: list[list[Fraction]] = []
    for raw in raw_preconditioner:
        _ask(isinstance(raw, list) and len(raw) == size, "the preconditioner is square")
        assert isinstance(raw, list)
        preconditioner.append(
            [_fraction(value, "preconditioner entries are exact rationals") for value in raw]
        )
    _ask(_nonsingular_rational_matrix(preconditioner), "the preconditioner is nonsingular")

    center = [(low + high) / 2 for low, high in box]
    jacobian = [
        [_interval_of(_derivative(poly, column), dict(enumerate(box))) for column in range(size)]
        for poly in polynomials
    ]
    point = {index: (value, value) for index, value in enumerate(center)}
    values = [_interval_of(poly, point) for poly in polynomials]
    image = _krawczyk_image(box, values, jacobian, preconditioner)
    _ask(
        all(box[i][0] < image[i][0] and image[i][1] < box[i][1] for i in range(size)),
        "the Krawczyk image lies strictly inside the box",
    )
    return _CheckedBox(tuple(polynomials), tuple(box))


def _krawczyk_image(
    box: Sequence[Interval],
    values: Sequence[Interval],
    jacobian: Sequence[Sequence[Interval]],
    preconditioner: Sequence[Sequence[Fraction]],
) -> list[Interval]:
    """Enclose the Newton image from bounded midpoint values and box derivatives."""
    size = len(box)
    center = [(low + high) / 2 for low, high in box]
    image: list[Interval] = []
    for row in range(size):
        base: Interval = (center[row], center[row])
        for column in range(size):
            base = _interval_sum(base, _scaled(values[column], -preconditioner[row][column]))
        correction: Interval = (Fraction(0), Fraction(0))
        for column in range(size):
            product: Interval = (Fraction(0), Fraction(0))
            for inner in range(size):
                term = jacobian[inner][column]
                scaled = _scaled(term, preconditioner[row][inner])
                product = (product[0] + scaled[0], product[1] + scaled[1])
            factor = (
                Fraction(int(row == column)) - product[1],
                Fraction(int(row == column)) - product[0],
            )
            offset = (box[column][0] - center[column], box[column][1] - center[column])
            term = _times_interval(factor, offset)
            correction = (correction[0] + term[0], correction[1] + term[1])
        image.append(_interval_sum(base, correction))
    return image


def _read_box_polynomial(data: object, size: int) -> Polynomial:
    """Read a sparse polynomial over local variable indices."""
    _ask(isinstance(data, list), "a polynomial is a list of terms")
    assert isinstance(data, list)
    result: Polynomial = {}
    for term in data:
        _ask(
            isinstance(term, list) and len(term) == 2,
            "a polynomial term has a coefficient and powers",
        )
        assert isinstance(term, list)
        coefficient = _fraction(term[0], "a coefficient is an exact rational")
        powers = term[1]
        _ask(isinstance(powers, list), "powers are a list")
        assert isinstance(powers, list)
        monomial: list[tuple[int, int]] = []
        for pair in powers:
            _ask(
                isinstance(pair, list)
                and len(pair) == 2
                and type(pair[0]) is int
                and 0 <= pair[0] < size
                and type(pair[1]) is int
                and 1 <= pair[1] <= _MOST_POWER,
                "a power names a variable and a positive bounded exponent",
            )
            assert isinstance(pair, list)
            monomial.append((pair[0], pair[1]))
        _ask(
            monomial == sorted(monomial) and len({name for name, _ in monomial}) == len(monomial),
            "powers are sorted and distinct",
        )
        key = tuple(monomial)
        _ask(coefficient != 0 and key not in result, "a nonzero term is listed only once")
        result[key] = coefficient
    return result


def _nonsingular_rational_matrix(rows: Sequence[Sequence[Fraction]]) -> bool:
    """Whether exact row reduction finds a pivot in every column."""
    size = len(rows)
    table = [list(row) for row in rows]
    for column in range(size):
        pivot = next((row for row in range(column, size) if table[row][column]), None)
        if pivot is None:
            return False
        table[column], table[pivot] = table[pivot], table[column]
        scale = table[column][column]
        table[column] = [value / scale for value in table[column]]
        for row in range(column + 1, size):
            scale = table[row][column]
            table[row] = [a - scale * b for a, b in zip(table[row], table[column], strict=True)]
    return True


# --- A rational Lyapunov certificate for a polynomial equilibrium. ---


def check_stability_certificate(data: object) -> bool:
    """Check an exact equilibrium and a strict quadratic Lyapunov witness."""
    try:
        _check_stability_certificate(data)
    except Refused, TypeError, ValueError, KeyError, ZeroDivisionError:
        return False
    return True


def check_routh_hurwitz_certificate(data: object) -> bool:
    """Check exact Routh-Hurwitz evidence for a rational matrix using only exact arithmetic."""
    try:
        _check_routh_hurwitz_certificate(data)
    except Refused, TypeError, ValueError, KeyError, ZeroDivisionError:
        return False
    return True


def check_instability_certificate(data: object) -> bool:
    """Check an exact positive-eigenpair witness for a polynomial equilibrium."""
    try:
        _check_instability_certificate(data)
    except Refused, TypeError, ValueError, KeyError, IndexError, ZeroDivisionError:
        return False
    return True


def check_spectral_certificate(data: object) -> bool:
    """Replay a Rayleigh-Ritz or finite density certificate without the producer."""
    try:
        _spectral_claim(data)
    except Refused, ValueError, TypeError, KeyError, IndexError, ZeroDivisionError:
        return False
    return True


def _check_spectrum_statement(s: Statement, data: Json, _before: Sequence[Statement]) -> None:
    _ask(
        not any((s.atoms, s.given, s.start, s.throughout, s.goal, s.always, s.rates, s.fixed)),
        "a finite spectrum claim uses its listed Hamiltonian or family alone",
    )
    s.explicit_words = _spectral_claim(data["finite_spectrum"])


def _spectral_claim(data: object) -> list[str]:
    _ask(isinstance(data, dict), "a finite spectrum certificate is a record")
    assert isinstance(data, dict)
    if data.get("kind") == "density_chain":
        return _density_chain_claim(data)
    _ask(
        data.get("kind") == "rayleigh_ritz"
        and set(data) == {"kind", "real", "imaginary", "polynomial"},
        "a Ritz certificate names its Hamiltonian and polynomial",
    )
    polynomial = _read_rationals(data["polynomial"], "characteristic polynomial")
    size = len(polynomial) - 1
    _ask(size > 0 and polynomial[0] == 1, "the polynomial is monic of positive degree")
    re = _read_rational_matrix(data["real"], size, "real part")
    _ask(_symmetric(re), "the real part is symmetric")
    im = data["imaginary"]
    if im != []:
        im = _read_rational_matrix(im, size, "imaginary part")
        _ask(
            all(im[i][j] == -im[j][i] for i in range(size) for j in range(i + 1)),
            "the imaginary part is skew-symmetric",
        )
        rows = [a + [-x for x in b] for a, b in zip(re, im, strict=True)]
        rows += [b + a for a, b in zip(re, im, strict=True)]
    else:
        rows = re

    # Both polynomials are monic of the same degree. Their difference has lower
    # degree and vanishes identically if it vanishes at these distinct arguments.
    # The realification of a complex Hermitian matrix repeats each eigenvalue twice.
    for point in range(len(rows)):
        value = Fraction()
        for coefficient in polynomial:
            value = value * point + coefficient
        shifted = [[point * (i == j) - x for j, x in enumerate(row)] for i, row in enumerate(rows)]
        _ask(_determinant(shifted) == (value**2 if im else value), "the determinant differs")

    # An orthonormal eigenbasis exists by the Hermitian spectral theorem. The quotient
    # is the convex combination of its eigenvalues weighted by squared amplitudes.
    entries = ", ".join(map(str, polynomial))
    return [
        "Hermitian Hamiltonian H = real part + i * imaginary part, with "
        f"real part {data['real']} and imaginary part {data['imaginary']}",
        "the ground energy is the least root of the monic polynomial with "
        f"coefficients {entries}, highest power first",
        "every nonzero complex state's Rayleigh quotient is at least that energy, "
        "with equality exactly in the ground eigenspace",
    ]


def _density_chain_claim(data: dict[str, Any]) -> list[str]:
    """Check the geometric premises of finite-chain Hohenberg-Kohn."""
    _ask(
        set(data) == {"kind", "hopping", "particles", "fillings", "parents"},
        "a density proof names the chain and its occupation graph witness",
    )
    hopping = _read_rationals(data["hopping"], "hopping")
    sites, particles = len(hopping) + 1, data["particles"]
    _ask(all(x > 0 for x in hopping), "every hopping is positive")
    _ask(type(particles) is int and 0 < particles < sites, "the chain is partially filled")
    fillings, parents = data["fillings"], data["parents"]
    _ask(
        isinstance(fillings, list)
        and isinstance(parents, list)
        and len(fillings) == len(parents) == comb(sites, particles),
        "there is one entry for each filling",
    )
    basis = set()
    for row in fillings:
        _ask(
            isinstance(row, list)
            and len(row) == sites
            and all(type(x) is int and x in (0, 1) for x in row)
            and sum(row) == particles,
            "each filling has the stated particle number",
        )
        basis.add(tuple(row))
    _ask(len(basis) == len(fillings), "the fillings are distinct and therefore complete")
    root = (1,) * particles + (0,) * (sites - particles)
    exchanges: set[int] = set()
    for row, parent in zip(fillings, parents, strict=True):
        current = tuple(row)
        _ask(type(parent) is int, "a parent names the bond of a leftward hop")
        if current == root:
            _ask(parent == -1, "the packed filling is the root")
        else:
            _ask(
                0 <= parent < sites - 1 and current[parent : parent + 2] == (0, 1),
                "a parent moves one particle left into an empty site",
            )
            # The parent is in the complete basis and strictly increases the occupation
            # tuple. Hence the parent links connect every filling to the packed root.
        exchanges.update(i for i in range(sites - 1) if current[i : i + 2] == (0, 1))
    _ask(len(exchanges) == sites - 1, "adjacent occupation differences span modulo constants")

    # The ordered fermion basis gives -hopping on every edge: a nearest-neighbor
    # hop crosses no other fermion. An arbitrary diagonal leaves this graph intact.
    # Replacing a ground state's coefficients by their moduli cannot raise the
    # Rayleigh quotient, so by Ritz equality the result is a ground eigenvector g.
    # A zero coordinate of g forces all its neighbors to vanish by the eigen-equation.
    # Connectivity would make g zero everywhere. With g strictly positive the form
    # of H-E is a sum over edges ij of t_ij*g_i*g_j*|z_i/g_i-z_j/g_j|^2, by Hg=Eg.
    # Its kernel is exactly the span of g, again by connectivity.
    #
    # For v and w with equal densities the two cross-trial Ritz gaps are nonnegative
    # and sum to (v-w) dot (rho_w-rho_v) = 0. Both vanish, so Ritz equality gives a
    # shared ground vector. Subtract its eigen-equations and divide by every g_i:
    # (v-w) dot occupation is constant. Adjacent exchanges give equal neighboring
    # entries of v-w, which proves uniqueness modulo a constant.
    #
    # At fixed v, minimize the expectation of the common Hamiltonian over normalized
    # states of each attainable density. Compactness gives this minimum. Adding
    # v dot rho gives the minimum of the full quotient on that fiber. Ritz and its
    # equality case give the minimum over densities, uniquely at the ground density.
    return [
        f"{particles} spinless fermions on {sites} open-chain sites "
        f"with hoppings {data['hopping']}",
        "the Hamiltonian has minus the hopping strength as the matrix entry of each "
        "nearest-neighbor hop in the occupation basis, a fixed real diagonal interaction, "
        "and the site potential times the occupations",
        "for every common diagonal interaction and every pair of real site potentials, "
        "the ground states are simple and equal ground densities imply "
        "a constant potential difference",
        "for each site potential the density functional is minimized "
        "uniquely at the ground density",
    ]


def check_linear_program_certificate(data: object) -> bool:
    """Check a serialized primal/dual or Farkas witness using only exact arithmetic."""
    try:
        _check_linear_program_certificate(data)
    except Refused, ValueError, TypeError, KeyError, IndexError, ZeroDivisionError:
        return False
    return True


def _check_hopf_statement(s: Statement, data: Json, _before: Sequence[Statement]) -> None:
    _ask(
        not any((s.atoms, s.given, s.start, s.throughout, s.goal, s.always, s.rates, s.fixed)),
        "a Hopf claim uses its listed family alone",
    )
    rates, (x, y, parameter), kind, crossing = _check_hopf_certificate(data["hopf"])
    atoms = [Atom("unknown", name) for name in ("x", "y", "mu")]
    s.explicit_words = [
        f"x' = {_formula_in_words(atoms, rates[0])}",
        f"y' = {_formula_in_words(atoms, rates[1])}",
        f"{kind} Hopf bifurcation at (x, y, mu) = ({x}, {y}, {parameter})",
        f"trace crosses zero in the {crossing} direction as mu increases",
    ]


def _check_hopf_certificate(
    data: object,
) -> tuple[list[Polynomial], tuple[Fraction, Fraction, Fraction], str, str]:
    """Check a planar Hopf point using the implicit equilibrium and rational second/third jets."""
    words = {"polynomials", "point", "kind", "crossing"}
    _ask(isinstance(data, dict) and set(data) == words, "a Hopf witness has four fields")
    assert isinstance(data, dict)
    raw = data["polynomials"]
    _ask(isinstance(raw, list) and len(raw) == 2, "a Hopf family has two rates")
    assert isinstance(raw, list)
    rates = [_read_box_polynomial(poly, 3) for poly in raw]
    x, y, mu = _read_rational_list(data["point"], 3, "the Hopf point")
    point = (x, y, mu)
    kind, crossing = data["kind"], data["crossing"]
    _ask(
        type(kind) is str and kind in ("supercritical", "subcritical"),
        "kind is supercritical or subcritical",
    )
    _ask(
        type(crossing) is str and crossing in ("increasing", "decreasing"),
        "crossing is increasing or decreasing",
    )
    assert isinstance(kind, str) and isinstance(crossing, str)
    _ask(not any(_evaluate_vector_field(rates, point)), "the point is not an equilibrium")

    first, second = rates
    fx, fy, fm = [_derivative(first, i) for i in range(3)]
    gx, gy, gm = [_derivative(second, i) for i in range(3)]
    (a, b, p), (c, d, q) = [
        [_evaluate_box_polynomial(poly, point) for poly in row]
        for row in ((fx, fy, fm), (gx, gy, gm))
    ]
    det = a * d - b * c
    _ask(det > 0, "the determinant must be positive at a Hopf point")
    _ask(a + d == 0, "the trace must be zero at a Hopf point")

    # The invertible state Jacobian gives a local equilibrium branch. Its derivative is
    # -J^{-1} times the parameter derivative of the field.
    tangent = ((b * q - d * p) / det, (c * p - a * q) / det, Fraction(1))
    slope = sum(
        weight * _evaluate_box_polynomial(_add(_derivative(fx, axis), _derivative(gy, axis)), point)
        for axis, weight in enumerate(tangent)
    )
    _ask(slope != 0, "the trace derivative is zero along the equilibrium branch")
    _ask((slope > 0) == (crossing == "increasing"), "the trace crosses in the wrong direction")
    lyapunov = _hopf_lyapunov_sign_value(first, second, point, a, c, det)
    _ask(lyapunov != 0, "the first Lyapunov coefficient is zero")
    _ask(
        (lyapunov < 0) == (kind == "supercritical"),
        "the first Lyapunov coefficient has the wrong sign",
    )
    return rates, point, kind, crossing


def _hopf_lyapunov_sign_value(
    first: Polynomial,
    second: Polynomial,
    point: tuple[Fraction, Fraction, Fraction],
    a: Fraction,
    c: Fraction,
    det: Fraction,
) -> Fraction:
    """Return a positive multiple of the planar first Lyapunov coefficient."""

    # In the basis (e_x, J e_x), the linear part is U' = -det V, V' = U.
    # c cannot vanish because the trace-zero determinant would then be -a².
    def directional(poly: Polynomial, u_order: int, v_order: int) -> Fraction:
        total = Fraction()
        for y_order in range(v_order + 1):
            term = poly
            for _ in range(u_order + v_order - y_order):
                term = _derivative(term, 0)
            for _ in range(y_order):
                term = _derivative(term, 1)
            scale = comb(v_order, y_order) * a ** (v_order - y_order) * c**y_order
            total += scale * _evaluate_box_polynomial(term, point)
        return total

    def f(i: int, j: int) -> Fraction:
        return directional(first, i, j) - a * g(i, j)

    def g(i: int, j: int) -> Fraction:
        return directional(second, i, j) / c

    f20, f11, f02 = f(2, 0), f(1, 1), f(0, 2)
    g20, g11, g02 = g(2, 0), g(1, 1), g(0, 2)
    # Scaling the second basis coordinate by sqrt(det) gives Kuznetsov's rotation form.
    # In the planar formula, multiplying by 8 sqrt(det) then cancels every square root.
    cubic = f(3, 0) + f(1, 2) / det + g(2, 1) + g(0, 3) / det
    quadratic = (
        f11 * (f20 + f02 / det) - g11 * (det * g20 + g02) - det * f20 * g20 + f02 * g02 / det
    )
    return cubic + quadratic / det


def _check_linear_statement(s: Statement, data: Json, _before: Sequence[Statement]) -> None:
    _ask(
        not any((s.atoms, s.given, s.start, s.throughout, s.goal, s.always, s.rates, s.fixed)),
        "a linear-program claim uses its listed constraints alone",
    )
    objective, constraints, variables, value = _check_linear_program_certificate(
        data["linear_program"]
    )

    def coefficients(row: Sequence[Fraction]) -> str:
        return "(" + ", ".join(map(str, row)) + ")"

    s.explicit_words = [
        f"linear program with {variables} nonnegative variables",
        *(f"constraint: {coefficients(row)} dot x <= {bound}" for row, bound in constraints),
        "so, no point meets the constraints"
        if value is None
        else f"so, the maximum of {coefficients(objective)} dot x is {value}",
    ]


def _check_linear_program_certificate(
    data: object,
) -> tuple[tuple[Fraction, ...], list[tuple[tuple[Fraction, ...], Fraction]], int, Fraction | None]:
    _ask(isinstance(data, dict), "an LP certificate is an object")
    assert isinstance(data, dict)
    kind = data.get("kind")
    _ask(kind in ("optimum", "infeasible"), "an LP certificate has an unknown kind")
    words = (
        {"kind", "constraints", "primal", "dual", "objective"}
        if kind == "optimum"
        else {"kind", "constraints", "ray", "variables"}
    )
    _ask(set(data) == words, "an LP certificate has missing or unknown fields")
    constraints = data["constraints"]
    _ask(isinstance(constraints, list), "constraints are a list")

    def number(value: object) -> Fraction:
        _ask(type(value) is int or isinstance(value, str), "an LP number is exact")
        if isinstance(value, str):
            try:
                return Fraction(value)
            except ValueError, ZeroDivisionError:
                _ask(False, "an LP number is exact")
        assert type(value) is int
        return Fraction(value)

    def vector(value: object, length: int | None = None) -> tuple[Fraction, ...]:
        _ask(isinstance(value, list), "an LP vector is a list")
        assert isinstance(value, list)
        result = tuple(number(part) for part in value)
        _ask(length is None or len(result) == length, "an LP vector has the wrong length")
        return result

    objective = vector(data["objective"]) if kind == "optimum" else ()
    variables = len(objective) if kind == "optimum" else data["variables"]
    _ask(type(variables) is int and variables >= 0, "the variable count is nonnegative")
    rows: list[tuple[Fraction, ...]] = []
    bounds: list[Fraction] = []
    for row in constraints:
        _ask(isinstance(row, list) and len(row) == 2, "a constraint has coefficients and a bound")
        assert isinstance(row, list)
        rows.append(vector(row[0], variables))
        bounds.append(number(row[1]))
    if kind == "optimum":
        primal, dual = vector(data["primal"], variables), vector(data["dual"], len(rows))
        _ask(all(v >= 0 for v in (*primal, *dual)), "a primal or dual value is negative")
        _ask(
            all(
                sum((a * x for a, x in zip(row, primal, strict=True)), Fraction()) <= b
                for row, b in zip(rows, bounds, strict=True)
            ),
            "the primal point violates a constraint",
        )
        _ask(
            all(
                sum((dual[i] * rows[i][j] for i in range(len(rows))), Fraction()) >= objective[j]
                for j in range(variables)
            ),
            "the dual does not bound the objective",
        )
        value = sum((a * x for a, x in zip(objective, primal, strict=True)), Fraction())
        _ask(
            value == sum((y * b for y, b in zip(dual, bounds, strict=True)), Fraction()),
            "the primal and dual values differ",
        )
    else:
        ray = vector(data["ray"], len(rows))
        _ask(all(v >= 0 for v in ray), "a Farkas weight is negative")
        _ask(
            all(
                sum((ray[i] * rows[i][j] for i in range(len(rows))), Fraction()) >= 0
                for j in range(variables)
            ),
            "the Farkas ray has a negative coefficient",
        )
        _ask(
            sum((y * b for y, b in zip(ray, bounds, strict=True)), Fraction()) < 0,
            "the Farkas ray does not contradict the bounds",
        )
        value = None
    return objective, list(zip(rows, bounds, strict=True)), variables, value


def _check_production_statement(s: Statement, data: Json, _before: Sequence[Statement]) -> None:
    _ask(
        not any(
            (s.atoms, s.given, s.start, s.throughout, s.goal, s.always, s.rates, s.fixed, s.endings)
        ),
        "a production claim uses its listed model alone",
    )
    s.explicit_words = _production_words(data["production"])


def _production_number(value: Json) -> Fraction:
    _ask(type(value) is str, "a production certificate number must be an exact rational string")
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError) as error:
        raise Refused("a production certificate number must be an exact rational string") from error


def _production_names(data: Json) -> list[str]:
    _ask(
        isinstance(data, list)
        and all(type(name) is str and name.strip() for name in data)
        and data == sorted(set(data)),
        "production species names must be distinct and in order",
    )
    for name in data:
        _quoted(name, "name of a species")
    return list(data)


def _essentiality_words(data: Json) -> list[str]:
    _ask(
        set(data) == {"kind", "gene", "genes", "rules", "intact", "knockout"},
        "wrong fields in essentiality certificate",
    )
    gene, rules, intact, knockout = (data[key] for key in ("gene", "rules", "intact", "knockout"))
    _ask(
        type(gene) is str and bool(gene.strip()) and isinstance(rules, list),
        "invalid knockout gene or rules",
    )
    _ask(
        isinstance(intact, dict) and intact.get("kind") == "flux_bound",
        "essentiality needs an intact optimum",
    )
    _ask(
        isinstance(knockout, dict)
        and knockout.get("kind") in ("flux_bound", "flux_infeasible", "flux_forced"),
        "essentiality needs a knockout optimum, a Farkas ray, or a forced reaction",
    )
    genes = _production_names(data["genes"])
    _ask(gene in genes, "the knockout gene must be present")
    premises = _production_words(intact)
    if knockout["kind"] != "flux_forced":
        # Its words are discarded because every one of them is derived again from the checked
        # fields below: the knockout's matrix, bounds, and objective must be exactly the intact
        # ones minus the deleted reactions, and only the intact words state the premises. This
        # call only replays the LP witness, so a knockout with a false optimum or Farkas ray is
        # refused.
        _production_words(knockout)
    width = len(intact["matrix"][0])
    seen: set[int] = set()
    gene_set = set(genes)
    descriptions = []
    deleted = set()
    for entry in rules:
        _ask(
            isinstance(entry, list) and len(entry) == 2,
            "each rule needs a reaction and alternatives",
        )
        index, alternatives = entry
        _ask(
            type(index) is int and 0 <= index < width and index not in seen,
            "each rule must name a distinct ordinary reaction",
        )
        _ask(
            not seen or index > max(seen),
            "rules must be listed in increasing order of reaction",
        )
        seen.add(index)
        _ask(
            isinstance(alternatives, list)
            and bool(alternatives)
            and all(
                isinstance(part, list)
                and bool(part)
                and all(type(name) is str and name in gene_set for name in part)
                for part in alternatives
            ),
            "each rule needs nonempty alternatives of gene names",
        )
        _ask(
            alternatives == sorted(alternatives)
            and all(a != b for a, b in pairwise(alternatives))
            and all(part == sorted(set(part)) for part in alternatives),
            "the alternatives of a rule must be sorted, without repeats",
        )
        choices = " or ".join("(" + " and ".join(map(repr, part)) + ")" for part in alternatives)
        descriptions.append(f"reaction {index + 1} requires {choices}")
        if all(gene in part for part in alternatives):
            deleted.add(index)
    kept = [index for index in range(width) if index not in deleted]
    # A knockout sets each deleted flux to zero, so a deleted reaction that must run at a positive
    # minimum leaves no steady state. Dropping its column would also drop that minimum, so such a
    # knockout is lethal for this reason alone and no other witness may claim otherwise.
    forced = [
        index
        for index in sorted(deleted)
        if intact["reaction_bounds"][index][0] is not None
        and _production_number(intact["reaction_bounds"][index][0]) > 0
    ]
    if forced:
        _ask(
            knockout["kind"] == "flux_forced",
            "a deleted reaction must not have a positive lower bound unless the knockout is "
            "stated as forced",
        )
    value = _production_value(intact["program"])
    _ask(value > 0, "the intact objective must be positive")
    if knockout["kind"] == "flux_forced":
        _ask(
            set(knockout) == {"kind", "reaction"}
            and bool(forced)
            and type(knockout["reaction"]) is int
            and knockout["reaction"] == forced[0],
            "a forced knockout names the first deleted reaction with a positive lower bound",
        )
        lower = _production_number(intact["reaction_bounds"][forced[0]][0])
        outcome = (
            f"the knockout has no steady state because reaction {forced[0] + 1} is deleted "
            f"but must carry at least {lower} {intact['unit']}"
        )
    else:
        outcome = _knockout_outcome(intact, knockout, kept)
    removed = ", ".join(str(i + 1) for i in sorted(deleted)) or "none"
    return [
        *premises,
        "present genes: " + ", ".join(map(repr, genes)),
        *descriptions,
        f"deleting {gene!r} removes ordinary reactions: {removed}",
        f"for deletion of {gene!r} in medium {intact['medium']!r}, the intact objective "
        f"attains {value} {intact['unit']} and {outcome}",
    ]


def _knockout_outcome(intact: Json, knockout: Json, kept: list[int]) -> str:
    """Check a knockout's LP against the intact one without the deleted columns."""
    _ask(
        all(knockout[key] == intact[key] for key in ("medium", "exchanges", "species", "unit"))
        and knockout["matrix"] == [[row[i] for i in kept] for row in intact["matrix"]]
        and knockout["reaction_bounds"] == [intact["reaction_bounds"][i] for i in kept],
        "the knockout must remove exactly the disabled reaction columns and bounds",
    )
    indices = {old: new for new, old in enumerate(kept)}
    if knockout["kind"] == "flux_infeasible":
        return "the knockout has no steady state by a Farkas ray"
    expected = [
        [indices[key] if type(key) is int else key, coefficient]
        for key, coefficient in intact["formula"]
        if type(key) is str or key in indices
    ]
    _ask(knockout["formula"] == expected, "the knockout must retain the intact objective")
    remaining = _production_value(knockout["program"])
    _ask(remaining >= 0, "the knockout objective must be nonnegative")
    return f"the knockout objective attains {remaining} {intact['unit']}"


def _production_value(program: Json) -> Fraction:
    return sum(
        (
            _production_number(c) * _production_number(v)
            for c, v in zip(program["objective"], program["primal"], strict=True)
        ),
        Fraction(),
    )


def _network_words(
    names: list[str], matrix: list[list[int]], limits: list[str] | None = None
) -> list[str]:
    """The species, and each reaction as its column of the matrix: what it uses up -> what it
    makes. For a bounded claim, `limits` says how fast each reaction may run."""

    def side(column: Sequence[int], sign: int) -> str:
        parts = [
            ("" if abs(n) == 1 else f"{abs(n)} ") + repr(name)
            for name, n in zip(names, column, strict=True)
            if n * sign > 0
        ]
        return " + ".join(parts) or "nothing"

    words = [f"species: {', '.join(map(repr, names))}"]
    for i, column in enumerate(zip(*matrix, strict=True)):
        limit = "" if limits is None else f", {limits[i]}"
        words.append(f"reaction {i + 1}: {side(column, -1)} -> {side(column, 1)}{limit}")
    return words


def _production_words(data: Json) -> list[str]:
    """Check the witness and generate the conclusion from the replayed fields."""
    _ask(isinstance(data, dict), "a production certificate is an object")
    kind = data.get("kind")
    if kind == "essentiality":
        return _essentiality_words(data)
    _ask(
        kind
        in ("conservation", "weak_flux", "optimum", "infeasible", "flux_bound", "flux_infeasible"),
        "unknown production certificate form",
    )
    structural = kind in ("conservation", "weak_flux")
    _ask(
        set(data)
        == {"kind", "species", "matrix"}
        | (
            {"formula"}
            if kind == "flux_bound"
            else set()
            if kind == "flux_infeasible"
            else {"target"}
        )
        | (
            {"nutrients", "witness"}
            if structural
            else {"medium", "unit", "reaction_bounds", "exchanges", "rows", "program"}
        ),
        "wrong fields in production certificate",
    )
    names = _production_names(data["species"])
    target: str | None = data.get("target")
    _ask(
        kind in ("flux_bound", "flux_infeasible") or (type(target) is str and target in names),
        "the production target must be a listed species",
    )
    matrix = data["matrix"]
    _ask(
        bool(names)
        and isinstance(matrix, list)
        and len(matrix) == len(names)
        and all(isinstance(row, list) and all(type(x) is int for x in row) for row in matrix)
        and all(len(row) == len(matrix[0]) for row in matrix),
        "the internal stoichiometric matrix must have an integer row per species",
    )
    if structural:
        assert target is not None
        return _weak_production_words(data, names, matrix, target)
    return _bounded_production_words(data, names, matrix, target)


def _weak_production_words(
    data: Json, names: list[str], matrix: list[list[int]], target: str
) -> list[str]:
    nutrients = _production_names(data["nutrients"])
    _ask(set(nutrients) <= set(names), "nutrients must be listed species")
    witness = data["witness"]
    _ask(isinstance(witness, list), "a production witness must be a list")
    values = [_production_number(x) for x in witness]
    target_row = names.index(target)
    width = len(matrix[0])
    supplies = ", ".join(map(repr, nutrients)) or "no nutrients"
    if data["kind"] == "conservation":
        _ask(len(values) == len(names), "give one conservation weight per species")
        _ask(
            all(value >= 0 for value in values)
            and values[target_row] > 0
            and all(values[names.index(name)] == 0 for name in nutrients),
            "conservation weights must be nonnegative, positive at the target, "
            "and zero at nutrients",
        )
        _ask(
            all(
                sum(value * coefficient for value, coefficient in zip(values, col, strict=True))
                == 0
                for col in zip(*matrix, strict=True)
            ),
            "a conservation weight combination changes in a reaction",
        )
        pool = ", ".join(repr(name) for name, value in zip(names, values, strict=True) if value)
        return [
            *_network_words(names, matrix),
            f"{target!r} is not weakly producible from {supplies} by conservation of "
            f"a weighted pool of {pool}",
        ]
    _ask(len(values) == width + len(nutrients), "give a flux per reaction and nutrient")
    intake = dict(zip(nutrients, values[width:], strict=True))
    _ask(all(value >= 0 for value in intake.values()), "a nutrient input is negative")
    for name, row in zip(names, matrix, strict=True):
        net = sum(x * v for x, v in zip(row, values[:width], strict=True)) + intake.get(name, 0)
        _ask(net >= int(name == target), "the weak flux fails the net production requirements")
    return [
        *_network_words(names, matrix),
        f"{target!r} is weakly producible from {supplies} by a reversible flux witness",
    ]


def _bounded_production_words(
    data: Json, names: list[str], matrix: list[list[int]], target: str | None
) -> list[str]:
    medium, unit = data["medium"], data["unit"]
    _ask(type(medium) is str and bool(medium.strip()), "give the medium a name")
    _quoted(medium, "name of the medium")
    _ask(unit in ("mol/s", "mol/kg/s"), "give the flux unit")
    exchanges = data["exchanges"]
    _ask(
        isinstance(exchanges, list)
        and all(isinstance(item, list) and len(item) == 3 for item in exchanges),
        "each exchange gives a species and two limits",
    )
    boundary = _production_names([item[0] for item in exchanges])
    _ask(set(boundary) <= set(names), "exchanges must name listed species")
    outside = {name: (_production_number(lo), _production_number(hi)) for name, lo, hi in exchanges}
    _ask(
        all(lo >= 0 and hi >= 0 for lo, hi in outside.values()),
        "exchange magnitudes are nonnegative",
    )
    if target is not None:
        boundary = sorted(set(boundary) | {target})
    reactions = len(matrix[0])
    width = reactions + 2 * len(boundary)
    program = data["program"]
    costs, constraints, variables, value = _check_linear_program_certificate(program)
    kind = {"flux_bound": "optimum", "flux_infeasible": "infeasible"}.get(
        data["kind"], data["kind"]
    )
    _ask(program["kind"] == kind and variables == width, "the LP form or width differs")

    def unit_row(index: int, sign: int = 1) -> tuple[Fraction, ...]:
        return tuple(Fraction(sign if i == index else 0) for i in range(width))

    expected: list[tuple[tuple[Fraction, ...], Fraction]] = []
    provenance: list[list[str | int]] = []
    for name, internal in zip(names, matrix, strict=True):
        row = tuple(map(Fraction, internal)) + tuple(
            x for item in boundary for x in (-Fraction(item == name), Fraction(item == name))
        )
        expected.extend([(row, Fraction(0)), (tuple(-x for x in row), Fraction(0))])
        provenance.extend([["balance+", name], ["balance-", name]])
    limits = data["reaction_bounds"]
    _ask(
        isinstance(limits, list)
        and len(limits) == reactions
        and all(isinstance(pair, list) and len(pair) == 2 for pair in limits),
        "give two bound entries per reaction",
    )
    required: dict[int, str] = {}
    runs: list[str] = []
    for i, (lower, upper) in enumerate(limits):
        lo = Fraction(0) if lower is None else _production_number(lower)
        hi = None if upper is None else _production_number(upper)
        _ask(
            lo >= 0 and (hi is None or hi >= lo),
            "ordinary flux bounds must be ordered and nonnegative",
        )
        bounds = [f"at least {lo} {unit}"] if lower is not None else []
        bounds += [f"at most {hi} {unit}"] if hi is not None else []
        runs.append(" ".join(["runs forward", *bounds[:1], *(f"and {b}" for b in bounds[1:])]))
        if lower is not None:
            if lo > 0:
                required[len(expected)] = f"reaction {i + 1} requires at least {lo} {unit}"
            expected.append((unit_row(i, -1), -lo))
            provenance.append(["lower", i])
        if hi is not None:
            expected.append((unit_row(i), hi))
            provenance.append(["upper", i])
    exchanged: list[str] = []
    for i, name in enumerate(boundary):
        index = reactions + 2 * i
        if name in outside:
            uptake, secretion = outside[name]
            expected.append((unit_row(index), secretion))
            provenance.append(["secretion", name])
            given_off = f"at most {secretion} {unit}"
        else:
            uptake = Fraction(0)
            given_off = "without limit"
        expected.append((unit_row(index + 1), uptake))
        provenance.append(["uptake", name])
        exchanged.append(
            f"in medium {medium!r}, {name!r} is taken up at most {uptake} {unit} "
            f"and given off {given_off}"
        )
    premises = [
        *_network_words(names, matrix, runs),
        *(exchanged or [f"in medium {medium!r}, nothing is exchanged"]),
    ]
    _ask(
        isinstance(data["rows"], list)
        and all(
            isinstance(row, list) and len(row) == 2 and type(row[1]) in (str, int)
            for row in data["rows"]
        )
        and data["rows"] == provenance
        and constraints == expected,
        "LP rows or their reaction provenance differ from the stated network constraints",
    )
    if data["kind"] == "flux_infeasible":
        return [*premises, f"a Farkas ray rules out steady state in medium {medium!r}"]
    if target is None:
        return [
            *premises,
            *_flux_bound_words(data["formula"], reactions, boundary, costs, value, medium, unit),
        ]
    if value is None:
        used = [
            reason for i, reason in required.items() if _production_number(program["ray"][i]) > 0
        ]
        _ask(bool(used), "a Farkas proof must use a positive reaction lower bound")
        return [
            *premises,
            f"for {target!r} in medium {medium!r}, a Farkas ray rules out steady state "
            f"under the declared constraints ({'; '.join(used)})",
        ]
    output = reactions + 2 * boundary.index(target)
    _ask(
        costs
        == tuple(a + b for a, b in zip(unit_row(output), unit_row(output + 1, -1), strict=True)),
        "the LP objective must be the target's signed net export",
    )
    _ask(value <= 0, "the production optimum allows positive export")
    return [
        *premises,
        f"a primal and dual witness bounds steady-state production of {target!r} "
        f"in medium {medium!r} above by {value} {unit}",
    ]


def _flux_bound_words(
    formula: Json,
    reactions: int,
    boundary: list[str],
    costs: tuple[Fraction, ...],
    value: Fraction | None,
    medium: str,
    unit: str,
) -> list[str]:
    _ask(isinstance(formula, list), "a flux formula lists coordinates and coefficients")
    expected = [Fraction(0)] * len(costs)
    seen: set[int | str] = set()
    terms = []
    for term in formula:
        _ask(isinstance(term, list) and len(term) == 2, "give a coordinate and coefficient")
        coordinate, raw = term
        _ask(
            (type(coordinate) is int and 0 <= coordinate < reactions)
            or (type(coordinate) is str and coordinate in boundary),
            "a flux coordinate must name an ordinary reaction or a declared exchange",
        )
        _ask(coordinate not in seen, "each flux coordinate occurs once")
        seen.add(coordinate)
        coefficient = _production_number(raw)
        if type(coordinate) is int:
            expected[coordinate] = coefficient
            label = f"reaction {coordinate + 1}"
        else:
            index = reactions + 2 * boundary.index(coordinate)
            expected[index : index + 2] = [coefficient, -coefficient]
            label = f"{coordinate!r} exchange"
        if coefficient:
            terms.append(f"({coefficient}) * {label}")
    _ask(tuple(expected) == costs, "the LP objective differs from the flux formula")
    expression = " + ".join(terms) or "0"
    return [f"in medium {medium!r}, the steady-state maximum of {expression} is {value} {unit}"]


def _check_stability_certificate(data: object) -> None:
    """Recompute the vector field, Jacobian, and Sylvester tests without the stability search."""
    words = {"polynomials", "point", "lyapunov"}
    _ask(isinstance(data, dict) and set(data) == words, "a stability witness has three fields")
    assert isinstance(data, dict)
    raw_polynomials, raw_point, raw_lyapunov = (
        data["polynomials"],
        data["point"],
        data["lyapunov"],
    )
    _ask(isinstance(raw_polynomials, list), "the rates are listed")
    assert isinstance(raw_polynomials, list)
    size = len(raw_polynomials)
    _ask(1 <= size <= 6, "a stability system has 1 to 6 variables")
    polynomials = [_read_box_polynomial(raw, size) for raw in raw_polynomials]
    point = _read_rational_list(raw_point, size, "the equilibrium point")
    lyapunov = _read_rational_matrix(raw_lyapunov, size, "the Lyapunov matrix")
    _ask(
        all(value == 0 for value in _evaluate_vector_field(polynomials, point)),
        "the point is an equilibrium",
    )
    _ask(_symmetric(lyapunov), "the Lyapunov matrix is symmetric")
    _ask(_positive_definite(lyapunov), "the Lyapunov matrix is positive definite")
    jacobian = [
        [_evaluate_box_polynomial(_derivative(poly, column), point) for column in range(size)]
        for poly in polynomials
    ]
    product = _multiply_rational_matrices(lyapunov, jacobian)
    transpose_product = _multiply_rational_matrices(_transpose_rational_matrix(jacobian), lyapunov)
    symmetric = [
        [product[i][j] + transpose_product[i][j] for j in range(size)] for i in range(size)
    ]
    _ask(_symmetric(symmetric), "the Lyapunov derivative matrix is symmetric")
    negative = [[-value for value in row] for row in symmetric]
    _ask(_positive_definite(negative), "the Lyapunov derivative is negative definite")


def _check_instability_certificate(data: object) -> None:
    """Recompute the equilibrium Jacobian and check its positive rational eigenpair."""
    fields = {"polynomials", "point", "eigenvalue", "eigenvector"}
    _ask(isinstance(data, dict) and set(data) == fields, "an instability witness has four fields")
    assert isinstance(data, dict)
    raw_polynomials = data["polynomials"]
    _ask(isinstance(raw_polynomials, list), "the rates are listed")
    assert isinstance(raw_polynomials, list)
    size = len(raw_polynomials)
    _ask(1 <= size <= 6, "an instability system has 1 to 6 variables")
    polynomials = [_read_box_polynomial(raw, size) for raw in raw_polynomials]
    point = _read_rational_list(data["point"], size, "the equilibrium point")
    eigenvalue = _fraction(data["eigenvalue"], "the eigenvalue is rational")
    eigenvector = _read_rational_list(data["eigenvector"], size, "the eigenvector")
    _ask(eigenvalue > 0, "the eigenvalue is positive")
    _ask(any(eigenvector), "the eigenvector is nonzero")
    _ask(
        all(value == 0 for value in _evaluate_vector_field(polynomials, point)),
        "the point is an equilibrium",
    )
    jacobian = [
        [_evaluate_box_polynomial(_derivative(poly, column), point) for column in range(size)]
        for poly in polynomials
    ]
    image = [
        sum((jacobian[row][column] * eigenvector[column] for column in range(size)), Fraction())
        for row in range(size)
    ]
    _ask(
        image == [eigenvalue * value for value in eigenvector],
        "the vector is not an eigenvector for the stated eigenvalue",
    )


def _check_routh_hurwitz_certificate(data: object) -> None:
    """Recompute characteristic coefficients and all leading Hurwitz determinants."""
    fields = {"jacobian", "characteristic", "determinants"}
    _ask(isinstance(data, dict) and set(data) == fields, "Routh-Hurwitz evidence has three fields")
    assert isinstance(data, dict)
    raw_jacobian = data["jacobian"]
    _ask(isinstance(raw_jacobian, list), "the Jacobian is a listed square matrix")
    assert isinstance(raw_jacobian, list)
    size = len(raw_jacobian)
    _ask(1 <= size <= 6, "a Routh-Hurwitz matrix has 1 to 6 rows")
    jacobian = _read_rational_matrix(raw_jacobian, size, "the Jacobian")
    characteristic = _read_rational_list(
        data["characteristic"], size, "characteristic coefficients"
    )
    determinants = _read_rational_list(data["determinants"], size, "Hurwitz determinants")
    found = _characteristic_coefficients(jacobian)
    _ask(characteristic == found, "the characteristic coefficients do not match the Jacobian")
    coefficients = [Fraction(1), *found]
    hurwitz = [
        [
            coefficients[index] if 0 <= index < len(coefficients) else Fraction(0)
            for index in (2 * column - row + 1 for column in range(size))
        ]
        for row in range(size)
    ]
    expected = [
        _determinant([row[:minor] for row in hurwitz[:minor]]) for minor in range(1, size + 1)
    ]
    _ask(determinants == expected, "the Hurwitz determinants do not match the coefficients")
    _ask(all(value > 0 for value in determinants), "a Hurwitz determinant is not positive")


def _characteristic_coefficients(
    matrix: Sequence[Sequence[Fraction]],
) -> list[Fraction]:
    """The exact coefficients after the leading one in det(lambda I - matrix)."""
    size = len(matrix)
    current = [[Fraction(int(row == column)) for column in range(size)] for row in range(size)]
    coefficients: list[Fraction] = []
    for order in range(1, size + 1):
        product = _multiply_rational_matrices(matrix, current)
        coefficient = -sum((product[i][i] for i in range(size)), Fraction()) / order
        coefficients.append(coefficient)
        for diagonal in range(size):
            product[diagonal][diagonal] += coefficient
        current = product
    return coefficients


def _read_rational_list(data: object, size: int, what: str) -> list[Fraction]:
    _ask(isinstance(data, list) and len(data) == size, f"{what} has one entry per variable")
    assert isinstance(data, list)
    return [_fraction(value, f"{what} uses exact rationals") for value in data]


def _read_rational_matrix(data: object, size: int, what: str) -> list[list[Fraction]]:
    _ask(isinstance(data, list) and len(data) == size, f"{what} is square")
    assert isinstance(data, list)
    return [_read_rational_list(row, size, what) for row in data]


def _evaluate_box_polynomial(poly: Polynomial, point: Sequence[Fraction]) -> Fraction:
    return _interval_of(poly, {index: (value, value) for index, value in enumerate(point)})[0]


def _evaluate_vector_field(
    polynomials: Sequence[Polynomial], point: Sequence[Fraction]
) -> list[Fraction]:
    return [_evaluate_box_polynomial(poly, point) for poly in polynomials]


def _symmetric(matrix: Sequence[Sequence[Fraction]]) -> bool:
    return all(
        matrix[row][column] == matrix[column][row]
        for row in range(len(matrix))
        for column in range(row)
    )


def _positive_definite(matrix: Sequence[Sequence[Fraction]]) -> bool:
    return all(
        _determinant([row[:size] for row in matrix[:size]]) > 0
        for size in range(1, len(matrix) + 1)
    )


def _determinant(rows: Sequence[Sequence[Fraction]]) -> Fraction:
    """Compute a rational determinant by elimination, including row-swap signs."""
    size = len(rows)
    table = [list(row) for row in rows]
    result = Fraction(1)
    for column in range(size):
        pivot = next((row for row in range(column, size) if table[row][column]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            table[column], table[pivot] = table[pivot], table[column]
            result = -result
        value = table[column][column]
        result *= value
        for row in range(column + 1, size):
            scale = table[row][column] / value
            for index in range(column + 1, size):
                table[row][index] -= scale * table[column][index]
    return result


def _multiply_rational_matrices(
    left: Sequence[Sequence[Fraction]], right: Sequence[Sequence[Fraction]]
) -> list[list[Fraction]]:
    size = len(left)
    return [
        [sum((left[i][k] * right[k][j] for k in range(size)), Fraction()) for j in range(size)]
        for i in range(size)
    ]


def _transpose_rational_matrix(matrix: Sequence[Sequence[Fraction]]) -> list[list[Fraction]]:
    return [list(column) for column in zip(*matrix, strict=True)]


# --- Matrix exponentials at exact or symbolic time. ---


def check_exponential_certificate(data: object) -> bool:
    """Check a matrix exponential's Taylor bound or its symbolic differential equation."""
    try:
        if isinstance(data, dict) and set(data) == {"generator", "terms"}:
            _check_symbolic_exponential(data)
        else:
            _check_exponential_certificate(data)
    except Refused, TypeError, ValueError, KeyError, ZeroDivisionError:
        return False
    return True


def _check_exponential_certificate(data: object) -> None:
    """Recompute `sum (At)^k/k!` and independently bound its omitted tail."""
    fields = {"generator", "time", "degree", "value", "exact", "error_bound"}
    _ask(
        isinstance(data, dict) and set(data) == fields, "an exponential certificate has six fields"
    )
    assert isinstance(data, dict)
    raw_generator = data["generator"]
    _ask(isinstance(raw_generator, list), "the generator matrix is written as rows")
    assert isinstance(raw_generator, list)
    size = len(raw_generator)
    _ask(1 <= size <= 6, "a generator is 1 to 6 square")
    generator = _read_rational_matrix(raw_generator, size, "generator")
    value = _read_rational_matrix(data["value"], size, "exponential value")
    time = _fraction(data["time"], "time is an exact rational")
    degree = data["degree"]
    _ask(type(degree) is int and 0 <= degree <= 64, "the Taylor degree is from 0 to 64")
    exact = data["exact"]
    _ask(type(exact) is bool, "the result is exact or bounded")
    bound = _fraction(data["error_bound"], "the error bound is an exact rational")
    _ask(bound >= 0, "the error bound is nonnegative")

    identity = [[Fraction(int(row == column)) for column in range(size)] for row in range(size)]
    total = [row[:] for row in identity]
    term = [row[:] for row in identity]
    for order in range(1, degree + 1):
        product = _multiply_rational_matrices(term, generator)
        term = [[entry * time / order for entry in row] for row in product]
        total = [[total[i][j] + term[i][j] for j in range(size)] for i in range(size)]
    _ask(value == total, "the written value is the exact rational Taylor sum")

    next_product = _multiply_rational_matrices(term, generator)
    next_term = [[entry * time / (degree + 1) for entry in row] for row in next_product]
    nilpotent_through_degree = time == 0 or all(entry == 0 for row in next_term for entry in row)
    _ask(exact is nilpotent_through_degree, "exactness agrees with a zero next Taylor term")
    if exact:
        _ask(bound == 0, "an exact exponential has zero error")
        return
    norm = max(
        (sum((abs(value) for value in row), Fraction()) for row in generator),
        default=Fraction(0),
    )
    argument = norm * abs(time)
    _ask(argument < 1, "the Taylor remainder bound requires ||A||∞ times |time| below one")
    required = argument ** (degree + 1) / (factorial(degree + 1) * (1 - argument))
    _ask(bound >= required, "the written bound covers the Taylor remainder")


def _check_symbolic_exponential(data: dict[str, Json]) -> None:
    """Check M(0) = I and M' = AM coefficient by coefficient for polynomial-exponential M."""
    raw_generator = data["generator"]
    _ask(
        isinstance(raw_generator, list) and 1 <= len(raw_generator) <= 6,
        "a generator is 1 to 6 square",
    )
    assert isinstance(raw_generator, list)
    size = len(raw_generator)
    generator = _read_rational_matrix(raw_generator, size, "generator")
    raw_terms = data["terms"]
    _ask(isinstance(raw_terms, list) and 1 <= len(raw_terms) <= size, "one term per distinct rate")
    assert isinstance(raw_terms, list)
    zero = [[Fraction(0)] * size for _ in range(size)]
    initial = [row[:] for row in zero]
    seen: set[Fraction] = set()
    remaining = size
    for term in raw_terms:
        _ask(
            isinstance(term, dict) and set(term) == {"rate", "coefficients"},
            "a symbolic exponential term lists its rate and polynomial coefficients",
        )
        assert isinstance(term, dict)
        rate = _fraction(term["rate"], "the rate is an exact rational")
        _ask(rate not in seen, "symbolic exponential rates are distinct")
        seen.add(rate)
        raw_coefficients = term["coefficients"]
        _ask(
            isinstance(raw_coefficients, list) and 1 <= len(raw_coefficients) <= remaining,
            "the total number of coefficients is at most the matrix size",
        )
        assert isinstance(raw_coefficients, list)
        remaining -= len(raw_coefficients)
        coefficients = [
            _read_rational_matrix(item, size, "polynomial coefficient") for item in raw_coefficients
        ]
        for i in range(size):
            for j in range(size):
                initial[i][j] += coefficients[0][i][j]
        pairs = zip(coefficients, [*coefficients[1:], zero], strict=True)
        for degree, (current, following) in enumerate(pairs):
            product = _multiply_rational_matrices(generator, current)
            _ask(
                all(
                    (degree + 1) * following[i][j] + rate * current[i][j] == product[i][j]
                    for i in range(size)
                    for j in range(size)
                ),
                "the derivative and the generator product agree at each degree",
            )
    _ask(
        all(initial[i][j] == int(i == j) for i in range(size) for j in range(size)),
        "the symbolic exponential starts at the identity",
    )


def check_linear_motion_certificate(data: object) -> bool:
    """Check a linear-motion state against its exponential and initial vector."""
    try:
        _check_linear_motion_certificate(data)
    except Refused, TypeError, ValueError, KeyError, ZeroDivisionError:
        return False
    return True


def _check_linear_motion_certificate(data: object) -> None:
    """Verify the matrix exponential, its action on the start, and the propagated error."""
    fields = {"exponential", "initial", "values", "error_bound"}
    _ask(
        isinstance(data, dict) and set(data) == fields, "a motion-state certificate has four fields"
    )
    assert isinstance(data, dict)
    exponential = data["exponential"]
    _check_exponential_certificate(exponential)
    assert isinstance(exponential, dict)
    raw_value = exponential["value"]
    assert isinstance(raw_value, list)
    size = len(raw_value)
    matrix_value = _read_rational_matrix(raw_value, size, "exponential value")
    initial = _read_rational_list(data["initial"], size, "initial state")
    state = _read_rational_list(data["values"], size, "motion state")
    expected = [
        sum((matrix_value[row][column] * initial[column] for column in range(size)), Fraction())
        for row in range(size)
    ]
    _ask(state == expected, "the motion state is the exponential times its initial state")
    matrix_error = _fraction(exponential["error_bound"], "the matrix error is rational")
    state_error = _fraction(data["error_bound"], "the state error is rational")
    initial_norm = max((abs(value) for value in initial), default=Fraction(0))
    _ask(
        state_error >= initial_norm * matrix_error,
        "the state error covers the propagated matrix error",
    )


# --- The integer trace of a planar or spatial lattice isometry. ---


def check_crystallographic_certificate(data: object) -> bool:
    """Check the hypotheses and trace-derived order of a 2D or 3D lattice rotation."""
    try:
        _check_crystallographic_certificate(data)
    except Refused, TypeError, ValueError, KeyError, ZeroDivisionError:
        return False
    return True


def _check_crystallographic_certificate(data: object) -> None:
    """Check an integer isometry in a positive rational metric and its trace-derived order."""
    fields = {"transform", "metric", "trace", "order"}
    _ask(isinstance(data, dict) and set(data) == fields, "a lattice certificate has four fields")
    assert isinstance(data, dict)
    transform = data["transform"]
    _ask(
        isinstance(transform, list)
        and len(transform) in (2, 3)
        and all(isinstance(row, list) and len(row) == len(transform) for row in transform),
        "a lattice transform is a 2 by 2 or 3 by 3 matrix",
    )
    assert isinstance(transform, list)
    size = len(transform)
    _ask(
        all(type(value) is int for row in transform for value in row),
        "lattice transform entries are integers",
    )
    transform_q = [[Fraction(value) for value in row] for row in transform]
    metric = _read_rational_matrix(data["metric"], size, "lattice metric")
    _ask(_symmetric(metric), "the lattice metric is symmetric")
    _ask(_positive_definite(metric), "the lattice metric is positive definite")
    _ask(_determinant(transform_q) == 1, "the lattice isometry preserves orientation")
    gram_after = _multiply_rational_matrices(
        _multiply_rational_matrices(_transpose_rational_matrix(transform_q), metric),
        transform_q,
    )
    _ask(gram_after == metric, "the transform preserves the lattice metric")
    trace = sum(row[index] for index, row in enumerate(transform))
    _ask(
        type(data["trace"]) is int and data["trace"] == trace,
        "the trace is the integer matrix trace",
    )
    orders = {-2: 2, -1: 3, 0: 4, 1: 6, 2: 1}
    # In odd dimension the conjugate eigenvalue pairs leave a real eigenvalue.
    # A metric-preserving real eigenvalue is ±1, and determinant one guarantees a +1.
    planar_trace = trace - (size - 2)
    _ask(planar_trace in orders, "the rotating plane has integer trace from -2 to 2")
    _ask(
        type(data["order"]) is int and data["order"] == orders[planar_trace],
        "the trace gives the only possible rotation order",
    )


def _network_rank(rows: Sequence[Sequence[Fraction]]) -> int:
    """Find a matrix rank with exact row reduction, without using the network solver."""
    matrix = [list(row) for row in rows]
    if not matrix:
        return 0
    rank = 0
    for column in range(len(matrix[0])):
        pivot = next((row for row in range(rank, len(matrix)) if matrix[row][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        divisor = matrix[rank][column]
        matrix[rank] = [value / divisor for value in matrix[rank]]
        for row in range(len(matrix)):
            if row == rank:
                continue
            factor = matrix[row][column]
            matrix[row] = [
                value - factor * pivot_value
                for value, pivot_value in zip(matrix[row], matrix[rank], strict=True)
            ]
        rank += 1
        if rank == len(matrix):
            break
    return rank


def check_network_certificate(data: Json) -> None:
    """Rebuild a formal network's matrix, conservation basis, deficiency, and reversibility.

    The payload contains only species names and reactant/product complexes, plus the answers that
    `networks.py` returned. This checker derives the stoichiometric matrix and graph from those
    complexes, then verifies each answer with exact arithmetic and graph traversal.
    """
    _ask(type(data) is dict, "a network certificate is not written as its fields")
    fields: tuple[str, ...] = (
        "species",
        "reactions",
        "stoichiometry",
        "conservation",
        "deficiency",
        "weakly_reversible",
    )
    ambient = data.get("ambient_species", [])
    if "ambient_species" in data:
        _ask(type(ambient) is list and bool(ambient), "give the declared ambient species")
        fields = (*fields, "ambient_species")
    _only(
        data,
        fields,
        "a network certificate has a field that is not read",
    )
    _ask(set(data) == set(fields), "a network certificate is missing a field")
    species = data["species"]
    _ask(
        type(species) is list
        and bool(species)
        and all(type(name) is str and name.strip() for name in species)
        and len(set(species)) == len(species),
        "network species are not distinct names",
    )
    reactions = data["reactions"]
    _ask(
        type(reactions) is list and (bool(reactions) or bool(ambient)),
        "a network certificate has no reactions",
    )
    complexes: set[tuple[int, ...]] = set()
    checked: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    for pair in reactions:
        _ask(
            type(pair) is list and len(pair) == 2, "a certified reaction is not a pair of complexes"
        )
        sides = []
        for side in pair:
            _ask(
                type(side) is list
                and len(side) == len(species)
                and all(type(coefficient) is int and coefficient >= 0 for coefficient in side),
                "a certified complex has invalid coefficients",
            )
            sides.append(tuple(side))
        left, right = sides
        _ask(left != right, "a certified reaction does not change its complex")
        checked.append((left, right))
        complexes.update((left, right))
    _ask(
        ambient
        == [
            name
            for index, name in enumerate(species)
            if not any(left[index] or right[index] for left, right in checked)
        ],
        "a certified species does not occur in any complex or is incorrectly declared ambient",
    )

    matrix = [[right[row] - left[row] for left, right in checked] for row in range(len(species))]
    written_matrix = data["stoichiometry"]
    _ask(
        type(written_matrix) is list
        and len(written_matrix) == len(matrix)
        and all(
            type(row) is list
            and len(row) == len(checked)
            and all(type(value) is int for value in row)
            for row in written_matrix
        )
        and written_matrix == matrix,
        "the stoichiometric matrix does not follow from the formal complexes",
    )
    rank = _network_rank([[Fraction(value) for value in row] for row in matrix])

    links: dict[tuple[int, ...], set[tuple[int, ...]]] = {}
    edges: dict[tuple[int, ...], set[tuple[int, ...]]] = {}
    for left, right in checked:
        links.setdefault(left, set()).add(right)
        links.setdefault(right, set()).add(left)
        edges.setdefault(left, set()).add(right)

    def reachable(
        graph: Mapping[tuple[int, ...], set[tuple[int, ...]]], start: tuple[int, ...]
    ) -> set[tuple[int, ...]]:
        found = {start}
        waiting = [start]
        while waiting:
            for neighbor in graph.get(waiting.pop(), set()) - found:
                found.add(neighbor)
                waiting.append(neighbor)
        return found

    components = 0
    unseen = set(links)
    while unseen:
        one = next(iter(unseen))
        unseen.difference_update(reachable(links, one))
        components += 1
    deficiency = len(complexes) - components - rank
    _ask(
        type(data["deficiency"]) is int and data["deficiency"] == deficiency,
        "network deficiency does not follow from its complexes and stoichiometry",
    )
    weakly_reversible = all(left in reachable(edges, right) for left, right in checked)
    _ask(
        type(data["weakly_reversible"]) is bool and data["weakly_reversible"] == weakly_reversible,
        "network weak reversibility does not follow from its directed reactions",
    )

    forms = data["conservation"]
    _ask(type(forms) is list, "network conservation forms are not a list")
    vectors: list[list[Fraction]] = []
    for form in forms:
        _ask(type(form) is list and len(form) == len(species), "a conservation form has wrong size")
        vector = []
        for pair in form:
            _ask(
                type(pair) is list
                and len(pair) == 2
                and type(pair[0]) is int
                and type(pair[1]) is int
                and pair[1] > 0
                and gcd(abs(pair[0]), pair[1]) == 1,
                "a conservation coefficient is not a reduced exact fraction",
            )
            vector.append(Fraction(pair[0], pair[1]))
        _ask(
            all(
                sum(weight * change for weight, change in zip(vector, column, strict=True)) == 0
                for column in zip(*matrix, strict=True)
            ),
            "a returned conservation form changes in a reaction",
        )
        vectors.append(vector)
    _ask(
        len(vectors) == len(species) - rank and _network_rank(vectors) == len(vectors),
        "returned conservation forms do not span the complete left kernel",
    )


def read(path: str | Path) -> Json:
    """Read a proof file, whether it is plain JSON or gzip-compressed JSON.

    Gzip keeps the proof's JSON representation unchanged. The magic bytes distinguish it from
    plain JSON proof files. The decoded JSON is loaded in memory in both cases.
    """
    with Path(path).open("rb") as source:
        compressed = source.read(2) == b"\x1f\x8b"
    if compressed:
        with gzip.open(path, "rt", encoding="utf-8") as source:
            return json.load(source)
    with Path(path).open("rt", encoding="utf-8") as source:
        return json.load(source)


def _check_stream(raw: Any) -> Checked:
    """Check a proof stream, spooling motion steps so a long path need not fit in memory."""
    try:
        with ExitStack() as stack:
            spool = stack.enter_context(
                tempfile.SpooledTemporaryFile(max_size=1_048_576, mode="w+t", encoding="utf-8")
            )
            compressed = raw.read(2) == b"\x1f\x8b"
            raw.seek(0)
            source = stack.enter_context(
                io.TextIOWrapper(
                    gzip.GzipFile(fileobj=raw, mode="rb") if compressed else raw,
                    encoding="utf-8",
                )
            )
            data = _JsonStream(source, spool).read()
            return check(data)
    except (EOFError, OSError, RecursionError, ValueError, ZlibError) as error:
        return Checked(problems=[f"cannot read proof file: {error}"])


def _cache_identity() -> str:
    """Name every implementation detail that can change replay of a certificate."""
    checker = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    identity = {
        "format": FORMAT,
        "checker": checker,
        "python": [sys.implementation.name, sys.version, sys.platform],
        "python_limits": [sys.get_int_max_str_digits(), sys.getrecursionlimit()],
        "zlib": [ZLIB_VERSION, ZLIB_RUNTIME_VERSION],
    }
    return hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()


def _cached_report(path: Path) -> Checked | None:
    """Read a successful report, refusing every cache shape not written below."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(data, dict) or set(data) != {
            "format",
            "theorems",
            "resting",
            "rests",
            "laws",
            "law_words",
        }:
            return None
        if data["format"] != 1:
            return None
        theorems = data["theorems"]
        resting = data["resting"]
        rests = data["rests"]
        laws, law_words = data["laws"], data["law_words"]
        if not isinstance(theorems, list) or not isinstance(resting, list):
            return None
        if not isinstance(rests, list) or not all(type(one) is bool for one in rests):
            return None
        if not isinstance(laws, list) or not isinstance(law_words, list):
            return None
        report = Checked(
            theorems=[(name, [list(lines) for lines in shown]) for name, shown in theorems],
            resting=[
                (name, list(shown), [tuple(entry) for entry in openings])
                for name, shown, openings in resting
            ],
            rests=rests,
            laws=[tuple(law) for law in laws],
            law_words=[(name, list(lines)) for name, lines in law_words],
            reused=True,
        )
        if any(
            type(name) is not str or not all(type(line) is str for lines in shown for line in lines)
            for name, shown in report.theorems
        ):
            return None
        if any(type(name) is not str for name, _ in report.laws):
            return None
        if any(
            type(name) is not str or not all(type(line) is str for line in lines)
            for name, lines in report.law_words
        ):
            return None
        return report
    except OSError, ValueError, TypeError, KeyError, IndexError:
        return None


def _write_cached_report(path: Path, report: Checked) -> None:
    """Atomically write a passing report; concurrent checkers may race safely."""
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "format": 1,
        "theorems": report.theorems,
        "resting": report.resting,
        "rests": report.rests,
        "laws": report.laws,
        "law_words": report.law_words,
    }
    temporary: str | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=path.parent, prefix=".totum-verdict-", delete=False
        ) as target:
            temporary = target.name
            json.dump(payload, target, separators=(",", ":"))
            target.write("\n")
        os.replace(temporary, path)
    except OSError:
        if temporary is not None:
            with suppress(OSError):
                os.unlink(temporary)


def check_file(path: str | Path, *, cache_dir: str | Path | None = None) -> Checked:
    """Check a proof file, optionally reusing its exact, successful certificate verdict.

    The opt-in disk cache keys on every input to standalone replay: the exact compressed or plain
    bytes, proof format, this checker source, and the Python implementation and version. Only a
    successful replay is stored. A miss is checked from the same byte snapshot that was hashed.
    """
    try:
        if cache_dir is None:
            with Path(path).open("rb") as source:
                return _check_stream(source)
        with tempfile.SpooledTemporaryFile(max_size=1_048_576, mode="w+b") as snapshot:
            digest = hashlib.sha256()
            with Path(path).open("rb") as source:
                while chunk := source.read(1_048_576):
                    digest.update(chunk)
                    snapshot.write(chunk)
            key = hashlib.sha256(f"{_cache_identity()}:{digest.hexdigest()}".encode()).hexdigest()
            cache_path = Path(cache_dir) / f"{key}.json"
            cached = _cached_report(cache_path)
            if cached is not None:
                return cached
            snapshot.seek(0)
            report = _check_stream(snapshot)
            if not report.problems:
                with suppress(OSError):
                    _write_cached_report(cache_path, report)
            return report
    except OSError as error:
        return Checked(problems=[f"cannot read proof file: {error}"])


def main(arguments: Sequence[str] | None = None) -> int:
    """Check files of proofs, say what each theorem shows, and return 1 if anything is wrong."""
    failed = False
    for name in sys.argv[1:] if arguments is None else arguments:
        checked = check_file(name)
        for problem in checked.problems:
            print(f"{name}: error: {problem}", file=sys.stderr)
        if not checked.problems:
            resting = f", {len(checked.resting)} resting on what is open" * bool(checked.resting)
            print(f"{name}: ok ({len(checked.theorems)} theorems{resting})")
            for theorem, shown in checked.theorems:
                print(f"\n{theorem}")
                print("\n\n".join("\n".join(f"  {line}" for line in lines) for lines in shown))
            for theorem, shown, opened in checked.resting:
                print(f"\n{theorem}, if what is open holds")
                print("\n\n".join("\n".join(f"  {line}" for line in lines) for lines in shown))
                for stating, why, lines in opened:
                    print(f"  open, in {stating or 'no theorem'}: {why}")
                    print("\n".join(f"    {line}" for line in lines))
            for law, lines in checked.law_words:
                print(f"\nlaw {law}")
                print("\n".join(f"  {line}" for line in lines))
        failed |= bool(checked.problems)
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
