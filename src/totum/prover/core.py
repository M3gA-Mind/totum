"""Claims about every case at once: unknown numbers, and proofs of what holds for all of them.

`unknown("x", "m")` is a length that nobody has chosen. The laws of the library take it like any
other quantity, and give back a formula. Comparing two formulas asks for a proof that covers every
case, and not for a test of some.

**What has to be trusted.** A proof of `N > 0` is a list of parts that add up to N, each a product
of things known to be above or at zero. A search finds the list, and `_adds_up` multiplies it out
and compares. So a fault in the search can lose a proof, but not make a false one. What is left to
trust is the arithmetic of formulas here and in `polynomials.py`, the rule for roots in `_shown`,
`Unknown.change`, `_replaced`, and the rules in `lasts`, `happens`, `settles`, `repeats`, and
`returns`.
"""

import dis
import itertools
import random
import sys
import threading
from collections.abc import Callable, Container, Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from copy import copy
from dataclasses import dataclass, fields, is_dataclass
from dataclasses import field as dataclass_field
from fractions import Fraction
from functools import lru_cache
from inspect import CO_ASYNC_GENERATOR, CO_COROUTINE, CO_GENERATOR
from math import ceil, comb, floor, isqrt, lcm
from types import CodeType, FrameType, FunctionType
from typing import TYPE_CHECKING, Literal, Protocol, cast, overload

from totum.certificates.atoms import _FUNCTION_WORDS
from totum.certificates.names import _plain_name
from totum.checking.evidence import (
    STATED_ONLY as _STATED_ONLY,
)
from totum.checking.evidence import (
    Evidence,
    UnknownEvidence,
    assume,
    keep_declaration,
    keep_shown,
    mark_fixed_unknown,
    note,
    stating,
    use_theorem,
)
from totum.errors import ChemError
from totum.numbers.agreement import agrees as _agrees
from totum.numbers.dimensions import Dimension, _unit_name
from totum.numbers.sources import MeasurementContext, Source
from totum.numbers.unit_parsing import parse_unit
from totum.numbers.units import OwnArithmetic, Quantity, as_quantity
from totum.prover.iterations import for_each_n as _for_each_n
from totum.prover.motion import (
    ABOUT_NUMBERS,
    Indexed,
    Shown,
    Steps,
)
from totum.prover.polynomials import (
    ONE,
    Monomial,
    Polynomial,
    add,
    constant,
    divided,
    over,
    solve_nonnegative,
    take_out,
    times,
)
from totum.prover.proofs import (
    ByRates,
    ByRoot,
    FromCircle,
    FromClaim,
    FromLaw,
    FromName,
    Kept,
    NotZero,
    PolynomialProof,
    Proof,
    Sum,
    Use,
    _Fact,
    _Part,
)

if TYPE_CHECKING:
    from totum.prover.complex_gamma import _ComplexRule
    from totum.prover.integrals import _Integral, _Open


_PLAIN: Dimension = parse_unit("").dimension
_COLUMNS = 600
"""The most products that one search looks at. More would take minutes and seldom help."""


@dataclass(frozen=True)
class _BoxRoot:
    """The checked system shared by the names of its coordinates."""

    certificate: str
    numbers: tuple[int, ...]
    equations: tuple[Polynomial, ...]
    bounds: tuple[tuple[Fraction, Fraction], ...]


@dataclass(eq=False)
class _Name:
    """A number in a formula: one that nobody has chosen, or the root of a polynomial."""

    number: int
    text: str
    dimension: Dimension
    above: Fraction | None = None
    square: Polynomial | None = None
    sure: bool = False
    """For a root: that its square is a sum of squares, so that it is there in every case."""
    squares: tuple[Polynomial, ...] = ()
    """For a root: what was squared to make what it is the root of, as far as that is known."""
    inverse: Polynomial | None = None
    """For one over a polynomial that is above zero. Only a search uses these, and no formula."""
    squared: Polynomial | None = None
    """What that polynomial is the square of, if it is only above zero for being one."""
    integral: _Integral | None = None
    """For a definite integral: its integrand, antiderivative, rates, parameter, and ends."""
    opened: _Open | None = None
    """For an open integral: the integrand, motion and ends. Its value is not worked out."""
    exp: Polynomial | None = None
    """For e to a power: the power, written in names, with one over what it is divided by."""
    log: Polynomial | None = None
    """For a natural log: what it is the log of, in the same way. It was shown above zero."""
    arg: Unknown | None = None
    """For e to a power, or a log: the formula that is its power, or that it is the log of."""
    complex_rule: _ComplexRule | None = None
    complex_partner: int | None = None
    analytic: str | None = None
    analytic_of: Polynomial | None = None
    least: tuple[Polynomial, ...] | None = None
    """For the least of some polynomials in unknowns: those polynomials, without repeats."""
    below: Fraction | None = None
    between: tuple[Fraction, Fraction] | None = None
    measured: bool = False
    sources: frozenset[Source] = frozenset()
    contexts: frozenset[MeasurementContext] = frozenset()
    box_root: _BoxRoot | None = None
    role: str = "parameter"
    description: str = ""
    index_scope: object | None = None
    """For a family value or fold: the indexed proof that assigns its meaning."""

    trig: str | None = None
    """For a wave: "sin" or "cos". The name is the exact value at a symbolic angle."""
    wave_angle: Unknown | None = None
    """For a wave: the angle whose sine or cosine this name is."""
    partner: int | None = None
    """For a wave: the number of the other one, the cosine of the same angle for a sine."""
    pi_symbol: bool = False
    """For the exact angle pi, which is a number and not the inexact `pi` quantity."""
    whole: bool = False
    """For a number that is a whole number, such as one used in a whole turn."""
    whole_turn: bool = False
    """For the angle `2 * pi * k`, with `whole_turn_of` the whole number k."""
    whole_turn_of: Polynomial | None = None
    jet: _Jet | None = None


_names: list[_Name] = []
_roots: dict[frozenset[tuple[Monomial, Fraction]], _Name] = {}
_exps: dict[frozenset[tuple[Monomial, Fraction]], _Name] = {}
_logs: dict[frozenset[tuple[Monomial, Fraction]], _Name] = {}
_inverses: dict[frozenset[tuple[Monomial, Fraction]], _Name] = {}
_waves: dict[tuple[object, ...], tuple[_Name, _Name]] = {}
"""The sine and cosine names for a base angle and a share of it."""
_wave_angles: dict[tuple[object, ...], Unknown] = {}
"""The wave of a sum of angles, by a key that is that same sum."""
_opaque_forms: dict[tuple[object, ...], Unknown] = {}
"""An angle that is not a sum of single names, kept so that its wave can be worked out again."""
_any_waves = False
"""That a wave has been made, so that formulas have to be looked at for the circle."""
_whole_turn_names: dict[int, _Name] = {}
"""The whole turn `2 pi k` for each whole number named k, made once."""
_new_names = threading.Lock()
_new_waves = threading.Lock()


class _Now(threading.local):
    """What a thread takes for true at the moment."""

    def __init__(self) -> None:
        """Start with nothing."""
        self.given: list[Claim] = []
        self.given_case: dict[int, Fraction] | None = None
        """An assignment already checked against the active `given` block."""
        self.moving: frozenset[int] = frozenset()
        """Names that change with time, so that a bound on their start says nothing of later."""
        self.asking: list[object] = []
        """Integrals whose value is being asked for, so that the search does not ask again."""
        self.cases: _Cases | None = None
        """What follows each way through the claim that is being checked, if it may take cases."""
        self.path: list[Claim] = []
        """The sides taken so far on this way through it. They are the first of what is given."""
        self.choices: list[_Choice] | None = None
        """The comparisons whose answers made formulas, in the program or claim that runs now.
        `None` outside of one, where nothing is remembered."""
        self.watch: _Watch | None = None
        """What the claim that runs now can reach outside itself, to see whether it changes."""
        self.used: list[tuple[object, str]] = []
        """What each program that the program which runs now `use`s defines."""
        self.refused: list[tuple[int, str]] = []
        """Claims of the program that runs now which were refused for what they changed, with
        their lines. They stay refused if the program catches the error."""
        self.proved: list[tuple[Claim, Proof]] | None = None
        """Each claim that `show` shows, with its proof, while something listens: a help that is a
        function shows what it returns where it is called, and that proof is kept for the claim."""


class _Watch(Protocol):
    """What a claim can reach outside itself: see `outside.Outside`."""

    def begin(self) -> None:
        """See what the program can reach now, if that was not seen yet."""

    def include(self, more: object, name: str) -> None:
        """See what the claim reaches from now on, as it is now."""


@dataclass(frozen=True)
class _Choice:
    """A comparison whose answer picked a formula, and was found from what is given or `above`.

    `if x > 0:`, `max(x, -x)`, and the root of `1 / x^2`, which is `1 / x` where `x > 0`, choose so.
    What is given about something that moves may be true only at the start. So a word about a
    motion asks for each choice about what moves again, without that: see `_choices_hold`.
    """

    shown: Claim
    """What was shown: the comparison that was asked, or its opposite."""
    what: str
    """How it is said in a message, such as "'- h > 0' was answered no on line 9 of f.totum.py,
    which may pick a formula"."""


class _Cases(Protocol):
    """What `branches.py` gives a claim that is being checked, so that it may take cases."""

    def split(self, claim: Claim, asked_in: FrameType) -> bool:
        """The side to take of a comparison that is true in some cases and false in others."""

    def name(self, text: str, dimension: Dimension, above: Fraction | None) -> _Name:
        """An unknown made while the claim runs: the same one each time that it is run again."""


_analytics: dict[tuple[str, frozenset[tuple[Monomial, Fraction]]], _Name] = {}


_now = _Now()


def _multiply(a: Polynomial, b: Polynomial) -> Polynomial:
    """The product. Squares of roots stay as they are, as written out they are long."""
    total: dict[Monomial, Fraction] = {}
    for (one, p), (two, q) in itertools.product(a.items(), b.items()):
        monomial = times(one, two)
        total[monomial] = total.get(monomial, Fraction(0)) + p * q
    return {monomial: number for monomial, number in total.items() if number}


def _written_out(a: Polynomial) -> Polynomial:
    """The same, with the square of each root replaced by what it is the root of."""
    result: Polynomial = {}
    for monomial, number in a.items():
        kept = [(x, n % 2 if _names[x].square is not None else n) for x, n in monomial]
        part: Polynomial = {tuple((x, n) for x, n in kept if n): number}
        for x, n in monomial:
            square = _names[x].square
            if square is not None and n > 1:
                part = _written_out(_multiply(part, _power(square, n // 2)))
        result = add(result, part)
    return result


def _power(a: Polynomial, power: int) -> Polynomial:
    result = constant(1)
    for _ in range(power):
        result = _multiply(result, a)
    return result


_Key = frozenset[tuple[Monomial, Fraction]]
_NO_PARTS: frozenset[int] = frozenset()


@dataclass(frozen=True)
class _Below:
    """What something is divided by: above zero if `signed`, and otherwise only not zero."""

    terms: _Key
    signed: bool

    @property
    def base(self) -> Polynomial:
        """The same as a polynomial."""
        return dict(self.terms)


Shape = tuple[object, ...]
"""How a formula was written: ("+", a, b), ("neg", a), ("*", a, b), ("^", a, n), ("inv", a), or
("sqrt", a), with a and b formulas. A formula that was not made in one of these ways has none."""

_Pieces = Mapping[frozenset[tuple[_Below, int]], Polynomial]
"""A sum of fractions: what is on top, for each thing that some of them are over."""


def _times(a: _Pieces, b: _Pieces) -> _Pieces:
    total: dict[frozenset[tuple[_Below, int]], Polynomial] = {}
    for (one, p), (two, q) in itertools.product(a.items(), b.items()):
        below = dict(one)
        for key, power in two:
            below[key] = below.get(key, 0) + power
        under = frozenset(below.items())
        total[under] = add(total.get(under, {}), _multiply(p, q))
    return total


def _has_waves(a: Polynomial) -> bool:
    """Whether a polynomial holds a sine or cosine of a symbolic angle."""
    return _any_waves and any(_names[atom].trig is not None for one in a for atom, _ in one)


def _reduce_waves(a: Polynomial) -> Polynomial:
    """Replace every `sin(t)^2` by `1 - cos(t)^2`, so that the circle is already a fact.

    This is the only rule of the waves that changes a polynomial. A sine left alone has power
    zero or one. The cosine is kept as it is, and the two names of one angle point at each other.
    """
    current = dict(a)
    while True:
        change = False
        total: dict[Monomial, Fraction] = {}
        for monomial, number in current.items():
            powers: dict[int, int] = dict(monomial)
            for atom, power in monomial:
                one = _names[atom]
                if one.trig == "sin" and power >= 2 and one.partner is not None:
                    rest = dict(powers)
                    rest.pop(atom)
                    for taken in range(power // 2 + 1):
                        made: dict[int, int] = dict(rest)
                        if power % 2:
                            made[atom] = 1
                        if taken:
                            made[one.partner] = made.get(one.partner, 0) + 2 * taken
                        key: Monomial = tuple(sorted(made.items()))
                        size = number * comb(power // 2, taken) * (-1) ** taken
                        total[key] = total.get(key, Fraction(0)) + size
                    change = True
                    break
            else:
                total[monomial] = total.get(monomial, Fraction(0)) + number
        if not change:
            return total
        note(trig=True)
        current = {monomial: number for monomial, number in total.items() if number}


class Scaled:
    """What a formula scales entry by entry: a vector or a matrix (see `vectors.py`).

    It is here, and not in `vectors.py`, because that module imports this one. A formula leaves
    the product with such a thing to it, as `Vector.__rmul__` and `Matrix.__rmul__` do the work.
    """

    __slots__ = ()
    kind = "an array"


class Unknown(OwnArithmetic):
    """A formula in unknown numbers: one polynomial over a product of others.

    What it is divided by was shown to be above zero, or not zero if its power is even.
    """

    __slots__ = (
        "_construction",
        "_declaration",
        "_has_partial",
        "below",
        "dimension",
        "everywhere",
        "made_of",
        "needs",
        "never_negative",
        "pieces",
        "shape",
        "top",
    )

    def __init__(
        self,
        top: Polynomial,
        below: Mapping[_Below, int],
        dimension: Dimension,
        never_negative: bool = False,
        pieces: _Pieces | None = None,
        everywhere: bool = False,
        needs: frozenset[int] = _NO_PARTS,
    ) -> None:
        """Make a formula. `never_negative` is for what was built so, as squares are.

        That may be so only here. With `y > 0` given, |2 / y| is written as 2 / y, which is below
        zero for other y. And sqrt(x)^2 is written as x where it is put under a root. `everywhere`
        says that it is so for every value of every unknown, wherever nothing is divided by zero,
        and that each root in it has a value for all of them. It is so for numbers that are not
        below zero, for even powers of what has only such roots, and for what is added, multiplied,
        or divided from these. The part about roots is checked here, whoever asks for the mark: a
        root may be left only in what the formula is divided by.

        `needs` holds the number of each root and log that the formula was made of, also those that
        cancelled: `sqrt(x) - sqrt(x)` is 0 only where `x` is not below zero, and has no value
        elsewhere. What it is divided by is kept in `below` for the same reason.
        """
        self.top, self.below, self.dimension = top, below, dimension
        self._declaration: UnknownEvidence | None = None
        self._has_partial = False
        self.needs = needs
        if _has_waves(top):
            # A sine squared is one less a cosine squared. Do it here, so that every formula,
            # and every proof about one, already holds the circle at a symbolic angle.
            self.top = _reduce_waves(top)
            pieces = None
        self.never_negative = never_negative
        self.everywhere = everywhere and self._has_sure_roots()
        # The same formula as the sum that it was written as, which shows a search what belongs
        # together: 1 / a - 1 / b rather than (b - a) / (a b).
        self.pieces: _Pieces = {frozenset(below.items()): self.top} if pieces is None else pieces
        self.made_of: tuple[Unknown, int] | None = None  # What it was made a power of.
        self.shape: Shape | None = None
        """How it was written, as a guide for `monotone.py`. A formula's meaning is its top and
        what it is divided by. A shape decides nothing, and a search that follows a wrong one
        only loses time: everything that it finds is shown from the top and the bottom."""
        self._construction: Shape | None = None
        """An operation whose inputs the certificate can replay directly."""

    def as_quantity(self) -> Quantity | None:
        """There is no one number to give."""
        return None

    def agrees(self, other: object) -> bool | None:
        """Whether the two are the same in every case."""
        return bool(self == other)

    # --- Arithmetic. ---

    def _with(self, other: object, action: str) -> Unknown:
        value = _formula(other, partials=True)
        if value is None:
            if isinstance(other, Scaled):
                raise ChemError(
                    f"cannot {action} {other.kind} and an unknown: "
                    f"{action} {other.kind} only with {other.kind}, "
                    "or multiply it by the unknown to scale it"
                )
            raise ChemError(f"cannot {action} {other!r} and an unknown: it is not an exact number")
        if _is_plain_zero(value):
            # A plain 0, from which `sum` starts. It may be what is left of a root.
            return Unknown({}, {}, self.dimension, True, None, True, value.needs)
        if value.dimension != self.dimension:
            if _is_plain_zero(self):
                return value
            kinds = " and ".join(str(Quantity(Fraction(1), x.dimension)) for x in (self, value))
            raise ChemError(f"cannot {action}: the units are those of {kinds}")
        return value

    def __add__(self, other: object) -> Unknown:
        value = self._with(other, "add")
        below = dict(self.below)
        for key, power in value.below.items():
            below[key] = max(below.get(key, 0), power)
        tops: list[Polynomial] = []
        for one in (self, value):
            top = one.top
            for key, power in below.items():
                top = _multiply(top, _power(key.base, power - one.below.get(key, 0)))
            tops.append(top)
        both = self.never_negative and value.never_negative
        everywhere = self.everywhere and value.everywhere
        pieces = dict(self.pieces)
        for under, top in value.pieces.items():
            pieces[under] = add(pieces.get(under, {}), top)
        needs = self.needs | value.needs
        total = Unknown(
            add(tops[0], tops[1]), below, value.dimension, both, pieces, everywhere, needs
        )
        total.shape = ("+", self, value)
        total._has_partial = self._has_partial or value._has_partial
        return total

    __radd__ = __add__

    def __neg__(self) -> Unknown:
        pieces = {under: add({}, top, -1) for under, top in self.pieces.items()}
        flipped = Unknown(
            add({}, self.top, -1),
            self.below,
            self.dimension,
            not self.top,
            pieces,
            not self.top,
            self.needs,
        )
        flipped.shape = ("neg", self)
        flipped._has_partial = self._has_partial
        return flipped

    def __sub__(self, other: object) -> Unknown:
        return self + -self._with(other, "subtract")

    def __rsub__(self, other: object) -> Unknown:
        return -self + other

    def __mul__(self, other: object) -> Unknown:
        from totum.numbers.functions import pi

        value = pi_angle if other is pi else _formula(other, partials=True)
        if value is None:
            if isinstance(other, Scaled):
                return NotImplemented  # `Vector.__rmul__` and `Matrix.__rmul__` scale it.
            raise ChemError(f"cannot multiply an unknown by {other!r}: it is not an exact number")
        below = dict(self.below)
        for key, power in value.below.items():
            below[key] = below.get(key, 0) + power
        dimension = tuple(a + b for a, b in zip(self.dimension, value.dimension, strict=True))
        both = self.never_negative and value.never_negative
        everywhere = self.everywhere and value.everywhere
        pieces = _times(self.pieces, value.pieces)
        needs = self.needs | value.needs
        product = Unknown(
            _multiply(self.top, value.top), below, dimension, both, pieces, everywhere, needs
        )
        product.shape = ("*", self, value)
        product._has_partial = self._has_partial or value._has_partial
        return product

    __rmul__ = __mul__

    def __pow__(self, power: object) -> Unknown:
        """This to a power, which is a whole number, another exact number, or a formula.

        A whole number is the product of that many of this, for any base, and that is what a
        polynomial has. No other power is a product. So a half is the root, `sqrt(p) ** k`, which
        is there for a base that is not below zero. All else is `exp(y * log(p))`, e to the power
        times the log of the base, which is there for a base that is shown to be above zero. A
        power that comes to a whole number is that whole power, however it is written.
        """
        if isinstance(power, bool):
            raise ChemError(f"a power is a whole number or a quantity, not {power}")
        if isinstance(power, int):
            return self._to_whole(power)
        value = _as_power(power)
        if any(value.dimension):
            raise ChemError(
                f"cannot raise {self} to the power {value}: "
                "the unit of a power is not 1, so divide by a unit"
            )
        number = _number_alone(value)
        if number is not None and number.denominator == 1:
            return self._to_whole(int(number))
        if number is not None and number.denominator == 2:
            return self._root_for_a_half(number)._to_whole(number.numerator)
        if any(self.dimension):
            raise ChemError(
                f"cannot raise {self} to the power {value}: its unit is not 1, so divide by a unit"
            )
        log_of_base = self._log_where_above_zero()
        if log_of_base is None:
            raise ChemError(
                f"cannot raise {self} to the power {value}: {self} is not shown to be above zero, "
                "and only a whole number as the power takes a base that may be zero or below; "
                "say when it is, as in `with given(x > 0):`"
            )
        return (value * log_of_base).exponential()

    def __rpow__(self, base: object) -> Unknown:
        """A number to this power. `2 ** n` is e to `n` times the exact log of 2."""
        if isinstance(base, float | complex):
            raise ChemError(
                f"{base!r} is a rounded float, so it cannot be raised to the power of an "
                "unknown; use exact(...)"
            )
        value = _formula(base)
        if value is None:
            raise ChemError(
                f"cannot raise {base!r} to the power of an unknown: it is not an exact number"
            )
        return value**self

    def _root_for_a_half(self, half: Fraction) -> Unknown:
        """The root of this, for a power that is a whole number of halves."""
        if any(power % 2 for power in self.dimension):
            raise ChemError(
                f"cannot raise {self} to the power {half}: its unit is not the square of a unit"
            )
        if not self.never_negative and not _is_shown(self >= self * 0):
            raise ChemError(
                f"cannot raise {self} to the power {half}: it could be below zero; "
                "say when it is not, as in `with given(x >= 0):`"
            )
        return self._root()

    def _to_whole(self, power: int) -> Unknown:
        """The product of `power` of this, or one over it for a power below zero."""
        if power < 0:
            return 1 / self._to_whole(-power)
        dimension = tuple(d * power for d in self.dimension)
        good = self.never_negative or power % 2 == 0
        everywhere = self.everywhere or power % 2 == 0
        if not power:
            # D^n / D^n, as x / x is: it has no value where D is zero.
            top = constant(1)
            for key, n in self.below.items():
                top = _multiply(top, _power(key.base, n))
            result = Unknown(top, dict(self.below), dimension, good, None, everywhere, self.needs)
            result.shape = ("^", self, power)
            result._has_partial = self._has_partial
            return result
        below = {key: n * power for key, n in self.below.items()}
        pieces: _Pieces = {frozenset(): constant(1)}
        for _ in range(power):
            pieces = _times(pieces, self.pieces)
        result = Unknown(
            _power(self.top, power), below, dimension, good, pieces, everywhere, self.needs
        )
        result._has_partial = self._has_partial
        result.made_of = (self, power) if power > 1 else None
        result.shape = ("^", self, power)
        return result

    def __truediv__(self, other: object) -> Unknown:
        value = _formula(other, partials=True)
        if value is None:
            if isinstance(other, Scaled):
                raise ChemError(
                    f"cannot divide an unknown by {other.kind}: "
                    f"divide {other.kind} by the unknown instead, which scales it"
                )
            raise ChemError(f"cannot divide an unknown by {other!r}: it is not an exact number")
        return self * value._inverse()

    def __rtruediv__(self, other: object) -> Unknown:
        value = _formula(other, partials=True)
        if value is None:
            raise ChemError(f"cannot divide {other!r} by an unknown: it is not an exact number")
        return value * self._inverse()

    def _inverse(self) -> Unknown:
        self._without_partial("divide by")
        result = self._inverted()
        result.shape = ("inv", self)
        return result

    def _inverted(self, *, formal: bool = False) -> Unknown:
        top = constant(1)
        for key, power in self.below.items():
            top = _multiply(top, _power(key.base, power))
        dimension = tuple(-d for d in self.dimension)
        if self.made_of is not None:
            one, many = self.made_of
            if _sign(one.top):
                return one._inverse() ** many
            if many % 2 == 0 and _is_not_zero(one.top):
                under = {_Below(_key(one.top), False): many}
                return Unknown(top, under, dimension, True, None, self.everywhere, self.needs)
        if not self.top:
            raise ChemError("division by zero")
        number, factors = _factors(self.top)
        top = _multiply(top, constant(1 / number))
        below: dict[_Below, int] = {}
        for base, power in factors:
            sign = _sign(base)
            if sign:
                top = _multiply(top, constant(sign**power))
                base = base if sign > 0 else add({}, base, -1)
            elif not formal and not _is_not_zero(base):
                raise ChemError(
                    f"division by {_text(base)}, which could be zero; say when it is not, "
                    "as in `with given(x > 0):`"
                )
            elif power % 2:  # 1 / D is D / D^2, where D^2 is above zero.
                top, power = _multiply(top, base), power + 1
            key = _Below(_key(base), bool(sign))
            below[key] = below.get(key, 0) + power
        return Unknown(
            top, below, dimension, self.never_negative, None, self.everywhere, self.needs
        )

    def __abs__(self) -> Unknown:
        return (self**2).square_root()

    def square_root(self) -> Unknown:
        """The root, which is a new number whose square is this."""
        if any(power % 2 for power in self.dimension):
            raise ChemError(f"cannot take sqrt of {self}: its unit is not the square of a unit")
        if not self.never_negative and not (self >= self * 0)._is_so():
            raise ChemError(f"cannot take sqrt of {self}: it is below zero")
        return self._root()

    def _root(self) -> Unknown:
        """The root of what has the square of a unit and is shown not to be below zero."""
        self._without_partial("take the root of")
        half = tuple(power // 2 for power in self.dimension)
        top, below = self.top, dict(self.below)
        for key, power in self.below.items():
            base = key.base
            if key.signed:
                # sqrt(N / D^n) is sqrt(N) / D^(n/2), or sqrt(N D) / D^((n+1)/2) if n is odd. That
                # is so where D > 0, which may have been shown from what is given: a choice.
                _chose_a_sign(self, base)
                below[key] = (power + 1) // 2
                top = _multiply(top, _power(base, power % 2))
            else:  # D^n is above zero, but D need not be: sqrt(N / D^n) is sqrt(N D^n) / D^n.
                top = _multiply(top, _power(base, power))
        even = all(power % 2 == 0 for power in below.values())  # 1 / y can be below zero.
        top = _written_out(top)
        if set(top) <= {ONE}:
            number = top.get(ONE, Fraction(0))
            exact = Fraction(isqrt(number.numerator), isqrt(number.denominator))
            if exact**2 == number:
                rooted = Unknown(constant(exact), below, half, True, None, even, self.needs)
                rooted.shape = ("sqrt", self)
                return rooted
        root = _roots.get(_key(top))
        if root is None:
            inside = tuple(power // 2 for power in _dimension(top))
            root = _named(f"sqrt({_text(top)})", inside, square=top)
            _roots[_key(top)] = root
        # What is under this root is `self` times an even power of what `self` is divided by.
        root.sure |= self.everywhere
        one: Polynomial = {((root.number, 1),): Fraction(1)}
        needs = self.needs | {root.number}
        rooted = Unknown(one, below, half, True, None, root.sure and even, needs)
        rooted.shape = ("sqrt", self)
        return rooted

    def exponential(self) -> Unknown:
        """e to this power, which is a new number above zero. It is 1 for the power 0."""
        if any(self.dimension):
            raise ChemError(f"cannot take exp of {self}: its unit is not 1, so divide by a unit")
        self._without_partial("take the exponential of")
        power = _in_parts(self)
        if not power:
            folded = Unknown(constant(1), {}, _PLAIN, True, None, True, self.needs)
            folded._construction = ("exp", self)
            return folded
        one = _exps.get(_key(power))
        if one is None:
            one = _named(f"exp({_text(power)})", _PLAIN, exp=power, arg=self)
            _exps[_key(power)] = one
        # It is so for every value of what it is made of: nothing is divided by or rooted here.
        alone: Polynomial = {((one.number, 1),): Fraction(1)}
        result = Unknown(alone, {}, _PLAIN, True, None, self.everywhere, self.needs)
        result._construction = ("exp", self)
        return result

    def logarithm(self) -> Unknown:
        """The natural log, which has a value where this is above zero, and is refused otherwise.

        It is 0 for 1. It is only made where it is shown that this is above zero, so a log of what
        may be zero or below is not in the language. Where this is shown is not kept: the proof of
        each claim has to show it again, from what is given there.
        """
        if any(self.dimension):
            raise ChemError(f"cannot take log of {self}: its unit is not 1, so divide by a unit")
        found = self._log_where_above_zero()
        if found is None:
            raise ChemError(
                f"cannot take log of {self}: it is not shown to be above zero; "
                "say when it is, as in `with given(x > 0):`"
            )
        return found

    def _log_where_above_zero(self) -> Unknown | None:
        """The natural log of what has no unit, or `None` if it is not shown to be above zero."""
        self._without_partial("take the logarithm of")
        if not _is_shown(self > 0):
            return None
        number = _in_parts(self)
        if number == constant(1):
            found = Unknown({}, {}, _PLAIN, True, None, True, self.needs)
            found._construction = ("log", self)
            return found
        one = _logs.get(_key(number))
        if one is None:
            one = _named(f"log({_text(number)})", _PLAIN, log=number, arg=self)
            _logs[_key(number)] = one
        alone: Polynomial = {((one.number, 1),): Fraction(1)}
        found = Unknown(alone, {}, _PLAIN, needs=self.needs | {one.number})
        found._construction = ("log", self)
        return found

    @property
    def has_field(self) -> bool:
        """Whether this formula contains a field application or a retained field derivative."""
        return any(name.jet is not None for name in _all_names_in(*_parts_of(self)))

    def _has_sure_roots(self) -> bool:
        """Whether each root in this formula has a value in every case."""
        names = _all_names_in(self.top, *(key.base for key in self.below))
        return all(name.square is None or name.sure for name in names)

    def _without_partial(self, operation: str) -> None:
        """Refuse operations whose certificate cannot keep a partial derivative."""
        if self._has_partial:
            raise ChemError(f"cannot {operation} a partial derivative in this proof")

    # --- Change with time. ---

    def change(
        self,
        rates: Mapping[int, Unknown],
        *,
        formal: bool = False,
        _field_partial: bool = False,
    ) -> Unknown:
        """How fast this changes if each name changes at the rate given, and others not at all.

        This is the chain rule: the sum over names of how much each matters, times how fast it
        changes. A root changes by its square, over twice the root. What it was made of is kept.
        """
        from totum.prover.integrals import _free_names, _refuse_moving_window

        total = Unknown({}, {}, _PLAIN, needs=self.needs)
        for name in _names_in(self.top, *(key.base for key in self.below)):
            rate = rates.get(name.number)
            if name.jet is not None:
                if not _field_partial:
                    raise ChemError("differentiate fields with partial(formula, coordinate)")
                rate = name.jet.change(rates, formal=formal)
                # A field at fixed arguments contributes no term to the chain rule.
                # Keep the rate if it carries obligations from a cancelled derivative.
                if _is_plain_zero(rate) and not rate.needs:
                    continue
            elif name.trig is not None:
                rate = _wave_change(name, rates, formal=formal, field_partial=_field_partial)
            elif name.square is not None:
                square = Unknown(name.square, {}, tuple(2 * d for d in name.dimension))
                root = Unknown({((name.number, 1),): Fraction(1)}, {}, name.dimension)
                rate = square.change(rates, formal=formal, _field_partial=_field_partial)
                rate = rate * (2 * root)._inverted(formal=formal) if rate.top else None
            elif name.integral is not None and name.integral.opaque:
                _refuse_moving_window(name, rates)
            elif name.integral is not None and name.integral.between:
                # Its value is shown for the ends as they are, so what it is made of may not move.
                one = name.integral
                parts = (one.of, one.antiderivative, one.at_from[one.by.number].top)
                for free in _all_names_in(*parts, one.at_to[one.by.number].top):
                    moved = rates.get(free.number)
                    if free.number != one.by.number and moved is not None and moved.top:
                        raise ChemError(
                            f"an integral with a log, a root, or a division depends on "
                            f"{free.text}, which changes here, and its value was shown only for "
                            "ends and names that stay as they are"
                        )
            elif name.integral is not None and name.integral.against is None:
                value = Unknown(name.integral.value, {}, name.dimension)
                rate = value.change(rates, _field_partial=_field_partial)
            elif name.opened is not None or name.integral is not None:
                if name.opened is not None:
                    inside = name.opened.free()
                else:
                    assert name.integral is not None
                    one = name.integral
                    inside = _free_names(
                        one.of, one.by, one.rates, one.at_from, one.at_to, one.antiderivative
                    )
                for free in inside:
                    moved = rates.get(free.number)
                    if moved is not None and (moved.top or moved.below):
                        raise ChemError(
                            f"an integral by parts depends on {free.text}, which changes here, "
                            "and how it changes is not known"
                        )
            elif name.complex_rule is not None:
                if any(
                    Unknown(arg, {}, _PLAIN).change(rates, _field_partial=_field_partial).top
                    for arg in name.complex_rule.arguments
                ):
                    raise ChemError("rates of complex Gamma and its integrals are not supported")
            elif name.analytic is not None:
                assert name.arg is not None
                inner = name.arg.change(rates, _field_partial=_field_partial)
                rate = _analytic_slope(name) * inner if inner.top else None
            elif name.arg is not None:
                # (e^p)' is e^p p', and (log p)' is p' / p, as p is above zero.
                inner = name.arg.change(rates, formal=formal, _field_partial=_field_partial)
                alone = Unknown({((name.number, 1),): Fraction(1)}, {}, _PLAIN)
                if not inner.top:
                    rate = None
                else:
                    rate = inner * (
                        alone if name.exp is not None else name.arg._inverted(formal=formal)
                    )
            elif name.least is not None:
                raise ChemError(
                    f"{name.text} has no rate: the least of some numbers is for claims about "
                    "numbers, and does not change smoothly"
                )
            if rate is not None:
                total = total + self._partly(name) * rate
        return total

    def _partly(self, name: _Name) -> Unknown:
        """How much this changes for each unit that one name does, with the others kept."""
        dimension = tuple(a - b for a, b in zip(self.dimension, name.dimension, strict=True))
        total = Unknown(_slope(self.top, name), self.below, dimension)
        for key, power in self.below.items():
            # (1 / D^n)' is -n D' / D^(n + 1).
            slope = _multiply(self.top, _slope(key.base, name))
            below = {**self.below, key: power + 1}
            if not key.signed:
                # D may be below zero, so its power has to stay even.
                slope, below[key] = _multiply(slope, key.base), power + 2
            total = total + Unknown(add({}, slope, -power), below, dimension)
        return total

    # --- Comparisons, which are claims about every case. ---

    def __eq__(self, other: object) -> Claim:  # type: ignore[override]
        return Claim(self - self._with(other, "compare"), "==")

    def __ne__(self, other: object) -> Claim:  # type: ignore[override]
        return Claim(self - self._with(other, "compare"), "!=")

    def __gt__(self, other: object) -> Claim:
        value = self._with(other, "compare")
        return Claim(self - value, ">", (self, value))

    def __ge__(self, other: object) -> Claim:
        value = self._with(other, "compare")
        return Claim(self - value, ">=", (self, value))

    def __lt__(self, other: object) -> Claim:
        value = self._with(other, "compare")
        return Claim(-(self - value), ">", (value, self))

    def __le__(self, other: object) -> Claim:
        value = self._with(other, "compare")
        return Claim(-(self - value), ">=", (value, self))

    __hash__ = None  # type: ignore[assignment]

    def __bool__(self) -> bool:
        raise ChemError(f"{self} is a number and not a claim; compare it, as in x != 0")

    def __str__(self) -> str:
        below = "".join(
            f" / ({_text(key.base)}){f'^{power}' if power > 1 else ''}"
            for key, power in self.below.items()
        )
        return f"({_text(self.top)}){below}" if below else _text(self.top)

    __repr__ = __str__


# --- Small helpers for polynomials of names. ---


def _named(
    text: str,
    dimension: Dimension,
    above: Fraction | None = None,
    square: Polynomial | None = None,
    inverse: Polynomial | None = None,
    integral: _Integral | None = None,
    opened: _Open | None = None,
    exp: Polynomial | None = None,
    log: Polynomial | None = None,
    arg: Unknown | None = None,
    least: tuple[Polynomial, ...] | None = None,
) -> _Name:
    """A name with a number that no other has, whichever thread asks."""
    with _new_names:
        name = _Name(
            len(_names),
            text,
            dimension,
            above,
            square,
            inverse=inverse,
            integral=integral,
            opened=opened,
            exp=exp,
            log=log,
            arg=arg,
            least=least,
        )
        _names.append(name)
        return name


def _key(a: Polynomial) -> _Key:
    return frozenset(a.items())


def _is_unknown(name: _Name) -> bool:
    """Whether nobody made this from other names: not a root, one over, an integral, e^, a log,
    a wave, pi, or a whole turn."""
    return (
        name.square is None
        and name.least is None
        and name.inverse is None
        and name.integral is None
        and name.opened is None
        and name.exp is None
        and name.log is None
        and name.trig is None
        and name.complex_rule is None
        and name.analytic is None
        and not name.pi_symbol
        and not name.whole_turn
        and name.box_root is None
        and name.jet is None
    )


def _dimension(a: Polynomial) -> Dimension:
    """The dimension of any of its terms, as all have the same."""
    total = [0] * len(_PLAIN)
    for x, n in next(iter(a)):
        total = [t + n * d for t, d in zip(total, _names[x].dimension, strict=True)]
    return tuple(total)


def _slope(a: Polynomial, name: _Name) -> Polynomial:
    total: Polynomial = {}
    for monomial, number in a.items():
        power = dict(monomial).get(name.number, 0)
        if power:
            rest = take_out(monomial, ((name.number, 1),))
            total = add(total, {rest: number * power})
    return total


def _parts_of(formula: Unknown) -> tuple[Polynomial, ...]:
    """What a formula is made of: its top, what it is divided by, and each root or log that it was
    made of, also one that cancelled."""
    made: tuple[Polynomial, ...] = tuple(
        {((number, 1),): Fraction(1)} for number in sorted(formula.needs)
    )
    return (formula.top, *(key.base for key in formula.below), *made)


def _forgotten(formula: Unknown) -> list[_Name]:
    """Each root or log that a formula was made of and that is not in it now, which has a value
    only in some cases. A root of a sum of squares has one in every case, and is left out."""
    if not formula.needs:
        return []
    seen = {name.number for name in _all_names_in(formula.top, *(k.base for k in formula.below))}
    return [
        _names[number]
        for number in sorted(formula.needs)
        if number not in seen and (_names[number].log is not None or not _names[number].sure)
    ]


def _said_of_forgotten(name: _Name) -> str:
    """Why a root or a log that cancelled still counts, for a message."""
    if name.jet is not None:
        where = "its arguments are defined"
    elif name.inverse is not None:
        where = f"{_text(name.inverse)} is nonzero"
    elif name.log is not None:
        where = f"{_text(name.log)} is above zero"
    elif name.complex_rule is not None:
        where = "its complex Gamma domain conditions hold"
    elif name.analytic_of is not None:
        where = f"{_text(name.analytic_of)} is above zero"
    else:
        assert name.square is not None
        where = f"{_text(name.square)} is not below zero"
    return f"{name.text}, which is not in it now, but has a value only where {where}"


def _names_in(*polynomials: Polynomial) -> list[_Name]:
    """Every name in them, but not those that a root hides."""
    return [_names[x] for x in sorted({x for a in polynomials for m in a for x, _ in m})]


def _all_names_in(*polynomials: Polynomial) -> list[_Name]:
    """Every name in them, with those that a root hides, and those in an integral's value."""
    found: dict[int, _Name] = {}
    waiting = list(polynomials)
    while waiting:
        for name in _names_in(waiting.pop()):
            if name.number not in found:
                found[name.number] = name
                if name.integral is not None:
                    # Only the value is a formula in the state; the rest is how it was checked.
                    waiting.append(name.integral.value)
                    if name.integral.opaque:
                        # A window has no value, so what it is made of is its ends.
                        for end in (*name.integral.at_from.values(), *name.integral.at_to.values()):
                            waiting.append(end.top)
                elif name.opened is not None:
                    waiting += [
                        one.top
                        for one in (*name.opened.at_from.values(), *name.opened.at_to.values())
                    ]
                    waiting.append(name.opened.of)
                elif name.complex_rule is not None:
                    waiting.extend(name.complex_rule.arguments)
                elif name.least is not None:
                    waiting += list(name.least)
                elif name.jet is not None:
                    waiting.extend(part for arg in name.jet.arguments for part in _parts_of(arg))
                else:
                    inside = (name.square, name.inverse, name.exp, name.log, name.analytic_of)
                    waiting += [a for a in inside if a is not None]
                if name.whole_turn_of is not None:
                    waiting.append(name.whole_turn_of)
                if name.wave_angle is not None:
                    waiting.append(name.wave_angle.top)
                    waiting += [key.base for key in name.wave_angle.below]
                if name.partner is not None:
                    waiting.append({((name.partner, 1),): Fraction(1)})
    return list(found.values())


def _note_measurements(names: Iterable[_Name]) -> None:
    """Record which measurements supplied the bounds of these names."""
    for name in names:
        if name.measured:
            note(measured=True, sources=name.sources, contexts=name.contexts)


def _wave_angles_in_names(names: Iterable[_Name]) -> set[int]:
    """Every name that makes up the angle of a wave among these names."""
    found: set[int] = set()
    for name in names:
        angle = name.wave_angle
        if name.trig is not None and angle is not None:
            found |= {
                one.number for one in _all_names_in(angle.top, *(key.base for key in angle.below))
            }
    return found


def _wave_angles_of(formulas: Iterable[Unknown]) -> set[int]:
    """Every name that makes up the angle of a wave in these formulas."""
    found: set[int] = set()
    for formula in formulas:
        found |= _wave_angles_in_names(
            _all_names_in(formula.top, *(key.base for key in formula.below))
        )
    return found


def _wave_angles_in_terms(key: object) -> set[int]:
    """Every name that makes up the angle of a wave in a polynomial's monomial."""
    if not isinstance(key, tuple) or any(
        not (
            isinstance(one, tuple)
            and len(one) == 2
            and isinstance(one[0], int)
            and isinstance(one[1], int)
        )
        for one in key
    ):
        return set()
    return _wave_angles_in_names(_all_names_in({cast(Monomial, key): Fraction(1)}))


def _wave_angles_in(*roots: object) -> set[int]:
    """Every angle of a wave in these statements and proofs.

    It follows the fields of each statement and proof, so a field added later is read without
    another list to keep in step. A formula is read where it is made, and a proof through its
    claim, what it is given, and the parts and facts of its polynomial proof.
    """
    found: set[int] = set()
    seen: set[int] = set()
    pending = list(roots)
    while pending:
        value = pending.pop()
        if isinstance(value, Unknown):
            found |= _wave_angles_of((value,))
        elif isinstance(value, _Name):
            if id(value) in seen:
                continue
            seen.add(id(value))
            found |= _wave_angles_in_names((value,))
            pending += [value.wave_angle, value.square, value.inverse, value.whole_turn_of]
        elif isinstance(value, Claim):
            if id(value) in seen:
                continue
            seen.add(id(value))
            pending += [value.of, value.sides, value.shown_by, value.same_as]
        elif isinstance(value, Use):
            # The theorem it uses is checked where it is placed. What is written here is what
            # this theorem puts in, and the proofs that it fits.
            if id(value) not in seen:
                seen.add(id(value))
                pending += [value.by, value.needs, value.bounds]
        elif isinstance(value, Kept):
            if id(value) not in seen:
                seen.add(id(value))
                pending += list(value.needs)
        elif is_dataclass(value) and not isinstance(value, type):
            if id(value) in seen:
                continue
            seen.add(id(value))
            pending += [getattr(value, one.name) for one in fields(value)]
        elif isinstance(value, Mapping):
            if id(value) in seen:
                continue
            seen.add(id(value))
            for key, item in value.items():
                found |= _wave_angles_in_terms(key)
                pending.append(item)
        elif isinstance(value, tuple | list | set | frozenset):
            pending += list(value)
    return found


def _refuse_wave_placement(by: Mapping[int, Unknown], angles: Container[int], word: str) -> None:
    """Refuse to replace an angle whose wave these statements and proofs use.

    The checker reads a wave from the angle that it was written with, so a proof that changed the
    angle of a wave could not be written down and checked. Refusing it here keeps the prover and
    the checker about the same theorems.
    """
    for number, value in by.items():
        name = _names[number]
        if number in angles and (value.below or value.top != {((number, 1),): Fraction(1)}):
            raise ChemError(
                f"`{word}` cannot put a formula in for {name.text}: it is the angle of a wave "
                "that is used"
            )


def _text(a: Polynomial) -> str:
    parts = []
    for monomial, number in sorted(a.items()):
        powers = [_names[x].text + (f"^{n}" if n > 1 else "") for x, n in monomial]
        size = [str(abs(number))] if abs(number) != 1 or not powers else []
        parts.append(("- " if number < 0 else "+ ") + " ".join(size + powers))
    return " ".join(parts).removeprefix("+ ") or "0"


def _formula(value: object, *, partials: bool = False) -> Unknown | None:
    if isinstance(value, Unknown):
        if not partials:
            value._without_partial("use this operation with")
        return value
    number = None if isinstance(value, OwnArithmetic) else as_quantity(value)
    if number is None:
        return None
    if number.ball is not None:
        raise ChemError(f"{number} is not exact, so nothing can be proved for every case with it")
    return Unknown(
        constant(number.value), {}, number.dimension, number.value >= 0, None, number.value >= 0
    )


def _as_power(power: object) -> Unknown:
    """What something is raised to, as a formula. A float and what is not a number are refused."""
    if isinstance(power, float | complex):
        raise ChemError(f"{power!r} is a rounded float, so it cannot be a power; use exact(...)")
    value = _formula(power, partials=True)
    if value is None:
        raise ChemError(f"the power of an unknown is an exact number or a formula, not {power!r}")
    value._without_partial("use as an exponent")
    return value


def _number_alone(formula: Unknown) -> Fraction | None:
    """The number that a formula comes to, if it has no name in it and is over nothing."""
    if formula.below or not set(formula.top) <= {ONE}:
        return None
    return formula.top.get(ONE, Fraction(0))


def _is_shown(claim: Claim) -> bool:
    """Whether a claim holds in every case that is given here. It takes no cases to find out."""
    try:
        return claim._is_so()
    except ChemError:
        return False


def _factors(a: Polynomial) -> tuple[Fraction, list[tuple[Polynomial, int]]]:
    """A number, and polynomials with their powers, whose product is `a`.

    Only what is easy to see is taken out: names that are in every term, and the square of a root.
    """
    shared = dict(next(iter(a)))
    for monomial in a:
        powers = dict(monomial)
        shared = {x: min(n, powers.get(x, 0)) for x, n in shared.items()}
    common = tuple((x, n) for x, n in shared.items() if n)
    rest = {}
    for monomial, number in a.items():
        left = take_out(monomial, common)
        rest[left] = number
    size = abs(rest[min(rest)])
    rest = {monomial: number / size for monomial, number in rest.items()}
    factors: list[tuple[Polynomial, int]] = [({((x, 1),): Fraction(1)}, n) for x, n in common]
    if set(rest) == {ONE}:
        return size * rest[ONE], factors
    for root in _roots.values():
        square = root.square
        if square and set(square) == set(rest):
            share = square[min(square)] / rest[min(rest)]
            if share > 0 and all(square[m] == share * rest[m] for m in rest):
                return size / share, [*factors, ({((root.number, 1),): Fraction(1)}, 2)]
    return size, [*factors, (rest, 1)]


def _expanded(part: _Part) -> Polynomial:
    number, facts, squares = part
    total = constant(number)
    for fact in facts:
        total = _multiply(total, fact.of)
    for one in squares:
        total = _multiply(total, _multiply(one, one))
    return _written_out(total)


def _adds_up(
    goal: Polynomial,
    strict: bool,
    parts: Sequence[_Part],
    known: list[_Fact],
    times: tuple[Polynomial, Polynomial] = ({}, {}),
) -> bool:
    """Whether the parts show the goal. This is the step that a proof rests on.

    With `times` as (g, p), they show that the goal is at least g times p, as `_found_but_for` asks.
    The two sides are compared as formulas are made: with each sine squared written as one less
    the cosine squared. `certificates/` compares them so too.
    """
    total = _written_out(_multiply(*times))
    above = False
    for number, facts, squares in parts:
        if number <= 0 or not all(any(fact is one for one in known) for fact in facts):
            return False
        total = add(total, _expanded((number, facts, squares)))
        above |= not squares and all(fact.strict for fact in facts)
    if total != goal and (_has_waves(total) or _has_waves(goal)):
        total, goal = _reduce_waves(total), _reduce_waves(goal)
    return total == goal and (above or not strict)


def _in_parts(formula: Unknown) -> Polynomial:
    """The formula with a name for one over each thing that it is over.

    N / D^2 becomes a + b / D + c / D^2, with `a`, `b`, and `c` as small as dividing N by D makes
    them. So fractions add up like anything else, where multiplying out would hide what they are.
    """
    whole: Polynomial = {}
    for under, top in formula.pieces.items():
        total = _written_out(top)
        for key, power in sorted(under, key=lambda one: sorted(one[0].terms)):
            base, many = key.base, power
            if not key.signed:  # What is not zero has a square that is above zero.
                base, many = _written_out(_multiply(base, base)), power // 2
            one_over = _one_over(base, None if key.signed else key.base)
            parts: Polynomial = {}
            for left in range(many, 0, -1):
                total, rest = divided(total, base)
                parts = add(parts, _multiply(rest, {((one_over, left),): Fraction(1)}))
            total = add(total, parts)
        whole = add(whole, _written_out(total))
    return whole


def _one_over(base: Polynomial, squared: Polynomial | None) -> int:
    """The name for one over something that is above zero."""
    name = _inverses.get(_key(base))
    if name is None:
        unit = tuple(-d for d in _dimension(base))
        name = _named(f"1/({_text(base)})", unit, inverse=base)
        _inverses[_key(base)] = name
    name.squared = name.squared or squared
    return name.number


@lru_cache(maxsize=256)
def _log_enclosure(argument: Fraction) -> tuple[Fraction, Fraction]:
    """Propose dyadic endpoints with room for the replay checker's separate series."""
    from totum.numbers.balls import Keeping
    from totum.numbers.functions import log

    with Keeping(160):
        number = log(argument)
    scale = 2**128
    # The replay enclosure has width below (1 + |k|) * 2^-145, where k is the
    # binary exponent of the argument. Reserve at least that much extra space.
    margin = 2 + abs(argument.numerator.bit_length() - argument.denominator.bit_length())
    return (
        Fraction(floor(number.least * scale) - margin, scale),
        Fraction(ceil(number.most * scale) + margin, scale),
    )


def _rational_log_facts(*formulas: Polynomial) -> list[_Fact]:
    """Offer numerical enclosures only after the exact identities have been tried."""
    facts = []
    for name in _all_names_in(*formulas):
        if name.log is None or set(name.log) != {ONE} or name.log[ONE] <= 0:
            continue
        low, high = _log_enclosure(name.log[ONE])
        alone = _one(name)
        facts.append(_Fact(add(alone, constant(-low)), False, FromName(name, "log lower")))
        facts.append(_Fact(add(constant(high), alone, -1), False, FromName(name, "log upper")))
    return facts


def _known(*about: Polynomial, split: bool = False, helped: bool = False) -> list[_Fact]:
    """All that is given, and what the names in it and in `about` say of themselves.

    With `helped`, the first of `about` is the goal of a search that found nothing, and it has e
    to a power or a log. Then the names that the laws of e and log need are made and are here too,
    and the order of two powers is looked for where it is not given word for word.
    """
    from totum.prover.finite_sets import _least_facts
    from totum.prover.integrals import _apart, _between_shown, _window_facts

    facts = []
    for claim in _now.given:
        facts += claim.facts(split)
    given_facts = facts[:]
    names = _all_names_in(*about, *(fact.of for fact in facts))
    if helped:
        names = [*names, *_names_that_help(names, about[0], [fact.of for fact in facts])]
    circled: set[frozenset[int]] = set()
    systems: set[int] = set()
    for name in names:
        alone: Polynomial = {((name.number, 1),): Fraction(1)}
        if name.trig is not None and name.partner is not None:
            # Either wave of the angle may be the one that a claim is about, so the circle is
            # offered from both, and once for the pair.
            other = _names[name.partner]
            pair = frozenset((name.number, other.number))
            if pair not in circled:
                circled.add(pair)
                sine, cosine = (name, other) if name.trig == "sin" else (other, name)
                circle = add(
                    {((sine.number, 2),): Fraction(1), ((cosine.number, 2),): Fraction(1)},
                    constant(1),
                    -1,
                )
                facts.append(_Fact(circle, False, FromCircle(sine, cosine)))
                # The other side of the circle is what meets a claim that has only one wave,
                # such as 1 - cos^2 >= 0, which is 1 - sin^2 - cos^2 plus sin^2.
                facts.append(_Fact(add({}, circle, -1), False, FromCircle(sine, cosine)))
                # A square is not below zero, so either wave may be used to meet a circle
                # claim that is written with only the other one, such as 1 - cos^2 >= 0.
                for wave in (sine, cosine):
                    squared: Polynomial = {((wave.number, 2),): Fraction(1)}
                    alone_wave: Polynomial = {((wave.number, 1),): Fraction(1)}
                    part: _Part = (Fraction(1), (), (alone_wave,))
                    facts.append(_Fact(squared, False, Sum(squared, False, [part])))
        elif name.square is not None:
            facts.append(_Fact(alone, False, FromName(name, "sign")))
        elif name.inverse is not None:
            facts.append(_Fact(alone, True, FromName(name, "sign")))
            same = add(_multiply(alone, name.inverse), constant(1), -1)
            facts.append(_Fact(same, False, FromName(name, "one")))
            facts.append(_Fact(add({}, same, -1), False, FromName(name, "one turned")))
        elif name.integral is not None and name.integral.opaque:
            continue  # A window has no value of its own, and the window rule is below.
        elif name.integral is not None and not _apart(name.integral, facts):
            continue  # The ends are not known to differ, so the rule of parts says nothing yet.
        elif name.integral is not None and not _between_shown(name.integral):
            continue  # Not all of it is shown to have a value between its ends, as given here.
        elif name.exp is not None:
            # e to any power is above zero, and not below one more than the power.
            facts.append(_Fact(alone, True, FromName(name, "sign")))
            gap = add(add(alone, constant(-1)), name.exp, -1)
            facts.append(_Fact(gap, False, FromName(name, "exp bound")))
        elif name.pi_symbol:
            facts.append(_Fact(alone, True, FromName(name, "pi sign")))
        elif name.complex_rule is not None:
            rule = name.complex_rule
            equations = [
                add(_multiply(alone, _in_parts(factor)), _in_parts(result), -1)
                for factor, result in rule.equations
            ]
            if rule.norm is not None and name.complex_partner is not None:
                norm: Polynomial = {
                    ((name.number, 2),): Fraction(1),
                    ((name.complex_partner, 2),): Fraction(1),
                }
                equations.append(add(norm, _in_parts(rule.norm), -1))
            for index, gap in enumerate(equations):
                facts.append(_Fact(gap, False, FromName(name, "complex equation", index)))
                facts.append(
                    _Fact(add({}, gap, -1), False, FromName(name, "complex equation turned", index))
                )
        elif name.analytic == "gamma":
            facts.append(_Fact(alone, True, FromName(name, "gamma sign")))
        elif name.log is not None:
            # The log of x is not above x - 1. It has a value only where x is above zero.
            gap = add(add(name.log, constant(-1)), alone, -1)
            facts.append(_Fact(gap, False, FromName(name, "log bound")))
        elif name.integral is not None:
            # The fundamental theorem makes the integral its antiderivative at the ends.
            gap = add(alone, name.integral.value, -1)
            facts.append(_Fact(gap, False, FromName(name, "integral")))
            facts.append(_Fact(add({}, gap, -1), False, FromName(name, "integral turned")))
        elif name.box_root is not None:
            root = name.box_root
            low, high = root.bounds[root.numbers.index(name.number)]
            facts.extend(
                (
                    _Fact(add(alone, constant(low), -1), True, FromName(name, "box lower")),
                    _Fact(add(constant(high), alone, -1), True, FromName(name, "box upper")),
                )
            )
            if root.numbers[0] not in systems:
                systems.add(root.numbers[0])
                for index, equation in enumerate(root.equations):
                    facts.extend(
                        (
                            _Fact(equation, False, FromName(name, "box equation", index)),
                            _Fact(
                                add({}, equation, -1),
                                False,
                                FromName(name, "box equation turned", index),
                            ),
                        )
                    )
        elif name.least is not None:
            facts.extend(_least_facts(name, alone))
        elif name.above is not None and name.number not in _now.moving:
            over_bound = add(alone, constant(name.above), -1)
            facts.append(_Fact(over_bound, True, FromName(name, "bound")))
            if name.above > 0:
                facts.append(_Fact(alone, True, FromName(name, "sign")))
        if name.below is not None and name.number not in _now.moving:
            gap = add(constant(name.below), alone, -1)
            facts.append(_Fact(gap, True, FromName(name, "below bound")))
        if name.between is not None and name.number not in _now.moving:
            low, high = name.between
            facts.append(
                _Fact(add(alone, constant(low), -1), False, FromName(name, "between lower"))
            )
            facts.append(
                _Fact(add(constant(high), alone, -1), False, FromName(name, "between upper"))
            )
    # The order of two powers may need the sign of a name, as x > 0 from x > 1.
    laws = _laws_of_e_and_log(
        names, about[0] if about else {}, given_facts, _with_signs(facts) if helped else None
    )
    return facts + _window_facts(names, facts) + laws + _gamma_signs(names, facts)


def _gamma_signs(names: Sequence[_Name], facts: list[_Fact]) -> list[_Fact]:
    """A supporting tangent of strictly convex Gamma has the sign given by its secant."""
    found = []
    for name in names:
        if name.analytic != "gamma_prime":
            continue
        assert name.analytic_of is not None
        for gap, direction, sign in (
            (add(name.analytic_of, constant(2), -1), "gamma increasing", 1),
            (add(constant(1), name.analytic_of, -1), "gamma decreasing", -1),
        ):
            parts = _searched(gap, False, (), facts, sorted(gap), quick=True)
            if parts is not None:
                bound = _Fact(gap, False, Sum(gap, False, parts))
                found.append(
                    _Fact(
                        add({}, _one(name), sign), True, FromLaw(direction, (name,), False, bound)
                    )
                )
    return found


def _one(name: _Name) -> Polynomial:
    return {((name.number, 1),): Fraction(1)}


def _exponential_bounds(
    exps: Sequence[_Name],
    goal: Polynomial,
    given: Sequence[_Fact],
    known: Sequence[_Fact] | None,
    cases: Sequence[_Case],
) -> list[_Fact]:
    """Offer the strict tangent, quadratic Taylor, and midpoint bounds for e."""
    relevant = {name.number for name in _names_in(goal)}
    powers = {
        _key(name.exp or {}): name for name in exps if name.number in relevant or not name.exp
    }
    found: list[_Fact] = []
    for name in powers.values():
        argument = name.exp or {}
        if not argument:
            continue
        opposite = add({}, argument, -1)
        square = _written_out(_multiply(argument, argument))
        tangent = add(add(_one(name), constant(-1)), argument, -1)
        orders = [fact for fact in given if fact.of in (argument, opposite, square)]
        if known is not None:
            for formula in (argument, opposite):
                if not any(fact.of == formula for fact in orders):
                    orders += _order(formula, known, cases)
        for fact in orders:
            if fact.strict:
                found.append(_Fact(tangent, True, FromLaw("exp strict", (name,), fact=fact)))
            if fact.of == argument:
                quadratic = add(tangent, square, Fraction(-1, 2))
                found.append(_Fact(quadratic, False, FromLaw("exp quadratic", (name,), fact=fact)))

    for left, right in itertools.combinations(powers.values(), 2):
        midpoint = add(add({}, left.exp or {}, Fraction(1, 2)), right.exp or {}, Fraction(1, 2))
        middle = powers.get(_key(midpoint))
        if middle is not None and middle.number in relevant:
            gap = add(add(_one(left), _one(right)), _one(middle), -2)
            found.append(_Fact(gap, False, FromLaw("exp midpoint", (left, right, middle))))
    return found


def _laws_of_e_and_log(
    names: Sequence[_Name],
    goal: Polynomial,
    given: Sequence[_Fact],
    known: Sequence[_Fact] | None = None,
) -> list[_Fact]:
    """What the laws of e and log say of the names that are here, and of what is given.

    Each names the step of the checker that shows it, and the checker does not take it from here.
    A larger power gives a larger e, and a larger number a larger log. That one is larger is taken
    from what is given, word for word. With `known`, it is also looked for with those facts.
    """
    exps = [name for name in names if name.exp is not None]
    logs = [name for name in names if name.log is not None]
    cases = _cases_for_orders([*exps, *logs], known) if known is not None else []
    found = _exponential_bounds(exps, goal, given, known, cases)

    def equal(gap: Polynomial, says: str, *of: _Name) -> None:
        found.append(_Fact(gap, False, FromLaw(says, of)))
        found.append(_Fact(add({}, gap, -1), False, FromLaw(says, of, True)))

    for power in exps:
        if not power.exp:
            equal(add(_one(power), constant(1), -1), "exp zero", power)
    # e to the power 0 is 1, which the step above says. Its products say nothing more.
    for first, second in itertools.combinations_with_replacement([e for e in exps if e.exp], 2):
        both = add(first.exp or {}, second.exp or {})
        if not both:
            found += _opposite_powers(first, second)
        for whole in exps:
            if whole.exp == both:
                gap = add(_one(whole), _multiply(_one(first), _one(second)), -1)
                found += [_Fact(gap, False, FromLaw("exp add", (whole, first, second)))]
                found += [
                    _Fact(add({}, gap, -1), False, FromLaw("exp add", (whole, first, second), True))
                ]
    if known is not None:
        for power in exps:
            found += _e_to_logs(power)
    for power in exps:
        for number in logs:
            if power.exp == _one(number):  # e^(log x) is x.
                equal(add(_one(power), number.log or {}, -1), "exp log", power, number)
            if number.log == _one(power):  # log(e^x) is x.
                equal(add(_one(number), power.exp or {}, -1), "log exp", number, power)
    for kind, named in (("exp", exps), ("log", logs)):
        for high, low in itertools.permutations(named, 2):
            gap = add(getattr(high, kind), getattr(low, kind), -1)
            orders = [fact for fact in given if fact.of == gap]
            if not orders and known is not None:
                # The order of two numbers may rest on the laws of e that were found above.
                orders = _order(gap, [*known, *found] if kind == "log" else known, cases)
            for fact in orders:
                # The power (or number) of one is above that of the other, so it is above it.
                one = add(_one(high), _one(low), -1)
                above = _Fact(one, fact.strict, FromLaw(f"{kind} mono", (high, low), False, fact))
                found.append(above)
                if kind == "log" and known is not None:
                    found += _as_powers(above, high, low)
    return found


def _as_powers(above: _Fact, high: _Name, low: _Name) -> list[_Fact]:
    """That one log is above another, with the power written for each that is the log of e to it.

    `log(e^p) >= log(x)` says `p >= log(x)`, as the log of e to a power is that power. A search
    would take a round for each of the two, and this takes none.
    """
    steps = [above]
    said = above.of
    for name, turned in ((high, True), (low, False)):
        power = _names[next(iter(name.log or {}))[0][0]] if _is_log_of_e(name) else None
        if power is not None:
            # log(e^p) - p is zero. Add it for the lower one, and take it away for the higher.
            gap = add(_one(name), power.exp or {}, -1)
            sign = -1 if turned else 1
            steps.append(
                _Fact(add({}, gap, sign), False, FromLaw("log exp", (name, power), turned))
            )
            said = add(said, gap, sign)
    if len(steps) == 1:
        return []
    parts: list[_Part] = [(Fraction(1), (step,), ()) for step in steps]
    if not _adds_up(said, above.strict, parts, steps):
        return []
    return [_Fact(said, above.strict, Sum(said, above.strict, parts))]


def _is_log_of_e(name: _Name) -> bool:
    """Whether this is the log of e to a power, and of nothing more."""
    number = name.log or {}
    if len(number) != 1:
        return False
    [(monomial, count)] = number.items()
    alone = len(monomial) == 1 and monomial[0][1] == 1 and count == 1
    return alone and _names[monomial[0][0]].exp is not None


def _cases_for_orders(names: Sequence[_Name], known: Sequence[_Fact]) -> list[_Case]:
    """A few cases that meet what is given, with a number for all that these names are made of.

    A name that a fact holds above zero, or below it, is only tried there.
    """
    about = [formula for name in names for formula in (name.exp, name.log) if formula]
    signs: dict[int, int] = {}
    for fact in known:
        monomial = next(iter(fact.of), ONE)
        if fact.strict and len(fact.of) == 1 and len(monomial) == 1 and monomial[0][1] == 1:
            signs[monomial[0][0]] = 1 if fact.of[monomial] > 0 else -1
    return list(itertools.islice(_cases(_now.given, 400, about, signs), _ORDER_CASES))


def _order(gap: Polynomial, known: Sequence[_Fact], cases: Sequence[_Case]) -> list[_Fact]:
    """That the gap is above zero, or not below it, with its proof, if a short search finds one.

    Most pairs of powers are in no order at all, and a search that finds nothing is the slowest.
    So the gap is first worked out in each of the cases, which meet what is given. If it is below
    zero in one, there is no proof to look for. With no case to try, none is looked for either.
    """
    if not gap or not cases:
        return []
    formula, strictly = Unknown(gap, {}, _PLAIN), True
    for case in cases:
        try:
            value = _value(formula, case)
            if value < 0:
                return []
            strictly = strictly and bool(value > 0)
        except ChemError:
            strictly = False  # It has no value there, or none that can be told from zero.
    for strict in (True, False) if strictly else (False,):
        parts = _searched(gap, strict, (), list(known), sorted(gap), quick=True)
        if parts is not None:
            return [_Fact(gap, strict, Sum(gap, strict, parts))]
    return []


def _in_logs(power: Polynomial) -> tuple[list[_Name], Polynomial]:
    """The logs that are alone in a term of a power, each as often as its number, and the rest.

    `2 log(x) + log(y) + z` has `log(x)` twice and `log(y)` once, and the rest is `z`. A log with
    a number that is not whole and above zero is left in the rest.
    """
    logs: list[_Name] = []
    rest = dict(power)
    for monomial, number in sorted(power.items()):
        name = _log_alone(monomial)
        if name is not None and number > 0 and number.denominator == 1:
            del rest[monomial]
            logs += [name] * int(number)
    return logs, rest


def _e_to_logs(whole: _Name) -> list[_Fact]:
    """That e to a sum of logs is the product of what they are logs of, with its proof.

    `e^(log x + log y)` is `x y`. It follows from the law of sums, once for each log, and from
    `e^(log x) = x`. A search finds that too, a step at a time, and gives up before the end where
    there are many steps. Here the steps are added up, as they are known: with `w` for e to the
    sum so far, `p` for e to the next log, and `v` for what that log is of, each `w' - w p` and
    each `p - v` is zero, and each is taken times what the others leave of the product.
    """
    logs, rest = _in_logs(whole.exp or {})
    if not logs or (len(logs) == 1 and not rest):
        return []
    parts = [(_e_to(_one(log)), log.log or {}, log) for log in logs]
    values = [value for _, value, _ in parts]
    names = [name for name, _, _ in parts]
    if rest:
        names.append(_e_to(rest))
        values.append(_one(names[-1]))
    zero: list[tuple[_Fact, _Fact, Polynomial]] = []
    """Each formula that is zero, as it is and turned, and what it is taken times."""

    def after(index: int) -> Polynomial:
        left = constant(1)
        for name in names[index + 1 :]:
            left = _multiply(left, _one(name))
        return left

    so_far, before = names[0], constant(1)
    power: Polynomial = names[0].exp or {}
    for index, name in enumerate(names):
        if index:
            power = add(power, name.exp or {})
            longer = _e_to(power)
            gap = add(_one(longer), _multiply(_one(so_far), _one(name)), -1)
            three = (longer, so_far, name)
            zero.append(
                (
                    _Fact(gap, False, FromLaw("exp add", three)),
                    _Fact(add({}, gap, -1), False, FromLaw("exp add", three, True)),
                    after(index),
                )
            )
            so_far = longer
        if index < len(parts):
            gap = add(_one(name), values[index], -1)
            two = (name, parts[index][2])
            zero.append(
                (
                    _Fact(gap, False, FromLaw("exp log", two)),
                    _Fact(add({}, gap, -1), False, FromLaw("exp log", two, True)),
                    _multiply(before, after(index)),
                )
            )
        # A root times itself is written as what it is the root of, as it is in every formula.
        before = _written_out(_multiply(before, values[index]))
    is_product = add(_one(whole), before, -1)
    found: list[_Fact] = []
    for turned in (False, True):
        of_sum = add({}, is_product, -1 if turned else 1)
        proof: list[_Part] = []
        for as_is, other, times_what in zero:
            first, second = (other, as_is) if turned else (as_is, other)
            if times_what == constant(1):
                proof.append((Fraction(1), (first,), ()))
            else:
                # With e >= 0 and - e >= 0, e q is (e (q + 1)^2 + (- e) (q - 1)^2) / 4.
                proof.append((Fraction(1, 4), (first,), (add(times_what, constant(1)),)))
                proof.append((Fraction(1, 4), (second,), (add(times_what, constant(1), -1),)))
        steps = [fact for pair in zero for fact in pair[:2]]
        if _adds_up(of_sum, False, proof, steps):
            found.append(_Fact(of_sum, False, Sum(of_sum, False, proof)))
    return found


_ORDER_CASES = 12
"""The cases that the order of two powers is held against, before a search for its proof."""

_HELPERS = 12
"""The most names that are made to help one search, so that the laws between them stay few."""

_LOG_TERMS = 6
"""The most logs on the two sides of a goal, counted with their numbers, for e to each side."""


def _e_to(power: Polynomial) -> _Name:
    """The name of e to a power, which is made here if no formula had it yet."""
    if not power:
        return _e_to_zero()
    one = _exps.get(_key(power))
    if one is None:
        one = _named(f"exp({_text(power)})", _PLAIN, exp=power, arg=Unknown(power, {}, _PLAIN))
        _exps[_key(power)] = one
    return one


def _log_of_e(power: _Name) -> _Name:
    """The name of the log of e to a power. It has a value, as e to any power is above zero."""
    number = _one(power)
    one = _logs.get(_key(number))
    if one is None:
        one = _named(f"log({_text(number)})", _PLAIN, log=number, arg=Unknown(number, {}, _PLAIN))
        _logs[_key(number)] = one
    return one


def _log_alone(monomial: Monomial) -> _Name | None:
    """The log that is this term, if the term is one log and nothing more."""
    if len(monomial) != 1 or monomial[0][1] != 1:
        return None
    name = _names[monomial[0][0]]
    return name if name.log is not None else None


def _names_that_help(
    names: Sequence[_Name], goal: Polynomial, given: Sequence[Polynomial]
) -> list[_Name]:
    """Names that no formula here has, and that a law of e and log needs to say something.

    A law is a step between names: e to a sum is a product, of three names, and a larger power
    gives a larger e, of two. So a claim with one name of the three has no law. These are made:

    - e to the power 0, which is 1, so that e to a power can be held against 1;
    - e to each log, which is what the log is of;
    - e to the opposite power, beside e to a power that has a log alone with a number below zero,
      as `e^(-2 log x)` is one over `e^(2 log x)`, and that is `x^2`;
    - the log of e to the power 0, which is 0, beside the log of a number, so that the two are in
      the order of the number and 1;
    - e to each side of the goal, where the goal has a log alone in a term, and the log of each.
      The log of e to a side is that side, and the two are in the order of what they are logs of;
    - e to the sum of the powers, for each product of e to some powers.

    Each is the name of a number that there is: e to any power has a value, and so does the log
    of it. Nothing is taken to hold of them but what the steps of the checker say.
    """
    exps = [name for name in names if name.exp is not None]
    logs = [name for name in names if name.log is not None]
    if not exps and not logs:
        return []
    have = {name.number for name in names}
    found: dict[int, _Name] = {}

    def take(name: _Name) -> _Name:
        if name.number not in have and len(found) < _HELPERS:
            found[name.number] = name
        return name

    take(_e_to_zero())
    for name in logs:
        take(_e_to(_one(name)))
    for name in exps:
        opposite = add({}, name.exp or {}, -1)
        if _in_logs(opposite)[0]:
            take(_e_to(opposite))
    if any(set(name.log or {}) == {ONE} for name in logs):
        # The log of a number is above zero, or below it, as the number is above 1, or below it.
        take(_log_of_e(_e_to_zero()))
    for side in _sides(goal):
        logs_of_side, rest = _in_logs(side)
        parts = [_e_to(_one(log)) for log in logs_of_side]
        if rest:
            parts.append(take(_e_to(rest)))
        if len(parts) == 1 and not rest:
            continue  # The side is one log, which is in the goal.
        take(_log_of_e(_e_to_sum(parts, take)))
    for formula in (goal, *given):
        for monomial in formula:
            powers = [_names[x] for x, n in monomial for _ in range(n) if _names[x].exp is not None]
            if len(powers) > 1:
                _e_to_sum(powers, take)
    return list(found.values())


def _e_to_sum(parts: Sequence[_Name], take: Callable[[_Name], _Name]) -> _Name:
    """e to the sum of the powers of these, with each sum on the way there, one part at a time."""
    power: Polynomial = {}
    whole = take(_e_to_zero())
    for part in parts:
        power = add(power, part.exp or {})
        whole = take(_e_to(power))
    return whole


def _sides(goal: Polynomial) -> list[Polynomial]:
    """The goal as one side less another, if a term of it is a log alone, with whole logs.

    `log(x y) - log(x) - log(y)` has the sides `log(x y)` and `log(x) + log(y)`. The goal is
    first made a whole number of each log, as e to half a log is not made from e to the log.
    """
    logs = [number for monomial, number in goal.items() if _log_alone(monomial) is not None]
    if not logs:
        return []
    scale = lcm(*(number.denominator for number in logs))
    if sum(abs(number) * scale for number in logs) > _LOG_TERMS:
        return []
    up = {monomial: number * scale for monomial, number in goal.items() if number > 0}
    down = {monomial: -number * scale for monomial, number in goal.items() if number < 0}
    return [up, down]


def _has_e_or_log(*formulas: Polynomial) -> bool:
    """Whether e to a power or a log is in one of these."""
    return any(name.exp is not None or name.log is not None for name in _all_names_in(*formulas))


def _e_to_zero() -> _Name:
    """The name of e to the power 0, which no formula has: `exp` of 0 is written as the number 1.

    It is only for a proof to go through. The checker has it as any other e to a power, and has
    a step that says that it is 1.
    """
    one = _exps.get(_key({}))
    if one is None:
        one = _named("exp(0)", _PLAIN, exp={}, arg=Unknown({}, {}, _PLAIN))
        _exps[_key({})] = one
    return one


def _opposite_powers(first: _Name, second: _Name) -> list[_Fact]:
    """That e to a power times e to the opposite power is 1, as two facts, each with its proof.

    The powers add up to 0. So the product is e to the power 0, by the law of sums, and that is
    1. The claim has no e to the power 0 for the law to be about, so it is named here, and each
    fact is the sum of the two steps, in which that name cancels.
    """
    zero = _e_to_zero()
    product = _multiply(_one(first), _one(second))
    is_product = add(_one(zero), product, -1)
    is_one = add(_one(zero), constant(1), -1)
    found: list[_Fact] = []
    for turned in (False, True):
        sign = -1 if turned else 1
        steps = [
            _Fact(
                add({}, is_product, -sign),
                False,
                FromLaw("exp add", (zero, first, second), not turned),
            ),
            _Fact(add({}, is_one, sign), False, FromLaw("exp zero", (zero,), turned)),
        ]
        of = add({}, add(product, constant(1), -1), sign)
        parts: list[_Part] = [(Fraction(1), (step,), ()) for step in steps]
        if _adds_up(of, False, parts, steps):
            found.append(_Fact(of, False, Sum(of, False, parts)))
    return found


def _shown(
    goal: Polynomial,
    strict: bool,
    hints: Sequence[Polynomial] = (),
    split: bool = False,
    quick: bool = False,
) -> PolynomialProof | None:
    """A proof that the goal is above zero, or at least not below it, if one was found.

    With `split`, what is given is used as `_in_parts` writes it. A `quick` search tries only sums
    of facts, each times a product of names.
    """
    from totum.prover.finite_sets import _by_least, _least_alone

    goal, hints = _written_out(goal), [_written_out(hint) for hint in hints]
    if set(goal) <= {ONE}:
        return _plainly(goal, strict)
    if len(goal) > 1 and _fails_somewhere(goal):
        return None  # Nothing can show it, and a search that fails takes the longest.
    if not split and _least_alone(goal) is not None:
        # `least + rest` is above zero just where each member plus `rest` is. So if one is not
        # shown there is nothing more to look for, and the search for the least itself is slow.
        return _by_least(goal, strict, hints, quick)
    found: PolynomialProof | None = _found(goal, strict, hints, split, quick)
    if found or split or quick:
        return found
    for root in _names_in(goal):
        # A goal a + b r, with r a root. If a >= 0 and a^2 > b^2 r^2, then a > |b r|. If b >= 0 and
        # b^2 r^2 > a^2, then b r > |a|. The goal is above zero in either case.
        part = {m: number for m, number in goal.items() if root.number in dict(m)}
        if root.square is None or len(part) == len(goal):
            continue
        rest = add(goal, part, -1)
        gap = _written_out(add(_multiply(rest, rest), _multiply(part, part), -1))
        for larger, by in ((rest, gap), (part, add({}, gap, -1))):
            first = _found(larger, False, hints)
            second = _found(by, strict, hints) if first else None
            if first and second:
                return ByRoot(goal, strict, first, second)
    return None


def _plainly(goal: Polynomial, strict: bool) -> Sum | None:
    """A proof about a number that is written out."""
    number = goal.get(ONE, Fraction(0))
    if number > 0:
        return Sum(goal, strict, [(number, (), ())])
    return None if number or strict else Sum(goal, strict, [])


def _found(
    goal: Polynomial,
    strict: bool,
    hints: Sequence[Polynomial],
    split: bool = False,
    quick: bool = False,
) -> Sum | None:
    """Facts and squares that add up to the goal, if the search found them."""
    if set(goal) <= {ONE}:
        return _plainly(goal, strict)
    known = _with_signs(_known(goal, *hints, split=split))
    # A goal of high degree that has waves is a wave of a multiple, or a product of waves. Even
    # the quick search is long for it, so the bounds of the waves that it is a sum of come first.
    high = _degree(goal) >= _HIGH_DEGREE
    bounds = _bounds_of_harmonics(goal) if high and _has_waves(goal) else []
    parts = _by_bounds(goal, strict, bounds) if bounds else None
    if parts is None:
        parts = _searched(goal, strict, hints, known, sorted(goal), quick=True)
    if parts is None:
        parts = _beside_squares(goal, strict, hints, known)
    if parts is None and _has_waves(goal):
        bounds = bounds or _bounds_of_harmonics(goal)
        parts = None if high or not bounds else _by_bounds(goal, strict, bounds)
        if parts is None and bounds:
            known = [*known, *bounds]
            parts = _searched(goal, strict, hints, known, sorted(goal), quick=True)
    if parts is None and _has_e_or_log(goal, *hints, *(fact.of for fact in known)):
        # A law of e and log may need a name that is not here. The names are made only now, so a
        # claim that was shown without them is shown as before.
        helped = _with_signs(_known(goal, *hints, split=split, helped=True))
        parts = _searched(goal, strict, hints, helped, sorted(goal), quick=True)
        if parts is None:
            enclosures = _rational_log_facts(goal, *hints, *(fact.of for fact in known))
            if enclosures:
                parts = _searched(
                    goal, strict, hints, [*helped, *enclosures], sorted(goal), quick=True
                )
    if parts is not None:
        return Sum(goal, strict, parts)
    alone = _one_fact(goal, strict, known)
    if alone is not None:
        return alone
    # Suppose that it is not so. If what is known then adds up to 0 > 0, it is.
    against = _Fact(add({}, goal, -1), not strict)
    start = sorted(set(goal).union(*(fact.of for fact in known)))
    if quick:
        parts = _searched({}, True, hints, [against, *known], start, quick=True)
        return None if parts is None else Sum(goal, strict, parts, against)
    for near in _nearest_first(goal, known):
        parts = _searched(goal, strict, hints, near, sorted(goal))
        if parts is not None:
            return Sum(goal, strict, parts)
        wider = set(goal).union(*(fact.of for fact in near))
        wider |= {times(a, b) for a in goal for b in wider}
        parts = _searched({}, True, hints, [against, *near], sorted(wider))
        if parts is not None:
            return Sum(goal, strict, parts, against)
    return _found_by_products(goal, strict, hints, known, against)


def _one_fact(goal: Polynomial, strict: bool, known: list[_Fact]) -> Sum | None:
    """The goal, if it is a known fact times a number above zero.

    A search over the terms of a long goal may give up before it tries the fact alone. It is tried
    after the quick searches, so that what they find is found as before.
    """
    first = min(goal)
    for fact in known:
        if set(fact.of) != set(goal) or (strict and not fact.strict):
            continue
        share = goal[first] / fact.of[first]
        part: _Part = (share, (fact,), ())
        if share > 0 and _adds_up(goal, strict, [part], known):
            return Sum(goal, strict, [part])
    return None


_HARMONICS = 16
"""The most angles whose waves are given bounds for one search."""

_Harmonic = tuple[tuple[int, int], ...]
"""An angle as whole multiples of the angles of some sines: `((s, 2), (t, -1))` is `2 a - b`."""
_Waves = dict[_Harmonic, tuple[Fraction, Fraction]]
"""A sum of waves: for each angle, how much of its cosine there is, and how much of its sine."""


def _harmonics(goal: Polynomial) -> list[_Harmonic]:
    """The angles whose waves add up to the goal, as a product of waves is a sum of waves.

    `cos a cos b` is half of `cos(a - b) + cos(a + b)`, and so on, so a goal that is made of the
    waves of `u` is a sum of the waves of `u`, `2 u`, and so on, each times a number. This finds
    which of them it has, and writes the goal in no other way: the angles are for choosing facts.
    """
    sums: dict[Monomial, _Waves] = {}
    for monomial, number in goal.items():
        waves: _Waves = {(): (number, Fraction(0))}
        for atom, power in monomial:
            name = _names[atom]
            if name.trig is None or name.partner is None:
                continue
            for _ in range(power):
                waves = _times_a_wave(
                    waves, atom if name.trig == "sin" else name.partner, name.trig
                )
        rest = tuple(one for one in monomial if _names[one[0]].trig is None)
        total = sums.setdefault(rest, {})
        for angle, (cosine, sine) in waves.items():
            was = total.get(angle, (Fraction(0), Fraction(0)))
            total[angle] = (was[0] + cosine, was[1] + sine)
    found = {
        angle for total in sums.values() for angle, much in total.items() if angle and any(much)
    }
    return sorted(found, key=lambda angle: (sum(abs(count) for _, count in angle), angle))[
        :_HARMONICS
    ]


def _times_a_wave(waves: _Waves, sine: int, kind: str) -> _Waves:
    """A sum of waves times the sine or the cosine of one more angle, named by its sine.

    With h for an angle of the sum and t for the new one: `cos h cos t` is half of
    `cos(h + t) + cos(h - t)`, `sin h cos t` is half of `sin(h + t) + sin(h - t)`, `cos h sin t`
    is half of `sin(h + t) - sin(h - t)`, and `sin h sin t` is half of `cos(h - t) - cos(h + t)`.
    """
    made: _Waves = {}
    half = Fraction(1, 2)
    for angle, (cosine, sine_of) in waves.items():
        for by in (1, -1):
            counts = dict(angle)
            counts[sine] = counts.get(sine, 0) + by
            kept = sorted((one, count) for one, count in counts.items() if count)
            # An angle is kept with its first count above zero. The cosine of its opposite is
            # the same, and the sine is turned.
            sign = -1 if kept and kept[0][1] < 0 else 1
            turned = tuple((one, sign * count) for one, count in kept)
            if kind == "cos":
                more = (half * cosine, half * sign * sine_of)
            else:
                more = (-half * by * sine_of, half * by * sign * cosine)
            was = made.get(turned, (Fraction(0), Fraction(0)))
            made[turned] = (was[0] + more[0], was[1] + more[1])
    return made


def _bounds_of_harmonics(goal: Polynomial) -> list[_Fact]:
    """What the circle says of each wave that the goal is a sum of, as facts.

    A wave of `2 u` is written as a polynomial in the waves of `u`, so it has no circle of its
    own for the search to use. With S and C for the sine and cosine of an angle that the goal
    has a wave of, `S^2 + C^2` is still 1, by the circles of the angles that it is made of. So
    `1 - S` is `(1 - S)^2 / 2 + C^2 / 2`. Each fact here has those two squares as its proof, and
    is only made if they add up to it.
    """
    made: list[_Fact] = []
    one, half = constant(1), Fraction(1, 2)
    for angle in _harmonics(goal):
        sine: Polynomial = {}
        cosine: Polynomial = one
        for atom, count in angle:
            partner = _names[atom].partner
            assert partner is not None
            step_sine: Polynomial = {((atom, 1),): Fraction(1 if count > 0 else -1)}
            step_cosine: Polynomial = {((partner, 1),): Fraction(1)}
            for _ in range(abs(count)):
                sine, cosine = (
                    _reduce_waves(add(_multiply(sine, step_cosine), _multiply(cosine, step_sine))),
                    _reduce_waves(
                        add(_multiply(cosine, step_cosine), _multiply(sine, step_sine), -1)
                    ),
                )
        for wave, other in ((sine, cosine), (cosine, sine)):
            for sign in (1, -1):
                of = _written_out(add(one, wave, -sign))
                parts: list[_Part] = [(half, (), (of,)), (half, (), (other,))]
                if of and _adds_up(of, False, parts, []):
                    made.append(_Fact(of, False, Sum(of, False, parts)))
    return made


def _by_bounds(goal: Polynomial, strict: bool, bounds: list[_Fact]) -> list[_Part] | None:
    """Some of each bound, and a number, that add up to the goal, if there are such.

    This multiplies nothing, so it is quick for a goal of any degree.
    """
    parts: list[_Part] = [(Fraction(1), (fact,), ()) for fact in bounds]
    parts.append((Fraction(1), (), ()))
    asked = [False] * len(bounds) + [strict]
    shares = _shares([_expanded(part) for part in parts], goal, asked)
    if shares is None:
        return None
    proof = [(share, part[1], part[2]) for share, part in zip(shares, parts, strict=True) if share]
    return proof if _adds_up(goal, strict, proof, bounds) else None


_PRODUCTS = 160
"""The most facts that products of given facts add to one search."""
_FACTORS = 10
"""The most given facts that are multiplied together, the ones nearest the goal first."""


def _found_by_products(
    goal: Polynomial,
    strict: bool,
    hints: Sequence[Polynomial],
    known: list[_Fact],
    against: _Fact,
) -> Sum | None:
    """The same search, with the products of given facts as more facts, and the squares as hints.

    This is the last try, after all else failed. Only hints are added: each product is a fact with
    a proof of its own, which is a part made of the facts that it is the product of. So whatever
    is found adds up as any other proof does, and nothing is taken to be so without it.
    """
    direct = _products(goal, known)
    squares = [*hints, goal, *(fact.of for fact in _nearest(goal, known)[:_FACTORS])]
    if direct:
        parts = _searched(goal, strict, squares, [*known, *direct], sorted(goal), quick=True)
        if parts is not None:
            return Sum(goal, strict, parts)
    # Suppose that it is not so: then the negation is one more fact to multiply with.
    negated = _products(goal, [against, *known])
    if negated:
        start = sorted(set(goal).union(*(fact.of for fact in known)))
        wide = [against, *known, *negated]
        parts = _searched({}, True, squares, wide, start, quick=True)
        if parts is not None:
            return Sum(goal, strict, parts, against)
    return None


def _nearest(goal: Polynomial, known: list[_Fact]) -> list[_Fact]:
    """The facts that are about more than a name's sign, those about the goal's names first."""
    names = {name.number for name in _names_in(goal)}
    many = [fact for fact in known if fact.of and not _is_a_sign(fact)]
    unique = {_key(fact.of): fact for fact in reversed(many)}
    return sorted(
        unique.values(),
        key=lambda fact: (
            -len(names & {name.number for name in _names_in(fact.of)}),
            len(fact.of),
        ),
    )


def _is_a_sign(fact: _Fact) -> bool:
    """Whether the fact says no more than that a name is above zero, or below it."""
    monomial = next(iter(fact.of), ONE)
    return len(fact.of) == 1 and len(monomial) == 1 and monomial[0][1] == 1


def _products(goal: Polynomial, known: list[_Fact]) -> list[_Fact]:
    """Facts that say that a product of two to four given facts is above zero, or not below it.

    A product of strict facts is strict. Those of more than the degree of the goal are left out,
    as the search multiplies only by names after this. Each fact has the part that it is as its
    proof, so it is as sure as the facts that it is made of.
    """
    factors = _nearest(goal, known)[:_FACTORS]
    reach = max(_degree(goal), max((_degree(fact.of) for fact in factors), default=0))
    made: list[_Fact] = []
    seen = {_key(fact.of) for fact in known}

    def multiply(*of: _Fact) -> _Fact | None:
        poly = _written_out(_expanded((Fraction(1), of, ())))
        if not poly or _degree(poly) > reach or _key(poly) in seen:
            return None
        seen.add(_key(poly))
        strict = all(fact.strict for fact in of)
        part: _Part = (Fraction(1), of, ())
        return _Fact(poly, strict, Sum(poly, strict, [part]))

    pairs: list[_Fact] = []
    for left, right in itertools.combinations_with_replacement(factors, 2):
        if (one := multiply(left, right)) is not None:
            pairs.append(one)
    made += pairs
    for left, right in itertools.product(factors, pairs):
        if len(made) < _PRODUCTS and (one := multiply(left, right)) is not None:
            made.append(one)
    for left, right in itertools.combinations_with_replacement(pairs, 2):
        if len(made) < _PRODUCTS and (one := multiply(left, right)) is not None:
            made.append(one)
    return made[:_PRODUCTS]


_SHARES = 120
"""The most monomials that a share g in `_found_but_for` is made of."""


def _found_but_for(goal: Polynomial, by: Polynomial) -> Polynomial | None:
    """A polynomial g such that the goal is at least g times `by` in every case open now, if found.

    The search looks for g as it does for the parts: each monomial of g is one more column, with a
    number of either sign. So it tries a g with no more than `_SHARES` monomials, of degree up to
    that of the goal less that of `by`, and with the names in either.
    """
    goal, by = _written_out(goal), _written_out(by)
    if not goal:
        return {}
    names = sorted({name.number for name in _names_in(goal, by)})
    degree = max(_degree(goal) - _degree(by), 0)
    monomials: list[Monomial] = [ONE]
    for _ in range(degree):
        grown = {times(m, ((x, 1),)) for m in monomials for x in names}
        monomials = sorted(set(monomials) | grown, key=lambda m: (_degree({m: Fraction(1)}), m))
    monomials = monomials[:_SHARES]
    known = _with_signs(_known(goal, by))
    for quick in (True, False):
        for near in [known] if quick else _nearest_first(goal, known):
            wanted = sorted(goal)
            found = _searched_but_for(goal, False, (), near, wanted, quick, (by, monomials))
            if found is not None:
                return found[1]
    return None


def _degree(a: Polynomial) -> int:
    return max((sum(n for _, n in monomial) for monomial in a), default=0)


def _beside_squares(
    goal: Polynomial, strict: bool, hints: Sequence[Polynomial], known: list[_Fact]
) -> list[_Part] | None:
    """The squares that completing the square finds in the goal, and parts that add up to the rest.

    The search itself offers squares of two terms only, and (x + y + z)^2 is no sum of those. A
    number in the goal may belong in the squares, as in (x + 1)^2, or beside them, as in x^2 + 1.
    So it goes into all of them at first, and then into one fewer at each try.
    """
    tried: list[list[tuple[Fraction, Polynomial]]] = []
    for numbered in range(len(_completed(goal, len(goal))), -1, -1):
        found = _completed(goal, numbered)
        if not found or found in tried:
            continue
        tried.append(found)
        squares: list[_Part] = [(size, (), (one,)) for size, one in found]
        rest = goal
        for part in squares:
            rest = add(rest, _expanded(part), -1)
        if set(rest) <= {ONE}:
            plain = _plainly(rest, strict)
            tail = None if plain is None else list(plain.parts)
        else:
            tail = _searched(rest, strict, hints, known, sorted(rest), quick=True)
        if tail is not None and _adds_up(goal, strict, [*squares, *tail], known):
            return [*squares, *tail]
    return None


def _completed(goal: Polynomial, numbered: int) -> list[tuple[Fraction, Polynomial]]:
    """Sums whose squares may be in the goal, each with how many times, by completing the square.

    The goal is read as a table over the roots of its squares: the term 2 a b is in row a, column
    b, and in row b, column a. Taking a row out as d (a + ...)^2 leaves a smaller table. Only the
    first `numbered` of the sums have a number in them. Nobody has to trust this: whoever asks
    takes the squares from the goal and sees what is left.
    """
    roots = sorted(
        (
            tuple((x, n // 2) for x, n in monomial)
            for monomial, number in goal.items()
            if number > 0 and all(n % 2 == 0 for _, n in monomial)
        ),
        key=lambda root: (
            root == ONE,
            root,
        ),  # A number goes last: what is left of it is above zero.
    )
    table = {(k, k): goal[times(root, root)] for k, root in enumerate(roots)}
    placed = {times(root, root) for root in roots}
    for i, j in itertools.combinations(range(len(roots)), 2):
        term = times(roots[i], roots[j])
        if term in goal and term not in placed:  # What two pairs make goes to the first pair.
            placed.add(term)
            table[i, j] = table[j, i] = goal[term] / 2
    found: list[tuple[Fraction, Polynomial]] = []
    for k in range(len(roots)):
        size = table[k, k]
        if size <= 0:
            continue
        row = {
            j: table[k, j] / size
            for j in range(len(roots))
            if j != k and table.get((k, j)) and (roots[j] != ONE or len(found) < numbered)
        }
        if not row:
            continue
        found.append((size, {roots[k]: Fraction(1), **{roots[j]: n for j, n in row.items()}}))
        for (i, a), (j, b) in itertools.product(row.items(), repeat=2):
            table[i, j] = table.get((i, j), Fraction(0)) - a * b * size
        for j in row:
            del table[k, j], table[j, k]
    return found


def _nearest_first(goal: Polynomial, known: list[_Fact]) -> Iterator[list[_Fact]]:
    """The facts about nothing but the names in the goal, then those one step further, then all."""
    names = {name.number for name in _names_in(goal)}
    before = -1
    for _ in range(2):
        near = [f for f in known if {name.number for name in _names_in(f.of)} <= names]
        if len(near) not in (before, len(known)):
            yield near
        before = len(near)
        for fact in known:
            about = {name.number for name in _names_in(fact.of)}
            if about & names:
                names = names | about
    yield known


def _with_signs(known: list[_Fact]) -> list[_Fact]:
    """The same facts, and the sign of a name where that follows, as x > 0 from x > y and y > 0.

    A product of names can then be multiplied into any fact, which is what most proofs need.
    """
    signed = {next(iter(fact.of)) for fact in known if len(fact.of) == 1 and fact.strict}
    found = list(known)
    for _ in range(2):  # What follows for one name can be what another one needs.
        for fact in known:
            for monomial, number in fact.of.items():
                alone = len(monomial) == 1 and monomial[0][1] == 1
                if alone and len(fact.of) > 1 and monomial not in signed:
                    goal = {monomial: Fraction(1 if number > 0 else -1)}
                    parts = _searched(goal, True, (), found, [monomial], quick=True)
                    if parts is not None:
                        signed.add(monomial)
                        found.append(_Fact(goal, True, Sum(goal, True, parts)))
    return found


def _searched(
    goal: Polynomial,
    strict: bool,
    hints: Sequence[Polynomial],
    known: list[_Fact],
    wanted: list[Monomial],
    quick: bool = False,
) -> list[_Part] | None:
    """Look for parts that add up to the goal, starting from products that have `wanted` in them."""
    found = _searched_but_for(goal, strict, hints, known, wanted, quick)
    return None if found is None else found[0]


def _searched_but_for(
    goal: Polynomial,
    strict: bool,
    hints: Sequence[Polynomial],
    known: list[_Fact],
    wanted: list[Monomial],
    quick: bool = False,
    free: tuple[Polynomial, Sequence[Monomial]] = ({}, ()),
) -> tuple[list[_Part], Polynomial] | None:
    """As `_searched`, and with `free` as a polynomial p and some monomials, also g.

    Then the goal may also take p times each monomial, with a number of either sign. The parts show
    that the goal is at least g times p, with g the sum of those monomials, each times its number.

    A column of the linear program is one part, or two that only help together.
    """
    by, monomials = free
    extra = [_written_out(_multiply(by, {m: Fraction(1)})) for m in monomials] if by else []
    extra += [add({}, column, -1) for column in extra]
    signs: dict[int, _Fact] = {}
    """For each name with a known sign, the fact that says so: x > 0, or - x >= 0."""
    others = []
    for fact in known:
        monomial = next(iter(fact.of), ONE)
        if len(fact.of) != 1 or len(monomial) != 1 or monomial[0][1] != 1:
            others.append(fact)
        elif monomial[0][0] not in signs:
            signs[monomial[0][0]] = fact
        elif (fact.of[monomial] > 0) != (signs[monomial[0][0]].of[monomial] > 0):
            others.append(fact)  # Not above zero and not below it either: it is zero.
        elif fact.strict:
            signs[monomial[0][0]] = fact
    opposites = _opposites(known)

    def share(monomial: Monomial) -> tuple[tuple[_Fact, ...], tuple[Polynomial, ...]] | None:
        """A product of powers as facts and squares, or `None` if its sign is not known."""
        facts: list[_Fact] = []
        squares: list[Polynomial] = []
        for x, n in monomial:
            if x in signs:
                facts += [signs[x]] * n
            elif n % 2 == 0:
                squares.append({((x, n // 2),): Fraction(1)})
            else:
                return None
        return tuple(facts), tuple(squares)

    bases: list[tuple[tuple[_Fact, ...], tuple[Polynomial, ...]]] = [((), ())]
    bases += [((fact,), ()) for fact in others] + [((), (hint,)) for hint in hints]
    single = bases[:]
    bases += [((a, b), ()) for a, b in itertools.combinations_with_replacement(others, 2)]
    parts: list[tuple[_Part, ...]] = []
    columns: list[Polynomial] = []
    strictly: list[bool] = []
    seen: set[_Key] = set()

    def offer(*together: _Part) -> None:
        column: Polynomial = {}
        for part in together:
            column = add(column, _expanded(part))
        key = _key(column)
        above = len(together) == 1 and _is_above(together[0])
        if column and len(columns) < _COLUMNS and (key not in seen or above):
            seen.add(key)
            parts.append(together)
            columns.append(column)
            strictly.append(above)

    for attempt in range(2 if quick else 3):
        for left, right in itertools.combinations(wanted, 2):
            for one in _squares_between(left, right, goal, signs):
                found = share(one[0])
                if found:
                    offer((Fraction(1), found[0], (*found[1], one[1])))
        for facts, squares in bases if attempt and not quick else single:
            shape = _expanded((Fraction(1), facts, squares))
            for monomial, piece in itertools.product(wanted, shape):
                rest = over(monomial, piece)
                found = None if rest is None else share(rest)
                if found:
                    offer((Fraction(1), facts + found[0], squares + found[1]))
                elif rest is not None and len(facts) == 1 and id(facts[0]) in opposites:
                    # What is zero may be times anything, whatever its sign. With e >= 0 and
                    # - e >= 0, e m is (e (m + 1)^2 + (- e) (m - 1)^2) / 4.
                    raised: Polynomial = {rest: Fraction(1), ONE: Fraction(1)}
                    lowered: Polynomial = {rest: Fraction(1), ONE: Fraction(-1)}
                    offer(
                        (Fraction(1, 4), facts, (raised,)),
                        (Fraction(1, 4), (opposites[id(facts[0])],), (lowered,)),
                    )
        asked = (strictly if strict else [False] * len(parts)) + [False] * len(extra)
        shares = _shares(columns + extra, goal, asked)
        if shares is not None:
            mine, theirs = shares[: len(parts)], shares[len(parts) :]
            proof = [
                (c * part[0], part[1], part[2])
                for c, together in zip(mine, parts, strict=True)
                if c
                for part in together
            ]
            half = len(theirs) // 2
            g = {m: c - d for m, c, d in zip(monomials, theirs[:half], theirs[half:], strict=True)}
            g = {m: c for m, c in g.items() if c}
            if _adds_up(goal, strict, proof, known, (g, by)):
                return proof, g
        further = sorted(set(wanted).union(*columns, *extra))
        # The first round has each fact once. Pairs of facts come after it, and can be all it takes.
        pairs_next = not quick and not attempt and len(bases) > len(single)
        if (further == wanted and not pairs_next) or len(columns) >= _COLUMNS:
            return None
        wanted = further
    return None


def _is_above(part: _Part) -> bool:
    """Whether the part is above zero, and not only not below it."""
    return not part[2] and all(fact.strict for fact in part[1])


def _opposites(known: list[_Fact]) -> dict[int, _Fact]:
    """For each fact e >= 0 that comes with - e >= 0, by its `id`, that other fact. So e is zero."""
    by_key = {_key(fact.of): fact for fact in known if not fact.strict}
    found = {}
    for fact in by_key.values():
        other = by_key.get(_key(add({}, fact.of, -1)))
        if other is not None:
            found[id(fact)] = other
    return found


def _shares(
    columns: list[Polynomial], goal: Polynomial, strictly: list[bool]
) -> list[Fraction] | None:
    """How much of each column adds up to the goal, with some of what is above zero if asked."""
    if goal:
        return solve_nonnegative(columns, goal, strictly)
    # Nothing at all adds up to nothing, so ask for one in all of what is above zero.
    count: Monomial = ((-1, 1),)
    marked = [
        {**column, count: Fraction(1)} if above else column
        for column, above in zip(columns, strictly, strict=True)
    ]
    return solve_nonnegative(marked, {count: Fraction(1)}, [False] * len(columns))


def _squares_between(
    left: Monomial, right: Monomial, goal: Polynomial, signs: Mapping[int, _Fact]
) -> Iterator[tuple[Monomial, Polynomial]]:
    """Squares of differences that have these two as their ends, each with what it is times."""
    odd = []
    for monomial in (left, right):
        odd.append(tuple((x, 1) for x, n in monomial if n % 2))
    if odd[0] != odd[1] or any(x not in signs for x, _ in odd[0]):
        return
    roots = []
    for monomial in (left, right):
        roots.append(tuple((x, n // 2) for x, n in monomial if n // 2))
    sizes = {Fraction(1)}
    a, b = goal.get(left, Fraction(0)), goal.get(right, Fraction(0))
    if a > 0 and b > 0:
        ratio = b / a
        size = Fraction(isqrt(ratio.numerator), isqrt(ratio.denominator))
        if size**2 == ratio:
            sizes.add(size)
    for size in sorted(sizes):
        for sign in (1, -1):
            yield odd[0], {roots[0]: Fraction(1), roots[1]: sign * size}


def _sign(a: Polynomial) -> int:
    """1 if it is above zero in every case, -1 if it is below, and 0 if neither was shown."""
    found = _signed(a)
    return found.sign if found else 0


def _signed(a: Polynomial) -> NotZero | None:
    """Why it is above zero in every case, or below it in every case."""
    negative = add({}, a, -1)
    for claim in _now.given:
        if a and claim.kind == ">" and claim.of.top in (a, negative):
            [fact] = claim.facts()
            sign = 1 if claim.of.top == a else -1
            return NotZero(a, sign, Sum(fact.of, True, [(Fraction(1), (fact,), ())]))
    by = _shown(a, True)
    if by:
        return NotZero(a, 1, by)
    by = _shown(negative, True)
    return NotZero(a, -1, by) if by else None


def _is_not_zero(a: Polynomial) -> bool:
    """Whether it is shown not to be zero, which is less than to know its sign."""
    return _not_zero(a) is not None


def _not_zero(a: Polynomial) -> NotZero | None:
    """Why it is not zero in any case."""
    a = _written_out(a)
    if not a:
        return None
    found = _signed(a)
    if found:
        return found
    for claim in _now.given:
        top = _written_out(claim.of.top)
        same = claim.kind == "!=" and set(top) == set(a)
        if same and len({top[m] / a[m] for m in a}) == 1:
            return NotZero(a, claim=claim)
    if len(a) > 1:
        return None
    [monomial] = a
    if len(monomial) == 1 and monomial[0][1] == 1:
        square = _names[monomial[0][0]].square
        inner = None if square is None else _not_zero(square)
        return NotZero(a, root_of=inner) if inner else None
    factors = [_not_zero({((x, 1),): Fraction(1)}) for x, _ in monomial]
    shown = tuple(one for one in factors if one)
    return NotZero(a, factors=shown) if len(shown) == len(factors) else None


def _is_defined_value(formula: Unknown, divisors_shown: set[_Below] | None = None) -> bool:
    """Check the domain of an expanded formula and its retained roots and logarithms."""
    names = _all_names_in(*_parts_of(formula))
    # What a wave divides by is in its angle, so it is asked for as it is for the formula itself.
    divisors = [
        *formula.below,
        *(key for name in names if name.wave_angle is not None for key in name.wave_angle.below),
    ]
    divisors.extend(
        key
        for name in names
        if name.jet is not None
        for arg in name.jet.arguments
        for key in arg.below
    )
    for key in divisors:
        if divisors_shown is not None and key in divisors_shown:
            continue
        if not (_sign(key.base) > 0 if key.signed else _is_not_zero(key.base)):
            return False
        if divisors_shown is not None:
            divisors_shown.add(key)
    return all(
        (name.sure or name.square is None or _shown(name.square, False) is not None)
        and (name.log is None or _shown(name.log, True) is not None)
        and (
            name.complex_rule is None
            or all(_is_shown(claim) for claim in name.complex_rule.conditions)
        )
        and (
            name.analytic not in _POSITIVE_ARGUMENT
            or _shown(name.analytic_of or {}, True) is not None
        )
        and (
            name.inverse is None
            or _is_not_zero(name.inverse)
            or (name.squared is not None and _is_not_zero(name.squared))
        )
        for name in names
    )


def _are_defined(parts: Iterable[Unknown]) -> bool:
    """Check the parts under the same givens, proving each shared divisor just once."""
    divisors_shown: set[_Below] = set()
    return all(_is_defined_value(part, divisors_shown) for part in parts)


def _is_defined(formula: Unknown) -> bool:
    """Whether it has a value in every case that is open now: no division by zero, no bad root.

    That was checked where it was made, but what was given there may no longer be given. So it is
    asked again of every part, however deep: of one over something in e to a power, in a log, or
    in a root, as of what the formula itself divides by.
    """
    if formula._has_partial:
        if not _are_defined(_partial_domain(formula)):
            return False
        if not all(_partial_roots_are_positive(source) for source, _ in _partial_sources(formula)):
            return False
        return _first_order_domains_hold(formula)
    return _is_defined_value(formula)


class Claim:
    """A comparison of formulas: that one is above zero, at least zero, zero, or not zero.

    Asking whether it is true asks for a proof. It is true if it holds in every case, false if it
    fails in every case, and otherwise a `ChemError`, as nobody can tell.
    """

    __slots__ = ("_parts", "kind", "of", "same_as", "shown_by", "sides")

    def __init__(
        self, of: Unknown, kind: str, sides: tuple[Unknown, Unknown] | None = None
    ) -> None:
        """Claim that `of` is `kind` zero. `sides` is for one that compares two formulas: the
        larger one, then the smaller. `monotone.py` reads them, and nothing else does."""
        self.of, self.kind, self.sides = of, kind, sides
        self.shown_by: Proof | Use | Kept | ByRates | None = None
        """Why it may be used, if it is not assumed but follows from what was given before it."""
        self.same_as: Claim | None = None
        self._parts: Polynomial | None = None

    def parts(self) -> Polynomial:
        """What the claim is about, as `_in_parts` writes it."""
        if self._parts is None:
            self._parts = _in_parts(self.of)
        return self._parts

    def facts(self, split: bool = False) -> list[_Fact]:
        """What follows if this is given: for the top of the formula, or for its parts."""
        top = self.parts() if split else _written_out(self.of.top)
        if self.kind == "!=":  # Its sign is not known, but that of its square is.
            return [_Fact(_written_out(_multiply(top, top)), True, FromClaim(self, split))]
        facts = [_Fact(top, self.kind == ">", FromClaim(self, split))]
        if self.kind == "==":
            facts.append(_Fact(add({}, top, -1), False, FromClaim(self, split, True)))
        return facts

    def once_shown(self, by: Proof | Use | Kept | ByRates) -> Claim:
        """The same claim, to be given to what comes next, with why it is so."""
        known = Claim(self.of, self.kind)
        known.shown_by, known.same_as = by, self
        return known

    def opposite(self) -> Claim:
        """What is true where this is not."""
        if self.kind in ("==", "!="):
            return Claim(self.of, "!=" if self.kind == "==" else "==")
        return Claim(-self.of, ">=" if self.kind == ">" else ">")

    def holds(self, hints: Sequence[Polynomial] = (), quickly: bool = False) -> bool:
        """Whether a proof was found that covers every case. `quickly` skips the long searches."""
        return self.proof(hints, quickly) is not None

    def proof(self, hints: Sequence[Polynomial] = (), quickly: bool = False) -> Proof | None:
        """A proof that covers every case, if one was found.

        A program that asks for one, or asks whether the claim `holds`, may choose by the answer,
        as with an `if`. So that is remembered as a choice, as `__bool__` does.
        """
        found = self._proof(hints, quickly)
        if found is not None and _now.choices is not None and self.of.top and not _now.moving:
            asked_in = sys._getframe(1)
            if asked_in.f_code is _HOLDS and asked_in.f_back is not None:
                asked_in = asked_in.f_back
            if not _is_totum(asked_in):
                said = f"'{self}' was shown{_placed_in(asked_in)}, which may pick a formula"
                _chose(_Choice(self, said))
        return found

    def _proof(self, hints: Sequence[Polynomial], quickly: bool) -> Proof | None:
        names = _all_names_in(self.of.top, *(key.base for key in self.of.below))
        _note_measurements(names)
        if any(name.trig is not None or name.pi_symbol or name.whole_turn for name in names):
            note(trig=True)
        if not _is_defined(self.of):
            lost = _forgotten(self.of)
            seen = Unknown(self.of.top, self.of.below, self.of.dimension)
            what = (
                f"was made with {_said_of_forgotten(lost[0])}"
                if lost and _is_defined(seen)
                else "divides by what could be zero, or takes a root of what could be below it"
            )
            raise ChemError(
                f"'{self}' {what}. If that was ruled out in a `with given(...):` block, ask for "
                "the proof inside the block, as in `return show(...)`"
            )
        # A verbatim polynomial premise already is a proof. Joins can carry large
        # nonlinear contexts in which even an unsuccessful counterexample search is costly.
        if self.kind != "!=" and self.of.top and _is_plain(self.of):
            for known in reversed(_now.given):
                if (
                    known.kind == self.kind
                    and known.of.dimension == self.of.dimension
                    and known.of.top == self.of.top
                    and _is_plain(known.of)
                ):
                    copies = tuple(
                        Sum(fact.of, fact.strict, [(Fraction(1), (fact,), ())])
                        for fact in known.facts()
                    )
                    return Proof(self, tuple(_now.given), by=copies)
        # Before the squares of roots are written out, which can take long. Even the quick search
        # is long for a goal of high degree, as a wave of a multiple is, so that gets every try now.
        every = _degree(self.of.top) >= _HIGH_DEGREE
        tries = 400 if every else 20
        if self.of.top and _a_case([*_now.given, self.opposite()], tries) is not None:
            return None
        given = tuple(_now.given)
        top = _written_out(self.of.top)
        if self.kind == "!=":
            why = _not_zero(top)
            return Proof(self, given, by=why) if why else None
        if self.kind == "==":
            if not top:
                return Proof(self, given)
            if not quickly and not every and _a_case([*_now.given, self.opposite()]) is not None:
                return None
            above = _shown(top, False, hints)
            below = _shown(add({}, top, -1), False, hints) if above else None
            return Proof(self, given, by=(above, below)) if above and below else None
        strict = self.kind == ">"
        forms = [(top, False)]
        if self.of.below:
            forms.insert(0, (self.parts(), True))
        elif any(claim.of.below for claim in _now.given):
            # A goal that divides by nothing seldom needs a name for one over what is given.
            forms.append((self.parts(), True))
        for quick in (True,) if quickly else (True, False):
            if not quick and not every and _a_case([*_now.given, self.opposite()]) is not None:
                return None  # A long search would end the same way, much later.
            for form, split in forms:
                found = _shown(form, strict, hints, split, quick)
                if found:
                    return Proof(self, given, split, (found,))
        return None

    def __bool__(self) -> bool:
        return self._answer(sys._getframe(1), kept=True)

    def _is_so(self) -> bool:
        """Whether this is so, asked by Totum itself to see that a step may be taken.

        A root has to be of what is not below zero, and a log of what is above it. The answer is
        the same as a program gets, and a claim that is not shown either way is refused in the same
        way. But what was found is a step, and not what the theorem says, so it is not kept as
        shown: one statement would else have another text for each way to prove it. Nothing is lost,
        as the proof of each claim with that root or log shows again that it has a value.
        """
        return self._answer(sys._getframe(1), kept=False)

    def _answer(self, asked_in: FrameType, *, kept: bool) -> bool:
        """The answer to this claim, asked in this frame, and whether the theorem says it."""
        for claim, answer in ((self, True), (self.opposite(), False)):
            proof = claim.proof()
            if proof is not None:
                if kept:
                    keep_shown(Shown("numbers", tuple(_now.given), (claim,), proofs=(proof,)))
                noted = _now.choices is not None and self.of.top and not _now.moving
                if noted and not _only_guards(asked_in, answer):
                    said = f"'{self}' was answered {'yes' if answer else 'no'}"
                    where = _placed_in(asked_in)
                    _chose(_Choice(claim, f"{said}{where}, which may pick a formula"))
                return answer
        if _now.cases is not None:
            return _now.cases.split(self, asked_in)
        raise _not_shown(self)

    def __eq__(self, other: object) -> bool:
        raise ChemError("claims are not compared with each other; ask for each claim by itself")

    __hash__ = None  # type: ignore[assignment]

    def __str__(self) -> str:
        return f"{self.of} {self.kind} 0"

    __repr__ = __str__


def _not_shown(claim: Claim) -> ChemError:
    case = _a_case([*_now.given, claim.opposite()])
    if case is not None and not case:
        # A case is a number for each unknown. The claim has none, so there is one case and no more.
        return ChemError(f"'{claim}' does not hold: there is no unknown in it, and it is false")
    if case is not None:
        return ChemError(f"'{claim}' does not hold in every case: it fails for {_spoken(case)}")
    return ChemError(
        f"cannot show '{claim}' for every case. It may still be true: split it into smaller steps, "
        "or name what helps with show(claim, using=[...])"
    )


# --- Choices: comparisons whose answers made formulas, asked again where things move. ---


def _only_guards(asked_in: FrameType, answer: bool) -> bool:
    """Whether this answer, to a comparison asked in this frame, picks no formula.

    Totum asks so itself, to see that a root or a division has a value: a yes lets the work go on,
    and a no stops it with an error. A program asks so in an `assert`. Only an answer that lets the
    work go on picks nothing. A program may catch the error that a no makes, and go on in another
    way, so a no is a choice. Anything else that a program asks picks what comes next, and so
    may pick a formula: an `if`, `while`, `and`, `or`, `not`, `x if c else y`, and `max` or `min`,
    which Python asks in the program's own line. `agrees` gives its answer back to the program, so
    the program is where it counts.
    """
    frame: FrameType | None = asked_in
    while frame is not None and _is_totum(frame):
        if frame.f_code not in _PASSED_ON:
            return answer
        frame = frame.f_back
    if frame is None:
        return answer
    return _goes_on_after(frame.f_code, frame.f_lasti) is answer and not may_be_caught(frame)


def _is_totum(frame: FrameType) -> bool:
    return str(frame.f_globals.get("__name__", "")).partition(".")[0] == "totum"


_ON_THE_WAY = frozenset({"CALL", "TO_BOOL", "COMPARE_OP", "NOT_TAKEN", "CACHE"})
"""Steps between where Python asks whether a claim is true and the jump that uses the answer."""
_ASSERTS: dict[tuple[CodeType, int], bool | None] = {}


def _goes_on_after(code: CodeType, at: int) -> bool | None:
    """The answer to the step at `at` that lets an `assert` go on, if it is asked for an assert.

    The answer goes to a jump, maybe through a `not`. One way goes on, and the other raises
    `AssertionError`. Anything else is not an assert, and gives `None`.
    """
    if (code, at) in _ASSERTS:
        return _ASSERTS[(code, at)]
    steps = list(dis.get_instructions(code))
    place = {step.offset: n for n, step in enumerate(steps)}
    n, turned = place.get(at, len(steps)), False
    while n < len(steps) and (steps[n].opname in _ON_THE_WAY or steps[n].opname == "UNARY_NOT"):
        turned ^= steps[n].opname == "UNARY_NOT"
        n += 1
    found: bool | None = None
    if n < len(steps) and steps[n].opname in ("POP_JUMP_IF_TRUE", "POP_JUMP_IF_FALSE"):
        jump = steps[n]
        taken = jump.opname == "POP_JUMP_IF_TRUE"  # The value with which it jumps.
        ways = {taken: place.get(jump.argval, len(steps)), not taken: n + 1}
        for value, way in ways.items():
            while way < len(steps) and steps[way].opname == "NOT_TAKEN":
                way += 1
            if way < len(steps) and steps[way].argrepr == "AssertionError":
                found = (not value) ^ turned  # The other value goes on.
    _ASSERTS[(code, at)] = found
    return found


def _chose_a_sign(rooted: Unknown, base: Polynomial) -> None:
    """Remember that the root of `rooted` is written as it is only where `base` is above zero.

    The root of `1 / x^2` is `1 / x` where `x > 0`, and `-1 / x` where `x < 0`. Which one it is
    was found from what was given where it was made. Inside a word about a motion nothing is
    remembered, as there it is shown from what is true at every moment.
    """
    if _now.choices is None or _now.moving:
        return
    above = Claim(Unknown(base, {}, _dimension(base)), ">")
    where = _placed_in(sys._getframe(1))
    said = f"the root of '{rooted}'{where} was written as it is where '{above}'"
    _chose(_Choice(above, said))


class _Handler(Protocol):
    """Where `dis` says that a handler catches errors: from `start` up to `end`, at `target`."""

    start: int
    end: int
    target: int


class _WithHandlers(Protocol):
    """`dis.Bytecode`, which has its handlers since Python 3.11, though its stubs do not say so."""

    exception_entries: list[_Handler]


_CATCHES: dict[tuple[CodeType, int], bool] = {}
_RUNS_CLAIMS = frozenset({"totum.prover.branches", "totum.checking.checker"})
"""What runs a claim, or the top of a program. Above them, nothing the program wrote catches."""


def may_be_caught(frame: FrameType | None) -> bool:
    """Whether an error raised here may be caught by the program, which then goes on another way.

    An `assert` that holds, or the range of a law that holds, lets the work go on, and so picks no
    formula. Inside a `try` it does: the program goes on in its `except` where it fails. So each
    frame of the program up the stack is looked at, for a `try` around where it is now. A `with`
    is taken to let errors through, as `given` does. One whose manager swallows them is not seen.
    """
    while frame is not None and frame.f_globals.get("__name__") not in _RUNS_CLAIMS:
        if not _is_totum(frame):
            key = (frame.f_code, frame.f_lasti)
            if key not in _CATCHES:
                _CATCHES[key] = _in_a_try(frame.f_code, frame.f_lasti)
            if _CATCHES[key]:
                return True
        frame = frame.f_back
    return False


def _in_a_try(code: CodeType, at: int) -> bool:
    """Whether the step at `at` is inside a `try` that can catch, or end with `return`."""
    found = dis.Bytecode(code)
    steps = [step.opname for step in found]
    place = {step.offset: n for n, step in enumerate(found)}
    for entry in cast("_WithHandlers", found).exception_entries:
        if entry.start <= at < entry.end and entry.target in place:
            first = place[entry.target]
            then = steps[first + 1] if first + 1 < len(steps) else ""
            # A `with` hands the error to its manager, and a plain `finally` raises it again.
            if steps[first] == "PUSH_EXC_INFO" and then not in ("WITH_EXCEPT_START", "RERAISE"):
                return True
    return False


def _placed_in(frame: FrameType | None) -> str:
    """Where the program that runs now asked, as " on line 9 of falls.totum.py"."""
    while frame is not None and _is_totum(frame):
        frame = frame.f_back
    if frame is None:
        return ""
    return f" on line {frame.f_lineno} of {frame.f_code.co_filename.rpartition('/')[2]}"


class Guard:
    """A check that runs code of a program, such as the range of a law, and stops if it fails.

    What that code answers is remembered as any choice is. If the check passes, the work goes on as
    it would without it, so those answers chose nothing, and they are forgotten. If it fails, the
    error may be caught, so they stay. Say which with `passed`.
    """

    def __init__(self) -> None:
        """Begin the check."""
        self._from = None if _now.choices is None else len(_now.choices)
        self._passed = False

    def passed(self, inside: bool) -> bool:
        """Say whether the check passed, and give that back."""
        self._passed = inside
        return inside

    def __enter__(self) -> Guard:
        return self

    def __exit__(self, *error: object) -> None:
        chosen, start = _now.choices, self._from
        if not self._passed or start is None or chosen is None:
            return
        if not may_be_caught(sys._getframe(1)):
            del chosen[start:]


def _chose(choice: _Choice) -> None:
    """Remember a choice. If it may rest on more than its own numbers, look at what is outside.

    It may rest on what is given, or on the side of an `if` that took cases, both of which end
    with the claim, or on what an unknown is `above`. Then a formula that it picked must not be
    handed to another claim. So what the claim can reach outside itself is seen now, before it can
    put the formula there, and again as it ends: see `kept_inside`.
    """
    if _now.choices is None:
        return
    _now.choices.append(choice)
    if _now.watch is not None and (_now.given or _has_a_floor(choice.shown)):
        _now.watch.begin()


def _has_a_floor(claim: Claim) -> bool:
    """Whether the claim is about an unknown that is `above` something."""
    names = _all_names_in(claim.of.top, *(key.base for key in claim.of.below))
    return any(name.above is not None for name in names)


@contextmanager
def choices_of_a_claim() -> Iterator[list[_Choice]]:
    """Remember the choices made while a claim runs, and forget them when it ends.

    Those of the program it is in stay, as its formulas were made with them. So do those that the
    claim puts in the list that this gives: it may hand a formula that they made to another, by
    what it changed outside itself (see `kept_inside`).
    """
    kept: list[_Choice] = []
    if _now.choices is None:
        _now.choices = []
        try:
            yield kept
        finally:
            _now.choices = None
        return
    before = len(_now.choices)
    try:
        yield kept
    finally:
        del _now.choices[before:]
        _now.choices.extend(kept)


def kept_inside(
    what: str, line: int, changed: Sequence[str], since: int, sides: Sequence[Claim]
) -> list[_Choice]:
    """Refuse a claim that changed what is outside it, if it chose by what ends with it.

    `changed` names what the claim changed outside itself, once it made its first choice that may
    rest on more than its own numbers. Its choices from `since` on are asked again, with nothing
    given. One that is not shown then rested on what is given in the claim, and a side that it took
    in an `if` rests on that side. Another claim has neither, so the claim is refused, and the
    refusal is kept for the program, even if the program catches it. A choice that is still shown
    rests only on what an unknown is `above`, which holds in every claim. Those are given back, to
    be kept for the program: a word about a motion asks them again.
    """
    chosen = (_now.choices or [])[since:]
    if not changed:
        return []
    before, path, moving = _now.given[:], _now.path, _now.moving
    _now.given[:], _now.path, _now.moving = [], [], frozenset()
    try:
        why = [f"it took the side '{side}' of an `if` that takes cases" for side in sides[:1]]
        for one in chosen:
            if why:
                break
            try:
                holds = one.shown.proof() is not None
            except ChemError:
                holds = False  # It has no value without what is given.
            if not holds:
                why.append(one.what)
    finally:
        _now.given[:], _now.path, _now.moving = before, path, moving
    if not why:
        return [one for one in chosen if _has_a_floor(one.shown)]
    names = ", ".join(changed[:3]) + (", and more" if len(changed) > 3 else "")
    message = (
        f"{what} changed {names}, outside it, after {why[0]}. That rests on what is given in it, "
        "or on a side that it took, and another claim has neither. Yet what was changed may hold "
        "a formula that it picked. Make each formula in the claim that uses it, and change "
        "nothing outside a claim that chooses so"
    )
    _now.refused.append((line, message))
    raise ChemError(message)


def refused_here() -> list[tuple[int, str]]:
    """The claims of the program that runs now that were refused for what they changed."""
    return _now.refused[:]


def reached(defined: object, name: str) -> None:
    """Note what a program that this one `use`s defines: a claim may change what is in it."""
    _now.used.append((defined, f'use("{name}")'))
    if _now.watch is not None:
        _now.watch.include(defined, f'use("{name}")')


def _choices_hold(word: str, moving: Iterable[int], assumed: Sequence[Claim] | None = None) -> None:
    """Refuse a motion if what moves may leave a choice that made one of its formulas.

    A choice was shown from what is given, and from what unknowns are `above`. Of something that
    moves, both may be true only at the start. So each choice about what moves is asked again,
    with neither: if it is still shown, it holds at every moment, and the formula it made too.
    `assumed` holds what the word takes for true at every moment, its `throughout`.
    """
    if word != "tells" and stating():
        raise ChemError(_STATED_ONLY)
    numbers = frozenset(moving)
    about = [one for one in _now.choices or () if _mentions(one.shown.of, numbers)]
    if not about:
        return
    before, was_moving = _now.given[:], _now.moving
    _now.given[:] = [claim for claim in before if not _mentions(claim.of, numbers)]
    _now.given.extend(assumed or ())
    _now.moving = was_moving | numbers
    try:
        asked: set[str] = set()
        for one in about:
            if one.what in asked:
                continue
            asked.add(one.what)
            try:
                holds = one.shown.proof() is not None
            except ChemError:
                holds = False  # It has no value without what is given.
            if not holds:
                raise ChemError(_left_by_the_motion(word, one, numbers, assumed is not None))
    finally:
        _now.given[:], _now.moving = before, was_moving


def _left_by_the_motion(word: str, one: _Choice, moving: frozenset[int], takes: bool) -> str:
    names = ", ".join(
        sorted(
            name.text
            for name in _all_names_in(one.shown.of.top, *(key.base for key in one.shown.of.below))
            if name.number in moving
        )
    )
    instead = "write a formula with no choice in it, or one theorem for each side, joined where "
    instead += "the motion crosses"
    if takes:
        instead += ". If nature keeps it so at every moment, say so in `throughout`"
    return (
        f"{one.what}. That came from what is given, or from what an unknown is `above`, and it is "
        f"about {names}, which `{word}` moves. So it may be true only at the start, and the motion "
        f"may leave it. Do not let what moves choose a formula: {instead}"
    )


_HOLDS = Claim.holds.__code__
_PASSED_ON = frozenset({Unknown.agrees.__code__, _agrees.__code__})
"""Code of Totum that gives a program the answer to a comparison, for the program to use."""


# --- Single cases, to see that something can be true. ---

_Case = dict[int, Fraction]
_HIGH_DEGREE = 4
"""The degree from which even the quick search is long, so that what is quicker goes first."""
_SIZES = [Fraction(n) for n in (1, 2, 3, 5, 10, 100, 1000)]
_SIZES += [1 / n for n in _SIZES[1:]]


def _value(formula: Unknown, case: _Case) -> Quantity:
    """The formula in one case, in base units and without a name for its unit."""
    from totum.numbers.functions import cos as wave_cos
    from totum.numbers.functions import (
        exp,
        log,
        sqrt,  # It builds on this module.
    )
    from totum.numbers.functions import pi as wave_pi
    from totum.numbers.functions import sin as wave_sin

    def of(a: Polynomial) -> Quantity:
        total = Quantity(Fraction(0))
        for monomial, number in a.items():
            part = Quantity(number)
            for x, n in monomial:
                one_name = _names[x]
                if one_name.opened is not None:
                    raise ChemError("an open integral is not a number that an example can try")
                members = one_name.least
                if members is not None:
                    one = min((of(member) for member in members), key=lambda q: q.value)
                elif one_name.integral is not None:
                    if one_name.integral.opaque:
                        raise ChemError("a window integral has no number of its own to draw")
                    if one_name.integral.between:
                        raise ChemError(
                            "an integral with a log, a root, or a division has its value only "
                            "by a proof, so an example has no number for it"
                        )
                    one = of(one_name.integral.value)
                elif one_name.exp is not None:
                    one = exp(of(one_name.exp))
                elif one_name.log is not None:
                    one = log(of(one_name.log))
                elif one_name.complex_rule is not None:
                    raise ChemError("the checker has no numeric bound for complex Gamma proofs")
                elif one_name.analytic is not None:
                    from totum.numbers.functions import atan, erf, gamma, pi

                    argument = of(one_name.analytic_of or {})
                    if one_name.analytic == "atan":
                        one = atan(argument)
                    elif one_name.analytic == "erf_integral":
                        one = erf(argument) * sqrt(pi) / 2
                    elif one_name.analytic == "gamma":
                        one = gamma(argument)
                    else:
                        raise ChemError("the checker has no numeric bound on a gamma derivative")
                elif one_name.trig is not None:
                    wave_angle = one_name.wave_angle
                    assert wave_angle is not None
                    angle = of(wave_angle.top)
                    for key, power in wave_angle.below.items():
                        angle = angle / of(key.base) ** power
                    one = wave_sin(angle) if one_name.trig == "sin" else wave_cos(angle)
                elif one_name.pi_symbol:
                    one = wave_pi
                elif one_name.whole_turn:
                    count = of(one_name.whole_turn_of or {})
                    one = 2 * wave_pi * count
                else:
                    square = one_name.square
                    inverse = one_name.inverse
                    if inverse is not None:
                        one = 1 / of(inverse)
                    else:
                        one = Quantity(case[x]) if square is None else sqrt(of(square))
                part = part * one**n
            total = total + part
        return total

    result = of(formula.top)
    for key, power in formula.below.items():
        result = result / of(key.base) ** power
    return result


def _is_met(claims: Sequence[Claim], case: _Case) -> bool:
    """Whether all hold in this case, beyond doubt.

    A claim that was shown from the claims before it holds wherever they do. Its value may have a
    bound on its error that reaches zero, as that of `log(6) - log(2) - log(3)` does: no digits
    tell it from zero. Such a claim is met, as it is shown, and the case does not say otherwise.
    """
    if any(_names[number].jet is not None for number in case):
        try:
            if not _consistent_jets(case):
                return False
        except ChemError:
            return False
    for claim in claims:
        try:
            value = _value(claim.of, case)
        except ChemError:
            return False
        try:
            good = {
                ">": lambda v: v > 0,
                ">=": lambda v: v >= 0,
                "==": lambda v: v == 0,
                "!=": lambda v: v != 0,
            }[claim.kind](value)
        except ChemError:
            good = isinstance(claim.shown_by, Proof)
        if not good:
            return False
    return True


def _a_case(claims: Sequence[Claim], tries: int = 400) -> _Case | None:
    """One case in which all of these hold, if this many tries find one.

    Each name is drawn from a few sizes. If that finds nothing, some more tries read the claims:
    a name that they hold between two numbers is taken from there, and one that an equality
    settles is worked out from the others. `_is_met` judges each case, however it was made.

    A wave of a symbolic angle is not drawn as a number on its own, as it must obey the circle.
    Its angle is drawn instead, and the wave is worked out from it, so every case is one that an
    angle could give. A wave of an angle with `pi` or a whole turn in it is left out, as a number
    cannot tell that angle from one very near it.
    """
    return next(_cases(claims, tries), None)


def _cases(
    claims: Sequence[Claim],
    tries: int,
    about: Sequence[Polynomial] = (),
    signs: Mapping[int, int] | None = None,
) -> Iterator[_Case]:
    """Each case that `_a_case` would find in which all of these hold, the first one first.

    The names of `about` are given a number too, though no claim has them. A name in `signs` is
    drawn on the side of zero that it has there, 1 for above. Without that, three names that are
    given above zero are all drawn so once in 27 tries.
    """
    for claim in claims:
        for name in _all_names_in(claim.of.top, *(key.base for key in claim.of.below)):
            angle = name.wave_angle
            if name.trig is None or angle is None:
                continue
            inside = _all_names_in(angle.top, *(key.base for key in angle.below))
            if any(one.pi_symbol or one.whole_turn for one in inside):
                return
    involved = _all_names_in(
        *(a for c in claims for a in (c.of.top, *(key.base for key in c.of.below))), *about
    )
    if any(name.box_root is not None for name in involved):
        # Sampling rational coordinates does not produce a case of the certified system.
        return
    names = [
        name
        for name in involved
        if name.square is None
        and name.least is None
        and name.integral is None
        and name.opened is None
        and name.exp is None
        and name.log is None
        and name.trig is None
        and name.complex_rule is None
        and name.analytic is None
        and not name.pi_symbol
        and not name.whole_turn
        and name.inverse is None
    ]
    chance = random.Random(0)

    def drawn(name: _Name) -> Fraction:
        if name.whole:
            return Fraction(chance.randint(-3, 3))
        low = name.above if name.number not in _now.moving else None
        high = name.below if name.number not in _now.moving else None
        if name.between is not None and name.number not in _now.moving:
            low = name.between[0] if low is None else max(low, name.between[0])
            high = name.between[1] if high is None else min(high, name.between[1])
        if low is not None and high is not None:
            return (low + high) / 2
        size = chance.choice(_SIZES)
        if high is not None:
            return high - size
        if signs and name.number in signs:
            return size * signs[name.number]
        if low is None:
            size *= chance.choice((1, -1, 0))
        return size + (low or 0)

    for _ in range(tries):
        case = {name.number: drawn(name) for name in names}
        if all(_in_bounds(name, case[name.number]) for name in names) and _is_met(claims, case):
            yield case
    between = {name.number: _left_open(name, claims) for name in names}
    settled = _settled(claims, {name.number for name in names})
    if settled or any(between.values()):
        for n in range(min(tries, 20)):
            case = {}
            for name in names:
                points = between[name.number]
                case[name.number] = points[n % len(points)] if points else drawn(name)
            for x, by, rest in settled:
                if share := _at(by, case):
                    case[x] = -_at(rest, case) / share
            if (
                all(_in_bounds(name, case[name.number]) for name in names)
                and _keeps_whole(case)
                and _is_met(claims, case)
            ):
                yield case
    # Last, so every case the ways above find is still found first and reads as it did. Drawing the
    # names apart cannot meet claims that tie them together, and reading one name at a time cannot
    # either: `x + y == 5` with `x - y == 1` holds at one point, and brackets around the two leave a
    # thin band. Those are linear, so they are solved rather than searched for.
    equations = _linear_equations(claims, {name.number for name in names})
    if not equations:
        return
    for _ in range(min(tries, 20)):
        drawn_now = {name.number: drawn(name) for name in names}
        solved = _solved(equations, drawn_now)
        if solved is None:
            return  # The equations disagree, so no draw of the free names will meet them.
        case = {**drawn_now, **solved}
        if (
            all(_in_bounds(name, case[name.number]) for name in names)
            and _keeps_whole(case)
            and _is_met(claims, case)
        ):
            yield case


def _keeps_whole(case: _Case) -> bool:
    """Whether every number that is whole has a whole number in this case."""
    return all(not _names[x].whole or value.denominator == 1 for x, value in case.items())


def _in_bounds(name: _Name, value: Fraction) -> bool:
    """Whether the name may have this value, by what it said of itself when it was made."""
    if name.number in _now.moving:
        return True
    if name.above is not None and value <= name.above:
        return False
    if name.below is not None and value >= name.below:
        return False
    return name.between is None or name.between[0] <= value <= name.between[1]


def _left_open(name: _Name, claims: Sequence[Claim]) -> list[Fraction]:
    """A few numbers between the ends that the claims about this name alone give it, if both.

    Its ends come first, where it may be there, as they are the easiest to read.
    """
    alone: Monomial = ((name.number, 1),)
    low: tuple[Fraction, bool] | None = None
    high: tuple[Fraction, bool] | None = None
    if name.above is not None and name.number not in _now.moving:
        low = (name.above, False)
    if name.below is not None and name.number not in _now.moving:
        high = (name.below, False)
    if name.between is not None and name.number not in _now.moving:
        low = (
            (name.between[0], True)
            if low is None
            else max((low[0], low[1]), (name.between[0], True), key=lambda end: (end[0], end[1]))
        )
        high = (
            (name.between[1], True)
            if high is None
            else min((high[0], high[1]), (name.between[1], True), key=lambda end: (end[0], end[1]))
        )
    for claim in claims:
        top = claim.of.top
        if claim.kind not in (">", ">=") or claim.of.below:
            continue
        # Pi is no name that is drawn, and a claim such as `pi - 2 * x >= 0` bounds x by half of it.
        # Pi is read as a number that its own claims allow. It only places the cases to try:
        # `_is_met` judges each one with pi itself.
        constant = top.get(ONE, Fraction(0))
        pis = [one for one in top if one not in (alone, ONE) and _only_pi(one)]
        if set(top) - {alone, ONE, *pis} or alone not in top:
            continue
        for one in pis:
            places = _left_open(_names[one[0][0]], claims) if name.number != one[0][0] else []
            if not places:
                break
            constant += top[one] * places[0] ** one[0][1]
        else:
            top = {alone: top[alone], ONE: constant}
        if set(top) - {alone, ONE}:
            continue
        end, closed = -top.get(ONE, Fraction(0)) / top[alone], claim.kind == ">="
        if top[alone] > 0:
            if low is None or (end, not closed) > (low[0], not low[1]):
                low = (end, closed)
        elif high is None or (end, closed) < high:
            high = (end, closed)
    if low is None or high is None or low[0] > high[0]:
        return []
    ends = [end for end, closed in (high, low) if closed]
    if low[0] == high[0]:
        return ends[:1] if len(ends) == 2 else []
    return [*ends, (low[0] + high[0]) / 2, (2 * low[0] + high[0]) / 3]


def _only_pi(monomial: Monomial) -> bool:
    """Whether this monomial is one power of pi, and nothing else."""
    return len(monomial) == 1 and _names[monomial[0][0]].pi_symbol


def _linear_parts(claim: Claim) -> tuple[dict[int, Fraction], Fraction] | None:
    """The coefficients and the constant of a claim that is linear in plain names, or None."""
    if claim.of.below:
        return None
    coefficients: dict[int, Fraction] = {}
    constant = Fraction(0)
    for monomial, number in claim.of.top.items():
        if monomial == ONE:
            constant = number
        elif len(monomial) == 1 and monomial[0][1] == 1:
            coefficients[monomial[0][0]] = number
        else:
            return None
    return (coefficients, constant) if coefficients else None


def _linear_equations(
    claims: Sequence[Claim], plain: set[int]
) -> list[tuple[dict[int, Fraction], Fraction]]:
    """Equations that say where the claims put each linear form, as coefficients and a constant.

    An equality gives its form outright. A form the claims bracket on both sides is aimed at the
    middle of the bracket, which is a point of the region whenever the bracket has width. Drawing
    the names apart cannot find such a region: `x + y == 5` with `x - y == 1` meets at one point,
    and brackets around the two make a thin band that independent draws miss.
    """
    equations: list[tuple[dict[int, Fraction], Fraction]] = []
    ends: dict[tuple[tuple[int, Fraction], ...], list[Fraction | None]] = {}
    for claim in claims:
        parts = _linear_parts(claim)
        if parts is None:
            continue
        coefficients, constant = parts
        if not set(coefficients) <= plain:
            continue
        if claim.kind == "==":
            equations.append((coefficients, constant))
            continue
        if claim.kind not in (">", ">="):
            continue
        # Name the form by its coefficients over the first one, so a form and its negative share a
        # key and their two bounds meet. Dividing by a negative turns a floor into a ceiling.
        first = min(coefficients)
        scale = coefficients[first]
        key = tuple(sorted((x, c / scale) for x, c in coefficients.items()))
        at = -constant / scale
        side = ends.setdefault(key, [None, None])
        if scale > 0:
            side[0] = at if side[0] is None else max(side[0], at)
        else:
            side[1] = at if side[1] is None else min(side[1], at)
    for key, (low, high) in ends.items():
        if low is not None and high is not None and low <= high:
            equations.append((dict(key), -(low + high) / 2))
    return equations


def _solved(
    equations: Sequence[tuple[dict[int, Fraction], Fraction]], drawn: _Case
) -> _Case | None:
    """Values that meet every equation, each name it does not settle keeping its drawn one."""
    names = sorted({x for coefficients, _ in equations for x in coefficients})
    rows = [[c.get(x, Fraction(0)) for x in names] + [-constant] for c, constant in equations]
    pivots: dict[int, int] = {}
    row = 0
    for column in range(len(names)):
        take = next((i for i in range(row, len(rows)) if rows[i][column]), None)
        if take is None:
            continue
        rows[row], rows[take] = rows[take], rows[row]
        head = rows[row][column]
        rows[row] = [value / head for value in rows[row]]
        for i, other in enumerate(rows):
            if i != row and other[column]:
                times = other[column]
                rows[i] = [a - times * b for a, b in zip(other, rows[row], strict=True)]
        # The row's index, not the row: later columns rebind it while eliminating.
        pivots[column] = row
        row += 1
        if row == len(rows):
            break
    if any(not any(one[:-1]) and one[-1] for one in rows):
        return None  # The equations disagree, so no case meets them all.
    case = {x: drawn[x] for i, x in enumerate(names) if i not in pivots and x in drawn}
    if len(case) + len(pivots) < len(names):
        return None  # A free name was not drawn, so its value is not known.
    for column, index in pivots.items():
        one = rows[index]
        total = one[-1]
        for i, x in enumerate(names):
            if i != column and one[i]:
                total -= one[i] * case[x]
        case[names[column]] = total
    return case


def _settled(claims: Sequence[Claim], plain: set[int]) -> list[tuple[int, Polynomial, Polynomial]]:
    """Names that follow from the others by what is claimed to be equal.

    Each comes with what it is times in its equality, and with the rest of it: in a x + b == 0,
    x is - b / a. An equality about fewer names goes first, and no name is settled that an
    earlier one is about, as that one would then no longer hold.
    """
    equal = []
    for claim in claims:
        about = {x for monomial in claim.of.top for x, _ in monomial}
        if claim.kind == "==" and about and about <= plain:  # So there is no root to write out.
            equal.append((claim.of.top, about))
    equal.sort(key=lambda one: len(one[1]))
    found: list[tuple[int, Polynomial, Polynomial]] = []
    fixed: set[int] = set()
    for top, about in equal:
        once = [x for x in about - fixed if all(dict(m).get(x, 0) <= 1 for m in top)]
        if once:
            # The name that the fewest equalities are about leaves the most for the others.
            x = min(once, key=lambda x: (sum(x in other for _, other in equal), x))
            by = {take_out(m, ((x, 1),)): number for m, number in top.items() if x in dict(m)}
            rest = {m: number for m, number in top.items() if x not in dict(m)}
            found.append((x, by, rest))
        fixed |= about
    return found


def _at(a: Polynomial, case: _Case) -> Fraction:
    """What a polynomial in plain names comes to in one case."""
    total = Fraction(0)
    for monomial, number in a.items():
        for x, n in monomial:
            number *= case[x] ** n
        total += number
    return total


def _fails_somewhere(goal: Polynomial) -> bool:
    """Whether one of a few cases that meet what is given has the goal below zero."""
    below = Claim(Unknown(add({}, goal, -1), {}, _PLAIN), ">")
    return _a_case([*_now.given, below], 20) is not None


def _spoken(case: _Case) -> str:
    words = []
    for number, value in case.items():
        name = _names[number]
        if name.jet is None:
            words.append(f"{name.text} = {value}")
        else:
            jet = name.jet
            point = ", ".join(map(str, _jet_point(jet, case)))
            words.append(f"{jet.field._name} at jet point ({point}), index {jet.index} = {value}")
    return ", ".join(words)


def _jet_point(jet: _Jet, case: _Case) -> tuple[Fraction, ...]:
    """Evaluate the point of a sampled jet, requiring exact arguments."""
    try:
        point = tuple(_value(arg, case) for arg in jet.arguments)
    except KeyError as error:
        raise ChemError("a jet point in a counterexample needs exact coordinates") from error
    if any(value.ball is not None for value in point):
        raise ChemError("a jet point in a counterexample needs exact coordinates")
    return tuple(value.value for value in point)


def _consistent_jets(case: _Case) -> bool:
    """Check that repeated derivatives at coincident points get the same value."""
    values: dict[tuple[Field, tuple[Fraction, ...], tuple[int, ...]], Fraction] = {}
    points: dict[_JetArguments, tuple[Fraction, ...]] = {}
    for number, value in case.items():
        jet = _names[number].jet
        if jet is not None:
            point = points.get(jet.argument_key)
            if point is None:
                point = points[jet.argument_key] = _jet_point(jet, case)
            key = (jet.field, point, jet.index)
            if values.setdefault(key, value) != value:
                return False
    return True


# --- What a program uses. ---


def _plain_name_or_refuse(name: object, advice: str) -> None:
    """Refuse a name that is not a plain word, as the checker would, so that none is printed."""
    if not isinstance(name, str) or not name.strip():
        raise ChemError(advice)
    if not _plain_name(name):
        raise ChemError(
            f"{name!r} cannot name an unknown: a name is ASCII letters, digits, and _ ' ^ | #, "
            "in words with single spaces, with a letter in it, so that it cannot pass for part of "
            "a claim when a proof is printed"
        )


def unknown_like(name: str, like: Unknown) -> Unknown:
    """An unknown with no value chosen, and the dimension of `like`: for words that make state."""
    cases = _now.cases
    made = cases.name(name, like.dimension, None) if cases else _named(name, like.dimension, None)
    return Unknown({((made.number, 1),): Fraction(1)}, {}, like.dimension)


def _unknown_evidence(
    function: object,
    statements: Sequence[object],
    declarations: Sequence[object],
    fixed: frozenset[str] = frozenset(),
) -> list[UnknownEvidence]:
    """Read unknowns named in theorem code, without treating other globals as its own."""
    if not isinstance(function, FunctionType):
        return []
    found: dict[int, UnknownEvidence] = {}
    derived: dict[int, UnknownEvidence] = {}
    shown = [statement for statement in statements if isinstance(statement, Shown)]
    moving = {
        number for statement in shown if statement.rates is not None for number in statement.rates
    }
    facts = [claim for statement in shown for claim in (*statement.given, *statement.always)]
    used = {name.number for claim in facts for name in _all_names_in(*_parts_of(claim.of))}
    for claim in facts:
        if claim.of._has_partial:
            for source, axis in _partial_sources(claim.of, include_first_order=True):
                used.add(axis.number)
                used.update(name.number for name in _all_names_in(*_parts_of(source)))
    used.update(
        name.number
        for statement in shown
        for term in statement.witness_terms.values()
        for name in _names_in(term.top)
    )
    number_proofs = bool(shown) and all(
        statement.rule in ("numbers", "cases") for statement in shown
    )

    def remember(name: _Name, unused: bool = False) -> None:
        role = "state" if name.number in moving else name.role
        found[name.number] = UnknownEvidence(
            name.text, role, name.description, name.text in fixed, unused
        )

    def visit(target: FunctionType, seen: set[FunctionType]) -> None:
        if target in seen:
            return
        seen.add(target)
        scope = target.__globals__.copy()
        if target.__closure__:
            scope.update(
                (name, cell.cell_contents)
                for name, cell in zip(target.__code__.co_freevars, target.__closure__, strict=True)
            )
        for word in (*target.__code__.co_names, *target.__code__.co_freevars):
            value = scope.get(word)
            if isinstance(value, FunctionType) and not (value.__module__ or "").startswith(
                "totum."
            ):
                visit(value, seen)
            if not isinstance(value, Unknown):
                continue
            if value._declaration is not None:
                derived[id(value)] = value._declaration
            for name in _all_names_in(value.top, *(key.base for key in value.below)):
                if _is_unknown(name):
                    remember(name)

    visit(function, set())
    for number in moving:
        remember(_names[number])
    for value in declarations:
        if isinstance(value, Unknown):
            if value._declaration is not None:
                derived[id(value)] = value._declaration
            else:
                name = _alone(value)
                if name is not None:
                    remember(name, number_proofs and name.number not in used)
    return [*derived.values(), *(found[number] for number in sorted(found))]


def unknown(
    name: str,
    unit: str = "",
    above: object = None,
    below: object = None,
    between: tuple[object, object] | None = None,
    whole: bool = False,
    role: str = "parameter",
    description: str = "",
    definition: Unknown | None = None,
) -> Unknown:
    """A number that nobody has chosen, so that what is shown with it holds for every one.

    `above` and `below` are strict bounds. `between` is a closed pair of bounds. A plain bound is
    taken in `unit`, so `unknown("x", "m", below=3)` is below 3 m. `whole=True` makes a unitless,
    unbounded unknown a whole number:

        m = unknown("m", "kg", above=0)
        assert m + 1 / m * quantity("1 kg^2") >= quantity("2 kg")

        x = unknown("x", "m", between=(1, 3))
        assert x >= quantity("1 m") and x <= quantity("3 m")
    """
    if type(whole) is not bool:
        raise ChemError("'whole' has to be True or False")
    if role not in {"state", "parameter", "constant", "tolerance", "derived"}:
        raise ChemError("'role' has to be state, parameter, constant, tolerance, or derived")
    if (role == "derived") != (definition is not None):
        raise ChemError(
            "a derived unknown needs definition=formula, and other roles cannot have one"
        )
    if not isinstance(description, str):
        raise ChemError("'description' has to be text")
    size = parse_unit(unit)

    def bound(value: object, word: str) -> Fraction | None:
        if value is None:
            return None
        found = as_quantity(value)
        if found is None or found.ball is not None:
            raise ChemError(f"'{word}' has to be an exact number, not {value!r}")
        if found.dimension == _PLAIN:
            found = found * size
        if found.dimension != size.dimension:
            raise ChemError(f"'{word}' has another unit than {name}, which is in '{unit}'")
        return found.value

    lower, upper = bound(above, "above"), bound(below, "below")
    interval = None
    if between is not None:
        if not isinstance(between, tuple) or len(between) != 2:
            raise ChemError("'between' has to be a pair of exact numbers")
        first, last = bound(between[0], "between"), bound(between[1], "between")
        assert first is not None and last is not None
        interval = (first, last)
    lower_edges = [one for one in (lower, interval[0] if interval else None) if one is not None]
    upper_edges = [one for one in (upper, interval[1] if interval else None) if one is not None]
    if lower_edges and upper_edges:
        low, high = max(lower_edges), min(upper_edges)
        closed_low = interval is not None and interval[0] == low and lower != low
        closed_high = interval is not None and interval[1] == high and upper != high
        if low > high or (low == high and not (closed_low and closed_high)):
            raise ChemError("the range of an unknown is empty")
    if whole and (size.dimension != _PLAIN or lower is not None or upper is not None or interval):
        raise ChemError("a whole unknown has no unit or range")
    _plain_name_or_refuse(name, 'give an unknown a name to print, as in unknown("x", "m")')
    if definition is not None:
        if definition.dimension != size.dimension:
            raise ChemError(f"the definition of {name} has another unit than '{unit}'")
        derived = copy(definition)
        derived._declaration = UnknownEvidence(name, role, " ".join(description.split()))
        keep_declaration(derived)
        return derived
    cases = _now.cases
    made = cases.name(name, size.dimension, lower) if cases else _named(name, size.dimension, lower)
    made.above, made.below, made.between = lower, upper, interval
    made.whole = whole
    made.role, made.description = role, " ".join(description.split())
    declared = Unknown({((made.number, 1),): Fraction(1)}, {}, size.dimension)
    keep_declaration(declared)
    return declared


def measured_unknown(name: str, value: Quantity) -> Unknown:
    """An unknown that lies in a measured quantity's closed bounds, keeping its unit.

    The measured value's whole ball is given to the proof. Neither endpoint is rounded or
    treated as strict: both ends of the interval are possible values.
    """
    if not isinstance(value, Quantity) or not value.measured:
        raise ChemError("a measured unknown needs a Quantity made by `measured`")
    note(measured=True)
    found = unknown(
        name,
        "" if value.dimension == _PLAIN else _unit_name(value.dimension),
        between=(value.least, value.most),
        role="constant",
        description="measured constant",
    )
    measured_name = _names[min(found.top)[0][0]]
    measured_name.measured = True
    measured_name.sources = value.sources
    measured_name.contexts = value.contexts
    return found


_MAX_WAVE_TERMS = 10
"""The most angles in a sum whose sine or cosine is taken apart by the addition laws.

A multiple counts as that many: `2 u + 3 v` is five.
"""


def _term_key(formula: Unknown) -> tuple[object, ...]:
    """Every part of a formula that is not an angle term, so that two are kept apart."""
    return ("expr", _key(formula.top), frozenset(formula.below.items()))


def _kept_whole(formula: Unknown) -> tuple[tuple[tuple[object, ...], Fraction], ...]:
    """An angle that is not taken apart, as a share of the angle whose first number is 1.

    So an angle, its opposite, and its double are shares of one angle, as they are for a name.
    """
    lead = formula.top[min(formula.top)] if formula.top else Fraction(1)
    base = formula if lead == 1 else formula / lead
    opaque = _term_key(base)
    _opaque_forms[opaque] = base
    return ((opaque, lead),)


def _angle_of(formula: Unknown) -> tuple[tuple[tuple[object, ...], Fraction], ...]:
    """An angle as a sum of single terms, when it is one, or as one opaque term.

    A term is one of these keys, with a share of it:

    - `("pi",)` is the exact angle pi.
    - `("whole_turn", n)` is the angle 2 pi k, where k is the whole number named n.
    - `("name", n)` is an unknown angle named n.
    - `("const", c)` is the plain angle c.
    - `("expr", ...)` is anything else, kept whole.

    Only the exact angle pi and a whole turn are given values. A sum of these terms is what the
    addition laws can take apart.
    """
    if formula.below:
        return _kept_whole(formula)
    terms: dict[tuple[object, ...], Fraction] = {}
    for monomial, number in formula.top.items():
        if not number:
            continue
        if not monomial:
            terms[("const",)] = terms.get(("const",), 0) + number
        elif len(monomial) == 1 and monomial[0][1] == 1:
            name = _names[monomial[0][0]]
            if name.trig is not None or name.square is not None or name.inverse is not None:
                return _kept_whole(formula)
            key: tuple[object, ...]
            if name.pi_symbol:
                key = ("pi",)
            elif name.whole_turn:
                key = ("whole_turn", name.number)
            elif name.whole:
                key = ("whole_name", name.number)
            else:
                key = ("name", name.number)
            terms[key] = terms.get(key, 0) + number
        elif len(monomial) == 2:
            powers = dict(monomial)
            is_pi = [x for x, power in powers.items() if power == 1 and _names[x].pi_symbol]
            is_whole = [x for x, power in powers.items() if power == 1 and _names[x].whole]
            if len(powers) == 2 and len(is_pi) == len(is_whole) == 1:
                # `2 pi k` is a whole turn. A half of one stays an atom, as its cosine depends
                # on whether k is even.
                turn = _whole_turn_name(_names[is_whole[0]])
                key = ("whole_turn", turn.number)
                terms[key] = terms.get(key, 0) + number / 2
            else:
                return _kept_whole(formula)
        else:
            return _kept_whole(formula)
    found = tuple(sorted((key, share) for key, share in terms.items() if share))
    if sum(_exact_wave("sin", key, share) is None for key, share in found) > _MAX_WAVE_TERMS:
        # The addition laws double the terms of each wave with every angle in the sum, so a long
        # one stays a single angle. That is sound: it only loses the laws of the sum.
        return _kept_whole(formula)
    return found


def _term_unknown(key: tuple[object, ...], share: Fraction) -> Unknown:
    """The formula that one term of an angle stands for."""
    kind = key[0]
    if kind == "pi":
        return pi_angle * share
    if kind in ("whole_turn", "name", "whole_name"):
        number = key[1]
        assert isinstance(number, int)
        return Unknown({((number, 1),): Fraction(1)}, {}, _PLAIN) * share
    if kind == "const":
        return Unknown(constant(share), {}, _PLAIN)
    return _opaque_forms[key] * share


def _term_text(key: tuple[object, ...], share: Fraction) -> str:
    """A term of an angle as a program would write it."""
    if key[0] == "pi":
        return "pi" if share == 1 else f"{share} * pi"
    if key[0] == "whole_turn":
        number = key[1]
        assert isinstance(number, int)
        text = _names[number].text
        return text if share == 1 else f"{share} * {text}"
    if key[0] == "const":
        return str(share)
    if key[0] in ("name", "whole_name"):
        number = key[1]
        assert isinstance(number, int)
        text = _names[number].text
    else:
        text = "an angle"
    return text if share == 1 else f"{share} * {text}"


def _exact_wave(kind: str, key: tuple[object, ...], share: Fraction) -> Fraction | None:
    """The exact sine or cosine of a term, when it is one, or `None`."""
    if key[0] == "pi":
        # Only multiples of a half turn have an exact value here. A fifth of a turn does not.
        if share.denominator not in (1, 2):
            return None
        quarter = share % 2
        if quarter == 0:
            return Fraction(0 if kind == "sin" else 1)
        if quarter == 1:
            return Fraction(0 if kind == "sin" else -1)
        if quarter == Fraction(1, 2):
            return Fraction(1 if kind == "sin" else 0)
        if quarter == Fraction(3, 2):
            return Fraction(-1 if kind == "sin" else 0)
        return None
    if key[0] == "whole_turn" and share.denominator == 1:
        return Fraction(0 if kind == "sin" else 1)
    return None


def _whole_turn_name(k: _Name) -> _Name:
    """The exact angle `2 pi k` for a whole number named k, made once."""
    with _new_waves:
        found = _whole_turn_names.get(k.number)
        if found is None:
            found = _named(f"2 pi * {k.text}", _PLAIN)
            found.whole_turn = True
            found.whole_turn_of = {((k.number, 1),): Fraction(1)}
            _whole_turn_names[k.number] = found
        return found


def _wave_atoms(key: tuple[object, ...], share: Fraction) -> tuple[Unknown, Unknown]:
    """The sine and cosine of a base angle, as exact names, made once."""
    cache = (key, share)
    with _new_waves:
        found = _waves.get(cache)
        if found is None:
            text = _term_text(key, share)
            sine = _named(f"sin({text})", _PLAIN)
            cosine = _named(f"cos({text})", _PLAIN)
            angle = _term_unknown(key, share)
            for one, kind, other in ((sine, "sin", cosine), (cosine, "cos", sine)):
                one.trig = kind
                one.partner = other.number
                one.wave_angle = angle
            found = (sine, cosine)
            _waves[cache] = found
            global _any_waves
            _any_waves = True
        sine, cosine = found
    return (
        Unknown({((sine.number, 1),): Fraction(1)}, {}, _PLAIN),
        Unknown({((cosine.number, 1),): Fraction(1)}, {}, _PLAIN),
    )


def _wave_base(share: Fraction, apart: bool, plain: bool) -> tuple[Fraction, int]:
    """The base angle's share and its signed whole multiplier."""
    if plain:
        return share, 1
    size = abs(share)
    if apart:
        return Fraction(1, size.denominator), share.numerator
    return size, -1 if share < 0 else 1


def _wave_of_share(
    key: tuple[object, ...], share: Fraction, apart: bool, /
) -> tuple[Unknown, Unknown]:
    """The sine and cosine of a share of an angle, from those of the smallest part of it.

    The sine of the opposite angle is the sine turned, and its cosine is the same. A whole
    multiple of a part is that many of it added up, by the addition law, if it is taken `apart`.
    If not, it is one wave of its own. That is sound: it only loses the laws of the sum.

    A plain number is no share of a name, and its wave stays one wave: `sin(2)` and `sin(-2)`.
    The second checker makes the wave of an end of an interval as one atom of that end, and an
    end is often a number.
    """
    base, multiple = _wave_base(share, apart, key == ("const",))
    of_part = _wave_atoms(key, base)
    sine, cosine = of_part
    for _ in range(abs(multiple) - 1):
        sine, cosine = (
            sine * of_part[1] + cosine * of_part[0],
            cosine * of_part[1] - sine * of_part[0],
        )
    return (-sine if multiple < 0 else sine), cosine


def _wave_terms(
    kind: str, terms: tuple[tuple[tuple[object, ...], Fraction], ...], apart: bool, /
) -> Unknown:
    """The exact sine or cosine of a sum of terms, with the addition law taken apart.

    A multiple of an angle is taken apart too, if `apart`.
    """
    if not terms:
        return Unknown(constant(1 if kind == "cos" else 0), {}, _PLAIN)
    cache = (kind, terms, apart)
    found = _wave_angles.get(cache)
    if found is not None:
        return found
    (key, share), rest = terms[0], terms[1:]
    exact = _exact_wave("sin", key, share)
    if exact is not None:
        sine = Unknown(constant(exact), {}, _PLAIN)
        cosine = Unknown(constant(_exact_wave("cos", key, share) or 0), {}, _PLAIN)
    else:
        sine, cosine = _wave_of_share(key, share, apart)
    other_sine = _wave_terms("sin", rest, apart)
    other_cosine = _wave_terms("cos", rest, apart)
    if kind == "sin":
        total = sine * other_cosine + cosine * other_sine
    else:
        total = cosine * other_cosine - sine * other_sine
    _wave_angles[cache] = total
    return total


def wave(value: object, kind: str) -> Unknown | None:
    """The exact sine or cosine of a symbolic angle, or `None` if it is not one."""
    formula = _formula(value, partials=True)
    if formula is None:
        return None
    formula._without_partial(f"take {kind} of")
    if formula.dimension != _PLAIN:
        raise ChemError(f"cannot take {kind} of {value}: an angle has no unit")
    note(trig=True)
    if not formula.top:
        # The angle is zero wherever it exists. Retain what it divides by even when it folds.
        result = formula * 0 + int(kind == "cos")
        result._construction = ("wave", kind, formula, (), True)
        return result
    terms = _angle_of(formula)
    # The terms of a wave multiply with each angle in the sum, and a multiple is a sum of its own.
    parts = sum(
        1 if key == ("const",) else abs(share).numerator
        for key, share in terms
        if _exact_wave("sin", key, share) is None
    )
    apart = parts <= _MAX_WAVE_TERMS
    result = copy(_wave_terms(kind, terms, apart))
    result._construction = ("wave", kind, formula, terms, apart)
    return result


_POSITIVE_ARGUMENT = frozenset(("gamma", "gamma_prime"))


def _wave_change(
    name: _Name, rates: Mapping[int, Unknown], *, formal: bool = False, field_partial: bool = False
) -> Unknown | None:
    """How fast a sine or cosine changes, by the chain rule at its angle."""
    if name.wave_angle is None:
        return None
    rate = name.wave_angle.change(rates, formal=formal, _field_partial=field_partial)
    if not rate.top and not rate.below:
        return None
    assert name.partner is not None
    other = Unknown({((name.partner, 1),): Fraction(1)}, {}, _PLAIN)
    return other * rate if name.trig == "sin" else -(other * rate)


def angle(name: str) -> Unknown:
    """An unknown angle in radians, for the exact waves `sin` and `cos`."""
    return unknown(name)


def integer(name: str) -> Unknown:
    """A number that is a whole number, for a whole turn such as `whole_turn(k)`."""
    _plain_name_or_refuse(name, 'give a whole number a name to print, as in integer("k")')
    made = _named(name, _PLAIN)
    made.whole = True
    return Unknown({((made.number, 1),): Fraction(1)}, {}, _PLAIN)


def analytic(argument: Unknown, kind: str) -> Unknown:
    """An integral-defined scalar function, as an exact name."""
    if any(argument.dimension):
        label = "erf" if kind == "erf_integral" else kind
        raise ChemError(f"cannot take {label} of {argument}: divide by a unit first")
    positive = kind in _POSITIVE_ARGUMENT
    if positive and not _is_shown(argument > 0):
        raise ChemError(f"cannot take {kind} of {argument}: its argument must be shown positive")
    of = _in_parts(argument)
    if kind in ("atan", "erf_integral") and not of:
        return Unknown({}, {}, _PLAIN, needs=argument.needs)
    if kind == "gamma" and of in (constant(1), constant(2)):
        return Unknown(constant(1), {}, _PLAIN, needs=argument.needs)
    return _analytic_atom(argument, kind, of)


def _analytic_atom(argument: Unknown, kind: str, of: Polynomial) -> Unknown:
    """Keep the function's argument and domain, including on derived certificate atoms."""
    key = (kind, _key(of))
    with _new_waves:
        name = _analytics.get(key)
        if name is None:
            name = _named(f"{kind}({_text(of)})", _PLAIN, arg=argument)
            name.analytic, name.analytic_of = kind, of
            _analytics[key] = name
    needs = argument.needs | ({name.number} if kind in _POSITIVE_ARGUMENT else _NO_PARTS)
    return Unknown(_one(name), {}, _PLAIN, needs=needs)


def _analytic_slope(name: _Name) -> Unknown:
    """Differentiate the defining integral with respect to its argument."""
    argument = name.arg
    assert argument is not None
    if name.analytic == "atan":
        return 1 / (1 + argument**2)
    if name.analytic == "erf_integral":
        return (-(argument**2)).exponential()
    if name.analytic == "gamma":
        assert name.analytic_of is not None
        return _analytic_atom(argument, "gamma_prime", name.analytic_of)
    raise ChemError("higher derivatives of gamma are not supported")


def whole_turn(k: object) -> Unknown:
    """The exact angle `2 * pi * k`, where k is a whole number or an `integer`.

    The waves of this angle are exact: `sin(whole_turn(k))` is 0 and `cos(whole_turn(k))` is 1.
    """
    if isinstance(k, bool):
        raise ChemError(f"a whole turn needs a whole number, not {k!r}")
    made = _named("2 pi", _PLAIN)
    made.whole_turn = True
    if isinstance(k, int):
        made.whole_turn_of = constant(k)
        made.text = f"2 pi * {k}"
    elif isinstance(k, Unknown):
        name = _alone(k)
        if name is None or not name.whole:
            raise ChemError(f"a whole turn needs a whole number, not {k}")
        made = _whole_turn_name(name)
    else:
        raise ChemError(f"a whole turn needs a whole number, not {k!r}")
    return Unknown({((made.number, 1),): Fraction(1)}, {}, _PLAIN)


def _pi_angle() -> Unknown:
    """The exact angle pi, for the waves of a symbolic angle."""
    made = _named("pi", _PLAIN)
    made.pi_symbol = True
    return Unknown({((made.number, 1),): Fraction(1)}, {}, _PLAIN)


pi_angle: Unknown = _pi_angle()
"""The exact angle pi, which may be used with `sin` and `cos` and is not the inexact `pi`."""


def exact_log(number: object) -> Unknown:
    """The exact natural log of an exact number above zero, as a name that a proof can use.

    `log(2)` is a number with digits and a bound on its error, so nothing is shown for every case
    with it. This is the log itself: e to it is the number, and it is in the order
    of the numbers. So `exact_log(2) / k` is the time in which half is left of what decays at the
    rate `k`, and `log(x) / exact_log(10)` is the log of `x` to the base ten. `exact_log(1)` is 0.

    It is the name that `log` makes of a formula that comes to this number, so the second checker
    asks of it what it asks of any log: that the number is shown to be above zero. It can also
    replay rational lower and upper bounds computed from the logarithm series.
    """
    if isinstance(number, Unknown):
        raise ChemError(f"exact_log is for a number, not for {number}: for an unknown, use `log`")
    value = None if isinstance(number, OwnArithmetic) else as_quantity(number)
    if value is None:
        raise ChemError(
            f"exact_log needs an exact number, such as 2 or Fraction(1, 2), not {number!r}"
        )
    if value.ball is not None:
        raise ChemError(
            f"exact_log needs an exact number, and {value} is not exact: "
            "use `log` for a number with a bound on its error"
        )
    if any(value.dimension):
        raise ChemError(f"cannot take log of {value}: its unit is not 1, so divide by a unit")
    if value.value <= 0:
        raise ChemError(f"cannot take log of {value}: it must be above zero")
    return Unknown(constant(value.value), {}, _PLAIN, True, None, True).logarithm()


def _listed(values: object, word: str, what: str) -> list[object]:
    """All of them at once, as what gives them one at a time can be gone through only once."""
    if not isinstance(values, Iterable):
        raise ChemError(f"`{word}` takes a list of {what}, and not {values!r}")
    return list(values)


def _as_claims(claims: Iterable[object], word: str, *, partials: bool = False) -> list[Claim]:
    claims = _listed(claims, word, "claims")
    for claim in claims:
        if claim is False or not isinstance(claim, Claim | bool):
            raise ChemError(f"{word} takes comparisons of unknowns, such as x > 0, not {claim!r}")
        if not partials and isinstance(claim, Claim) and claim.of._has_partial:
            raise ChemError("use show(...) for comparisons of partial derivatives")
    return [claim for claim in claims if isinstance(claim, Claim)]


class given:
    """Assume something inside the `with` block, such as `with given(x > y):`.

    From what can never be true, anything follows. So at least one case has to meet all that is
    given. It is looked for, and `example=[x == 2, y == 1]` names one if none is found.
    For a field, a premise restricts its jet at the application point. An example can
    assign a field value or a derivative that isolates one jet entry.

    Write it in the theorem or `assert` itself, which then says that it rests on this.
    """

    def __init__(self, *claims: object, example: Sequence[object] = ()) -> None:
        """Say what to assume. Nothing is assumed until the block begins."""
        self._claims = _as_claims(claims, "given", partials=True)
        self._example = _as_claims(example, "example", partials=True)

    def __enter__(self) -> None:
        caller = sys._getframe(1).f_code
        if caller.co_flags & _STOPS:
            # It can stop inside the block, and what is given would then hold for whoever goes on.
            raise ChemError("`given` cannot be used in a generator or a coroutine")
        for claim in self._claims:
            if not _is_defined(claim.of):
                raise ChemError(
                    f"'{claim}' cannot be given, as it may divide by zero; give what rules that "
                    "out in a `with given(...):` block around this one"
                )
            if claim.kind == "==":
                terms = list(claim.of.top.items())
                variables = [(monomial, coefficient) for monomial, coefficient in terms if monomial]
                constants = [coefficient for monomial, coefficient in terms if not monomial]
                if (
                    len(variables) == 1
                    and len(constants) <= 1
                    and len(variables[0][0]) == 1
                    and variables[0][0][0][1] == 1
                ):
                    mark_fixed_unknown(_names[variables[0][0][0][0]].text)
        assume([f"given: '{claim}'" for claim in self._claims], caller)
        for claim in self._claims:
            _note_measurements(_all_names_in(claim.of.top, *(key.base for key in claim.of.below)))
        before = len(_now.given)
        _now.given.extend(self._claims)
        try:
            found = _case_for(self._example, fields=True)
        except BaseException:
            del _now.given[before:]  # The block never opens, so nothing in it is given.
            raise
        if found is None:
            everything = " and ".join(f"'{claim}'" for claim in _now.given)
            del _now.given[before:]
            raise ChemError(
                f"no case was found in which {everything}. If there is "
                "one, name it with example=[x == 2, ...], with a number for each unknown"
            )
        self._previous_case, _now.given_case = _now.given_case, found

    def __exit__(self, *failure: object) -> None:
        _now.given_case = self._previous_case
        first = len(_now.given) - len(self._claims)
        last = _now.given[max(first, 0) :]
        if first < 0 or any(a is not b for a, b in zip(last, self._claims, strict=True)):
            _now.given.clear()
            if failure[0] is not None:
                return  # What went wrong inside says more.
            raise ChemError(
                "of several `with given(...):` blocks, the one opened last has to close first"
            )
        del _now.given[first:]
        if failure[0] is None:
            _end_what_has_no_value()


def _end_what_has_no_value() -> None:
    """Take back each side of the path that has a value only by what a block gave, as it closes.

    A side that was taken in an `if` stays true for the rest of the run, and so after the block in
    which it was taken. But `x / m > 1` that was written where `m > 0` was given says `x > m`, and
    that is wrong where `m` is below zero. So it ends with the block, as what the block gave does.
    """
    at = 0
    while at < len(_now.path) and at < len(_now.given) and _now.given[at] is _now.path[at]:
        claim = _now.given.pop(at)
        if _is_defined(claim.of):
            _now.given.insert(at, claim)
            at += 1
        else:
            del _now.path[at]
            at = 0  # One that is still there may have its value from this one.


_STOPS = CO_GENERATOR | CO_COROUTINE | CO_ASYNC_GENERATOR


@contextmanager
def nothing_given() -> Iterator[list[_Choice]]:
    """Check a claim that has to say itself what it assumes, and what it chooses.

    The choices that the claim puts in the list that this gives are kept for the program.
    """
    if _now.given:
        _now.given.clear()
        raise ChemError("a claim starts with nothing given, so write `given` inside it")
    try:
        with choices_of_a_claim() as kept:
            yield kept
        if _now.given:
            raise ChemError("this claim left a `with given(...):` block open")
    finally:
        _now.given.clear()


@contextmanager
def set_aside() -> Iterator[list[_Choice]]:
    """Run another program, for which nothing that is assumed or chosen here is given.

    It gives the choices that the program makes. Once it has run, those of its claims are gone,
    and what is left are those that made the formulas that it defines.
    """
    given_here, moving, cases, path = _now.given[:], _now.moving, _now.cases, _now.path
    chosen, watch, used, refused = _now.choices, _now.watch, _now.used, _now.refused
    given_case, _now.given_case = _now.given_case, None
    _now.given[:], _now.moving, _now.cases, _now.path = [], frozenset(), None, []
    _now.choices, _now.watch, _now.used, _now.refused = [], None, [], []
    try:
        yield _now.choices
    finally:
        _now.given[:], _now.moving, _now.cases, _now.path = given_here, moving, cases, path
        _now.choices, _now.watch, _now.used = chosen, watch, used
        _now.refused = refused
        _now.given_case = given_case


def take_choices(chosen: Sequence[_Choice]) -> None:
    """Remember the choices of another program, whose formulas this one uses."""
    if _now.choices is not None:
        _now.choices.extend(chosen)


def _has_a_case(example: list[Claim]) -> bool:
    return _case_for(example) is not None


def _case_for(example: list[Claim], *, fields: bool = False) -> _Case | None:
    """Check an exact assignment supplied as equalities, or find one if none was supplied."""
    if not example:
        return _a_case(_now.given, 5000)  # Being refused for bad luck is worse than slow.
    return _case_for_example(example, _now.given, fields=fields)


def _case_for_example(
    example: Sequence[Claim], given: Sequence[Claim], *, fields: bool = False
) -> _Case | None:
    """The exact case named by an example, if it meets what is given."""
    case: _Case = {}
    for claim in example:
        names = _names_in(claim.of.top)
        if claim.kind != "==" or len(names) != 1 or names[0].square or claim.of.below:
            raise ChemError(f"an example names one number at a time, as in x == 2, not '{claim}'")
        alone = ((names[0].number, 1),)
        if set(claim.of.top) - {alone, ONE}:
            raise ChemError(f"an example names one number at a time, as in x == 2, not '{claim}'")
        if not (
            _is_ordinary_name(names[0]) or names[0].whole or (fields and names[0].jet is not None)
        ):
            raise ChemError(
                f"an example cannot name {names[0].text}, as it is worked out from other numbers; "
                "name the numbers that it is made of"
            )
        if names[0].number in case:
            raise ChemError(f"the example gives two numbers for {names[0].text}")
        value = -claim.of.top.get(ONE, Fraction(0)) / claim.of.top[alone]
        if names[0].whole and value.denominator != 1:
            raise ChemError(
                f"the example gives {names[0].text} the value {value}, which is not a whole number"
            )
        case[names[0].number] = value
    mentioned = {
        name.number
        for name in _all_names_in(
            *(a for c in given for a in (c.of.top, *(key.base for key in c.of.below)))
        )
    }
    for name in _all_names_in(
        *(a for c in example for a in (c.of.top, *(key.base for key in c.of.below)))
    ):
        if fields and name.jet is not None and name.number not in mentioned:
            raise ChemError(f"the example names {name.text}, which no given mentions")
    for name in _all_names_in(
        *(a for c in (*given, *example) for a in (c.of.top, *(key.base for key in c.of.below)))
    ):
        if (_is_unknown(name) or (fields and name.jet is not None)) and name.number not in case:
            raise ChemError(f"the example gives no number for {name.text}")
    if not all(_in_bounds(_names[number], value) for number, value in case.items()):
        return None
    above = (None if number in _now.moving else _names[number].above for number in case)
    if not all(low is None or value > low for low, value in zip(above, case.values(), strict=True)):
        return None
    if any(_names[number].jet is not None for number in case) and not _consistent_jets(case):
        raise ChemError("the example gives different values for the same jet entry at one point")
    if not _is_met(given, case):
        return None
    if any(claim.of._has_partial for claim in example):
        # Check the derivative where the example puts it. A retained domain can involve
        # a coordinate that has disappeared from the normalized assignment.
        before = _now.given[:]
        _now.given[:] = example
        try:
            for claim in example:
                if claim.of._has_partial and not _is_defined(claim.of):
                    raise ChemError("the derivative in an example must have a value at that point")
        finally:
            _now.given[:] = before
    return case


def _instance_counterexample(
    example: Sequence[Claim], given: Sequence[Claim], goals: Sequence[Claim]
) -> tuple[bool, str | None]:
    """Whether an exact example meets these givens, and its counterexample if a goal fails."""
    case = _case_for_example(example, given)
    if case is None:
        return False, None
    for claim in goals:
        for name in _all_names_in(claim.of.top, *(key.base for key in claim.of.below)):
            if (
                name.square is None
                and name.integral is None
                and name.opened is None
                and name.exp is None
                and name.log is None
                and name.trig is None
                and name.complex_rule is None
                and name.analytic is None
                and not name.pi_symbol
                and not name.whole_turn
                and name.number not in case
            ):
                raise ChemError(f"the example gives no number for {name.text}")
    if not _is_met(goals, case):
        return True, f"the example {_spoken(case)}"
    return True, None


def show(
    claim: object,
    using: Sequence[object] = (),
    *,
    sos: Sequence[tuple[Fraction | int, Unknown]] | Literal[True] | None = None,
    rates: object = None,
    start: Sequence[object] = (),
    throughout: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show a claim for every case, with help for the search or an exact SOS decomposition.

    `using` holds formulas whose squares may help, and claims that are shown first:

        show(x**2 + x * y + y**2 >= 0, using=[2 * x + y, y])

    `sos` supplies positive rational weights and polynomial squares that add up to a claim:

        show(x**4 + y**4 + x**2 * y**2 >= 0, sos=[(1, x**2), (1, y**2), (1, x * y)])

    With the optional solver installed, `sos=True` searches for those squares.

    Earlier theorems can supply claims once their premises are proved. `for_each_n` needs its
    `given`, `each`, and `large` at the chosen values. `repeats` supplies claims at the initial
    state. `using` may also hold theorems that used `show`: if the theorem's givens follow from
    those here, its conclusions count as given too. `theorem.where([(x, 2 * y)])` puts other
    formulas in for the unknowns of a theorem.

    With `rates`, `using` gives the theorems of a motion in order. The claim is about the
    last moment reached, as in `joined(..., once=[claim])`.
    """
    if rates is not None:
        from totum.motions.joins import _joined

        if sos is not None or stating():
            raise ChemError("motion `show` takes neither `sos` nor `stated`")
        return _joined(
            sys._getframe(1).f_code, using, rates, (), [claim], start, throughout, (), example
        )
    if start or throughout or example:
        raise ChemError("give `rates` to use motion premises in `show`")
    if isinstance(claim, bool):
        if sos is not None:
            raise ChemError("`sos` needs a comparison of unknowns, such as x**2 >= 0")
        return claim
    if not isinstance(claim, Claim):
        raise ChemError(f"show takes a comparison of unknowns, such as x > 0, not {claim!r}")
    why = stating()
    if why:
        if claim.of._has_partial:
            raise ChemError("a claim about partial derivatives must be proved with show(...)")
        if using:
            raise ChemError("a stated claim uses nothing, as it is not shown; leave out `using`")
        if sos is not None:
            raise ChemError("a stated claim uses nothing, as it is not shown; leave out `sos`")
        keep_shown(Shown("numbers", given=tuple(_now.given), always=(claim,), open=why))
        return True
    before = len(_now.given)
    proof: Proof | None
    try:
        if sos is not None:
            if using:
                raise ChemError("`using` and `sos` cannot be combined in one `show`")
            proof = _sos_proof(claim, sos)
        else:
            hints = _help_from(using, sys._getframe(1).f_code)
            proof = claim.proof(hints)
            if not proof:
                # What is shown without help stays as it was found. Only a claim that is refused
                # gets more, so that no proof is lost or made slower by the facts that are added.
                from totum.prover.monotone import term_by_term  # It builds on this module.

                proof = term_by_term(claim, hints)
        if not proof:
            raise _not_shown(claim)
        if _now.proved is not None:
            _now.proved.append((claim, proof))
    finally:
        del _now.given[before:]
    keep_shown(Shown("numbers", given=tuple(_now.given), always=(claim,), proofs=(proof,)))
    asked_in = sys._getframe(1)
    if (
        _now.choices is not None
        and claim.of.top
        and not _now.moving
        and not _is_totum(asked_in)
        and may_be_caught(asked_in)
    ):
        # Where it fails, the program would go on in its `except`, so this picks the other way.
        said = f"'{claim}' was shown{_placed_in(asked_in)} inside a `try`, which may pick a formula"
        _chose(_Choice(claim, said))
    return True


def _sos_proof(
    claim: Claim, decomposition: Sequence[tuple[Fraction | int, Unknown]] | Literal[True]
) -> Proof:
    """Check a polynomial sum of squares and put it in the ordinary proof format."""
    if claim.kind != ">=" or claim.of.below:
        raise ChemError("`sos` proves only a polynomial claim of the kind >=")
    if not _is_defined(claim.of):
        raise ChemError("the `sos` claim must have a value in every case here")
    goal = _written_out(claim.of.top)
    if decomposition is True:
        from totum.prover.sos import find_squares

        if any(not _is_unknown(name) for name in _names_in(goal)):
            raise ChemError("`sos=True` needs a polynomial in plain unknowns")

        def square_has_unit(monomial: Monomial) -> bool:
            dimension = _dimension({monomial: Fraction(1)})
            return tuple(2 * power for power in dimension) == claim.of.dimension

        squares = find_squares(goal, square_has_unit)
        if not squares:
            raise ChemError("the optional solver found no exact sum of squares for the claim")
        decomposition = [
            (weight, Unknown(polynomial, {}, _dimension(polynomial)))
            for weight, polynomial in squares
        ]
    if not decomposition:
        raise ChemError("`sos` needs at least one weighted square")
    parts: list[_Part] = []
    for part in decomposition:
        if not isinstance(part, tuple) or len(part) != 2:
            raise ChemError("each `sos` part is a (positive exact weight, polynomial) pair")
        weight, formula = part
        if isinstance(weight, bool) or not isinstance(weight, int | Fraction) or weight <= 0:
            raise ChemError("each `sos` weight has to be a positive exact number")
        if not isinstance(formula, Unknown) or formula.below:
            raise ChemError("each `sos` square has to be a polynomial in unknowns")
        if not _is_defined(formula):
            raise ChemError("each `sos` square must have a value in every case here")
        polynomial = _written_out(formula.top)
        if any(not _is_unknown(name) for name in _names_in(polynomial)):
            raise ChemError("each `sos` square has to use plain unknowns, not roots or waves")
        if tuple(2 * dimension for dimension in formula.dimension) != claim.of.dimension:
            raise ChemError("an `sos` square has a different unit from the claim")
        parts.append((Fraction(weight), (), (polynomial,)))
    if not _adds_up(goal, False, parts, []):
        raise ChemError("the supplied `sos` squares do not add up to the claim")
    return Proof(claim, tuple(_now.given), by=(Sum(goal, False, parts),))


def _witness_names_for(claims: Sequence[Claim]) -> set[int]:
    return {name.number for claim in claims for name in _names_in(claim.of.top)}


def _witness_polynomial(formula: Unknown) -> bool:
    return (
        not formula.below
        and not formula.needs
        and all(_is_unknown(name) for name in _names_in(formula.top))
    )


def _witness_terms(pairs: Sequence[object], claims: Sequence[Claim]) -> dict[int, Unknown]:
    if not all(_witness_polynomial(claim.of) for claim in claims):
        raise ChemError("a witness needs polynomial claims in ordinary or whole unknowns")
    used = _witness_names_for(claims)
    terms = {}
    for pair in _listed(pairs, "witness", "pairs"):
        if not isinstance(pair, tuple) or len(pair) != 2 or not isinstance(pair[0], Unknown):
            raise ChemError("a witness takes pairs of an unknown and a term, as in [(y, x + 1)]")
        name, term = _alone(pair[0]), _formula(pair[1])
        if name is None or name.number not in used:
            raise ChemError("a witness can only bind an unknown in the givens or claim")
        if name.number in terms:
            raise ChemError(f"the witness binds {name.text} twice")
        if term is None or not _witness_polynomial(term):
            raise ChemError("a witness term must be an exact polynomial")
        if term.dimension != name.dimension and not _is_plain_zero(term):
            raise ChemError(f"the witness term for {name.text} has another unit")
        if name.whole and (_names_in(term.top) or term.top.get(ONE, Fraction(0)).denominator != 1):
            raise ChemError("a whole unknown needs a whole constant as its witness")
        terms[name.number] = term
    if not terms:
        raise ChemError("a witness must bind at least one unknown")
    if any(_mentions(term, terms) for term in terms.values()):
        raise ChemError("a witness term cannot depend on a bound unknown")
    return terms


def _witness_bounds(name: _Name, term: Unknown) -> Iterator[Claim]:
    """What a term needs to show before it can stand for this unknown."""
    if name.above is not None:
        yield Claim(term - Unknown(constant(name.above), {}, term.dimension), ">")
    if name.below is not None:
        yield Claim(Unknown(constant(name.below), {}, term.dimension) - term, ">")
    if name.between is not None:
        low, high = name.between
        yield Claim(term - Unknown(constant(low), {}, term.dimension), ">=")
        yield Claim(Unknown(constant(high), {}, term.dimension) - term, ">=")


def _show_witness(claim: Claim, pairs: Sequence[object]) -> bool:
    givens = tuple(_now.given)
    terms = _witness_terms(pairs, (*givens, claim))
    assumptions = [one for one in givens if not _mentions(one.of, terms)]
    obligations = [_put_into(one, terms) for one in givens if _mentions(one.of, terms)]
    for number, term in terms.items():
        obligations.extend(_witness_bounds(_names[number], term))
    obligations.append(_put_into(claim, terms))
    _now.given[:] = assumptions
    try:
        proofs = tuple(_need(one, "the witness must meet it") for one in obligations)
    finally:
        _now.given[:] = givens
    keep_shown(Shown("there_is_by", givens, (claim,), proofs=proofs, witness_terms=terms))
    return True


def there_is(claim: object, *, witness: Sequence[object] | None = None) -> bool:
    """Show that a comparison holds by giving exact values or terms for unknowns.

    With no witness, search for a rational point meeting the givens and the claim. With
    `witness=[(y, x + 1)]`, show that the claim and givens involving y hold after replacing y
    by x + 1, for every x that meets its declared bounds and the remaining givens.
    """
    if not isinstance(claim, Claim):
        raise ChemError(f"there_is takes a comparison of unknowns, such as x > 0, not {claim!r}")
    if stating():
        raise ChemError("`there_is` is proved by its witness, so it cannot be inside `stated`")
    if witness is not None:
        return _show_witness(claim, witness)
    case = _point_witness((*_now.given, claim), None)
    keep_shown(Shown("there_is", tuple(_now.given), (claim,), witness_case=case))
    return True


def _point_witness(claims: Sequence[Claim], pairs: Sequence[object] | None) -> _Case:
    """Find or check an exact point where all of the comparisons hold."""
    needed = {
        name.number
        for one in claims
        for name in _all_names_in(one.of.top, *(key.base for key in one.of.below))
        if _is_unknown(name)
    }
    if pairs is None:
        case = _a_case(claims, 5000)
        if case is None or not needed <= case.keys():
            raise ChemError(f"no exact witness was found for '{claims[-1]}'")
        return {number: case[number] for number in needed}
    terms = _witness_terms(pairs, claims)
    if needed != terms.keys() or _names_in(*(one.top for one in terms.values())):
        raise ChemError("an exact point witness must give a constant for every unknown")
    case = {number: term.top.get(ONE, Fraction(0)) for number, term in terms.items()}
    if not all(_in_bounds(_names[number], value) for number, value in case.items()):
        raise ChemError("the witness is outside a declared bound")
    if not _is_met(claims, case):
        raise ChemError("the witness does not meet every given and the required comparison")
    return case


def refutes(theorem: Usable, *, witness: Sequence[object] | None = None) -> bool:
    """Refute one shown or stated numerical claim at an exact point.

    Supply exact constants as `witness=[(x, 1 / 2)]`, or let the prover search for a point.
    The point must meet the theorem's givens and make its claim false.
    """
    if not isinstance(theorem, Usable):
        raise ChemError(f"refutes takes a theorem, not {theorem!r}")
    if stating():
        raise ChemError("`refutes` is proved by its witness, so it cannot be inside `stated`")
    shown = [one for one in theorem.shown if isinstance(one, Shown) and one.always]
    if len(shown) != 1 or len(shown[0].always) != 1 or shown[0].rule not in ABOUT_NUMBERS:
        raise ChemError("refutes takes a theorem with one claim about every number")
    original = shown[0]
    goal = original.always[0]
    case = _point_witness((*original.given, goal.opposite()), witness)
    keep_shown(Shown("refutes", original.given, (goal,), witness_case=case, refuted=original))
    return True


def _help_from(using: Sequence[object], caller: CodeType) -> list[Polynomial]:
    """Formulas whose squares may help. Claims are shown, and then given until the caller ends."""
    helpers = []
    for hint in _listed(using, "using", "claims, formulas, and theorems"):
        if isinstance(hint, Usable | Placed):
            _now.given.extend(_used(hint, caller))
            continue
        if isinstance(hint, Unknown):
            if not _is_defined(hint):
                raise ChemError(f"{hint} may divide by zero, so it cannot help")
            helpers.append(hint.top)
            continue
        for step in _as_claims([hint], "using"):
            proof = step.proof()
            if not proof:
                raise _not_shown(step)
            _now.given.append(step.once_shown(proof))
    return helpers


def _alone(one: Unknown) -> _Name | None:
    """The name, if this is a single unknown and nothing else."""
    names = _names_in(one.top)
    if len(names) != 1 or names[0].square or names[0].least is not None or one.below:
        return None
    return names[0] if dict(one.top) == {((names[0].number, 1),): Fraction(1)} else None


def _is_plain_zero(value: Unknown) -> bool:
    """Whether it is a 0 without a unit, which fits any unit. A 0 with a unit fits only that one."""
    return (
        not value._has_partial and not value.top and not value.below and value.dimension == _PLAIN
    )


def _unknowns_in(formulas: Iterable[Unknown]) -> list[_Name]:
    """Every unknown in some formulas, also inside a root or below a line, or in a root or a log
    that one was made of."""
    parts = (part for one in formulas for part in _parts_of(one))
    return [one for one in _all_names_in(*parts) if _is_unknown(one) and not one.whole]


def _is_plain(formula: Unknown) -> bool:
    """Whether it is a polynomial in unknowns, with no other kind of atom in it, nor one that it was
    made of and that may have no value."""
    if formula.below or _forgotten(formula):
        return False
    return all(_is_unknown(name) and not name.whole for name in _all_names_in(formula.top))


def _partial_sources(
    formula: Unknown, *, include_first_order: bool = False
) -> list[tuple[Unknown, _Name]]:
    """The sources and axes of partial derivatives composed into this formula."""
    found: list[tuple[Unknown, _Name]] = []
    waiting = [formula]
    seen: set[int] = set()
    while waiting:
        one = waiting.pop()
        if not one._has_partial or id(one) in seen:
            continue
        seen.add(id(one))
        operation, *operands = one._construction or one.shape or ()
        if operation == "partial":
            source, axis = operands
            assert isinstance(source, Unknown) and isinstance(axis, _Name)
            found.append((source, axis))
            waiting.append(source)
        elif operation == "first_order":
            if include_first_order:
                source, axis, _, _ = operands
                assert isinstance(source, Unknown) and isinstance(axis, _Name)
                found.append((source, axis))
                waiting.append(source)
        else:
            waiting.extend(part for part in operands if isinstance(part, Unknown))
    return found


def _partial_domain(formula: Unknown) -> list[Unknown]:
    """The constructed operands whose domains survive algebraic normalization."""
    waiting: list[object] = [formula]
    seen: set[int] = set()
    found: list[Unknown] = []
    while waiting:
        part = waiting.pop()
        if isinstance(part, Unknown) and id(part) not in seen:
            seen.add(id(part))
            found.append(part)
            shape = part._construction or part.shape
            match shape:
                case ("first_order", _, _, tuple() as domain, tuple() as positive):
                    waiting.extend(domain)
                    waiting.extend(positive)
                case _:
                    waiting.extend(shape or ())
        elif isinstance(part, tuple):
            waiting.extend(part)
    return found


def _partial_roots_are_positive(source: Unknown) -> bool:
    """A root used for differentiation must have a strictly positive argument."""
    polynomials = [poly for part in _partial_domain(source) for poly in _parts_of(part)]
    return all(
        name.square is None or _shown(name.square, True) is not None
        for name in _all_names_in(*polynomials)
    )


def partial(formula: object, by: object) -> Unknown:
    """Differentiate a smooth formula in one real unknown, with every other unknown held fixed."""
    source = _formula(formula, partials=True)
    if source is None:
        raise ChemError("partial takes an exact formula to differentiate")
    axis = _partial_axis(by, "partial", "differentiates by")
    _require_smooth(source, "partial")
    if (
        not _are_defined(_partial_domain(source))
        or not _partial_roots_are_positive(source)
        or (source._has_partial and not _first_order_domains_hold(source))
    ):
        raise ChemError(
            "partial needs a defined formula with strictly positive square root arguments; "
            "give the domain before differentiating"
        )
    result = _differentiate(source, axis)
    result._construction = ("partial", source, axis)
    result._has_partial = True
    return result


def _partial_axis(by: object, word: str, action: str) -> _Name:
    axis = (
        _alone(by)
        if isinstance(by, Unknown) and by.shape is None and by._construction is None
        else None
    )
    if axis is None or not _is_ordinary_name(axis):
        raise ChemError(f"{word} {action} one independent real unknown")
    return axis


def _require_smooth(source: Unknown, word: str) -> None:
    parts = [poly for part in _partial_domain(source) for poly in _parts_of(part)]
    for name in _all_names_in(*parts):
        if not (
            _is_ordinary_name(name)
            or name.jet is not None
            or name.square is not None
            or name.inverse is not None
            or name.exp is not None
            or name.log is not None
            or name.trig is not None
            or name.pi_symbol
        ):
            raise ChemError(f"{word} needs a smooth formula in real unknowns")


def _differentiate(source: Unknown, axis: _Name, *, formal: bool = False) -> Unknown:
    rate = Unknown(constant(1), {}, _PLAIN)
    rates = {axis.number: rate}
    derivative = source.change(rates, formal=formal, _field_partial=True)
    # A jet can disappear from the polynomial before the chain rule is used.
    # Retain its required order and the domain of the derivative in that case too.
    visible = {name.number for name in _names_in(source.top, *(key.base for key in source.below))}
    needs = derivative.needs
    for number in sorted(source.needs - visible):
        jet = _names[number].jet
        if jet is not None:
            needs |= jet.change(rates, formal=formal).needs
    dimension = tuple(a - b for a, b in zip(source.dimension, axis.dimension, strict=True))
    assert not derivative.top or derivative.dimension == dimension
    return Unknown(
        derivative.top,
        derivative.below,
        dimension,
        derivative.never_negative,
        derivative.pieces,
        derivative.everywhere,
        needs,
    )


def _zero_givens(given: Sequence[Claim], axis: _Name) -> list[Claim]:
    return [
        claim
        for claim in given
        if not any(_mentions(part, {axis.number}) for part in _partial_domain(claim.of))
    ]


def _zero_point(axis: _Name) -> dict[int, Unknown]:
    return {axis.number: Unknown({}, {}, axis.dimension, True, None, True)}


def _on_zero(formula: Unknown, axis: _Name) -> Unknown:
    bare = Unknown(
        formula.top, formula.below, formula.dimension, pieces=formula.pieces, needs=formula.needs
    )
    return _replaced(bare, _zero_point(axis), True, specialize_jets=True)


def _root_checks(source: Unknown) -> list[Unknown]:
    """Strict root arguments and denominator signs retained by normalized roots."""
    arguments = []
    signs: dict[frozenset[tuple[Monomial, Fraction]], Polynomial] = {}
    for part in _partial_domain(source):
        match part._construction or part.shape:
            case ("sqrt", Unknown() as radicand):
                arguments.append(radicand)
                signs.update((key.terms, key.base) for key in radicand.below if key.signed)
    return arguments + [Unknown(base, {}, _PLAIN) for base in signs.values()]


def _zero_domain_holds(domain: Sequence[Unknown], positive: Sequence[Unknown]) -> bool:
    return (
        _are_defined(domain)
        and all(_partial_roots_are_positive(part) for part in domain)
        and all(_is_shown(part > 0) for part in positive)
    )


def _first_order_domains_hold(formula: Unknown) -> bool:
    """Recheck specialized obligations if a coefficient is used under different givens."""
    for part in _partial_domain(formula):
        match part._construction:
            case (
                "first_order",
                Unknown() as source,
                _Name() as axis,
                tuple() as domain,
                tuple() as positive,
            ):
                if source._has_partial and not _is_defined(source):
                    return False
                before = _now.given[:]
                _now.given[:] = _zero_givens(before, axis)
                try:
                    if not _zero_domain_holds([part, *domain], positive):
                        return False
                finally:
                    _now.given[:] = before
    return True


_ZERO_DOMAIN = "first_order needs an open domain at zero; give a formula defined and smooth at zero"


@dataclass(frozen=True, eq=False)
class FirstOrder:
    """The value and first coefficient of a factored expression at zero.

    Pairs add, subtract, negate and multiply, with another pair or a number. They cannot be
    divided or raised to a power, and a pair is not a number to compare: compare `.value` or
    `.coefficient`.
    """

    _at: Unknown
    coefficient: Unknown
    _axis: Unknown

    @property
    def value(self) -> Unknown:
        """Give the checked value at zero."""
        at = self._at
        result = Unknown(at.top, at.below, at.dimension, pieces=at.pieces, needs=at.needs)
        result._has_partial = True
        result._construction = ("first_order_value", self.coefficient)
        return result

    def _operand(self, other: object) -> FirstOrder:
        if isinstance(other, FirstOrder):
            if self._axis is not other._axis:
                raise ChemError("combine first_order factors in the same axis")
            return other
        result = first_order(other, self._axis, factored=True)
        return result

    def __add__(self, other: object) -> FirstOrder:
        if type(other) in (int, Fraction) and other == 0:
            return self
        right = self._operand(other)
        at = self._at + right._at
        coefficient = self.coefficient + right.coefficient
        coefficient._construction = ("first_order_sum", self.coefficient, right.coefficient)
        return FirstOrder(at, coefficient, self._axis)

    __radd__ = __add__

    def __mul__(self, other: object) -> FirstOrder:
        right = self._operand(other)
        at = self._at * right._at
        coefficient = self._at * right.coefficient + self.coefficient * right._at
        coefficient._construction = ("first_order_product", self.coefficient, right.coefficient)
        return FirstOrder(at, coefficient, self._axis)

    __rmul__ = __mul__

    def __neg__(self) -> FirstOrder:
        return self * -1

    def __sub__(self, other: object) -> FirstOrder:
        return self + -self._operand(other)

    def __rsub__(self, other: object) -> FirstOrder:
        raise ChemError(
            "subtract a first_order pair only from another pair: "
            "lift the number first with first_order(number, axis, factored=True)"
        )

    def __truediv__(self, other: object) -> FirstOrder:
        raise ChemError(
            "divide a first_order pair is not supported: "
            "lift the quotient as one formula with first_order(..., factored=True)"
        )

    __rtruediv__ = __truediv__

    def __pow__(self, other: object) -> FirstOrder:
        raise ChemError(
            "raise a first_order pair to a power is not supported: multiply it by itself, "
            "or lift the power as one formula with first_order(..., factored=True)"
        )

    __rpow__ = __pow__

    def __eq__(self, other: object) -> bool:
        raise ChemError(
            "compare the .value or the .coefficient of a first_order pair, not the pair"
        )

    __ne__ = __eq__


@overload
def first_order(formula: object, by: object, *, factored: Literal[False] = False) -> Unknown: ...


@overload
def first_order(formula: object, by: object, *, factored: Literal[True]) -> FirstOrder: ...


@overload
def first_order(formula: object, by: object, *, factored: bool) -> Unknown | FirstOrder: ...


def first_order(formula: object, by: object, *, factored: bool = False) -> Unknown | FirstOrder:
    """Give the coefficient at zero, or retain both terms for arithmetic with factored formulas."""
    source = _formula(formula, partials=True)
    if source is None:
        raise ChemError("first_order takes an exact formula to differentiate")
    if source._has_partial and any(
        part._construction and part._construction[0] == "first_order"
        for part in _partial_domain(source)
    ):
        raise ChemError("first_order takes a formula before other first_order steps")
    if source._has_partial and not _is_defined(source):
        raise ChemError("first_order needs the domain of its partial derivatives")
    axis = _partial_axis(by, "first_order", "takes")
    if (
        (axis.above is not None and axis.above >= 0)
        or (axis.below is not None and axis.below <= 0)
        or (axis.between is not None and not axis.between[0] < 0 < axis.between[1])
    ):
        raise ChemError(_ZERO_DOMAIN + " and declare bounds that put zero in their interior")
    _require_smooth(source, "first_order")
    before = _now.given[:]
    _now.given[:] = _zero_givens(before, axis)
    try:
        domain = []
        point = _zero_point(axis)
        positive = [_on_zero(part, axis) for part in _root_checks(source)]
        for part in _partial_domain(source):
            specialized = _on_zero(part, axis)
            domain.append(specialized)
            for name in _all_names_in(*_parts_of(part)):
                if name.square is not None:
                    positive.append(_put_in(name.square, point, True, specialize_jets=True))
        result = _on_zero(_differentiate(source, axis, formal=True), axis)
        if not _zero_domain_holds([result, *domain], positive):
            raise ChemError(_ZERO_DOMAIN)
    except ChemError as error:
        raise ChemError(_ZERO_DOMAIN) from error
    finally:
        _now.given[:] = before
    result._construction = ("first_order", source, axis, tuple(domain), tuple(positive))
    result._has_partial = True
    if factored:
        assert isinstance(by, Unknown)
        # The domain walk visits the source before its operands.
        return FirstOrder(domain[0], result, by)
    return result


class Field:
    """A scalar field with ordered coordinate slots and a declared smoothness order."""

    def __init__(self, name: str, dimension: Dimension, coordinates: tuple[_Name, ...], order: int):
        """Keep the declaration and its shared jet entries."""
        self._name = name
        self._dimension = dimension
        self._coordinates = coordinates
        self._order = order
        self._entries: dict[tuple[object, ...], _Name] = {}
        self._lock = threading.Lock()

    def __call__(self, *arguments: object) -> Unknown:
        """Apply the field to exact coordinate formulas in their declared order."""
        if len(arguments) != len(self._coordinates):
            raise ChemError(f"{self._name} takes {len(self._coordinates)} field arguments")
        values = []
        for argument, coordinate in zip(arguments, self._coordinates, strict=True):
            value = _formula(argument)
            if value is None or value.dimension != coordinate.dimension:
                raise ChemError(
                    f"give field coordinate {coordinate.text} an exact argument with matching units"
                )
            values.append(value)
        return self._entry(tuple(values), (0,) * len(values))

    def _entry(self, arguments: tuple[Unknown, ...], index: tuple[int, ...]) -> Unknown:
        """Intern an entry by its argument formulas and canonical mixed-partial index."""
        if sum(index) > self._order:
            raise ChemError(
                f"field {self._name} has declared order {self._order}; need order {sum(index)}"
            )
        normalized = []
        obligations: set[int] = set()
        for arg in arguments:
            top = arg.top
            below: dict[_Below, int] = {}
            obligations.update(arg.needs)
            for denominator, power in arg.below.items():
                base = denominator.base
                if not top:
                    obligations.add(_one_over(base, None))
                    continue
                # Use one representation regardless of what is known of the divisor's sign.
                # An odd power can be made even by multiplying the top and bottom by the base.
                if power % 2:
                    top = _multiply(top, base)
                    power += 1
                unsigned = _Below(denominator.terms, False)
                below[unsigned] = below.get(unsigned, 0) + power
            normalized.append(Unknown(top, below, arg.dimension))
        argument_key = tuple((_key(arg.top), frozenset(arg.below.items())) for arg in normalized)
        key = (index, argument_key)
        with self._lock:
            name = self._entries.get(key)
            if name is None:
                dimension = tuple(
                    power
                    - sum(
                        n * coord.dimension[i]
                        for n, coord in zip(index, self._coordinates, strict=True)
                    )
                    for i, power in enumerate(self._dimension)
                )
                label = f"{self._name}({', '.join(map(str, arguments))})"
                if any(index):
                    label += f" jet {index}"
                name = _named(label, dimension)
                # Extra domain obligations belong to each application, not the shared atom.
                name.jet = _Jet(self, tuple(normalized), index, argument_key)
                self._entries[key] = name
        needs = frozenset(obligations | {name.number})
        return Unknown({((name.number, 1),): Fraction(1)}, {}, name.dimension, needs=needs)


_JetArguments = tuple[tuple[_Key, frozenset[tuple[_Below, int]]], ...]


@dataclass(frozen=True)
class _Jet:
    """One derivative of a field at a symbolic application point."""

    field: Field
    arguments: tuple[Unknown, ...]
    index: tuple[int, ...]
    argument_key: _JetArguments

    def change(self, rates: Mapping[int, Unknown], *, formal: bool = False) -> Unknown:
        """Multiply each argument's rate by the next jet in its slot."""
        total = Unknown({}, {}, _PLAIN)
        for slot, argument in enumerate(self.arguments):
            slope = argument.change(rates, formal=formal, _field_partial=True)
            if slope.top:
                higher = tuple(n + (i == slot) for i, n in enumerate(self.index))
                total += self.field._entry(self.arguments, higher) * slope
            else:
                total += Unknown({}, {}, _PLAIN, needs=slope.needs)
        return total


def field(name: str, unit: str = "1", *, of: Sequence[Unknown], order: int) -> Field:
    """Declare a real scalar field with continuous partial derivatives through `order`."""
    _plain_name_or_refuse(name, "give the field a name")
    if name in _FUNCTION_WORDS:
        raise ChemError(
            f"rename the field {name!r}: a proof prints F(x) as the name and its arguments, so "
            "the name of a function or an operation would make a field read as that word"
        )
    if type(order) is not int or order < 0:
        raise ChemError("give the field a nonnegative integer order")
    if not isinstance(unit, str):
        raise ChemError("give the field a unit as text")
    if not isinstance(of, Sequence) or not of:
        raise ChemError("give the field a nonempty sequence of coordinates")
    coordinates: list[_Name] = []
    for value in of:
        coordinate = (
            _alone(value)
            if isinstance(value, Unknown)
            and value.shape is None
            and value._construction is None
            and value._declaration is None
            and not value.needs
            else None
        )
        if (
            coordinate is None
            or not _is_ordinary_name(coordinate)
            or coordinate.measured
            or any(
                bound is not None
                for bound in (coordinate.above, coordinate.below, coordinate.between)
            )
            or coordinate in coordinates
        ):
            raise ChemError("declare field coordinates as distinct unbounded real unknowns")
        coordinates.append(coordinate)
    return Field(name, parse_unit("" if unit == "1" else unit).dimension, tuple(coordinates), order)


def _is_ordinary_name(name: _Name) -> bool:
    """Whether this is an ordinary unknown, rather than a compound or exact-angle atom."""
    return (
        name.square is None
        and name.inverse is None
        and name.integral is None
        and name.opened is None
        and name.least is None
        and name.exp is None
        and name.log is None
        and name.trig is None
        and name.complex_rule is None
        and name.analytic is None
        and not name.pi_symbol
        and not name.whole
        and not name.whole_turn
        and name.box_root is None
        and name.jet is None
    )


def _ask_for_a_start(
    claims: Sequence[Claim],
    example: list[Claim],
    changing: Container[int],
    what: str,
    takes_example: bool = True,
    checked_later: bool = True,
) -> None:
    """Refuse a motion that cannot start where all that is given, and these claims, are true.

    What is given about an unknown that moves is not used after the start, as it may be true only
    there, and nor is what it is `above`. But the theorem rests on both. So some state at the start
    has to meet them with `claims`, or the theorem is about no motion at all, as it is when what is
    given can never be true. Ask this before the unknowns that move are taken to move.

    With `checked_later`, the word asks itself for a state that meets `claims` and what is given of
    what does not move, and says so in its own words if there is none. Then this says nothing.
    """
    before, moving = _now.given[:], _now.moving
    _now.given.extend(claims)
    try:
        if _has_a_case(example):
            return
        if not checked_later:
            raise _no_start(before, changing, what, takes_example)
        # If the claims cannot be met even without what is given of what moves, the word says so
        # itself, in its own words.
        _now.given[:] = [claim for claim in before if not _mentions(claim.of, changing)]
        _now.given.extend(claims)
        _now.moving = moving | frozenset(number for number in _unknown_numbers(claims, changing))
        if not _has_a_case(example):
            return
    finally:
        _now.given[:], _now.moving = before, moving
    raise _no_start(before, changing, what, takes_example)


def _no_start(
    given: Sequence[Claim], changing: Container[int], what: str, takes_example: bool
) -> ChemError:
    """Why a motion cannot start, naming what is given about what moves."""
    about = ", ".join(f"'{claim}'" for claim in given if _mentions(claim.of, changing))
    return ChemError(
        f"no state was found at the start that meets {what}, all that is given"
        + (f" ({about})" if about else "")
        + ", and what each unknown is above. A theorem about such a start would be about no "
        "motion at all. "
        + (
            "If there is one, name it with example=[x == 2, ...]"
            if takes_example
            else "Start where what is given is true"
        )
    )


def _unknown_numbers(claims: Sequence[Claim], among: Container[int]) -> list[int]:
    """The numbers of the unknowns in these claims, or in what is given, that are among some."""
    formulas = [claim.of for claim in [*claims, *_now.given]]
    return [one.number for one in _unknowns_in(formulas) if one.number in among]


def _new_number(one: object, word: str) -> _Name:
    """The unknown that `settles` takes for a limit or a margin."""
    name = _alone(one) if isinstance(one, Unknown) else None
    if name is None:
        raise ChemError(f"`{word}` takes a single unknown of its own, and not {one!r}")
    if not _is_ordinary_name(name):
        raise ChemError(f"`{word}` takes an ordinary unknown, and {name.text} is not one")
    return name


def _use_if_defined(claims: Sequence[Claim]) -> None:
    """Take as given those that have a value in every case that is open now."""
    for claim in claims:
        if not _is_given(claim) and _is_defined(claim.of):
            _now.given.append(claim)


def _is_given(claim: Claim) -> bool:
    return any(claim is one or claim is one.same_as for one in _now.given)


def _use_if_shown(claims: Sequence[Claim], quickly: bool = True) -> None:
    """Take as given those that follow from what is given now."""
    for claim in claims:
        if _is_given(claim) or not _is_defined(claim.of):
            continue
        proof = claim.proof(quickly=quickly)
        if proof:
            _now.given.append(claim.once_shown(proof))


def _proof_with(claim: Claim, helpers: Sequence[Claim]) -> Proof | None:
    """A proof of a claim, with a long search for what helps only if it is needed."""
    _use_if_shown(helpers)
    quick = claim.proof(quickly=True)
    if quick:
        return quick
    _use_if_shown(helpers, quickly=False)
    return claim.proof()


# --- For each n, and an n that is large enough. ---


class _IterationRuntime:
    """The core number-proof operations used by `prover_iterations` without a reverse import."""

    @property
    def given(self) -> list[Claim]:
        return _now.given

    @property
    def plain_dimension(self) -> Dimension:
        return _PLAIN

    def new_number(self, value: object, word: str) -> _Name:
        return _new_number(value, word)

    def listed(self, values: object, word: str, what: str) -> list[object]:
        return _listed(values, word, what)

    def is_claim(self, value: object) -> bool:
        return isinstance(value, Claim)

    def as_claims(self, values: Sequence[object], word: str) -> list[Claim]:
        return _as_claims(values, word)

    def mentions(self, formula: Unknown, numbers: set[int]) -> bool:
        return _mentions(formula, numbers)

    def is_defined(self, formula: Unknown) -> bool:
        return _is_defined(formula)

    def all_names_in(self, *polynomials: Polynomial) -> list[_Name]:
        return _all_names_in(*polynomials)

    def written_out(self, polynomial: Polynomial) -> Polynomial:
        return _written_out(polynomial)

    def with_dimension(self, polynomial: Polynomial, like: Unknown) -> Unknown:
        return Unknown(polynomial, {}, like.dimension)

    def has_a_case(self, example: list[Claim]) -> bool:
        return _has_a_case(example)

    def help_from(self, using: Sequence[object], caller: CodeType) -> list[Polynomial]:
        return _help_from(using, caller)

    def prove_claim(self, claim: object, hints: Sequence[Polynomial]) -> Proof | None:
        if not isinstance(claim, Claim):
            raise ChemError("for_each_n takes a comparison of unknowns, such as x > 0")
        return claim.proof(hints)

    def not_shown(self, claim: Claim) -> ChemError:
        return _not_shown(claim)

    def assume_each_n(self, claims: Sequence[Claim], caller: CodeType) -> None:
        assume([f"for each n: '{one}'" for one in claims], caller)

    def keep_each_n(
        self,
        given: Sequence[Claim],
        claim: Claim,
        proof: Proof,
        each: Sequence[Claim],
        large: Sequence[Claim],
        changing: set[int],
        grows: int,
    ) -> None:
        keep_shown(
            Shown(
                "each_n",
                given=tuple(given),
                always=(claim,),
                proofs=(proof,),
                each=tuple(each),
                large=tuple(large),
                varies=frozenset(changing),
                grows=grows,
            )
        )


_ITERATION_RUNTIME = _IterationRuntime()


def for_each_n(
    count: object,
    claim: object,
    each: Sequence[object],
    large: Sequence[object],
    varying: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show a claim from what is true for each n, with one n that is large enough.

    A number that is at most `c / 2^n` for each n is at most 0. Here `count` is the number `2^n`,
    `each` is what is true for each n, and `large` says how large `count` has to be:

        if G > 0:
            for_each_n(count, G <= 0, each=[G * count <= c], large=[G * count - 2 * c >= 0])
        else:
            show(G <= 0)

    `each` is true for each n, in numbers that may be other numbers for each n. `count` is one of
    them, and `varying=[...]` names the others, such as the n-th term of a row. All else stands
    for one number, which is the same for each n, as `claim` and what is given do.

    `large` is a claim of the first degree in `count`, `count * a + b >= 0`, with `a` and `b` made
    of numbers that do not change with n, such as `G * count - 2 * c >= 0`. It has to be given that
    `a` is above 0, as in `G > 0` above. Then `count >= -b / a` is enough. There is such an n, as
    2^n passes every number (Archimedes). Where `a` may be 0 or below, there may be none, and
    so that is asked for. Taking cases at an `if` gives the other side.

    The claim is shown from all of `given`, `each`, and `large`, as `show` does: for the n that is
    large enough. It cannot be about what changes with n. A theorem that used this cannot be used
    by another, as there is no claim about one number to give it. It has to be shown again, in
    one that says what it takes for each n. A case that meets `given` and `each` is looked for, so
    that a row is possible, and `example=[...]` names one. **That is no proof that there is a
    row for each n.** If there is none, the claim is true and says nothing, as with `given`.
    """
    return _for_each_n(
        count,
        claim,
        each,
        large,
        varying,
        using,
        example,
        runtime=_ITERATION_RUNTIME,
        caller=sys._getframe(1).f_code,
    )


# --- Using what a theorem showed. ---


class Usable:
    """What has a name and evidence, so that other claims can build on what it showed."""

    name: str
    evidence: Evidence
    shown: tuple[object, ...]

    def where(self, pairs: Sequence[object]) -> Placed:
        """The same for other formulas: `theorem.where([(x, 2 * y)])` has `2 * y` for each `x`.

        Use it in `show(..., using=[...])` or in `joined`. An unknown that is not in a pair stays
        as it is.
        """
        return Placed(self, _pairs(pairs, "formulas"))


@dataclass(frozen=True)
class Placed:
    """A theorem, with formulas to put in for some of its unknowns."""

    of: Usable
    by: Mapping[int, Unknown] = dataclass_field(default_factory=dict)


def _used(what: Usable | Placed, caller: CodeType) -> list[Claim]:
    """What a theorem about numbers says of the ones here, if all that it was given is so here."""
    placed = what if isinstance(what, Placed) else Placed(what)
    use_theorem(placed.of.name, placed.of.evidence, caller, assumed=False)
    about = [one for one in placed.of.shown if isinstance(one, Shown)]
    if not about:
        raise ChemError(
            f"theorem '{placed.of.name}' keeps nothing to build on; "
            "state what it shows with `show`, `lasts`, `happens`, or `settles`"
        )
    numbers = [one for one in about if one.rule in NUMBER_PREMISES]
    if not numbers:
        raise ChemError(
            f"theorem '{placed.of.name}' is about a motion; give `rates` to `show` or use `joined`"
        )
    return _all_that_fit(placed, numbers, lambda shown: _fitted(placed, shown))


def _all_that_fit(
    placed: Placed, about: Iterable[Shown], fit: Callable[[Shown], list[Claim]]
) -> list[Claim]:
    """All that the fitting ones say. A theorem can show steps that it needed for itself alone.

    If none fits, the reason is that of the one that was given the least. A theorem that took
    cases says most with no side given, so that is the one that was meant.
    """
    found: list[Claim] = []
    why: ChemError | None = None
    least = 0
    for shown in about:
        try:
            found += fit(shown)
        except ChemError as error:
            if why is None or len(shown.given) < least:
                why, least = error, len(shown.given)
    if not found and why is not None:
        raise ChemError(f"theorem '{placed.of.name}' does not fit here: {why}")
    return found


def _check_placement(placed: Placed, shown: Shown) -> None:
    """Refuse to put a formula in for what is not a free number.

    A sine, a cosine, pi, and a whole turn are not free: what is shown of one rests on what it is.
    Neither is an angle whose wave the statement uses, as putting a number in for it would make a
    wave stand for one that it was not shown of.
    """
    angles = _wave_angles_in(shown)
    for number in placed.by:
        name = _names[number]
        if (
            name.trig is not None
            or name.complex_rule is not None
            or name.analytic is not None
            or name.pi_symbol
            or name.whole
            or name.whole_turn
        ):
            raise ChemError(f"cannot put a formula in for {name.text}: it is not a free number")
    _refuse_wave_placement(placed.by, angles, "where")


def _fitted(placed: Placed, shown: Shown, helpers: Sequence[Claim] = ()) -> list[Claim]:
    """What a statement about numbers says here. All that it was given has to be shown here."""
    _check_placement(placed, shown)
    premises, conclusions = _number_premises(shown), _number_conclusions(shown)
    names = _unknowns_in(claim.of for claim in (*premises, *conclusions))
    bounds = _check_formulas(placed, names)
    needs = tuple(_need(_put_into(claim, placed.by), "it was given", helpers) for claim in premises)
    return [
        _put_into(claim, placed.by).once_shown(Use(shown, which, placed.by, needs, bounds))
        for which, claim in enumerate(conclusions)
    ]


def _check_formulas(
    placed: Placed, names: Iterable[_Name], bounded: Container[int] | None = None
) -> dict[int, Proof]:
    """Whether each formula may stand for its unknown: it has a value, its unit, and its bound.

    The bound is what the unknown is `above`. It is asked of those in `bounded`, or of all. Gives
    the proofs of those that had to be shown.
    """
    shown: dict[int, Proof] = {}
    for name in names:
        value = placed.by.get(name.number)
        if value is not None:
            if value.dimension != name.dimension and not _is_plain_zero(value):
                raise ChemError(f"{name.text} has another unit than '{value}'")
            if not _is_defined(value):
                raise ChemError(f"'{value}', put in for {name.text}, may have no value here")
        if bounded is not None and name.number not in bounded:
            continue
        if name.above is not None and (value is not None or name.number in _now.moving):
            one = _itself(name) if value is None else value
            bound = Unknown(constant(name.above), {}, one.dimension)
            shown[name.number] = _need(
                Claim(one - bound, ">"), f"{name.text} is above a bound there"
            )
        if name.below is not None and (value is not None or name.number in _now.moving):
            one = _itself(name) if value is None else value
            bound = Unknown(constant(name.below), {}, one.dimension)
            shown[name.number] = _need(
                Claim(bound - one, ">"), f"{name.text} is below a bound there"
            )
        if name.between is not None and (value is not None or name.number in _now.moving):
            one = _itself(name) if value is None else value
            low = name.between[0]
            lo = Unknown(constant(low), {}, one.dimension)
            shown[name.number] = _need(
                Claim(one - lo, ">="), f"{name.text} is within its range there"
            )
    return shown


def _itself(name: _Name) -> Unknown:
    return Unknown({((name.number, 1),): Fraction(1)}, {}, name.dimension)


def _above(name: _Name) -> Claim:
    """That an unknown is above the bound that it was made with."""
    assert name.above is not None
    return Claim(_itself(name) - Quantity(name.above, name.dimension), ">")


NUMBER_PREMISES = (*ABOUT_NUMBERS, "each_n", "repeats")


def _number_premises(shown: Shown) -> tuple[Claim, ...]:
    """The hypotheses of a statement used as a scalar implication."""
    if shown.rule == "each_n":
        return (*shown.given, *shown.each, *shown.large)
    return shown.given


def _number_conclusions(shown: Shown) -> tuple[Claim, ...]:
    """The claims of a scalar implication or the checked initial claims of an induction."""
    return shown.initial if shown.rule == "repeats" else shown.always


def _put_into(claim: Claim, by: Mapping[int, Unknown]) -> Claim:
    """The claim with formulas put in. What was defined there need not be here, so ask again."""
    result = Claim(_replaced(claim.of, by, True), claim.kind)
    if not _is_defined(result.of):
        raise ChemError(f"'{result}' may divide by zero here, or take a root of what is below it")
    return result


def _need(claim: Claim, why: str, helpers: Sequence[Claim] = ()) -> Proof:
    """Show a claim that a theorem rests on, or say which one is missing."""
    before = len(_now.given)
    try:
        proof = _proof_with(claim, helpers)
        if not proof:
            case = _a_case([*_now.given, claim.opposite()])
            where = f"; it fails for {_spoken(case)}" if case else ""
            raise ChemError(f"cannot show '{claim}' here, and {why}{where}")
        return proof
    finally:
        del _now.given[before:]


# --- Steps. ---


def repeats(
    steps: Sequence[object],
    start: Sequence[object],
    keeps: Sequence[object],
    new: Sequence[object] = (),
    each: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that claims hold after any number of steps, such as for a sum of any length.

    `steps` says what each step makes of the unknowns, all at once, and `start` what they are
    before the first one:

        repeats(
            [(total, total + size * part), (bound, bound + size)],
            start=[(total, 0), (bound, 0)],
            keeps=[total <= bound],
            new=[size, part],
            each=[size >= 0, part <= 1],
        )

    `new` names unknowns that are other numbers at each step, such as the next term. `each` holds
    what is true of them at every step. It is assumed, and not shown. It may speak of
    what changes as well, such as of how far a step goes. Then that is assumed of every step too,
    so take care that it is not what you set out to show. An unknown in neither `steps` nor `new`
    is the same number all along.

    This shows that each claim in `keeps` holds at the start. Then it takes all of them as given,
    for numbers that nobody has chosen, and shows each for what one step makes of those numbers.

    **Why that is enough.** The claims hold before the first step, so also after it, so also after
    the second, and so on up to any step. This is proof by induction.

    What is given about an unknown that changes, or is new, is not used, as it may be true of one
    of its numbers only. Nor is what an unknown that changes is `above`. `using` holds what helps,
    as in `show`, and is asked for after `keeps` and `each` are given. At least one step has to be
    possible, and `example` names one as it does for `given`.

    **An earlier induction.** `using` may also hold a theorem that `repeats` showed about some of
    the same unknowns. Each of those has to start here where it started there, and be made by the
    same step; what was fixed there has to be fixed here. Then what it keeps is given at the
    start, before each step, and after it. That is what lets one invariant rest on another, as in
    `keeps=[travelled * (1 - r) <= top * (1 + r)]` once `h >= 0` was shown by itself. What it was
    given has to be shown here, and so, at a step, does all of its `each`, from what is known
    before the step and nothing that it keeps. For now it has to be plain: its steps and claims are
    polynomials, without roots and without dividing by unknowns.

    **Why that is enough.** The steps here pass through the states that its steps pass through.
    What it keeps holds in each of them, as long as its `each` held at every step before, and that
    is shown here at each step from what holds then.
    """
    return _repeats(sys._getframe(1).f_code, steps, start, keeps, new, each, using, example)


def _repeats(
    caller: CodeType,
    steps: Sequence[object],
    start: Sequence[object],
    keeps: Sequence[object],
    new: Sequence[object] = (),
    each: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
    *,
    indexed: Indexed | None = None,
) -> bool:
    """`repeats`, for the theorem whose code is `caller`, so that words built on it can use it."""
    after = _pairs(steps, "steps")
    first = _pairs(start, "start")
    fresh = _fresh(new, after)
    for number, value in after.items():
        text = _names[number].text
        if number not in first:
            raise ChemError(f"say where {text} starts, as in start=[({text}, 0)]")
        for result in (first[number], value):
            if not _is_plain_zero(result) and result.dimension != _names[number].dimension:
                raise ChemError(f"{text} would change its unit, from one step to the next")
    for number, value in first.items():
        if number not in after:
            raise ChemError(f"{_names[number].text} has a start and no step")
        if _mentions(value, after):
            raise ChemError(
                f"{_names[number].text} cannot start at {value}, as that changes with the steps"
            )
    kept, true = _as_claims(keeps, "keeps"), _as_claims(each, "each")
    if not kept:
        raise ChemError("say what each step keeps, as in keeps=[x >= 0]")
    wave_angles = _wave_angles_in(*kept, *true, *_now.given, *after.values(), *first.values())
    _refuse_wave_placement(after, wave_angles, "steps")
    _refuse_wave_placement(first, wave_angles, "start")
    if any(name.number in wave_angles for name in fresh):
        raise ChemError("a wave's angle cannot be another number at each step")
    for formula in (*first.values(), *(claim.of for claim in kept)):
        for name in fresh:
            if _mentions(formula, {name.number}):
                raise ChemError(
                    f"{name.text} is another number at each step, so it cannot be in `start` or "
                    "`keeps`"
                )
    earlier, using = _inductions(using, first, after, fresh, caller)
    assumed = [f"'{claim}'" for claim in true]
    assumed += [f"'{name.text} > {name.above}'" for name in fresh if name.above is not None]
    assume([f"at every step: {claim}" for claim in assumed], caller)
    # What is given of what changes, and what it is above, is so of its first number at least.
    bounds = [_above(_names[n]) for n in after if _names[n].above is not None]
    at_first = [
        Claim(_replaced(claim.of, first), claim.kind)
        for claim in [*_now.given, *bounds]
        if _mentions(claim.of, after)
    ]
    _ask_for_a_start(at_first, [], after, "all claims of `start`", False, checked_later=False)
    before, was_moving = _now.given[:], _now.moving
    changing = {*after, *(name.number for name in fresh)}
    _choices_hold("repeats", changing)
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.moving = was_moving | after.keys()
    try:
        _now.given[:] = fixed
        for number, value in first.items():
            if not _is_defined(value):
                raise ChemError(
                    f"{_names[number].text} may have no value at the start, as {value} divides by "
                    "what could be zero, or takes a root of what could be below it"
                )
        _keep_earlier(earlier, first, after, "start")
        proofs: list[Proof] = []
        initial = tuple(Claim(_replaced(claim.of, first), claim.kind) for claim in kept)
        for claim, at_start in zip(kept, initial, strict=True):
            proof = at_start.proof()
            if not proof:
                raise ChemError(f"'{claim}' is not so at the start, or that cannot be shown")
            proofs.append(proof)
        for _ in range(len(kept) + len(true)):
            _use_if_defined([*kept, *true])
        for claim in [*kept, *true]:
            if not _is_defined(claim.of):
                raise ChemError(f"'{claim}' may divide by zero, so say in `keeps` why it does not")
        for number, value in after.items():
            if not _is_defined(value):
                raise ChemError(
                    f"{_names[number].text} may have no value after a step, as {value} divides by "
                    "what could be zero, or takes a root of what could be below it. Say in `keeps` "
                    "why not"
                )
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no step was found that meets all claims of `keeps` and `each`. If there is one, "
                "name it with example=[x == 2, ...]"
            )
        _now.given[:] = [claim for claim in _now.given if not isinstance(claim.shown_by, Kept)]
        _keep_earlier(earlier, first, after, "step")
        squares = _help_from(using, caller)
        for claim in kept:
            later = Claim(_replaced(claim.of, after), claim.kind)
            proof = later.proof(squares)
            if not proof:
                case = _a_case([*_now.given, later.opposite()])
                raise ChemError(
                    f"'{claim}' is not kept by every step"
                    + (f": it fails after {_spoken(case)}" if case else ", or that cannot be shown")
                )
            proofs.append(proof)
            _now.given.append(later.once_shown(proof))
    finally:
        _now.given[:], _now.moving = before, was_moving
    in_steps = Steps(first, after, tuple(name.number for name in fresh), indexed)
    keep_shown(
        Shown(
            "repeats",
            given=tuple(fixed),
            always=tuple(kept),
            throughout=tuple(true),
            proofs=tuple(proofs),
            steps=in_steps,
            initial=initial,
        )
    )
    return True


def _inductions(
    using: Sequence[object],
    first: Mapping[int, Unknown],
    after: Mapping[int, Unknown],
    fresh: Sequence[_Name],
    caller: CodeType,
) -> tuple[list[Shown], list[object]]:
    """The earlier inductions in `using` that fit these steps, and the rest of what helps."""
    earlier: list[Shown] = []
    rest: list[object] = []
    for one in _listed(using, "using", "claims, formulas, and theorems"):
        theorem = one.of if isinstance(one, Placed) else one
        about = [s for s in getattr(theorem, "shown", ()) if isinstance(s, Shown)]
        if not isinstance(theorem, Usable) or not about or about[0].rule != "repeats":
            rest.append(one)
            continue
        if isinstance(one, Placed):
            raise ChemError(
                f"theorem '{theorem.name}' holds after any number of steps, so use it as it is, "
                "without `where`: it is about the same unknowns"
            )
        use_theorem(theorem.name, theorem.evidence, caller, assumed=False)
        why = ""
        for shown in about:
            why = _misfit(shown, first, after, {name.number for name in fresh})
            if not why:
                earlier.append(shown)
                break
        if why:
            raise ChemError(f"theorem '{theorem.name}' does not fit these steps: {why}")
    return earlier, rest


def _misfit(
    shown: Shown, first: Mapping[int, Unknown], after: Mapping[int, Unknown], fresh: set[int]
) -> str:
    """Why an earlier induction cannot be kept by these steps, or nothing if it can."""
    steps = shown.steps
    if shown.rule != "repeats" or steps is None:
        return "it is not about steps"
    formulas = [*steps.first.values(), *steps.after.values()]
    formulas += [claim.of for claim in (*shown.given, *shown.always, *shown.throughout)]
    for formula in formulas:
        if formula.below or any(
            name.square is not None
            or name.least is not None
            or name.exp is not None
            or name.log is not None
            for name in _all_names_in(formula.top)
        ):
            return f"'{formula}' has a root or divides by an unknown, which is not yet allowed"
    for number, value in steps.after.items():
        text = _names[number].text
        if number not in after:
            return f"{text} changes there, and not here"
        here = (first[number], after[number])
        if any(
            one.below or one.top != two.top
            for one, two in zip(here, (steps.first[number], value), strict=True)
        ):
            return f"{text} does not start or change here as it does there"
    moving = {*steps.after, *steps.fresh}
    for name in _all_names_in(*(formula.top for formula in formulas)):
        if name.number not in moving and (name.number in after or name.number in fresh):
            return f"{name.text} is fixed there, and changes here"
    return ""


def _keep_earlier(
    earlier: Sequence[Shown], first: Mapping[int, Unknown], after: Mapping[int, Unknown], at: str
) -> None:
    """Give what earlier inductions keep, once all that they need is shown from what is known.

    All of that is shown first, so that none of it rests on what they keep.
    """
    needs = []
    for shown in earlier:
        wanted = [*shown.given, *(shown.throughout if at == "step" else ())]
        needs.append(tuple(_need(claim, "the induction that is used needs it") for claim in wanted))
    for shown, need in zip(earlier, needs, strict=True):
        for which, claim in enumerate(shown.always):
            states = [("start", first)] if at == "start" else [("now", {}), ("next", after)]
            for word, values in states:
                one = Claim(_replaced(claim.of, values), claim.kind)
                _now.given.append(one.once_shown(Kept(shown, which, word, need)))


def _pairs(pairs: Sequence[object], word: str) -> dict[int, Unknown]:
    found: dict[int, Unknown] = {}
    for pair in _listed(pairs, word, "pairs"):
        if not isinstance(pair, tuple) or len(pair) != 2 or not isinstance(pair[0], Unknown):
            raise ChemError(f"`{word}` takes pairs of an unknown and a formula, as in [(x, x + 1)]")
        name, value = _alone(pair[0]), _formula(pair[1])
        if name is None or value is None:
            raise ChemError(f"`{word}` takes only a single unknown for each formula, not {pair[0]}")
        if (
            name.trig is not None
            or name.complex_rule is not None
            or name.analytic is not None
            or name.pi_symbol
            or name.whole
            or name.whole_turn
            or name.box_root is not None
        ):
            raise ChemError(f"`{word}` cannot put a formula in for {name.text}: it is not free")
        if name.number in found:
            raise ChemError(f"{name.text} has two {word}")
        found[name.number] = value
    return found


def _fresh(new: Sequence[object], after: Mapping[int, Unknown]) -> list[_Name]:
    found = []
    for one in _listed(new, "new", "unknowns"):
        name = _alone(one) if isinstance(one, Unknown) else None
        if name is None:
            raise ChemError(f"`new` takes unknowns, not {one!r}")
        if not _is_ordinary_name(name):
            raise ChemError(f"`new` takes ordinary unknowns, and {name.text} is not one")
        if name.number in after:
            raise ChemError(f"{name.text} changes in steps, so it cannot be new")
        found.append(name)
    return found


def _mentions(formula: Unknown, numbers: Container[int]) -> bool:
    """Whether any of these names is in a formula, also inside a root or below a line, or in a
    root or a log that it was made of."""
    return any(name.number in numbers for name in _all_names_in(*_parts_of(formula)))


def _replaced(
    formula: Unknown,
    by: Mapping[int, Unknown],
    with_e: bool = False,
    *,
    specialize_jets: bool = False,
) -> Unknown:
    """The formula with other formulas for some of its names, all put in at once.

    It is worked out again from its parts, by the same arithmetic that made it. So what is divided
    by has to be shown not to be zero, and what a root is taken of not to be below it.

    With `with_e`, e to a power and a log are made again too, and a log needs what it is the log
    of to be shown above zero where it is asked for. `intervals.py` asks for it, to write a
    formula at an end of an interval or along a segment, and so do `where` and `joined`. The second
    checker takes that by ADR 72. `repeats` and an event do not ask for it, so they still refuse.
    """
    formula._without_partial("substitute into")
    if not _mentions(formula, by):
        return formula
    names = _all_names_in(*_parts_of(formula))
    if not specialize_jets and any(name.jet is not None for name in names):
        raise ChemError(
            "cannot substitute into field applications; apply the field at new arguments"
        )
    if any(
        name.opened is not None
        or name.least is not None
        or (name.integral is not None and (name.number in by or not _total_integral(name.integral)))
        for name in names
    ):
        raise ChemError("an integral or a least cannot be put in for another name yet")
    if not with_e and any(name.exp is not None or name.log is not None for name in names):
        raise ChemError("e to a power, or a log, cannot be put in for another name yet")
    # The numbers in a polynomial have no unit of their own, so all of this is without units.
    result = Unknown({}, {}, _PLAIN, True, None, True)
    powers: dict[tuple[int, int], Unknown] = {}
    for under, top in formula.pieces.items():
        part = _put_in(top, by, with_e, specialize_jets=specialize_jets, powers=powers)
        for key, power in under:
            part = (
                part
                / _put_in(key.base, by, with_e, specialize_jets=specialize_jets, powers=powers)
                ** power
            )
        result = result + part
    for number in sorted(formula.needs):
        # A root or a log that cancelled is made again of what is put in, and still counts.
        alone = Unknown({((number, 1),): Fraction(1)}, {}, _PLAIN, needs=frozenset({number}))
        again = (
            _one_put_in(_names[number], by, with_e, specialize_jets=specialize_jets)
            if _mentions(alone, by)
            else alone
        )
        result = result + 0 * again
    # It is only compared from here on, so it does not say whether it can be below zero.
    return Unknown(
        result.top, result.below, formula.dimension, pieces=result.pieces, needs=result.needs
    )


def _put_in(
    a: Polynomial,
    by: Mapping[int, Unknown],
    with_e: bool = False,
    *,
    specialize_jets: bool = False,
    powers: dict[tuple[int, int], Unknown] | None = None,
) -> Unknown:
    """A polynomial with formulas put in for names.

    `powers` keeps each power of a name once it is put in, for the other polynomials of one
    formula that are put in with the same formulas, so that a name which many terms share is
    worked out once.
    """
    powers = {} if powers is None else powers
    total = Unknown({}, {}, _PLAIN, True, None, True)
    for monomial, number in a.items():
        part = Unknown(constant(number), {}, _PLAIN, number >= 0, None, number >= 0)
        for x, power in monomial:
            if (x, power) not in powers:
                one = _one_put_in(_names[x], by, with_e, specialize_jets=specialize_jets)
                powers[x, power] = one**power
            part = part * powers[x, power]
        total = total + part
    return total


def _total_integral(one: _Integral) -> bool:
    """Whether the endpoint value needs no hypotheses about the integration domain."""
    return not one.between and not one.opaque and one.against is None


def _one_put_in(
    name: _Name, by: Mapping[int, Unknown], with_e: bool = False, *, specialize_jets: bool = False
) -> Unknown:
    if name.number in by:
        if name.box_root is not None:
            raise ChemError(f"cannot put a formula in for {name.text}: it is a certified root")
        one = by[name.number]
        return Unknown(
            one.top, one.below, _PLAIN, one.never_negative, one.pieces, one.everywhere, one.needs
        )
    if name.jet is not None and specialize_jets:
        jet = name.jet
        arguments = tuple(_replaced(arg, by, with_e, specialize_jets=True) for arg in jet.arguments)
        value = jet.field._entry(arguments, jet.index)
        return Unknown(value.top, {}, _PLAIN, needs=value.needs)
    if name.inverse is not None and _mentions(Unknown(name.inverse, {}, _PLAIN), by):
        return _put_in(name.inverse, by, with_e, specialize_jets=specialize_jets)._inverse()
    if name.complex_rule is not None and any(
        _mentions(Unknown(arg, {}, _PLAIN), by) for arg in name.complex_rule.arguments
    ):
        raise ChemError("substitution into a complex Gamma rule is not supported")
    if name.analytic is not None and name.arg is not None and _mentions(name.arg, by):
        return analytic(
            _replaced(name.arg, by, with_e, specialize_jets=specialize_jets), name.analytic
        )
    if name.integral is not None and _total_integral(name.integral):
        return _put_in(name.integral.value, by, with_e, specialize_jets=specialize_jets)
    if with_e and name.arg is not None and _mentions(name.arg, by):
        inside = _replaced(name.arg, by, with_e, specialize_jets=specialize_jets)
        again = inside.exponential() if name.exp is not None else inside.logarithm()
        assert isinstance(again, Unknown)
        return again
    if name.trig is not None and name.wave_angle is not None:
        angle = name.wave_angle
        if _mentions(angle, by):
            put = wave(_replaced(angle, by, with_e, specialize_jets=specialize_jets), name.trig)
            assert put is not None
            return put
    partial = (
        name.square is not None
        or name.log is not None
        or name.complex_rule is not None
        or name.analytic in _POSITIVE_ARGUMENT
    )
    alone = Unknown(
        {((name.number, 1),): Fraction(1)},
        {},
        _PLAIN,
        name.square is not None,
        None,
        name.sure,
        frozenset({name.number}) if partial else _NO_PARTS,
    )
    if name.square is None or not _mentions(alone, by):
        return alone
    return _put_in(name.square, by, with_e, specialize_jets=specialize_jets).square_root()
