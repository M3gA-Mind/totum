"""What the prover knows of a definite integral: `_Integral`, `_Open`, and what is asked of them.

An `_Integral` is the integrand, its antiderivative, the rates, the parameter, and the two ends
of one integral that was shown to have a value. An `_Open` is one that has a name and no value.
The predicates here tell what an integrand is (an exponential times a wave, a wave polynomial)
and when an end is entire, so that the rules in `definite.py` and `windows.py` pick the right fact.
"""

from totum.errors import ChemError
from totum.prover.core.claims import Claim
from fractions import Fraction
from collections.abc import Mapping
from totum.prover.polynomials import Monomial
from totum.prover.polynomials import ONE
from totum.prover.polynomials import Polynomial
from collections.abc import Sequence
from totum.prover.core.unknowns import Unknown
from totum.prover.proofs import _Fact
from totum.prover.core.state import _Name
from totum.prover.core.state import _PLAIN
from totum.prover.core.unknowns import _all_names_in
from totum.prover.core.unknowns import _alone
from totum.prover.core.search import _is_not_zero
from totum.prover.core.unknowns import _is_ordinary_name
from totum.prover.core.unknowns import _is_unknown
from totum.prover.core.unknowns import _mentions
from totum.prover.core.state import _names
from totum.prover.core.unknowns import _names_in
from totum.prover.core.state import _now
from totum.prover.core.search import _shown
from totum.prover.polynomials import add
from dataclasses import dataclass


@dataclass(eq=False)
class _Integral:
    """A definite integral formed from an exhibited antiderivative, on its own rates.

    `of` is the integrand, which is how fast `antiderivative` changes along `rates`. The parameter
    `by` changes at the rate 1. `at_from` and `at_to` hold only the value of `by` at the two ends.
    The conservative wave path also rebuilds sin(by) and cos(by) semantically at those ends. `value`
    is the antiderivative at the end, less it at the start.
    """

    of: Polynomial
    antiderivative: Polynomial
    rates: dict[int, Unknown]
    by: _Name
    at_from: dict[int, Unknown]
    at_to: dict[int, Unknown]
    value: Polynomial
    against: _Name | None = None
    """For an integral by parts: the open integral that its value takes away."""
    wave: str = ""
    """For an integral of `factor * |wave|`: "sin" or "cos". Empty for an ordinary integral."""
    factor: Polynomial | None = None
    opaque: bool = False
    """For a window with no antiderivative: it has no value, and only the window rule meets it."""
    between: bool = False
    """For an integral with a log, a root, or a division: its value holds only where all of it is
    shown to have a value at each point between its ends. Then `of`, `antiderivative`, and `value`
    are written with a name for one over each thing that they divide by."""
    at_ends: tuple[Polynomial, ...] = ()
    """For such an integral: the antiderivative at the end, and at the start, for the writer."""
    shown_for: tuple[list[Claim], bool] | None = None
    """For such an integral: what was given when its value was last asked for, and the answer."""


def _free_names(
    of: Polynomial,
    by: _Name,
    rates: Mapping[int, Unknown],
    at_from: Mapping[int, Unknown],
    at_to: Mapping[int, Unknown],
    *more: Polynomial,
) -> list[_Name]:
    """The names that an integral depends on: all but the parameter and what changes along it."""
    bound = {by.number, *rates}
    for rate in rates.values():
        bound |= {one.number for one in _names_in(rate.top)}
    found: dict[int, _Name] = {}
    for formula in (of, *more, *(one.top for one in (*at_from.values(), *at_to.values()))):
        for one in _names_in(formula):
            if one.number not in bound and one.trig is None:
                found[one.number] = one
    return list(found.values())


@dataclass(eq=False)
class _Open:
    """An integral left open: of `of`, by `by`, along `rates`, with the values at both ends."""

    of: Polynomial
    rates: dict[int, Unknown]
    by: _Name
    at_from: dict[int, Unknown]
    at_to: dict[int, Unknown]

    def free(self) -> list[_Name]:
        """The names that its value depends on: all but the parameter and what changes."""
        return _free_names(self.of, self.by, self.rates, self.at_from, self.at_to)


def _ends_gap(one: _Integral) -> Polynomial:
    """The end of the parameter less the start of it."""
    return add(one.at_to[one.by.number].top, one.at_from[one.by.number].top, -1)


def _apart(one: _Integral, facts: Sequence[_Fact]) -> bool:
    """Whether the ends of an integral by parts are known to differ, if that matters for it.

    That matters when an unknown changes along it. It is known if a fact says that the gap between
    the ends is above zero, or that its negative is. A gap that is a number, not zero, is known.
    """
    if one.against is None or set(one.rates) == {one.by.number}:
        return True
    gap = _ends_gap(one)
    if gap and set(gap) == {ONE}:
        return True
    return any(fact.strict and fact.of in (gap, add({}, gap, -1)) for fact in facts)


def _ordered_ends(one: _Integral) -> tuple[Unknown, Unknown] | None:
    """The lower and the upper end of an integral, if their order is shown from what is given."""
    start, end = one.at_from[one.by.number], one.at_to[one.by.number]
    gap = _ends_gap(one)
    if _shown(gap, False, quick=True) is not None:
        return start, end
    if _shown(add({}, gap, -1), False, quick=True) is not None:
        return end, start
    return None


def _between_given(one: _Integral, low: Unknown, high: Unknown) -> list[Claim]:
    """What is given of a point between the ends of an integral: where it is, and what says
    nothing of the parameter."""
    runner = Unknown({((one.by.number, 1),): Fraction(1)}, {}, one.by.dimension)
    outside = [claim for claim in _now.given if not _mentions(claim.of, {one.by.number})]
    return [Claim(runner - low, ">="), Claim(high - runner, ">="), *outside]


def _valued_between(one: _Integral) -> bool:
    """Whether each root, log, and division of an integral has a value, from what is given now.

    A root that changes with the parameter also has to be shown not to be zero, as it has no rate
    where it is.
    """
    for name in _all_names_in(one.of, one.antiderivative):
        if name.square is not None:
            if not name.sure and _shown(name.square, False) is None:
                return False
            alone: Polynomial = {((name.number, 1),): Fraction(1)}
            moves = any(x.number == one.by.number for x in _all_names_in(name.square))
            if moves and not _is_not_zero(alone):
                return False
        if name.log is not None and _shown(name.log, True) is None:
            return False
        if name.inverse is not None and not _is_not_zero(name.inverse):
            return False
    return True


def _between_shown(one: _Integral) -> bool:
    """Whether an integral with a log, a root, or a division has its value, from what is given.

    It has if the order of its ends is shown, and each part of it is shown to have a value for
    any one number of its parameter between them. Any other integral has its value as it is.
    """
    if not one.between:
        return True
    if any(one is other for other in _now.asking):
        return False
    given = _now.given[:]
    last = one.shown_for
    same = last is not None and len(last[0]) == len(given)
    if last is not None and same and all(a is b for a, b in zip(last[0], given, strict=True)):
        return last[1]
    _now.asking.append(one)
    try:
        ends = _ordered_ends(one)
        found = False
        if ends is not None:
            _now.given[:] = _between_given(one, *ends)
            found = _valued_between(one)
    finally:
        _now.given[:] = given
        _now.asking.pop()
    one.shown_for = (given, found)
    return found


def _is_entire(formula: Unknown) -> bool:
    """Whether it is a polynomial in unknowns and in e to a power of these, all the way down.

    Such a formula has a value and a rate at every number, as a polynomial has. So an integral of
    one needs no proof that it is continuous between its ends.
    """
    if formula.below:
        return False
    return all(
        (_is_unknown(name) and not name.whole) or name.exp is not None
        for name in _all_names_in(formula.top)
    )


def _has_e(formula: Unknown) -> bool:
    """Whether e to a power is anywhere in a formula, also inside another."""
    return any(name.exp is not None for name in _all_names_in(formula.top))


def _is_rate_one(rate: Unknown) -> bool:
    """Whether a formula is exactly the number 1, with no unit."""
    return not rate.below and rate.top == {ONE: Fraction(1)} and rate.dimension == _PLAIN


def _has_wave(formula: Unknown) -> bool:
    """Whether a formula directly contains an exact symbolic wave."""
    return any(name.trig is not None for name in _names_in(formula.top))


def _is_wave_polynomial(formula: Unknown, by: _Name) -> bool:
    """Whether this is a polynomial in t, sin(t), cos(t), and fixed ordinary unknowns."""
    if formula.below:
        return False
    parameter = {((by.number, 1),): Fraction(1)}
    for name in _names_in(formula.top):
        if name.trig is not None:
            angle = name.wave_angle
            if angle is None or angle.below or angle.top != parameter:
                return False
        elif not _is_ordinary_name(name):
            return False
    return True


def _is_exp_wave_polynomial(formula: Unknown, by: _Name) -> bool:
    """Whether this is a polynomial in t, sin(t), cos(t), and e to a polynomial in t."""
    if formula.below:
        return False
    parameter = {((by.number, 1),): Fraction(1)}
    for name in _names_in(formula.top):
        if name.trig is not None:
            angle = name.wave_angle
            if angle is None or angle.below or angle.top != parameter:
                return False
        elif name.exp is not None:
            if any(not _is_ordinary_name(inner) for inner in _all_names_in(name.exp)):
                return False
        elif not _is_ordinary_name(name):
            return False
    return True


def _is_wave_end(formula: Unknown, by: _Name) -> bool:
    """Whether an end is zero, one fixed ordinary angle, or one direct whole turn."""
    if formula.below:
        return False
    if not formula.top:
        return True
    name = _alone(formula)
    if name is None or name.number == by.number:
        return False
    return _is_ordinary_name(name) or name.whole_turn


def _tail_limit(formula: Polynomial, by: _Name) -> Polynomial:
    """Keep fixed terms and certify that the remaining terms tend to zero.

    For t >= 1, a term of polynomial degree d with exponential slope -c is
    bounded by C/t, using exp(c*t) >= (c*t)**(d+1)/(d+1)! and |sin|, |cos| <= 1.
    """
    limit: dict[Monomial, Fraction] = {}
    for term, coefficient in formula.items():
        if by not in _all_names_in({term: coefficient}):
            limit[term] = coefficient
            continue
        slope = Fraction(0)
        for number, power in term:
            exponent = _names[number].exp
            if exponent is None:
                continue
            for monomial, factor in exponent.items():
                if monomial == ((by.number, 1),):
                    slope += power * factor
                elif by in _all_names_in({monomial: factor}):
                    raise ChemError("an integral to infinity has no decaying exponential tail")
        if slope >= 0:
            raise ChemError("an integral to infinity has no decaying exponential tail")
    return limit


_integrals: dict[tuple[object, ...], _Name] = {}
