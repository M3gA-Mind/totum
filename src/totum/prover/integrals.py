"""Definite integral rules and their facts for symbolic proof search."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction

from totum.errors import ChemError
from totum.prover.core import (
    _PLAIN,
    Claim,
    Unknown,
    _all_names_in,
    _alone,
    _forgotten,
    _formula,
    _in_parts,
    _is_not_zero,
    _is_ordinary_name,
    _is_plain,
    _is_plain_zero,
    _is_unknown,
    _key,
    _mentions,
    _multiply,
    _Name,
    _named,
    _names,
    _names_in,
    _new_names,
    _now,
    _replaced,
    _said_of_forgotten,
    _shown,
    _text,
    _written_out,
    pi_angle,
    wave,
)
from totum.prover.motions import (
    _rates,
)
from totum.prover.polynomials import (
    ONE,
    Monomial,
    Polynomial,
    add,
)
from totum.prover.proofs import (
    FromWindow,
    _Fact,
)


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


def integral(
    antiderivative: object,
    rates: object,
    by: object,
    start: object,
    end: object,
) -> Unknown:
    """A definite integral: how fast `antiderivative` changes as `by` runs from `start` to `end`.

    This is the fundamental theorem of calculus, part 2:

        integral_a^b F' du = F(b) - F(a).

    `by` is the parameter and changes at the rate 1. The value is `F(end) - F(start)`. The original
    path takes polynomials in the parameter and fixed ordinary names. A separate path takes
    polynomials in `t`, `sin(t)`, and `cos(t)`, optionally multiplied by e to a polynomial in `t`
    and fixed ordinary coefficients, on exactly the rate map `t' = 1`, with zero, fixed
    ordinary-angle, or direct whole-turn ends.

    That wave path rebuilds every endpoint wave and exponential semantically. It takes no other
    angle or rate. Neither path takes roots, formula denominators, or nested integrals. A name in
    the value may move in the surrounding motion, and then the integral moves at the rate of that
    value. Use `end=None` for positive infinity. Each parameter-dependent term of the
    antiderivative must have an exponential with a negative rational net slope, times
    polynomial or wave factors. Its tail tends to zero.
    """
    formula = _formula(antiderivative)
    parameter = _formula(by)
    first = _formula(start)
    last = _formula(end)
    if formula is None or parameter is None or first is None or (last is None and end is not None):
        raise ChemError("integral takes formulas for the antiderivative, parameter, and ends")
    name = _alone(parameter)
    if (
        name is None
        or name.square is not None
        or name.inverse is not None
        or name.integral is not None
        or name.exp is not None
        or name.log is not None
    ):
        raise ChemError(f"the integral is over one unknown, such as u, and not {parameter}")
    lost = _forgotten(formula)
    if lost:
        # Its rate would have no value where that part has none, and nothing here would see it.
        raise ChemError(
            f"the antiderivative was made with {_said_of_forgotten(lost[0])}, so write it "
            "without that"
        )
    wave_aware = _has_wave(formula)
    exp_wave = False
    if wave_aware:
        exp_wave = _has_e(formula)
        allowed = (
            _is_exp_wave_polynomial(formula, name)
            if exp_wave
            else _is_wave_polynomial(formula, name)
        )
        if not allowed:
            raise ChemError(
                "a wave integral antiderivative has to be a polynomial in unknowns and "
                "sin(t), cos(t), and allowed e to a power of its parameter t"
            )
    elif not _is_entire(formula) and not _is_between(formula):
        raise ChemError(
            "the antiderivative has to be made of unknowns, e to a power, logs, roots, and "
            "division, with no integral, least, whole number, or exact angle in it"
        )
    between = not wave_aware and not _is_entire(formula)
    with_e = _has_e(formula)
    if last is None and (between or not with_e):
        raise ChemError("an integral to infinity needs an entire exponential antiderivative")
    ends = ((first, "start"),) if last is None else ((first, "start"), (last, "end"))
    if not wave_aware and any(not _is_plain(value) for value, _ in ends):
        raise ChemError("the start and end of an integral have to be polynomials in unknowns")
    changing = _rates(rates)
    for atom in changing:
        one = _names[atom]
        if not _is_unknown(one):
            raise ChemError(
                "a rate in an integral is for an unknown, not a root, fraction, or integral"
            )
    if name.number not in changing or not _is_rate_one(changing[name.number]):
        raise ChemError(f"the parameter {name.text} has to change at the rate 1")
    if wave_aware and set(changing) != {name.number}:
        raise ChemError("a wave integral has exactly one rate: its parameter changes at the rate 1")
    if with_e and set(changing) != {name.number}:
        raise ChemError(
            "an integral with e to a power has exactly one rate: its parameter changes at the "
            "rate 1"
        )
    for rate in changing.values():
        if not _is_plain(rate):
            raise ChemError("a rate in an integral has to be a polynomial in unknowns")
    if any(value.dimension != name.dimension for value, _ in ends):
        raise ChemError(f"the ends of the integral have another unit than {name.text}")
    if between:
        assert last is not None
        return _integral_between(formula, name, first, last, changing)
    if wave_aware:
        for value, word in ends:
            if not _is_wave_end(value, name):
                raise ChemError(
                    f"the {word} of a wave integral has to be 0, one fixed ordinary angle, "
                    "or whole_turn(k)"
                )
    else:
        # A name that changes along the integral would make the value depend on its path.
        for inner in _all_names_in(formula.top):
            if (
                inner.number != name.number
                and inner.number in changing
                and changing[inner.number].top
            ):
                raise ChemError(
                    f"the antiderivative may depend only on {name.text} and names fixed along the "
                    f"integral, not {inner.text}"
                )
        # The ends are fixed along the integral, and may not be the parameter itself.
        for value, word in ends:
            for inner in _all_names_in(value.top):
                if inner.number in changing and changing[inner.number].top:
                    raise ChemError(
                        f"the {word} of an integral has to be a value that does not change, "
                        f"not {inner.text}"
                    )
    from_end = {name.number: first}
    to_end = {} if last is None else {name.number: last}
    integrand = formula.change(changing)
    if wave_aware:
        allowed = (
            _is_exp_wave_polynomial(integrand, name)
            if exp_wave
            else _is_wave_polynomial(integrand, name)
        )
        if not allowed:
            raise ChemError(
                "the wave integrand is not a polynomial in t, sin(t), cos(t), and e to a power"
            )
    elif not _is_entire(integrand):
        raise ChemError("the integrand is not a polynomial in unknowns and in e to a power")
    # e to a power is made again at each end, as the second checker makes it.
    at_end = (
        Unknown(_tail_limit(formula.top, name), {}, formula.dimension)
        if last is None
        else _replaced(formula, to_end, with_e)
    )
    value = at_end - _replaced(formula, from_end, with_e)
    if wave_aware:
        if value.below:
            raise ChemError("the value of a wave integral is not a polynomial")
    elif not _is_entire(value):
        raise ChemError("the value of the integral is not a polynomial in unknowns")
    key = (
        _key(formula.top),
        _key(integrand.top),
        tuple(sorted((atom, _key(rate.top)) for atom, rate in changing.items())),
        name.number,
        _key(first.top),
        None if last is None else _key(last.top),
    )
    if key not in _integrals:
        _integrals[key] = _named(
            f"integral of {_text(integrand.top)} by {name.text}",
            formula.dimension,
            integral=_Integral(
                of=integrand.top,
                antiderivative=formula.top,
                rates=changing,
                by=name,
                at_from=from_end,
                at_to=to_end,
                value=value.top,
            ),
        )
    found = _integrals[key]
    return Unknown({((found.number, 1),): Fraction(1)}, {}, formula.dimension)


def integral_substitution(
    antiderivative: object,
    *,
    by: object,
    via: tuple[object, object],
    start: object,
    end: object,
) -> tuple[Unknown, Unknown]:
    """Give the original and transformed integrals for a polynomial change of variable.

    With `via=(u, g)`, the new interval is from `start` to `end` in `u`. The original
    interval runs from `g(start)` to `g(end)`. Composing the antiderivative with `g`
    makes its derivative include the Jacobian factor `g'`. Both integrals are checked
    by the fundamental theorem, which also covers reversed ends and nonmonotone maps.
    """
    formula = _formula(antiderivative)
    source = _formula(by)
    if not isinstance(via, tuple) or len(via) != 2:
        raise ChemError("integral_substitution takes via=(parameter, polynomial)")
    target, mapping = map(_formula, via)
    first, last = _formula(start), _formula(end)
    if source is None or target is None or mapping is None or first is None or last is None:
        raise ChemError("integral_substitution takes formulas for its parameters, map, and ends")
    old, new = _alone(source), _alone(target)
    if (
        old is None
        or new is None
        or old is new
        or not _is_ordinary_name(old)
        or not _is_ordinary_name(new)
    ):
        raise ChemError("integral_substitution needs two distinct ordinary parameters")
    if formula is None or not _is_entire(formula) or _forgotten(formula):
        raise ChemError("integral_substitution takes a polynomial or exponential antiderivative")
    if _mentions(formula, {new.number}):
        raise ChemError("the new parameter cannot occur in the original antiderivative")
    if not _is_plain(mapping) or _mentions(mapping, {old.number}):
        raise ChemError("the substitution map must be a polynomial free of the old parameter")
    if mapping.dimension != source.dimension and not _is_plain_zero(mapping):
        raise ChemError("the substitution map must have the unit of the old parameter")
    for bound in (first, last):
        if _mentions(bound, {old.number, new.number}):
            raise ChemError("the substitution ends must be free of both parameters")
    original = integral(
        formula,
        [(source, 1)],
        by=source,
        start=_replaced(mapping, {new.number: first}),
        end=_replaced(mapping, {new.number: last}),
    )
    changed = integral(
        _replaced(formula, {old.number: mapping}, True),
        [(target, 1)],
        by=target,
        start=first,
        end=last,
    )
    return original, changed


_BETWEEN = "an integral with a log, a root, or a division"


def _is_between(formula: Unknown) -> bool:
    """Whether a formula is made of unknowns, e to a power, logs, roots, and division only."""
    return all(
        (_is_unknown(name) and not name.whole)
        or name.exp is not None
        or name.log is not None
        or name.square is not None
        or name.inverse is not None
        for name in _all_names_in(formula.top, *(key.base for key in formula.below))
    )


def _integral_between(
    formula: Unknown, name: _Name, first: Unknown, last: Unknown, changing: dict[int, Unknown]
) -> Unknown:
    """An integral whose antiderivative has a log, a root, or a division.

    These have no value at some numbers, so the fundamental theorem holds only between ends that
    stay away from those. The order of the ends has to be shown where this is called, and from
    it, and from what is given that says nothing of the parameter, each part has to have a value
    for any one number of the parameter between the ends. A claim about the integral asks for
    that again, from what is given there.
    """
    if set(changing) != {name.number}:
        raise ChemError(f"{_BETWEEN} has exactly one rate: its parameter changes at the rate 1")
    if name.above is not None:
        raise ChemError(
            f"{name.text} is above a bound, so it cannot run between the ends of {_BETWEEN}; "
            "a bound says nothing of the points between the ends"
        )
    for value, word in ((first, "start"), (last, "end")):
        if _mentions(value, {name.number}):
            raise ChemError(
                f"the {word} of an integral has to be a value that does not change, not {name.text}"
            )
    from_end, to_end = {name.number: first}, {name.number: last}
    record = _Integral({}, {}, changing, name, from_end, to_end, {}, between=True)
    ends = _ordered_ends(record)
    if ends is None:
        raise ChemError(
            f"{_BETWEEN} needs the order of its ends; say it where the integral is made, "
            "as in `with given(b >= a):`"
        )
    unvalued = (
        f"{_BETWEEN} needs each of them to have a value at every point between its ends, and "
        "that is not shown from the order of the ends and what is given"
    )
    saved = _now.given[:]
    try:
        # Only where the parameter is, and what says nothing of it, is given between the ends.
        _now.given[:] = _between_given(record, *ends)
        try:
            integrand = formula.change(changing)
        except ChemError as error:
            # What is given of the parameter itself does not count, so that advice is left out.
            raise ChemError(f"{unvalued}: {str(error).split(';')[0]}") from None
        if not _is_between(integrand):
            raise ChemError("the integrand is not made of unknowns, e, logs, roots, and division")
        if (formula.below or integrand.below) and any(len(e.top) > 1 for e in (first, last)):
            # The second checker makes one over something again at an end as the atom of the
            # same formula there, so a sum at an end is refused here, as for `increases`.
            raise ChemError(
                "an end of an integral that divides has to be one term, as the second checker "
                "finds what is made again there only as it is written"
            )
        record.of, record.antiderivative = _in_parts(integrand), _in_parts(formula)
        if not _valued_between(record):
            raise ChemError(unvalued)
    finally:
        _now.given[:] = saved
    # At an end, each part is made again, and has to have a value from what is given here.
    at_end = _replaced(formula, to_end, True)
    at_start = _replaced(formula, from_end, True)
    record.at_ends = (_in_parts(at_end), _in_parts(at_start))
    record.value = _in_parts(at_end - at_start)
    key = (
        "between",
        _key(record.antiderivative),
        _key(record.of),
        name.number,
        _key(first.top),
        _key(last.top),
    )
    if key not in _integrals:
        _integrals[key] = _named(
            f"integral of {integrand} by {name.text}", formula.dimension, integral=record
        )
    found = _integrals[key]
    return Unknown({((found.number, 1),): Fraction(1)}, {}, formula.dimension)


_opens: dict[tuple[object, ...], _Name] = {}


def _ends_of(pairs: object, word: str) -> dict[int, Unknown]:
    """The value of each changing unknown at one end, from pairs such as `[(e, e_at_start)]`."""
    found: dict[int, Unknown] = {}
    for pair in [] if pairs is None else list(pairs):  # type: ignore[call-overload]
        if not isinstance(pair, tuple) or len(pair) != 2 or not isinstance(pair[0], Unknown):
            raise ChemError(f"say the {word} value of each changing unknown as pairs, [(e, e_a)]")
        name, value = _alone(pair[0]), _formula(pair[1])
        if name is None or value is None:
            raise ChemError(f"the {word} value is for a single unknown, with a formula for it")
        if name.number in found:
            raise ChemError(f"{name.text} has two values at the {word}")
        found[name.number] = value
    return found


def by_parts(
    u: object,
    v: object,
    rates: object,
    by: object,
    start: object,
    end: object,
    at_start: object = (),
    at_end: object = (),
) -> tuple[Unknown, Unknown]:
    """Integration by parts: the integrals of u v' and of u' v, the second one by the first.

    Along `rates` the parameter `by` changes at the rate 1, and each other unknown listed in
    them is any continuously differentiable function that changes at one other unknown:

        by_parts(e - e0, sin(t), [(t, 1), (e, edot)], by=t, start=a, end=b,
                 at_start=[(e, e_a)], at_end=[(e, e_b)])

    The first result is the integral of u v' from `start` to `end`. It is left open: no value is
    worked out, and it is a number. The second is the integral of u' v, and its value is

        [u v] at the end - [u v] at the start - the first.

    The rule is the product rule and then the fundamental theorem of calculus, and the checker
    recomputes the rates of u v itself. The boundary term is worked out exactly at both ends:
    each changing unknown takes the value that `at_start` and `at_end` give it, and the waves of
    the parameter are rebuilt at the ends, so that sin(whole_turn(k)) is 0. For a changing unknown
    the ends have to be known to differ, which is a fact that has to be given: any two values at
    the same point could not be reached by a function.

    The unknowns here have no unit, and a changing one is not a root, a fraction, or an integral.
    A rate is itself an unknown that is not in u or v, and that is never differentiated. Only
    sin(by) and cos(by) are waves, and the ends of the parameter are zero, one fixed ordinary
    angle, or a whole turn if there are waves, and polynomials in fixed unknowns if not.
    """
    first, second = _formula(u), _formula(v)
    parameter, begin, last = _formula(by), _formula(start), _formula(end)
    if any(one is None for one in (first, second, parameter, begin, last)):
        raise ChemError("by_parts takes formulas for u, v, the parameter, and the ends")
    assert first is not None and second is not None and begin is not None and last is not None
    name = _alone(parameter) if parameter is not None else None
    if name is None or not _is_ordinary_name(name):
        raise ChemError(f"the integral is over one unknown, such as t, and not {parameter}")
    changing = _rates(rates)
    if name.number not in changing or not _is_rate_one(changing[name.number]):
        raise ChemError(f"the parameter {name.text} has to change at the rate 1")
    moving = {number: rate for number, rate in changing.items() if number != name.number}
    drivers: dict[int, _Name] = {}
    for number, rate in moving.items():
        driver = _alone(rate)
        if driver is None or not _is_ordinary_name(driver) or not _is_ordinary_name(_names[number]):
            raise ChemError("an unknown that changes along an open integral changes at one unknown")
        drivers[number] = driver
    bound = {name.number, *moving, *(one.number for one in drivers.values())}
    if len(bound) != 1 + 2 * len(moving):
        raise ChemError("the parameter, each changing unknown, and each rate are all different")
    for one in (first, second, begin, last):
        if one.dimension != _PLAIN:
            raise ChemError("integration by parts is for numbers without units")
    for one in (first, second):
        if not _is_wave_polynomial(one, name):
            raise ChemError(
                "u and v are polynomials in unknowns, sin(t), and cos(t) of the parameter"
            )
    product = first * second
    if any(
        one.number in {x.number for x in drivers.values()} for one in _all_names_in(product.top)
    ):
        raise ChemError("u and v may not have a rate in them, as a rate is never differentiated")
    waves = _has_wave(first) or _has_wave(second)
    at_from, at_to = _ends_of(at_start, "start"), _ends_of(at_end, "end")
    if set(at_from) != set(moving) or set(at_to) != set(moving):
        raise ChemError("give the start and the end value of each unknown that changes")
    from_end = {name.number: begin, **at_from}
    to_end = {name.number: last, **at_to}
    for ends in (from_end, to_end):
        for number, value in ends.items():
            checked = waves and number == name.number
            if value.dimension != _PLAIN or not (
                _is_wave_end(value, name) if checked else _is_plain(value)
            ):
                raise ChemError(
                    "an end is zero, one fixed angle, or whole_turn(k) for the parameter of waves, "
                    "and otherwise a polynomial in unknowns"
                )
            if any(one.number in bound for one in _all_names_in(value.top)):
                raise ChemError("an end is a value that does not change along the integral")
    open_of = first * second.change(changing)
    closing_of = first.change(changing) * second
    for one in (open_of, closing_of):
        if not _is_wave_polynomial(one, name):
            raise ChemError("an integrand is not a polynomial in unknowns, sin(t), and cos(t)")
    value = _replaced(product, to_end) - _replaced(product, from_end)
    if value.below:
        raise ChemError("the boundary term is not a polynomial")
    motion = tuple(sorted((atom, _key(rate.top)) for atom, rate in changing.items()))
    end_keys = (
        tuple(sorted((atom, _key(one.top)) for atom, one in from_end.items())),
        tuple(sorted((atom, _key(one.top)) for atom, one in to_end.items())),
    )
    open_key = (_key(open_of.top), motion, name.number, *end_keys)
    if open_key not in _opens:
        _opens[open_key] = _named(
            f"open integral of {_text(open_of.top)} by {name.text}",
            _PLAIN,
            opened=_Open(open_of.top, changing, name, from_end, to_end),
        )
    opened = _opens[open_key]
    open_formula = Unknown({((opened.number, 1),): Fraction(1)}, {}, _PLAIN)
    closing_value = value - open_formula
    key = (_key(product.top), _key(closing_of.top), opened.number, motion, name.number, *end_keys)
    if key not in _integrals:
        _integrals[key] = _named(
            f"integral of {_text(closing_of.top)} by {name.text}",
            _PLAIN,
            integral=_Integral(
                of=closing_of.top,
                antiderivative=product.top,
                rates=changing,
                by=name,
                at_from=from_end,
                at_to=to_end,
                value=closing_value.top,
                against=opened,
            ),
        )
    found = _integrals[key]
    return open_formula, Unknown({((found.number, 1),): Fraction(1)}, {}, _PLAIN)


# --- Integrals of a wave that is split where it changes sign. ---

_MOST_QUARTERS = 64
"""The most quarter turns that a sign-split integral may cross: sixteen turns."""
_the_wave = wave


def _refuse_moving_window(name: _Name, rates: Mapping[int, Unknown]) -> None:
    """A window has no value to differentiate, so it may not be in a motion that moves its ends."""
    inner = name.integral
    assert inner is not None
    ends = [one.top for one in (*inner.at_from.values(), *inner.at_to.values())]
    if inner.factor is not None:
        ends.append(inner.factor)
    for end in _all_names_in(*ends):
        if end.number == inner.by.number:
            continue
        rate = rates.get(end.number)
        if rate is not None and (rate.top or rate.below):
            raise ChemError(
                f"{name.text} is a window with no value, so it cannot move with {end.text}"
            )


def _pi_units(formula: Unknown) -> Fraction | None:
    """The number of pi that a formula is, if it is a sum of pi and whole turns by a number.

    Only a half number of pi counts, as only those have a sine and cosine that are known exactly.
    """
    if formula.below:
        return None
    total = Fraction(0)
    for monomial, number in formula.top.items():
        if len(monomial) != 1 or monomial[0][1] != 1:
            return None
        name = _names[monomial[0][0]]
        if name.pi_symbol:
            total += number
        elif (
            name.whole_turn and name.whole_turn_of is not None and set(name.whole_turn_of) <= {ONE}
        ):
            total += 2 * number * name.whole_turn_of.get(ONE, Fraction(0))
        else:
            return None
    return total if (2 * total).denominator == 1 else None


def _nonnegative_factor(top: Polynomial) -> bool:
    """Whether a factor is not below zero for every angle: a sum of even powers of waves, times
    numbers that are not below zero."""
    for monomial, number in top.items():
        if number < 0:
            return False
        for x, power in monomial:
            if _names[x].trig is None or power % 2:
                return False
    return True


def _is_wave_coefficient(formula: Unknown, by: _Name) -> bool:
    """Whether this is a polynomial in sin(by), cos(by), and fixed ordinary unknowns, with no by."""
    if formula.below:
        return False
    parameter = {((by.number, 1),): Fraction(1)}
    for name in _names_in(formula.top):
        if name.trig is not None:
            angle = name.wave_angle
            if angle is None or angle.below or angle.top != parameter:
                return False
        elif not _is_ordinary_name(name) or name.number == by.number:
            return False
    return True


def _quarter_sign(kind: str, quarter: int) -> int:
    """The sign of a sine or cosine between `quarter` and `quarter + 1` quarters of a half turn.

    The sine is above zero between 0 and pi, that is quarters 0 and 1, then below zero for two.
    The cosine is above zero between -pi/2 and pi/2, that is quarters -1 and 0.
    """
    count = quarter // 2 if kind == "sin" else (quarter + 1) // 2
    return -1 if count % 2 else 1


def _vanishing_part(top: Polynomial, sine: int, cosine: int, kind: str) -> Polynomial | None:
    """R with F = W * R, for a polynomial F in sin and cos that is zero where W is, or None.

    A polynomial in the circle has a sine of power at most 1. For W = sin, F = F0(c) + s F1(c) is
    zero where s is exactly if F0 has the factor 1 - c^2, which is s^2. For W = cos, F is zero where
    c is exactly if every term has a cosine.
    """
    if kind == "cos":
        found: dict[Monomial, Fraction] = {}
        for monomial, number in top.items():
            powers = dict(monomial)
            if not powers.get(cosine):
                return None
            powers[cosine] -= 1
            made = tuple(sorted((x, n) for x, n in powers.items() if n))
            found[made] = found.get(made, Fraction(0)) + number
        return found
    even: dict[int, Polynomial] = {}
    odd: Polynomial = {}
    for monomial, number in top.items():
        powers = dict(monomial)
        if powers.get(sine, 0) > 1:
            return None
        if powers.pop(sine, 0):
            made = tuple(sorted((x, n) for x, n in powers.items() if n))
            odd = add(odd, {made: number})
            continue
        degree = powers.pop(cosine, 0)
        made = tuple(sorted((x, n) for x, n in powers.items() if n))
        even[degree] = add(even.get(degree, {}), {made: number})
    quotient: dict[int, Polynomial] = {}
    # Dividing by 1 - c^2 pushes a remainder down by two degrees, so go down every degree.
    for degree in range(max(even, default=0), 1, -1):
        if even.get(degree):
            quotient[degree - 2] = even[degree]
            even[degree - 2] = add(even.get(degree - 2, {}), even[degree])
            even[degree] = {}
    if even.get(0) or even.get(1):
        return None
    root: Polynomial = {((sine, 1),): Fraction(1)}
    result: Polynomial = dict(odd)
    for degree, part in quotient.items():
        shape: Polynomial = {((cosine, degree),): Fraction(1)} if degree else {(): Fraction(1)}
        result = add(result, _multiply(_multiply(root, shape), part), -1)
    return result


def _split_value(
    antiderivative: Unknown, by: _Name, kind: str, lo: Fraction, hi: Fraction
) -> Unknown:
    """The integral of the sign of the wave times its antiderivative's change, between two zeros
    of its sign: the sum of the antiderivative's gain on each quarter turn, with its sign."""
    first, last = int(2 * lo), int(2 * hi)
    if last < first:
        raise ChemError("a sign-split integral runs from the lower end to the higher one")
    if last - first > _MOST_QUARTERS:
        raise ChemError(f"a sign-split integral crosses at most {_MOST_QUARTERS} quarter turns")
    total = Unknown({}, {}, _PLAIN)
    before = _replaced(antiderivative, {by.number: pi_angle * Fraction(first, 2)})
    for quarter in range(first, last):
        after = _replaced(antiderivative, {by.number: pi_angle * Fraction(quarter + 1, 2)})
        total = total + (after - before) * _quarter_sign(kind, quarter)
        before = after
    return total


def _closed_value(
    antiderivative: Unknown, by: _Name, kind: str, first: Unknown, last: Unknown
) -> Unknown:
    """|W(end)| R(end) - |W(start)| R(start), where the antiderivative is W R and is zero with W."""
    parameter = Unknown({((by.number, 1),): Fraction(1)}, {}, _PLAIN)
    sine, cosine = _the_wave(parameter, "sin"), _the_wave(parameter, "cos")
    assert sine is not None and cosine is not None
    sine_name, cosine_name = _alone(sine), _alone(cosine)
    assert sine_name is not None and cosine_name is not None
    part = _vanishing_part(antiderivative.top, sine_name.number, cosine_name.number, kind)
    if part is None:
        raise ChemError(
            f"the integral from {first} to {last} is not at pi ends, so its antiderivative has "
            f"to be zero where the {kind} is, as {kind}(t) * R does. This one is not."
        )
    rest = Unknown(part, {}, _PLAIN)
    total = Unknown({}, {}, _PLAIN)
    for end, sign in ((last, 1), (first, -1)):
        shown = _the_wave(end, kind)
        assert shown is not None
        magnitude = abs(shown)
        total = total + sign * magnitude * _replaced(rest, {by.number: end})
    return total


_window_names: dict[tuple[object, ...], _Name] = {}


def abs_wave_integral(
    antiderivative: object,
    rates: object,
    by: object,
    wave: object,
    start: object,
    end: object,
    factor: object = 1,
) -> Unknown:
    """The integral from `start` to `end` of `factor * |wave|`, split where the wave changes sign.

        integral_a^b factor(t) |sin t| dt        or        integral_a^b factor(t) |cos t| dt

    `wave` is `sin(t)` or `cos(t)` of the parameter `by`, which changes at the rate 1. `factor` is a
    polynomial in `sin(t)`, `cos(t)`, and fixed ordinary unknowns. With an `antiderivative` F, the
    program shows that F changes at `factor * wave`, which is the integrand where the wave is not
    below zero. The value is then worked out, and the checker works it out again:

    - **Both ends a half number of pi** (`0`, `pi_angle`, `2 * pi_angle`, `whole_turn(1)`, ...), at
      most sixteen turns apart and in order. The zeros of the wave are the multiples of pi for the
      sine and of pi/2 + pi n for the cosine, and the sign is fixed between them. The value is the
      sum over each quarter turn of the sign times the gain of F, with the sine and cosine of each
      multiple of pi/2 known exactly.
    - **Any ends allowed for the wave integral** (zero, one fixed ordinary angle, `whole_turn(k)`),
      where F is zero where the wave is, as `sin(t)**2 / 2` is for the sine. Then `|wave| * R`, for
      F = wave * R, has the integrand as its change away from the zeros, and does not jump at them,
      so it is the antiderivative: the value is `|wave(end)| R(end) - |wave(start)| R(start)`.

    With `antiderivative=None` this is a **window**: it has no value, and says only that it is this
    integral. The window rule gives it what it has: when the integrand is not below zero, as for
    `factor` a sum of even powers of waves, a window inside another has the smaller integral.
    """
    parameter = _formula(by)
    first, last = _formula(start), _formula(end)
    base, scale = _formula(wave), _formula(factor)
    if parameter is None or first is None or last is None or base is None or scale is None:
        raise ChemError(
            "abs_wave_integral takes formulas for the parameter, wave, factor, and ends"
        )
    name = _alone(parameter)
    if name is None or not _is_ordinary_name(name):
        raise ChemError(f"the integral is over one unknown, such as u, and not {parameter}")
    cause = _alone(base)
    angle = None if cause is None else cause.wave_angle
    if (
        cause is None
        or cause.trig is None
        or angle is None
        or angle.below
        or angle.top != {((name.number, 1),): Fraction(1)}
    ):
        raise ChemError(f"the wave has to be sin({name.text}) or cos({name.text}), and not {wave}")
    kind = cause.trig
    if scale.dimension != _PLAIN or not _is_wave_coefficient(scale, name):
        raise ChemError("the factor has to be a polynomial in sin(t), cos(t), and fixed unknowns")
    changing = _rates(rates)
    if set(changing) != {name.number} or not _is_rate_one(changing[name.number]):
        raise ChemError(f"the only rate is that the parameter {name.text} changes at the rate 1")
    for one, word in ((first, "start"), (last, "end")):
        if one.dimension != _PLAIN or not (_is_wave_end(one, name) or _pi_units(one) is not None):
            raise ChemError(
                f"the {word} of this integral has to be 0, one fixed angle, whole_turn(k), "
                "or a half number of pi"
            )
    formula = None if antiderivative is None else _formula(antiderivative)
    if antiderivative is not None and formula is None:
        raise ChemError("the antiderivative has to be a formula, or None for a window")
    signed = scale * base
    value: Unknown | None = None
    if formula is not None:
        if formula.dimension != _PLAIN or not _is_wave_coefficient(formula, name):
            raise ChemError(
                "the antiderivative has to be a polynomial in sin(t), cos(t), and fixed unknowns"
            )
        gap = formula.change(changing) - signed
        if gap.top or gap.below:
            raise ChemError(
                f"the antiderivative does not change at factor * {wave}: it changes at "
                f"{formula.change(changing)}"
            )
        low, high = _pi_units(first), _pi_units(last)
        if low is not None and high is not None:
            value = _split_value(formula, name, kind, low, high)
        else:
            value = _closed_value(formula, name, kind, first, last)
        if value.below:
            raise ChemError("the value of the integral is not a polynomial")
    text = (
        f"integral of {_text(scale.top)} * |{_text(base.top)}| by {name.text}"
        if scale.top != {ONE: Fraction(1)}
        else f"integral of |{_text(base.top)}| by {name.text}"
    )
    key = (
        kind,
        _key(scale.top),
        None if formula is None else _key(formula.top),
        name.number,
        _key(first.top),
        _key(last.top),
    )
    with _new_names:
        found = _window_names.get(key)
    if found is None:
        found = _named(
            text,
            _PLAIN,
            integral=_Integral(
                of=signed.top,
                antiderivative={} if formula is None else formula.top,
                rates=changing,
                by=name,
                at_from={name.number: first},
                at_to={name.number: last},
                value={} if value is None else value.top,
                wave=kind,
                factor=scale.top,
                opaque=formula is None,
            ),
        )
        with _new_names:
            found = _window_names.setdefault(key, found)
    return Unknown({((found.number, 1),): Fraction(1)}, {}, _PLAIN)


def _window_facts(names: Sequence[_Name], facts: Sequence[_Fact]) -> list[_Fact]:
    """What the window rule gives for integrals of the same integrand whose ends are in order.

    For ends c, a, b, d with c <= a <= b <= d known from what is given, and an integrand that is not
    below zero, the integral from a to b is at most that from c to d. Each order is a given fact, or
    the same formula on both sides.
    """
    wanted = [
        one
        for one in names
        if one.integral is not None
        and one.integral.wave
        and one.integral.factor is not None
        and _nonnegative_factor(one.integral.factor)
    ]
    found: list[_Fact] = []
    for inner in wanted:
        for outer in wanted:
            small, big = inner.integral, outer.integral
            assert small is not None and big is not None
            if inner is outer or (small.wave, _key(small.of), small.by.number) != (
                big.wave,
                _key(big.of),
                big.by.number,
            ):
                continue
            a, b = small.at_from[small.by.number].top, small.at_to[small.by.number].top
            c, d = big.at_from[big.by.number].top, big.at_to[big.by.number].top
            premises: list[_Fact | None] = []
            for gap in (add(a, c, -1), add(b, a, -1), add(d, b, -1)):
                gap = _written_out(gap)
                if not gap:
                    premises.append(None)
                    continue
                one = next((f for f in facts if _written_out(f.of) == gap), None)
                if one is None:
                    break
                premises.append(one)
            else:
                larger: Polynomial = {((outer.number, 1),): Fraction(1)}
                smaller: Polynomial = {((inner.number, 1),): Fraction(1)}
                found.append(
                    _Fact(
                        add(larger, smaller, -1), False, FromWindow(inner, outer, tuple(premises))
                    )
                )
    return found
