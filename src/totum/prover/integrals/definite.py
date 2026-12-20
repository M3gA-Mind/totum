"""The rules for definite integrals: `integral`, `integral_substitution`, and `by_parts`.

`integral` shows the value of the integral of a formula from its antiderivative, with the checks
that make that so: the end points, the limit at an end that is infinite, and the rate of what
changes inside. `integral_substitution` changes the variable and `by_parts` shows a value by
integration by parts, with the integral of what is left as a name.
"""

from totum.errors import ChemError
from fractions import Fraction
from totum.prover.core.unknowns import Unknown
from totum.prover.core.state import _Name
from totum.prover.core.state import _PLAIN
from totum.prover.core.unknowns import _all_names_in
from totum.prover.core.unknowns import _alone
from totum.prover.core.unknowns import _forgotten
from totum.prover.core.unknowns import _formula
from totum.prover.core.unknowns import _in_parts
from totum.prover.core.unknowns import _is_ordinary_name
from totum.prover.core.unknowns import _is_plain
from totum.prover.core.unknowns import _is_plain_zero
from totum.prover.core.unknowns import _is_unknown
from totum.prover.core.unknowns import _key
from totum.prover.core.unknowns import _mentions
from totum.prover.core.unknowns import _named
from totum.prover.core.state import _names
from totum.prover.core.state import _now
from totum.prover.motions.system import _rates
from totum.prover.core.substitution import _replaced
from totum.prover.core.unknowns import _said_of_forgotten
from totum.prover.core.unknowns import _text
from totum.prover.integrals.records import _Integral, _Open, _between_given, _has_e, _has_wave, _integrals, _is_entire, _is_exp_wave_polynomial, _is_rate_one, _is_wave_end, _is_wave_polynomial, _ordered_ends, _tail_limit, _valued_between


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
