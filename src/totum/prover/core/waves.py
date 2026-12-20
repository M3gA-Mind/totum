"""Sines, cosines, and functions known by name: `wave`, `angle`, `analytic`, and `exact_log`.

An angle is a sum of unknown angles with shares of a half turn. The sine and cosine of each angle
are two names that point at each other, so that `sin^2 + cos^2 = 1` is already a fact. This
module has the addition laws for the wave of a sum or a multiple (at most `_MAX_WAVE_TERMS`
angles), the exact values at multiples of a half turn, `pi_angle`, and the analytic functions that
are kept as names (`atan`, `erf_integral`, `gamma`). `Unknown` calls `_wave_change`,
`_analytic_slope`, and `pi_angle` for rates and for the product with `pi`, and imports them where
it does, as this module imports `Unknown`.
"""

from collections.abc import Mapping
from copy import copy
from fractions import Fraction

from totum.checking.evidence import note
from totum.errors import ChemError
from totum.numbers.units import OwnArithmetic, as_quantity
from totum.prover.core import state
from totum.prover.core.arithmetic import _NO_PARTS
from totum.prover.core.constructors import _plain_name_or_refuse, unknown
from totum.prover.core.state import (
    _PLAIN,
    _analytics,
    _Name,
    _names,
    _new_waves,
    _opaque_forms,
    _wave_angles,
    _waves,
    _whole_turn_names,
)
from totum.prover.core.unknowns import (
    Unknown,
    _alone,
    _formula,
    _in_parts,
    _is_shown,
    _key,
    _named,
    _one,
    _text,
)
from totum.prover.polynomials import Polynomial, constant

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
            # A name, not an import of the value: `arithmetic._has_waves` reads it from `state`.
            state._any_waves = True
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
