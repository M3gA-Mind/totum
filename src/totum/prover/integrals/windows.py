"""Integrals of the absolute value of a wave over a window: `abs_wave_integral`.

`abs_wave_integral` shows the exact value of the integral of `|sin|` or `|cos|` of a
multiple of an angle over a window of whole quarter turns, splitting where the wave changes sign.
`_window_facts` gives the facts that the search may use for it.
"""

from totum.errors import ChemError
from fractions import Fraction
from totum.prover.proofs import FromWindow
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
from totum.prover.core.unknowns import _formula
from totum.prover.core.unknowns import _is_ordinary_name
from totum.prover.core.unknowns import _key
from totum.prover.core.arithmetic import _multiply
from totum.prover.core.unknowns import _named
from totum.prover.core.state import _names
from totum.prover.core.unknowns import _names_in
from totum.prover.core.state import _new_names
from totum.prover.motions.system import _rates
from totum.prover.core.substitution import _replaced
from totum.prover.core.unknowns import _text
from totum.prover.core.arithmetic import _written_out
from totum.prover.polynomials import add
from totum.prover.core.waves import pi_angle
from totum.prover.core.waves import wave
from totum.prover.integrals.records import _Integral, _is_rate_one, _is_wave_end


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
