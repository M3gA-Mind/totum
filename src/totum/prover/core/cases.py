"""Single cases: numbers for the unknowns that meet what is given, to see that a claim can fail.

A proof shows that a claim holds in every case, and one case where it does not is a refutation,
and the quickest way to say that a search is for nothing. `_a_case` looks for numbers that make
every claim of a list true, `_value` works a formula out at them, and `_spoken` writes the case in
a message. The case is exact, and is found with `Fraction` and not with floats.
"""

import random
from collections.abc import Iterator, Mapping, Sequence
from fractions import Fraction
from typing import TYPE_CHECKING

from totum.errors import ChemError
from totum.numbers.units import Quantity
from totum.prover.core.state import _Name, _names, _now
from totum.prover.core.unknowns import Unknown, _all_names_in
from totum.prover.polynomials import ONE, Monomial, Polynomial, take_out
from totum.prover.proofs import Proof

if TYPE_CHECKING:
    from totum.prover.core.claims import Claim
    from totum.prover.core.fields import Field, _Jet, _JetArguments


# --- Single cases, to see that something can be true. ---
_Case = dict[int, Fraction]


_HIGH_DEGREE = 4
"""The degree from which even the quick search is long, so that what is quicker goes first."""


_SIZES = [Fraction(n) for n in (1, 2, 3, 5, 10, 100, 1000)]


_SIZES += [1 / n for n in _SIZES[1:]]


def _read_from_the_case(name: _Name) -> bool:
    """Whether `_value` takes this name's number from the case itself, as it does for an unknown,
    a whole number, a field's value, and any other name that it does not work out from others."""
    return (
        name.opened is None
        and name.least is None
        and name.integral is None
        and name.exp is None
        and name.log is None
        and name.complex_rule is None
        and name.analytic is None
        and name.trig is None
        and not name.pi_symbol
        and not name.whole_turn
        and name.inverse is None
        and name.square is None
    )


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
    # A number of `same_for_all` is worked out from its formula, so what that is made of is drawn.
    # Once it is, the number is known: an equality such as `x == x0` can then settle x by it.
    worked = [name.number for name in involved if name.number in _now.formulas]
    known = frozenset(worked)
    if worked:
        formulas = [_now.formulas[number] for number in worked]
        involved = _all_names_in(
            *(a for c in claims for a in (c.of.top, *(key.base for key in c.of.below))),
            *about,
            *(a for one in formulas for a in (one.top, *(key.base for key in one.below))),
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
        and name.number not in _now.formulas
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
        if (
            all(_in_bounds(name, case[name.number]) for name in names)
            and _worked_out(case, worked)
            and _is_met(claims, case)
        ):
            yield case
    between = {name.number: _left_open(name, claims) for name in names}
    settled = _settled(claims, {name.number for name in names} | known, known)
    if settled or any(between.values()):
        for n in range(min(tries, 20)):
            case = {}
            for name in names:
                points = between[name.number]
                case[name.number] = points[n % len(points)] if points else drawn(name)
            if not _worked_out(case, worked):
                continue
            for x, by, rest in settled:
                if share := _at(by, case):
                    case[x] = -_at(rest, case) / share
            if (
                all(_in_bounds(name, case[name.number]) for name in names)
                and _keeps_whole(case)
                and _worked_out(case, worked)
                and _is_met(claims, case)
            ):
                yield case
    # Last, so every case the ways above find is still found first and reads as it did. Drawing the
    # names apart cannot meet claims that tie them together, and reading one name at a time cannot
    # either: `x + y == 5` with `x - y == 1` holds at one point, and brackets around the two leave a
    # thin band. Those are linear, so they are solved rather than searched for.
    equations = _linear_equations(claims, {name.number for name in names} | known)
    if not equations:
        return
    for _ in range(min(tries, 20)):
        drawn_now = {name.number: drawn(name) for name in names}
        if not _worked_out(drawn_now, worked):
            continue
        these = _with_known(equations, drawn_now, known)
        solved = None if these is None else _solved(these, drawn_now)
        if solved is None and not known:
            return  # The equations disagree, so no draw of the free names will meet them.
        if solved is None:
            continue  # They may disagree only for the numbers that this draw gave.
        case = {**drawn_now, **solved}
        if (
            all(_in_bounds(name, case[name.number]) for name in names)
            and _keeps_whole(case)
            and _worked_out(case, worked)
            and _is_met(claims, case)
        ):
            yield case


def _with_known(
    equations: Sequence[tuple[dict[int, Fraction], Fraction]], case: _Case, known: frozenset[int]
) -> list[tuple[dict[int, Fraction], Fraction]] | None:
    """The equations with the known numbers of a case put in, or None if one is then false."""
    found = []
    for coefficients, constant in equations:
        rest = {x: c for x, c in coefficients.items() if x not in known}
        constant += sum(c * case[x] for x, c in coefficients.items() if x in known)
        if rest:
            found.append((rest, constant))
        elif constant:
            return None
    return found


def _worked_out(case: _Case, numbers: Sequence[int]) -> bool:
    """Put in these numbers of `same_for_all`, which runs now, as their formulas are in this case.

    A formula is given while it runs, as `number == formula`, and no draw of the number apart
    from what it is made of would meet that. A formula with no value here leaves no case.
    """
    for number in numbers:
        try:
            value = _value(_now.formulas[number], case)
        except ChemError:
            return False
        if value.ball is not None:
            return False
        case[number] = value.value
    return True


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


def _settled(
    claims: Sequence[Claim], plain: set[int], known: frozenset[int] = frozenset()
) -> list[tuple[int, Polynomial, Polynomial]]:
    """Names that follow from the others by what is claimed to be equal.

    Each comes with what it is times in its equality, and with the rest of it: in a x + b == 0,
    x is - b / a. An equality about fewer names goes first, and no name is settled that an
    earlier one is about, as that one would then no longer hold. A name in `known` has its value
    before any is settled, so none is settled by an equality.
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
        once = [x for x in about - fixed - known if all(dict(m).get(x, 0) <= 1 for m in top)]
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
