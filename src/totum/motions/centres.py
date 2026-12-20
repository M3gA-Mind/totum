"""A motion that starts at a regular singular point: `emerges`.

Some rates cannot be followed from where the motion begins. The equations of a star have a rate
with `r` below the line at the centre, and `m` and `p` there are 0 over 0. A motion from a place
near the centre needs the numbers there, and those come from a series at the centre.
`emerges` shows what such a series says: that there is one motion that is regular at the singular
point, that it is the series plus a remainder of a high power of the clock, and where that is at
the end of a short time.

**How.** Each unknown z that moves, but the clock, is written z = M + c^j u, with M the series,
c the clock, j a whole number, and u a number in a box. A motion is regular at the point if and
only if its u is a fixed point of the integral of what is left of the rates, once M and
c^j u are put in. That map keeps the box, and shrinks distances by less than one, so it has
one fixed point, and the remainder of each unknown is in a box.

**Nothing here is trusted.** It guesses the orders j and the boxes. `_check_emerges` in
`certificates/` puts the series into the rates again with whole numbers, and `emerges` is only
true once that has passed. So an error here can lose a proof, but not make one.
"""

import sys
from collections.abc import Sequence
from fractions import Fraction

from totum.certificates import Emergence, Interval, Refused, check
from totum.certificates.emerges import _ask_emerged, _bounds_of_numbers, _emerged, _end_of_emergence
from totum.certificates.formulas import _unknowns
from totum.checking.evidence import assume, keep_shown
from totum.errors import ChemError
from totum.motions.comebacks import _clock
from totum.motions.flows import _claims, _plain
from totum.numbers.units import Quantity
from totum.prover import (
    Claim,
    Unknown,
    _about_motion,
    _alone,
    _choices_hold,
    _formula,
    _itself,
    _listed,
    _Name,
    _names,
    _rates,
    _replaced,
    _said_of_fixed,
    _unknowns_in,
)
from totum.prover.witness.book import Book
from totum.prover.witness.paths import EmergencePath, enclosure_rates, motion_unknowns

_MOST_ROUNDS = 80
"""How many times the boxes are made again before it is given up."""
_NO_LIMIT = 1000
"""The order of an unknown whose rate the series has no error in: it is bound by the others."""


def emerges(
    rates: object,
    clock: object,
    series: object,
    until: object,
    goal: Sequence[object],
    remainders: object = (),
) -> bool:
    """Show where the one motion that is regular at a singular point is, a short time on.

        emerges(rates, clock=r, series=[(p, pc - a * r**2 / 2), (m, ...)], until=exact("0.01"),
                remainders=[(p, ep)], goal=[ep >= -low, ep <= high])

    `rates` is as for `reaches`, and `clock` is the unknown with the rate 1. It is 0 where the
    motion begins, which is where a rate has a denominator that is 0. `series` gives each other
    unknown that moves as a polynomial in the clock and in the unknowns that never change. It
    needs to be right to a power of the clock that leaves a remainder small enough for the rates:
    too short a series is refused, with the power that it lacks.

    It shows that there is one motion that is regular at the clock 0 and begins where the series
    does, each unknown of which is its series plus a power of the clock times a number in a box,
    and that it meets each claim of `goal` when the clock is `until`. `remainders` gives, for
    some of the unknowns, an unknown that stands for what is left of it over its series at that
    moment, so that the goal can bound it. An unknown that stands for a remainder is the one that
    a later `reaches` can start from, with `p == series + ep`, and a hand-over then shows that it
    does. The unknowns that never change are those that `given` bounds, and are in a box each.
    """
    changing = _rates(rates)
    _choices_hold("emerges", changing)
    timer = _clock(clock, changing)
    moving = {number: rate for number, rate in changing.items() if number != timer.number}
    if not moving:
        raise ChemError("nothing but the clock moves; say how each unknown changes")
    end = _end_of(until)
    series_of = _series(series, timer, moving)
    left = _remainders(remainders, moving, changing)
    goal_claims = _claims(_listed(goal, "goal", "claims"), "goal")
    fixed = [claim for claim in _given() if not _mentions_any(claim, changing)]
    zero = _constant(Fraction(0), timer)
    start = [Claim(_itself(timer), "==")]
    start += [
        Claim(_itself(_names[number]) - _replaced(of, {timer.number: zero}), "==")
        for number, of in series_of.items()
    ]
    at_end = _constant(end, timer)
    wanted = [Claim(_itself(timer) - at_end, "==")]
    for number, name in left.items():
        value = _replaced(series_of[number], {timer.number: at_end})
        wanted.append(Claim(_itself(_names[number]) - value - _itself(name), "=="))
    still = [
        one
        for one in motion_unknowns(
            [
                *changing.values(),
                *series_of.values(),
                *(c.of for c in (*start, *fixed, *wanted, *goal_claims)),
            ]
        )
        if one.number not in changing
    ]
    shown = _about_motion(
        "emerges", changing, still, fixed, start=start, goal=[*wanted, *goal_claims]
    )
    assume(_said_of_fixed(still), sys._getframe(1).f_code)
    path = _follow(shown, timer, end, series_of, left)
    shown = shown.__class__(**{**shown.__dict__, "path": path})
    book = Book()
    number = book.number(shown)
    book.theorems.append({"name": "it", "file": "", "shows": [number]})
    problems = check(book.data()).problems
    if problems:
        raise ChemError(
            f"the motion was followed from the singular point, but not closely enough to show "
            f"this ({problems[0]}); ask for claims that are less fine, or give a longer series"
        )
    keep_shown(shown)
    return True


def _name_of(value: object) -> _Name | None:
    """The unknown that a value is, or None."""
    formula = _formula(value)
    return None if formula is None else _alone(formula)


def _constant(number: Fraction, timer: _Name) -> Unknown:
    """A number in the unit of the clock, as a formula."""
    formula = _formula(Quantity(number, timer.dimension))
    assert formula is not None
    return formula


def _given() -> list[Claim]:
    from totum.prover import _now

    return list(_now.given)


def _mentions_any(claim: Claim, changing: dict[int, Unknown]) -> bool:
    return any(one.number in changing for one in _unknowns_in([claim.of]))


def _end_of(until: object) -> Fraction:
    time = _formula(until)
    if time is None or set(time.top) != {()} or time.below or time.top[()] <= 0:
        raise ChemError("`until` is where the clock stops: an exact number above zero")
    return time.top[()]


def _series(series: object, timer: _Name, moving: dict[int, Unknown]) -> dict[int, Unknown]:
    """The series of each unknown that moves, but the clock."""
    found: dict[int, Unknown] = {}
    for pair in _listed(series, "series", "pairs"):
        if not isinstance(pair, tuple | list) or len(pair) != 2:
            raise ChemError("`series` takes pairs: an unknown, and its series in the clock")
        name = _name_of(pair[0])
        of = _formula(pair[1])
        if name is None or name.number not in moving or of is None:
            raise ChemError(
                "`series` takes pairs of an unknown that moves, and its series in the clock"
            )
        if name.number in found:
            raise ChemError(f"{name.text} has two series")
        if not _plain(of):
            raise ChemError(f"the series of {name.text} has to be a polynomial, with no division")
        for one in _unknowns_in([of]):
            if one.number in moving:
                raise ChemError(
                    f"the series of {name.text} has {one.text} in it, and that moves. A series is "
                    "of the clock and of what never changes"
                )
        found[name.number] = of
    for number in moving:
        if number not in found:
            raise ChemError(
                f"give a series for {_names[number].text}, as in ({_names[number].text}, ...)"
            )
    return found


def _remainders(
    remainders: object, moving: dict[int, Unknown], changing: dict[int, Unknown]
) -> dict[int, _Name]:
    found: dict[int, _Name] = {}
    for pair in _listed(remainders, "remainders", "pairs"):
        if not isinstance(pair, tuple | list) or len(pair) != 2:
            raise ChemError("`remainders` takes pairs: an unknown, and what is left of it")
        one, rest = _name_of(pair[0]), _name_of(pair[1])
        if one is None or one.number not in moving or rest is None or rest.number in changing:
            raise ChemError(
                "`remainders` takes pairs of an unknown that moves, and one that never changes"
            )
        if one.number in found:
            raise ChemError(f"{one.text} has two remainders")
        found[one.number] = rest
    return found


def _follow(
    shown: object,
    timer: _Name,
    end: Fraction,
    series_of: dict[int, Unknown],
    left: dict[int, _Name],
) -> EmergencePath:
    """The orders and boxes, for the certificate to check."""
    table, rates = enclosure_rates(shown)  # type: ignore[arg-type]
    atom = {number: table.name(_names[number]) for number in (*series_of, timer.number)}
    given = [(claim.kind, table.formula(claim.of)) for claim in shown.given]  # type: ignore[attr-defined]
    polynomials = {atom[n]: table.formula(of) for n, of in series_of.items()}
    remains = {atom[n]: table.name(name) for n, name in left.items()}
    fixed = {table.name(_names[n]) for n in shown.fixed}  # type: ignore[attr-defined]
    try:
        numbers = (
            (fixed | _unknowns(table.atoms, *rates.values())) - rates.keys() - set(remains.values())
        )
        box = _bounds_of_numbers(table.atoms, given, sorted(numbers))
        orders = _orders(table.atoms, rates, atom[timer.number], end, polynomials, box)
        boxes = _boxes(
            table.atoms, rates, atom[timer.number], end, polynomials, orders, remains, box
        )
    except Refused as why:
        raise ChemError(f"the motion cannot be followed from the singular point: {why}") from why
    inverse = {value: key for key, value in atom.items()}
    return EmergencePath(
        timer.number,
        end,
        series_of,
        {inverse[z]: j for z, j in orders.items()},
        {inverse[z]: b for z, b in boxes.items()},
        {n: name.number for n, name in left.items()},
    )


def _orders(
    atoms: Sequence[object],
    rates: dict[int, dict],  # type: ignore[type-arg]
    clock: int,
    end: Fraction,
    series: dict[int, dict],  # type: ignore[type-arg]
    box: dict[int, Interval],
) -> dict[int, int]:
    """The power of the clock that the remainder of each unknown starts at.

    It is one more than the power at which the series stops being right, and less where another
    unknown, whose remainder starts lower, pushes it lower.
    """
    zero = Fraction(0)
    orders = dict.fromkeys(series, _NO_LIMIT)
    tiny: Interval = (-Fraction(1, 2**40), Fraction(1, 2**40))
    first = _emerged(
        atoms,  # type: ignore[arg-type]
        rates,
        Emergence(
            clock, end, series, {z: _NO_LIMIT for z in series}, dict.fromkeys(series, tiny), {}
        ),
        box,
    )
    for z, (power, _) in first.images.items():
        if power is not None:
            orders[z] = power + 1
    for _ in range(len(series) + 20):
        again = _emerged(
            atoms,  # type: ignore[arg-type]
            rates,
            Emergence(clock, end, series, orders, dict.fromkeys(series, tiny), {}),
            box,
        )
        changed = False
        for (z, w), (power, _) in again.slopes.items():
            lower = power + orders[w] + 1
            if lower < orders[z]:
                orders[z], changed = lower, True
        if not changed:
            break
    del zero
    if any(j < 1 for j in orders.values()) or any(j >= _NO_LIMIT for j in orders.values()):
        raise Refused("a series is too short, or its rate leaves nothing to follow")
    return orders


def _rounded(number: Fraction, side: int) -> Fraction:
    """A number with four digits that is not above it (side -1) or not below it (side 1)."""
    if number == 0:
        return number
    size = 1
    while abs(number) * Fraction(10) ** size < 10**4:
        size += 1
    while abs(number) * Fraction(10) ** size >= 10**5:
        size -= 1
    scaled = number * Fraction(10) ** size
    whole = scaled.numerator // scaled.denominator
    if side > 0 and whole < scaled:
        whole += 1
    return Fraction(whole) / Fraction(10) ** size


def _boxes(
    atoms: Sequence[object],
    rates: dict[int, dict],  # type: ignore[type-arg]
    clock: int,
    end: Fraction,
    series: dict[int, dict],  # type: ignore[type-arg]
    orders: dict[int, int],
    remains: dict[int, int],
    box: dict[int, Interval],
) -> dict[int, tuple[Fraction, Fraction]]:
    """Boxes for what is left of each unknown, each a little wider than the image of the last."""
    tiny = Fraction(1, 2**80)
    boxes = {z: (-tiny, tiny) for z in series}
    why: Refused | None = None
    for _ in range(_MOST_ROUNDS):
        e = Emergence(clock, end, series, orders, boxes, remains)
        found = _emerged(atoms, rates, e, box)  # type: ignore[arg-type]
        try:
            _ask_emerged(e, found)
            return boxes
        except Refused as error:
            why = error
        wider = {}
        for z, (power, size) in found.images.items():
            reach = (Fraction(0), Fraction(0))
            if power is not None:
                h = power + 1 - orders[z]
                if h < 0:
                    raise Refused(
                        "the series is too short: what is left of its rate is of too low a power"
                    )
                scale = end**h / (power + 1)
                reach = (scale * size[0], scale * size[1])
                if h > 0:
                    reach = (min(reach[0], Fraction(0)), max(reach[1], Fraction(0)))
            pad = (reach[1] - reach[0]) / 8 + tiny
            wider[z] = (_rounded(reach[0] - pad, -1), _rounded(reach[1] + pad, 1))
        boxes = wider
    assert why is not None
    raise why


__all__ = ["_end_of_emergence", "emerges"]
