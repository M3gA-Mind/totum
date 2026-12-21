"""Certify a nonconstant orbit using a fixed point of a planar return map.

`periodic_orbit` follows a polynomial planar motion from a section interval with `orbits.py`, and
has `certificates/` check that it returns to the same interval after a transverse crossing.
"""

from collections.abc import Sequence
from dataclasses import replace
from fractions import Fraction

from totum.certificates import check
from totum.checking.evidence import keep_shown
from totum.errors import ChemError
from totum.motions.orbits import _follow, _read
from totum.prover import Claim, _alone, _formula, _is_ordinary_name, _itself, _names, _now, _rates
from totum.prover.witness.book import Book


def periodic_orbit(
    rates: object,
    *,
    section: object,
    level: int | Fraction,
    interval: Sequence[int | Fraction],
    within: object,
    direction: str = "increasing",
    digits: int = 8,
    bends: int = 3,
    steps: int = 10_000,
) -> bool:
    """Show that a nonconstant orbit returns to its exact start on a planar section.

    Fix one state variable at `level`, and give the closed interval for the other state
    variable. The field must be autonomous and polynomial, with just the two state variables.
    The section selects a transverse crossing within the time allowed, with the section
    coordinate crossing in the specified direction. The crossing need not be the first.
    """
    changing = _rates(rates)
    formula = _formula(section)
    axis = None if formula is None else _alone(formula)
    if formula is None or axis is None or len(changing) != 2 or axis.number not in changing:
        raise ChemError("`periodic_orbit` needs two state rates and one of their states as section")
    if (
        _now.given
        or any(not _is_ordinary_name(_names[n]) or _names[n].above is not None for n in changing)
        or any(
            rate.below or rate.needs or any(n not in changing for term in rate.top for n, _ in term)
            for rate in changing.values()
        )
    ):
        raise ChemError(
            "`periodic_orbit` needs autonomous polynomial rates on two unbounded states"
        )
    if (
        not isinstance(interval, list | tuple)
        or len(interval) != 2
        or any(type(n) not in (int, Fraction) for n in (level, *interval))
    ):
        raise ChemError("give an exact section level and two exact interval endpoints")
    low, high = map(Fraction, interval)
    if low >= high:
        raise ChemError("the section interval must have positive width")
    if direction not in ("increasing", "decreasing"):
        raise ChemError("the section direction is 'increasing' or 'decreasing'")
    along = _itself(_names[next(n for n in changing if n != axis.number)])
    normal = changing[axis.number]
    start = [formula == level, along >= low, along <= high]
    goal = [formula == level, normal > 0 if direction == "increasing" else normal < 0]
    assert all(isinstance(one, Claim) for one in [*start, *goal])
    motion = _read("periodic_orbit", rates, start, within, digits, bends, steps)
    shown = motion.shown(goal, [])
    path, _ = _follow(motion, shown, goal, [])
    shown = replace(
        shown,
        rule="periodic_orbit",
        path=path,
        section=(axis.number, Fraction(level), low, high),
    )
    book = Book()
    book.theorems.append({"name": "it", "file": "", "shows": [book.number(shown)]})
    if problems := check(book.data()).problems:
        raise ChemError(f"the return could not certify a periodic orbit ({problems[0]})")
    keep_shown(shown)
    return True
