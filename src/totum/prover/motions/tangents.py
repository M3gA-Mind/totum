"""Derivatives in the start: `tangent`, which adds to a motion how its state changes with its start.

The first variational equations of x' = f(x) are v' = Df(x) v, from v = d at the start. `tangent`
works them out by the chain rule (`Unknown.change`) and gives a `Tangent`, a `Motion` with the
rates of both. `joined`, `tells` and `goes` give it its meaning: each starts each tangent at its
direction, holds every unknown of the rates that has no rate, and writes the pairs into its
statement, where the second checker differentiates the rates again (`certificates/tangents.py`).
"""

from collections.abc import Sequence
from dataclasses import dataclass

from totum.errors import ChemError
from totum.prover.core.claims import Claim
from totum.prover.core.state import _Name
from totum.prover.core.unknowns import (
    Unknown,
    _all_names_in,
    _alone,
    _formula,
    _is_plain_zero,
    _mentions,
    _parts_of,
    _unknowns_in,
)
from totum.prover.motions.system import Motion, _rates, motion


@dataclass(frozen=True)
class Tangent(Motion):
    """A motion with derivatives in its start: for each pair (x, vx), vx' = Df(x) v along v.

    It is a `Motion` with the rates of both, and any word that takes rates takes it so. `joined`
    alone says what the tangents are: at each moment, how the state then changes with the start
    along `direction`, with all else as it was.
    """

    along: tuple[tuple[Unknown, Unknown], ...] = ()
    direction: tuple[Unknown, ...] = ()

    def starts(self) -> list[Claim]:
        """That each tangent starts at its part of the direction."""
        return [v == d for (_, v), d in zip(self.along, self.direction, strict=True)]

    def held(self) -> list[Unknown]:
        """The rates of the motion itself, and the direction: what has no rate in them is fixed."""
        tangents = {_number_of(v) for _, v in self.along}
        return [rate for state, rate in self.rates if _number_of(state) not in tangents] + list(
            self.direction
        )


def _in_the_start(rates: object) -> tuple[list[Claim], tuple[tuple[int, int, Unknown], ...]]:
    """For rates that are a `Tangent`: that each tangent starts at its direction, and the pairs
    that a statement writes. For any other rates, nothing. `tells` and `goes` take a tangent as
    `joined` does: the start says where each tangent begins, and the words say what it is."""
    if not isinstance(rates, Tangent):
        return [], ()
    pairs = tuple(
        (_number_of(x), _number_of(v), d)
        for (x, v), d in zip(rates.along, rates.direction, strict=True)
    )
    return rates.starts(), pairs


def _number_of(one: Unknown) -> int:
    name = _alone(one)
    assert name is not None
    return name.number


_NOT_SMOOTH = (
    "a derivative in the start needs rates made of sums, products, roots, one over, waves, e, "
    "logs, atan, erf, and Gamma"
)


def _smooth(name: _Name) -> bool:
    """Whether a name is of a kind that the second checker differentiates (`_is_smooth`)."""
    return (
        name.integral is None
        and name.opened is None
        and name.least is None
        and name.jet is None
        and name.complex_rule is None
        and name.box_root is None
        and not name.whole
        and not name.whole_turn
    )


def _inside_a_root(name: _Name, numbers: set[int]) -> bool:
    """Whether one of these unknowns is inside a root, a log, atan or Gamma that this name is.

    The derivative of such a name needs one over the root, one over what the log is of, or another
    atom. Along a tangent that atom is in the rates of the tangent. Along an unknown that has none,
    nothing puts it there, and the checker would not know that it has a value.
    """
    inside = [
        name.square,
        name.log,
        name.analytic_of if name.analytic in ("atan", "gamma", "gamma_prime") else None,
    ]
    return any(
        part is not None and any(one.number in numbers for one in _all_names_in(part))
        for part in inside
    )


def tangent(rates: object, along: Sequence[object], direction: Sequence[object]) -> Tangent:
    """Add to a motion how its state changes with its start, along a direction.

        q, w, u, z = unknown("q"), unknown("w"), unknown("u"), unknown("z")
        swing = tangent([(q, w), (w, -sin(q))], along=[(q, u), (w, z)], direction=[1, 0])

    `along` pairs each unknown x of the motion with a new unknown vx, and `direction` gives where
    each vx starts. The rate of vx is how the rate of x changes when each tracked y changes at vy,
    worked out by the chain rule: here u' = z and z' = -cos(q) u. These are the first variational
    equations.

    Pass it as the rates of `joined`, and of the theorems it joins. `joined` starts each vx at its
    direction, takes every unknown in the rates that has no rate as fixed, and says: at each
    moment, u, z are how q, w change with their start along (1, 0), at the same time after the
    start, with all else as it was. Any other word takes it as rates, and says nothing more.

    An unknown of the motion that is not in `along`, such as a clock, starts where it did. Its rate
    may not lean on one that is in `along`, and it may not be inside a root, a log, atan or Gamma.
    The rates have to be made of sums, products, roots, one over, waves, e, logs, atan, erf and
    Gamma, so that they have a derivative wherever they have a value and what that needs is in
    the rates. This is first order only: the state at a time, not at a moment that moves with the
    start, such as a return.
    """
    base = rates if isinstance(rates, Motion) else motion(rates)
    changing = _rates(base)
    if not changing:
        raise ChemError("a derivative in the start is of a motion: give its rates")
    pairs = list(along) if isinstance(along, list | tuple) else [along]
    turns = list(direction) if isinstance(direction, list | tuple) else [direction]
    if not pairs:
        raise ChemError("say which unknowns have a derivative in the start, as along=[(x, dx)]")
    if len(turns) != len(pairs):
        raise ChemError("give one number of the direction for each pair of `along`")
    states: list[tuple[Unknown, Unknown]] = []
    for pair in pairs:
        if not (isinstance(pair, tuple) and len(pair) == 2):
            raise ChemError("pair each unknown with its derivative in the start, as (x, dx)")
        x, v = pair
        if not (isinstance(x, Unknown) and isinstance(v, Unknown)):
            raise ChemError("pair each unknown with its derivative in the start, as (x, dx)")
        x_name, v_name = _alone(x), _alone(v)
        if x_name is None or v_name is None:
            raise ChemError(f"a derivative in the start pairs two single unknowns, not {x} and {v}")
        if x_name.number not in changing:
            raise ChemError(f"{x} has no rate in the motion, so it has no derivative in the start")
        if v_name.number in changing:
            raise ChemError(f"{v} has a rate in the motion; name a new unknown for the derivative")
        states.append((x, v))
    numbers = [_number_of(one) for pair in states for one in pair]
    if len(numbers) != len(set(numbers)):
        raise ChemError("a derivative in the start names an unknown twice")
    tracked = {_number_of(x) for x, _ in states}
    tangents = {_number_of(v) for _, v in states}
    others = set(changing) - tracked
    for number, rate in changing.items():
        if _mentions(rate, tangents):
            raise ChemError("the motion's rates may not have a derivative in the start in them")
        names = _all_names_in(*_parts_of(rate))
        if not all(_smooth(name) for name in names):
            raise ChemError(_NOT_SMOOTH)
        if any(_inside_a_root(name, others) for name in names):
            raise ChemError(
                "an unknown that the start does not move is inside a root, a log, atan or Gamma, "
                "so its derivative may need what the rates do not have; give it a derivative too"
            )
        if number in others and _mentions(rate, tracked):
            raise ChemError(
                "an unknown that the start does not move changes with one that it does; "
                "give it a derivative in the start too"
            )
    moving = tracked | tangents | others
    turned: list[Unknown] = []
    scale = None
    for (x, v), one in zip(states, turns, strict=True):
        d = _formula(one)
        if d is None:
            raise ChemError(f"a direction is a number or a formula, not {one!r}")
        if _mentions(d, moving) or any(name.number in moving for name in _unknowns_in([d])):
            raise ChemError(f"a direction is made of what never changes, and {d} changes")
        unit = tuple(a - b for a, b in zip(v.dimension, x.dimension, strict=True))
        if scale not in (None, unit):
            raise ChemError(
                "each derivative in the start has the unit of its unknown over one unit, the same "
                "for each pair"
            )
        scale = unit
        if d.dimension != v.dimension and not _is_plain_zero(d):
            raise ChemError(f"the direction for {v} has another unit than {v}")
        turned.append(d)
    chain = {_number_of(x): v for x, v in states}
    rates_of = list(base.rates)
    for x, v in states:
        rates_of.append((v, changing[_number_of(x)].change(chain)))
    _ask_no_more_than_the_motion(
        list(changing.values()), [rate for _, rate in rates_of[len(base.rates) :]]
    )
    return Tangent(tuple(rates_of), tuple(states), tuple(turned))


_MORE = (
    "the derivative of the rates divides by something, or has a root, a log or Gamma, that the "
    "motion's own rates do not have, so the motion of the derivatives could end before the motion "
    "does; write it into the motion's rates, as (1 + x**2) / sqrt(1 + x**2) for sqrt(1 + x**2)"
)


def _always_has_a_value(name: _Name) -> bool:
    """Whether a name has a value whatever is true: an unknown, pi, or a wave, e, atan or erf."""
    if name.square is not None or name.log is not None:
        return False
    return name.analytic is None or name.analytic in ("atan", "erf_integral")


def _ask_no_more_than_the_motion(motion_rates: list[Unknown], tangent_rates: list[Unknown]) -> None:
    """Refuse a tangent rate with a division, root, log or Gamma that the motion's rates lack.

    The checker asks the same: then the tangents have a value wherever the motion's rates do, and
    the motion of both goes on exactly as long as the motion does.
    """
    names = {name.number for rate in motion_rates for name in _all_names_in(*_parts_of(rate))}
    below = {tuple(sorted(key.base.items())) for rate in motion_rates for key in rate.below}
    for rate in tangent_rates:
        if any(tuple(sorted(key.base.items())) not in below for key in rate.below):
            raise ChemError(_MORE)
        for name in _all_names_in(*_parts_of(rate)):
            if name.number not in names and not _always_has_a_value(name):
                raise ChemError(_MORE)
