"""A polynomial that does not fall on an interval, the mean value theorem, and Taylor bounds.

`increases(F, by=u, start=a, end=b)` is the claim `F(b) - F(a) >= 0`. It is shown if `a <= b` is
shown here, and the rate of `F` by `u`, which is the derivative, is shown not to be below zero for
a `u` that is only known to be between `a` and `b`. `certificates.py` checks that as the step
`increases`: see the docstring of `Run._increases` for why it is enough.

The mean value theorem and the Taylor bounds are not rules of their own. Each is a chain of such
claims. The bound on the derivative is not taken: it has to be shown for a `u` between the ends, by
the search that `show` uses, from what is given.

**What has to be trusted.** Only the step in `certificates.py`. This module can lose a proof, and
it cannot make a false one: if it writes a claim that does not follow, the checker refuses it.
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from math import factorial

from chemlean.errors import ChemError
from chemlean.polynomials import Monomial
from chemlean.prover import (
    Claim,
    Proof,
    Unknown,
    _all_names_in,
    _alone,
    _formula,
    _is_defined,
    _is_ordinary_name,
    _is_plain_zero,
    _mentions,
    _named,
    _not_shown,
    _now,
    _replaced,
    is_one_wave,
)


@dataclass(frozen=True, eq=False)
class Increase(Proof):
    """A claim `F(end) - F(start) >= 0`, from a rate that is not below zero between the ends.

    `ordered` shows that `start` is not above `end`. `inner` shows the rate, with `given` of its
    own: two claims that the runner `variable` is not below `start` and not above `end`, then
    what is outside that says nothing of the runner (`outside`), then what was shown inside.
    """

    variable: object = None
    start: Unknown | None = None
    end: Unknown | None = None
    of: Unknown | None = None
    ordered: Proof | None = None
    inner: Proof | None = None
    seeds: "tuple[Claim, Claim] | None" = None
    outside: "tuple[Claim, ...]" = ()


def _is_smooth(formula: Unknown) -> bool:
    """Whether a formula is made of unknowns, the exact pi, waves, roots, and division, only.

    These are the atoms that `increases` in the second checker has a rate for. Where a root or a
    denominator is, the proof of the rate has to show that it has a value inside the interval.
    """
    return all(
        _is_ordinary_name(name)
        or name.pi_symbol
        or name.trig is not None
        or name.square is not None
        for name in _all_names_in(formula.top, *(key.base for key in formula.below))
    )


def _is_constant_formula(formula: Unknown) -> bool:
    """Whether it is a polynomial in unknowns and the exact pi, which an end of an interval is."""
    return not formula.below and all(
        _is_ordinary_name(name) or name.pi_symbol for name in _all_names_in(formula.top)
    )


def _runner(by: object) -> Unknown:
    one = _formula(by)
    name = None if one is None else _alone(one)
    if (
        one is None
        or name is None
        or name.square is not None
        or name.inverse is not None
        or name.integral is not None
        or name.trig is not None
        or name.whole
        or name.whole_turn
        or name.pi_symbol
    ):
        raise ChemError(f"it runs over one unknown, such as u, and not {by}")
    if name.above is not None:
        raise ChemError(f"{name.text} is above a bound, so it cannot run over an interval")
    return one


def _end(value: object, runner: Unknown, word: str) -> Unknown:
    formula = _formula(value)
    if formula is None or not _is_constant_formula(formula):
        raise ChemError(f"the {word} of an interval has to be a polynomial in unknowns and pi")
    name = _alone(runner)
    assert name is not None
    if _mentions(formula, {name.number}):
        raise ChemError(f"the {word} of an interval may not be about {name.text}, which runs")
    if formula.dimension != name.dimension and not _is_plain_zero(formula):
        raise ChemError(f"the {word} of the interval has another unit than {name.text}")
    return formula


class Increasing(Claim):
    """The claim `F(end) - F(start) >= 0`, whose proof is that `F` does not fall between."""

    __slots__ = ("end", "poly", "runner", "start", "using")

    def __init__(
        self,
        poly: Unknown,
        runner: Unknown,
        start: Unknown,
        end: Unknown,
        using: Sequence[object] = (),
    ) -> None:
        """Say what is shown: `poly` at `end`, less `poly` at `start`, is not below zero."""
        name = _alone(runner)
        assert name is not None
        if (poly.below or any(n.trig is not None for n in _all_names_in(poly.top))) and any(
            len(e.top) > 1 for e in (start, end)
        ):
            # The second checker rebuilds a wave, root or inverse at an end from the table of atoms
            # only. It has no addition law, so a sum at an end is refused here, as there (ADR 50).
            raise ChemError(
                "an end of an interval, for a formula with waves, roots or division, has to be "
                "one term, as the second checker has no addition law for the angle there"
            )
        for wave in _all_names_in(poly.top):
            if wave.wave_angle is None:
                continue
            for at in (start, end):
                if not is_one_wave(_replaced(wave.wave_angle, {name.number: at})):
                    # The prover writes `sin(2 a)` with the waves of `a`. The second checker
                    # makes the wave of an end as one atom of that end, and has no law for more.
                    raise ChemError(
                        "an end of an interval, for a formula with waves, cannot be the opposite "
                        "of an angle or a multiple of one, such as -a or 2 * a: the wave there "
                        "is made of the waves of a, and the second checker has no law for that "
                        "at an end. Give the end a name of its own"
                    )
        gap = _replaced(poly, {name.number: end}) - _replaced(poly, {name.number: start})
        super().__init__(gap, ">=")
        self.poly, self.runner, self.start, self.end = poly, runner, start, end
        self.using = tuple(using)

    def proof(self, hints: Sequence[object] = (), quickly: bool = False) -> Proof | None:
        """A proof, if the ends are in order here and the rate is shown not to be below zero."""
        name = _alone(self.runner)
        assert name is not None
        if not _is_defined(self.of):
            return None
        ordered = Claim(self.end - self.start, ">=").proof()
        if ordered is None:
            return None
        outside = tuple(claim for claim in _now.given if not _mentions(claim.of, {name.number}))
        low = Claim(self.runner - self.start, ">=")
        high = Claim(self.end - self.runner, ">=")
        one = _formula(1)
        assert one is not None
        saved = _now.given[:]
        try:
            # Inside, only the two ends of the runner and what says nothing of it are given.
            _now.given[:] = [low, high, *outside]
            helpers: list[Mapping[Monomial, Fraction]] = [
                hint for hint in hints if isinstance(hint, dict)
            ]
            for hint in self.using:
                if isinstance(hint, Unknown):
                    helpers.append(hint.top)
                elif isinstance(hint, Claim):
                    shown = hint.proof()
                    if shown is None:
                        raise _not_shown(hint)
                    _now.given.append(hint.once_shown(shown))
                else:
                    raise ChemError(
                        "an interval takes claims and formulas in `using`, not theorems"
                    )
            # The rate divides by a root, which has to be above zero for a runner between the ends.
            # So it is worked out here, where only the facts of that runner are given.
            rate = Claim(self.poly.change({name.number: one}), ">=")
            inner = rate.proof(helpers)
            if inner is None:
                from chemlean.monotone import term_by_term

                inner = term_by_term(rate, helpers)
        finally:
            _now.given[:] = saved
        if inner is None:
            return None
        return Increase(
            self,
            tuple(saved),
            variable=self.runner,
            start=self.start,
            end=self.end,
            of=self.poly,
            ordered=ordered,
            inner=inner,
            seeds=(low, high),
            outside=outside,
        )


def increases(
    antiderivative: object,
    by: object,
    start: object,
    end: object,
    using: Sequence[object] = (),
) -> Claim:
    """The claim that a polynomial `F` is not lower at `end` than at `start`, as `by` runs there.

        u = unknown("u")
        assert increases(u**3, by=u, start=0, end=2)

    It is shown if `start <= end` is shown here, and the change of `F` by `by` is shown not to be
    below zero for any `by` from `start` to `end`. The proof of that may use what is given here,
    `start <= by`, and `by <= end`, and claims and formulas in `using`, as `show` does. It may not
    use what is given of `by` itself, as `by` is any number between the ends.

    `F` is a polynomial in unknowns, and so are the ends, which may not be about `by`. This is the
    mean value theorem for a polynomial, in the form that it is used: a rate that is not below zero
    on an interval gives a value that does not fall. Use it in `show(..., using=[...])`, or as the
    claim of a `show`.
    """
    runner = _runner(by)
    poly = _formula(antiderivative)
    if poly is None or not _is_smooth(poly):
        raise ChemError(
            "the antiderivative has to be made of unknowns, pi, waves, roots, and division"
        )
    name = _alone(runner)
    assert name is not None
    return Increasing(poly, runner, _end(start, runner, "start"), _end(end, runner, "end"), using)


def _fresh(like: Unknown, word: str) -> Unknown:
    """A new unknown that has the unit of another, to run over an interval."""
    name = _alone(like)
    assert name is not None
    cases = _now.cases
    made = (
        cases.name(f"{word}", name.dimension, None)
        if cases
        else _named(f"{word}", name.dimension, None)
    )
    return Unknown({((made.number, 1),): Fraction(1)}, {}, name.dimension)


def _bound(value: object, runner: Unknown, word: str) -> Unknown:
    formula = _formula(value)
    name = _alone(runner)
    assert name is not None
    if formula is None or not _is_smooth(formula):
        raise ChemError(f"the {word} has to be made of unknowns, pi, waves, roots, and division")
    if _mentions(formula, {name.number}):
        raise ChemError(f"the {word} may not be about {name.text}, which runs")
    return formula


def mean_value(
    f: object,
    by: object,
    start: object,
    end: object,
    lower: object = None,
    upper: object = None,
    using: Sequence[object] = (),
) -> list[Claim]:
    """The mean value theorem as an inequality, for a polynomial `f` of `by`, as claims.

    If `lower <= f'` on the interval, then `lower * (end - start) <= f(end) - f(start)`. If
    `f' <= upper` there, then `f(end) - f(start) <= upper * (end - start)`. The claims are in that
    order, for those that are given. Each is shown if `start <= end` is, and the bound on the
    derivative is shown for a `by` between the ends, from what is given and `using`:

        u, m = unknown("u"), unknown("m", above=0)
        with given(m >= 1):
            assert all(mean_value(u**3 + m * u, by=u, start=0, end=2, lower=m))

    `lower` and `upper` may not be about `by`.
    """
    runner = _runner(by)
    poly = _formula(f)
    if poly is None or not _is_smooth(poly):
        raise ChemError("the function has to be made of unknowns, pi, waves, roots, and division")
    if lower is None and upper is None:
        raise ChemError("give a `lower` or an `upper` bound for the derivative")
    first, last = _end(start, runner, "start"), _end(end, runner, "end")
    claims: list[Claim] = []
    if lower is not None:
        claims.append(
            Increasing(
                poly - _bound(lower, runner, "lower bound") * runner, runner, first, last, using
            )
        )
    if upper is not None:
        claims.append(
            Increasing(
                _bound(upper, runner, "upper bound") * runner - poly, runner, first, last, using
            )
        )
    return claims


def taylor_bound(
    f: object,
    by: object,
    at: object,
    end: object,
    order: int,
    bound: object,
    using: Sequence[object] = (),
) -> list[Claim]:
    """Two claims, that give `|f(end) - T(end)| <= bound * |end - at|^(order + 1) / (order + 1)!`.

    `T` is the Taylor polynomial of `f` at `at`, of degree `order`, and `f` is a formula in
    `by`. A claim in `using` is about one unknown, but each order has a runner of its own, so an
    item of `using` may also be a function of the runner, `lambda w: P(w) > 0`: it is called with
    the runner of each order, and its claim is shown inside, with the runners of the orders above.

    The claims are `bound * (end - at)^(order + 1) / (order + 1)! - (f(end) - T(end)) >= 0`
    and the same with `+`. They need `at <= end`. The bound is on the derivative of order
    `order + 1`, and it is not taken: it has to be shown, for a `by` between `at` and `end`, that
    `-bound <= f^(order + 1) <= bound`, from what is given and `using`.

    Each claim is a chain of `increases`, one for each order, as the remainder of `f` is, by the
    same argument, the integral of the remainder of `f'`: the rate of one is the one before it.
    """
    if not isinstance(order, int) or isinstance(order, bool) or order < 0:
        raise ChemError("the order of a Taylor bound is a whole number, 0 or more")
    runner = _runner(by)
    poly = _formula(f)
    if poly is None or not _is_smooth(poly):
        raise ChemError("the function has to be made of unknowns, pi, waves, roots, and division")
    low, last = _end(at, runner, "point"), _end(end, runner, "end")
    big = _bound(bound, runner, "bound")
    name = _alone(runner)
    assert name is not None
    slopes = [poly]
    one = _formula(1)
    assert one is not None
    held = _now.given[:]
    # The derivatives divide by what the formula does, at a runner between the ends: that is taken
    # for true for the writing, as for each order below, and shown by the proof of each claim.
    _now.given.append(Claim(runner - low, ">="))
    _now.given.append(Claim(last - runner, ">="))
    _now.given.extend(
        made for one_ in using if callable(one_) and isinstance(made := one_(runner), Claim)
    )
    try:
        for _ in range(order + 1):
            slopes.append(slopes[-1].change({name.number: one}))
    finally:
        _now.given[:] = held

    def at_point(formula: Unknown, place: Unknown) -> Unknown:
        return _replaced(formula, {name.number: place})

    def remainder(level: int, place: Unknown) -> Unknown:
        """What is left of the derivative of this level, after its Taylor polynomial."""
        total = at_point(slopes[level], place)
        for step in range(order - level + 1):
            term = at_point(slopes[level + step], low) * (place - low) ** step
            total = total - term / factorial(step)
        return total

    def room(level: int, place: Unknown) -> Unknown:
        return big * (place - low) ** (order + 1 - level) / factorial(order + 1 - level)

    def chain(level: int, sign: int, place: Unknown) -> Claim:
        """The claim at this level, for the end `place`: `room - sign * remainder` is not below 0.

        Its rate by the runner is the same claim one level up, at the runner. At the last level the
        rate is `bound - sign * f^(order + 1)`, and that is left to be shown.
        """
        runner_here = _fresh(runner, f"{name.text}_{level}")
        # To write the formulas at the runner, what is divided by has to be above zero there. It is
        # taken so for the writing only, for a runner between the ends, which is where the claim
        # is about. The proof of the claim shows it, as the proof of the rate has these two facts
        # and what is given outside, and it is not a fact that the checker is given.
        held = _now.given[:]
        _now.given.append(Claim(runner_here - low, ">="))
        _now.given.append(Claim(place - runner_here, ">="))
        try:
            # A helper that is a function is for the runner of this level: it is called with it.
            # Its claim is shown inside, before the rest, so it too is taken for true for writing.
            helpers: list[object] = []
            for one in using:
                made = one(runner_here) if callable(one) else one
                helpers.append(made)
                if callable(one):
                    # Also at the end, which is a runner of an order above, or the end itself. There
                    # it is not shown inside: the claim that has this end is asked, where it is
                    # shown that nothing is divided by what could be zero at its end.
                    for claim in (made, one(place)):
                        if isinstance(claim, Claim):
                            _now.given.append(claim)
            shape = room(level, runner_here) - sign * remainder(level, runner_here)
            if level < order:
                helpers.append(chain(level + 1, sign, runner_here))
            return Increasing(shape, runner_here, low, place, helpers)
        finally:
            _now.given[:] = held

    claims = []
    for sign in (1, -1):
        claims.append(chain(0, sign, last))
    return claims


def along_segment(
    f: object, over: Sequence[object], start: Sequence[object], end: Sequence[object], by: object
) -> Unknown:
    """The formula `f` at the point `start + by * (end - start)`, as a formula of `by`.

    `over` lists the unknowns of `f` that are put in, `start` and `end` the two points, as lists of
    one value for each of them: `along_segment(f, [x, y], [a, b], [c, d], by=t)`. Then
    `mean_value`, `increases`, and `taylor_bound` of this formula, from 0 to 1, are the mean value
    theorem and the Taylor bounds of `f` between the two points. That is how a function of several
    unknowns is bounded by a bound on its rate along the segment, which is a function of one.

    What `f` divides by, and what it takes a root of, has to be above zero where it is put in. So
    for the writing of the formula only, `0 <= by <= 1` is taken for true. The claim that is then
    made about the formula shows it for each `by` from 0 to 1 itself: see `increases`.
    """
    runner = _runner(by)
    formula = _formula(f)
    if formula is None or not _is_smooth(formula):
        raise ChemError("the function has to be made of unknowns, pi, waves, roots, and division")
    if not len(over) == len(start) == len(end):
        raise ChemError("give a start and an end for each unknown that is put in")
    name = _alone(runner)
    assert name is not None
    put: dict[int, Unknown] = {}
    for key, first, last in zip(over, start, end, strict=True):
        one = _formula(key)
        which = None if one is None else _alone(one)
        if which is None or which.above is not None or which.number == name.number:
            raise ChemError(f"a point is given for unknowns without a bound, not for {key}")
        low, high = _formula(first), _formula(last)
        if low is None or high is None:
            raise ChemError(f"the two points have to give a value for {which.text}")
        for value in (low, high):
            if not _is_constant_formula(value) or _mentions(value, {name.number}):
                raise ChemError("the points are polynomials in unknowns, not about the parameter")
        put[which.number] = low + runner * (high - low)
    held = _now.given[:]
    _now.given.append(Claim(runner, ">="))
    _now.given.append(Claim(1 - runner, ">="))
    try:
        return _replaced(formula, put)
    finally:
        _now.given[:] = held


__all__ = ["Increase", "Increasing", "along_segment", "increases", "mean_value", "taylor_bound"]
