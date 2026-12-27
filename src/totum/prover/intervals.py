"""A polynomial that does not fall on an interval, the mean value theorem, and Taylor bounds.

`increases(F, by=u, start=a, end=b)` is the claim `F(b) - F(a) >= 0`. It is shown if `a <= b` is
shown here, and the rate of `F` by `u`, which is the derivative, is shown not to be below zero for
a `u` that is only known to be between `a` and `b`. `certificates/` checks that as the step
`increases`: see the docstring of `Run._increases` for why it is enough.

The mean value theorem and the Taylor bounds are not rules of their own. Each is a chain of such
claims. The bound on the derivative is not taken: it has to be shown for a `u` between the ends, by
the search that `show` uses, from what is given.

**What has to be trusted.** Only the step in `certificates/`. This module can lose a proof, and
it cannot make a false one: if it writes a claim that does not follow, the checker refuses it.
"""

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from math import factorial

from totum.errors import ChemError
from totum.prover.core.claims import Claim, _not_shown
from totum.prover.core.domains import _is_defined
from totum.prover.core.state import _now
from totum.prover.core.substitution import _replaced
from totum.prover.core.unknowns import (
    Unknown,
    _all_names_in,
    _alone,
    _formula,
    _is_ordinary_name,
    _is_plain_zero,
    _mentions,
    _named,
)
from totum.prover.polynomials import Monomial
from totum.prover.proofs import Proof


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
    seeds: tuple[Claim, Claim] | None = None
    outside: tuple[Claim, ...] = ()
    strict: bool = False


def _is_smooth(formula: Unknown) -> bool:
    """Whether a formula is made of unknowns, the exact pi, waves, roots, division, e to a power,
    and logs, only.

    These are the atoms that `increases` in the second checker has a rate for. Where a root, a
    denominator or a log is, the proof of the rate has to show that it has a value inside the
    interval. What e to a power and a log are of is looked into, as `_all_names_in` does.
    """
    return all(
        _is_ordinary_name(name)
        or name.pi_symbol
        or name.trig is not None
        or name.analytic is not None
        or name.square is not None
        or name.exp is not None
        or name.log is not None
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
        or name.analytic is not None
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


_NOT_SMOOTH = (
    "the {} has to be made of unknowns, pi, waves, roots, division, e to a power, and logs"
)


def _at_end(formula: Unknown, runner: int, end: Unknown) -> Unknown:
    """A formula where the unknown that runs is at an end of the interval, or at another point.

    e to a power and a log are made again there, as the second checker makes them. A log needs
    what it is the log of to be shown above zero at that point, from what is given here.
    """
    return _replaced(formula, {runner: end}, True)


def _asked(hint: Callable[[Unknown], object], place: Unknown) -> tuple[object, Proof | None]:
    """What a help that is a function says of `place`, and the proof that it found for that.

    The help may show what it returns, as `show(claim, using=[...])` with a theorem does, which a
    search of the claim alone would not find. That proof is kept if all that it rests on is given
    now, was shown with a reason (as a theorem used), or is something that the help showed
    before. A proof that rests on more, such as on what
    the help only took for true inside a `with given(...)`, is not kept: it is not a proof here.
    """
    seen: list[tuple[Claim, Proof]] = []
    before, _now.proved = _now.proved, seen
    try:
        made = hint(place)
    finally:
        _now.proved = before
    kept: list[Claim] = []
    found = None
    for claim, proof in seen:
        if all(
            rest.shown_by is not None
            or any(one is rest or one.same_as is rest for one in (*_now.given, *kept))
            for rest in proof.given
        ):
            kept.append(claim)
            if claim is made:
                found = proof
    return made, found


class Increasing(Claim):
    """The claim `F(end) - F(start) >= 0`, or `> 0` in strict mode."""

    __slots__ = ("at_end", "end", "poly", "runner", "start", "strict", "using")

    def __init__(
        self,
        poly: Unknown,
        runner: Unknown,
        start: Unknown,
        end: Unknown,
        using: Sequence[object] = (),
        at_end: Sequence[Callable[[Unknown], object]] = (),
        strict: bool = False,
    ) -> None:
        """Say what is shown: `poly` at `end`, less `poly` at `start`, is not below zero.

        `at_end` are helps that are functions of the runner, which are asked about the end itself,
        as no claim above shows them there: that a root there is above zero, say. Each is shown
        from what is given where the claim is asked, and is then given to the question whether
        the claim has a value at its ends. One that is not shown is left out: it is a help.
        """
        name = _alone(runner)
        assert name is not None
        if poly.below and any(len(e.top) > 1 for e in (start, end)):
            # The second checker rebuilds one over something at an end as the atom of the same
            # formula there, from the table of atoms only, so a sum at an end is refused here, as
            # there (ADR 50). A wave it makes by the laws of waves (ADR 57).
            raise ChemError(
                "an end of an interval, for a formula that divides, has to be one term, as the "
                "second checker finds what is rebuilt there only as it is written"
            )
        gap = _at_end(poly, name.number, end) - _at_end(poly, name.number, start)
        super().__init__(gap, ">" if strict else ">=")
        self.poly, self.runner, self.start, self.end = poly, runner, start, end
        self.strict = strict
        self.using = tuple(using)
        self.at_end = tuple(at_end)

    def proof(self, hints: Sequence[object] = (), quickly: bool = False) -> Proof | None:
        """A proof, if the ends are in order here and the rate is shown not to be below zero."""
        name = _alone(self.runner)
        assert name is not None
        # What is said of the end by a help is shown here, from what is given here, and given on: a
        # claim that is not shown is not used. Only then is it asked whether the ends have a value.
        held = _now.given[:]
        try:
            # In order, so that a help may rest on the one before it, as `using` does.
            for hint in self.at_end:
                _now.given.extend(self._shown_at_end(hint))
            if not _is_defined(self.of):
                return None
            return self._proof_with_ends(hints)
        finally:
            _now.given[:] = held

    def _shown_at_end(self, hint: Callable[[Unknown], object]) -> list[Claim]:
        """What a help that is a function of the runner says of the end, if that is shown here.

        The help is called with the end and given what is given here, and not what was taken for
        true to write the claim. It may show what it returns, as `show(claim, using=[...])` with a
        theorem, which a search of the claim alone would not find: that proof is kept for it. Else
        the claim is shown as it is. A claim that is not shown is not used: it is a help.
        """
        made, found = _asked(hint, self.end)
        if not isinstance(made, Claim):
            return []
        if found is None and _is_defined(made.of):
            found = made.proof()
        return [] if found is None else [made.once_shown(found)]

    def _proof_with_ends(self, hints: Sequence[object]) -> Proof | None:
        """The proof, once the ends are known to have a value."""
        name = _alone(self.runner)
        assert name is not None
        ordered = Claim(self.end - self.start, ">" if self.strict else ">=").proof()
        if ordered is None:
            return None
        outside = tuple(claim for claim in _now.given if not _mentions(claim.of, {name.number}))
        low = Claim(self.runner - self.start, ">=")
        high = Claim(self.end - self.runner, ">=")
        one = _formula(1)
        assert one is not None
        saved, running = _now.given[:], _now.running
        try:
            # Inside, only the two ends of the runner and what says nothing of it are given, and
            # the runner runs, so that no premise about it is read there.
            _now.given[:] = [low, high, *outside]
            _now.running = running | {name.number}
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
                elif callable(hint):
                    # A help that is a function of the runner: asked here, of this runner, so that
                    # what it shows is shown from what is given here and not what was taken for
                    # true to write the claim.
                    made, shown = _asked(hint, self.runner)
                    if isinstance(made, Claim):
                        if shown is None:
                            shown = made.proof() if _is_defined(made.of) else None
                        if shown is None:
                            raise _not_shown(made)
                        _now.given.append(made.once_shown(shown))
                else:
                    raise ChemError(
                        "an interval takes claims and formulas in `using`, not theorems"
                    )
            # The rate divides by a root, which has to be above zero for a runner between the ends.
            # So it is worked out here, where only the facts of that runner are given.
            rate = Claim(self.poly.change({name.number: one}), ">" if self.strict else ">=")
            inner = rate.proof(helpers)
            if inner is None:
                from totum.prover.monotone import term_by_term

                inner = term_by_term(rate, helpers)
        finally:
            _now.given[:], _now.running = saved, running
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
            strict=self.strict,
        )


def increases(
    antiderivative: object,
    by: object,
    start: object,
    end: object,
    using: Sequence[object] = (),
    strict: bool = False,
) -> Claim:
    """The claim that a polynomial `F` is not lower at `end` than at `start`, as `by` runs there.

        u = unknown("u")
        assert increases(u**3, by=u, start=0, end=2)

    It is shown if `start <= end` is shown here, and the change of `F` by `by` is shown not to be
        below zero for any `by` from `start` to `end`. Set `strict=True` to require a strictly
        positive rate and a strictly ordered interval, proving `F(end) > F(start)`. The proof of
        that may use what is given here,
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
        raise ChemError(_NOT_SMOOTH.format("antiderivative"))
    name = _alone(runner)
    assert name is not None
    if not isinstance(strict, bool):
        raise ChemError("strict is True or False")
    return Increasing(
        poly, runner, _end(start, runner, "start"), _end(end, runner, "end"), using, strict=strict
    )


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


def _automatic_bound(rate: Unknown, runner: Unknown, start: Unknown, end: Unknown) -> Unknown:
    """A conservative polynomial bound from the sum of absolute monomials."""
    if rate.below:
        raise ChemError("cannot find a Taylor bound automatically for a formula with division")
    name = _alone(runner)
    assert name is not None
    start_radius = (
        start
        if Claim(start, ">=").proof() is not None
        else -start
        if Claim(-start, ">=").proof() is not None
        else (start**2).square_root()
    )
    end_radius = (
        end
        if Claim(end, ">=").proof() is not None
        else -end
        if Claim(-end, ">=").proof() is not None
        else (end**2).square_root()
    )
    radius = start_radius + end_radius
    grouped: dict[int, dict[Monomial, Fraction]] = {}
    for monomial, coefficient in rate.top.items():
        powers = dict(monomial)
        power = powers.pop(name.number, 0)
        rest = tuple(sorted(powers.items()))
        part = grouped.setdefault(power, {})
        part[rest] = part.get(rest, Fraction(0)) + coefficient
    total = _formula(0)
    assert total is not None
    for power, terms in grouped.items():
        dimension = tuple(
            a - power * b for a, b in zip(rate.dimension, runner.dimension, strict=True)
        )
        coefficient_formula = Unknown(terms, {}, dimension)
        absolute = (coefficient_formula**2).square_root()
        total += absolute * radius**power
    return total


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
        raise ChemError(_NOT_SMOOTH.format("function"))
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
    bound: object = None,
    using: Sequence[object] = (),
) -> list[Claim]:
    """Two claims, that give `|f(end) - T(end)| <= bound * |end - at|^(order + 1) / (order + 1)!`.

    `T` is the Taylor polynomial of `f` at `at`, of degree `order`, and `f` is a formula in
    `by`. A claim in `using` is about one unknown, but each order has a runner of its own, so an
    item of `using` may also be a function of the runner, `lambda w: P(w) > 0`: it is called with
    the runner of each order, and its claim is shown inside, with the runners of the orders above.
    It is also asked of `end`, for the top claim. What it shows with theorems counts, if it rests on
    what is given there. It is not asked of `at`: give what it needs there.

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
        raise ChemError(_NOT_SMOOTH.format("function"))
    low, last = _end(at, runner, "point"), _end(end, runner, "end")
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
    big = (
        _automatic_bound(slopes[-1], runner, low, last)
        if bound is None
        else _bound(bound, runner, "bound")
    )

    def at_point(formula: Unknown, place: Unknown) -> Unknown:
        return _at_end(formula, name.number, place)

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
                helpers.append(one)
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
            # The end of the top claim is not a runner, so no claim above shows a help there. The
            # end of a claim below is the runner above, where its help is shown already.
            ends: list[Callable[[Unknown], object]] = (
                [one for one in using if callable(one)] if level == 0 else []
            )
            return Increasing(shape, runner_here, low, place, helpers, ends)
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
        raise ChemError(_NOT_SMOOTH.format("function"))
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
        return _replaced(formula, put, True)
    finally:
        _now.given[:] = held


__all__ = ["Increase", "Increasing", "along_segment", "increases", "mean_value", "taylor_bound"]
