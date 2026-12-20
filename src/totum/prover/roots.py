"""A formula has exactly one root on an interval: `root_between`.

A claim about numbers says what is so for every number that meets what is given. It cannot say
that there is a number. `root_between` says that, for one thing only: that a formula `F` of an
unknown `u` comes to zero at one number `at`, between two ends, and at no other.

    F(start) <= 0,  F(end) >= 0,  and F rises by at least `rising_by` for each unit of u

where `rising_by` is above zero. Then `F` has a value at each number from `start` to `end`, and
is continuous there, as it has a rate. By the intermediate value theorem there is a root. For two
numbers `x < y` between the ends, the mean value theorem gives `F(y) - F(x) >= rising_by (y - x)`,
which is above zero, so there is no other.

**What is shown here, and what is trusted.** The things above are shown by the search that
`show` uses, as `increases` does it, and `certificates/rules_motion.py` checks them:
`_check_root`. That the root exists and is one is argued once, in the docstring of that check,
and not here. This module can lose a proof, and it cannot make a false one: `root_between` is
true only once the second checker has passed the statement, as for `encloses`.
"""

import sys
from collections.abc import Callable, Sequence
from fractions import Fraction

from totum.certificates import check
from totum.checking.evidence import assume, keep_shown
from totum.errors import ChemError
from totum.numbers.units import Quantity
from totum.prover.core.claims import Claim
from totum.prover.core.given import _new_number
from totum.prover.core.placement import _itself
from totum.prover.core.state import _now
from totum.prover.core.unknowns import Unknown, _alone, _formula, _mentions
from totum.prover.intervals import (
    _NOT_SMOOTH,
    Increasing,
    _at_end,
    _bound,
    _end,
    _is_smooth,
    _runner,
)
from totum.prover.motion import Rooted, Shown
from totum.prover.proofs import Proof
from totum.prover.witness.book import Book


def root_between(
    f: object,
    by: object,
    start: object,
    end: object,
    rising_by: object,
    at: object,
    using: Sequence[object] = (),
) -> bool:
    """Show that `f` is zero at exactly one number `at` from `start` to `end`.

        u, r = unknown("u"), unknown("r")
        root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=1, at=r)

    `f` is a formula in unknowns, as in `increases`: where it divides, or takes a root, write it
    for a `by` that is given between the ends. `by` runs, and has no bound. `start` and `end` are
    polynomials that are not about `by`, and a formula that divides needs each to be one term.
    `at` is a new unknown with no bound, that nothing else says anything about: it stands for the
    root. `rising_by` is a number or formula that is not about `by`.

    It shows five things, from what is given here and `using`, and the second checker checks them:

    1. `start <= end`.
    2. `f` is not above zero at `start`.
    3. `f` is not below zero at `end`.
    4. `rising_by` is above zero.
    5. `f - rising_by * by` does not fall from `start` to `end`: its rate is not below zero for a
       `by` between the ends, and `f` has a value there. This is `increases`.

    Then for every number that meets what is given, there is one `at` between `start` and `end`
    with `f(at) == 0`, and no other number between them has `f` at zero. The goal of the
    statement says the first, and `rising_by` is why there is no other: two roots would be as
    far apart as `f` rises, which is above zero.

    **What it does not do.** It does not say which number `at` is. It says nothing about a root
    outside the ends: `f` may have more, and they are not looked for. What is given has to be met
    by some numbers, or it is about nothing, and this does not ask. Nothing builds on it, as `at`
    is not any number: it cannot be used as a fact in another claim.
    """
    runner = _runner(by)
    name = _alone(runner)
    assert name is not None
    poly = _formula(f)
    if poly is None or not _is_smooth(poly):
        raise ChemError(_NOT_SMOOTH.format("function"))
    low, high = _end(start, runner, "start"), _end(end, runner, "end")
    rise = _bound(rising_by, runner, "rise")
    root = _new_number(at, "at")
    if root.above is not None:
        raise ChemError(
            f"{root.text} stands for the root, so it has no bound: make it without `above`"
        )
    for one in (poly, low, high, rise, *(claim.of for claim in _now.given)):
        if _mentions(one, {root.number}):
            raise ChemError(
                f"'{one}' has {root.text} in it. `at` is the root, and nothing is known of it "
                "before this; give it a name that nothing else uses"
            )
    for claim in _now.given:
        if _mentions(claim.of, {name.number}):
            raise ChemError(
                f"'{claim}' is about {name.text}, which runs. What is given is not used of it, "
                "so say it of the ends or the rise"
            )
    assert isinstance(at, Unknown)
    where = _itself(root)
    rising = Increasing(poly - rise * runner, runner, low, high, using)
    wanted: list[tuple[str, Claim]] = [
        ("that the start is not above the end", Claim(high - low, ">=")),
        (
            "that the formula is not above zero at the start",
            Claim(-_at_end(poly, name.number, low), ">="),
        ),
        (
            "that the formula is not below zero at the end",
            Claim(_at_end(poly, name.number, high), ">="),
        ),
        ("that the rise is above zero", Claim(rise, ">")),
        ("that the formula less the rise times what runs does not fall", rising),
    ]
    proofs: list[Proof] = []
    for what, claim in wanted:
        shown = claim.proof()
        if shown is None:
            raise ChemError(f"cannot show {what}: '{claim}'")
        proofs.append(shown)
    between = (Claim(where - low, ">="), Claim(high - where, ">="))
    # The formula may divide by what runs, which is not zero between the ends: that is how it was
    # written, and the root is between them.
    held = _now.given[:]
    _now.given.extend(between)
    try:
        at_the_root = _at_end(poly, name.number, where)
    finally:
        _now.given[:] = held
    goal = (*between, Claim(at_the_root, "=="))
    assume([], sys._getframe(1).f_code)
    found = Shown(
        "root",
        given=tuple(_now.given),
        goal=goal,
        proofs=tuple(proofs),
        root=Rooted(runner, poly, low, high, rise, where),
    )
    book = Book()
    number = book.number(found)
    book.theorems.append({"name": "it", "file": "", "shows": [number]})
    problems = check(book.data()).problems
    if problems:
        raise ChemError(f"the root was found, but the second checker refused it: {problems[0]}")
    keep_shown(found)
    return True


def _enclose_increasing_root(
    evaluate: Callable[[Fraction], Quantity], low: Fraction, high: Fraction, width: Fraction
) -> tuple[Fraction, Fraction]:
    """Narrow a bracket using only certified signs of a continuous increasing function."""
    if evaluate(low).most >= 0 or evaluate(high).least <= 0:
        raise ChemError("cannot certify opposite signs at the root bracket ends")
    while high - low > width:
        middle = (low + high) / 2
        value = evaluate(middle)
        if value.most < 0:
            low = middle
        elif value.least > 0:
            high = middle
        else:
            # The root may be exactly at the midpoint. On either side, update
            # only with a strict sign, and require at least one certified step.
            left, right = (low + middle) / 2, (middle + high) / 2
            below, above = evaluate(left).most < 0, evaluate(right).least > 0
            if not (below or above):
                raise ChemError("cannot narrow the root bracket at this precision")
            low = left if below else low
            high = right if above else high
    return low, high


__all__ = ["root_between"]
