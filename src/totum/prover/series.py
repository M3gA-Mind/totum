"""Sums of any number of terms with an explicit bound: geometric sums and power series tails.

Both words are `repeats` with the steps and the invariants written out, and have no rule of their
own. What they show is what `repeats` shows, and the second checker takes them as that. So a mistake
in this file can make a word refuse what is true, or say something other than its docstring says,
and it cannot make a false claim pass: each claim it makes is shown by `repeats` from the facts that
the theorem is given.
"""

import sys
from collections.abc import Sequence
from fractions import Fraction

from totum.errors import ChemError
from totum.prover.core.claims import Claim
from totum.prover.core.constructors import unknown_like
from totum.prover.core.repeats import _repeats
from totum.prover.core.substitution import _replaced
from totum.prover.core.unknowns import (
    Unknown,
    _alone,
    _formula,
    _is_ordinary_name,
    _mentions,
    _names_in,
)
from totum.prover.polynomials import ONE


def _mine(word: str, value: object) -> Unknown:
    found = _formula(value)
    if found is None:
        raise ChemError(f"`{word}` takes a formula or a number, not {value!r}")
    return found


def _given(claim: object, word: str, why: str) -> None:
    """Ask that the claim follows from what the theorem is given, or refuse, and say why."""
    try:
        shown = claim._is_so() if isinstance(claim, Claim) else bool(claim)
    except ChemError:
        shown = False
    if not shown:
        raise ChemError(f"{word} has to be given, as {why}")


def _example(example: Sequence[object], starts: Sequence[tuple[Unknown, Unknown]]) -> list[object]:
    """The example of the caller, and the numbers of the state at the start, for what this made.

    The caller cannot name the unknowns that a word makes, so `example` has numbers for the
    caller's own, and the start state of the steps is worked out from them. That state meets every
    claim that is kept, as `repeats` shows each at the start. With no example, there is none.
    """
    if not example:
        return []
    known: dict[int, Unknown] = {}
    for claim in example:
        one = claim.of if isinstance(claim, Claim) and claim.kind == "==" else None
        names = _names_in(one.top) if one is not None else []
        if one is None or len(names) != 1 or names[0].square or one.below:
            raise ChemError(f"an example names one number at a time, as in x == 2, not {claim!r}")
        name, alone = names[0], ((names[0].number, 1),)
        if set(one.top) - {ONE, alone}:
            raise ChemError(f"an example names one number at a time, as in x == 2, not {claim!r}")
        number = _formula(-one.top.get(ONE, Fraction(0)) / one.top[alone])
        assert number is not None
        known[name.number] = number
    found: list[object] = list(example)
    for one, formula in starts:
        value = _replaced(formula, known)
        if set(value.top) - {ONE} or value.below:
            raise ChemError(
                "the example has to give a number for each unknown that the start is made of, "
                f"and '{formula}' is not a number from them"
            )
        found.append(one == value.top.get(ONE, Fraction(0)))
    return found


def geometric_sum(
    ratio: object,
    first: object = 1,
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that the sum of `first * ratio^k`, for k below any n, is at most `first / (1 - ratio)`.

    The sum so far `S` starts at 0, and the next term `T` at `first`. A step adds `T` to `S`, and
    makes `T` the term times `ratio`. So after n steps `S` is the sum of the n terms
    `first * ratio^k`, and `T` is `first * ratio^n`. Four claims hold after any number of steps:

        T >= 0,   S >= 0,   (1 - ratio) S + T == first,   (1 - ratio) S <= first.

    The last is the bound `S <= first / (1 - ratio)`, written without a division. The proof needs
    only `ratio >= 0` and `first >= 0`, which the theorem has to be given: `repeats` refuses it
    if it is not. The word asks for `ratio < 1` too, and refuses without it, as the bound has no
    meaning with a ratio of 1 or more: `(1 - ratio) S <= first` is then true and says nothing.
    The two unknowns that this makes are `geometric_sum_so_far` and `geometric_next_term`.

    The sum is for every step count, as the claim of `repeats` is. A scalar `show` can use
    the claims at step zero. `using` and `example` are as in
    `repeats`, but for the unknowns that the theorem has: the state at the start is worked out from
    those numbers, as the two unknowns that this makes cannot be named. Without it, a state that
    meets the claims is looked for, which is found for most facts that are given.
    """
    r, a = _mine("ratio", ratio), _mine("first", first)
    _given(r < 1, f"'{r} < 1'", "without it the bound `first / (1 - ratio)` has no meaning")
    total, term = unknown_like("geometric_sum_so_far", a), unknown_like("geometric_next_term", a)
    return _repeats(
        sys._getframe(1).f_code,
        [(total, total + term), (term, r * term)],
        [(total, 0), (term, a)],
        [term >= 0, total >= 0, (1 - r) * total + term == a, (1 - r) * total <= a],
        (),
        (),
        using,
        _example(example, [(total, _mine("zero", 0)), (term, a)]),
    )


def counted_geometric_sum(
    ratio: object,
    first: object = 1,
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that the sum of `first * (k + 1) * ratio^k`, for k below any n, is at most
    `first / (1 - ratio)^2`.

    These sums come up wherever a count that grows by one with each step is weighed by a ratio:
    the walls of a given length in a lattice model, the mean of a geometric chance, a lattice
    sum. The sum so far `S` starts at 0. The next term is `T = first (n + 1) ratio^n` and `G =
    first ratio^n`, which start at `first`. A step makes `S` into `S + T`, `T` into `ratio T +
    ratio G`, and `G` into `ratio G`. After any number of steps these hold:

        T >= 0,   G >= 0,   S >= 0,   (1 - ratio)^2 S + (1 - ratio) T + ratio G == first,
        (1 - ratio)^2 S <= first.

    The last is the bound, written without a division. The theorem has to be given `ratio >= 0`
    and `first >= 0`, and `ratio < 1`, which the word asks for itself: without it the bound
    says nothing. The unknowns that it makes are `counted_sum_so_far`, `counted_next_term`, and
    `counted_power`. It is for every n at once, as `repeats` is. A scalar `show` uses step zero.
    `using` and `example` are as in `geometric_sum`.
    """
    r, a = _mine("ratio", ratio), _mine("first", first)
    _given(r < 1, f"'{r} < 1'", "without it the bound `first / (1 - ratio)^2` has no meaning")
    total = unknown_like("counted_sum_so_far", a)
    term, power = unknown_like("counted_next_term", a), unknown_like("counted_power", a)
    return _repeats(
        sys._getframe(1).f_code,
        [(total, total + term), (term, r * term + r * power), (power, r * power)],
        [(total, 0), (term, a), (power, a)],
        [
            term >= 0,
            power >= 0,
            total >= 0,
            (1 - r) ** 2 * total + (1 - r) * term + r * power == a,
            (1 - r) ** 2 * total <= a,
        ],
        (),
        (),
        using,
        _example(example, [(total, _mine("zero", 0)), (term, a), (power, a)]),
    )


def power_series_tail(
    point: object,
    size: object,
    shrink: object,
    majorant: object,
    coefficient: Unknown,
    power: object = 1,
    power_size: object = 1,
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show a bound on a tail of a power series, from a bound on its coefficients.

    The series is `sum a_k x^k`, with `x = point`. Take the tail that begins at term `n`, with
    these as what is given about it:

    - `-size <= point <= size`: so `|x| <= s`.
    - `power`, `power_size`: `x^n`, and a number `p` with `-p <= x^n <= p`. For the tail from term
      0, they are 1 and 1, which is the default.
    - `shrink`, `majorant`: `q = 1 / rho` and `m = C q^n`, for a bound `|a_k| <= C q^k`, which is
      `C rho^(-k)`. `m` bounds `|a_n|`, the first coefficient of the tail. For n = 0, `m = C`.
    - `coefficient`: an unknown, which stands for `a_k`, a different number at each step. It is
      assumed that `-m q^j <= a <= m q^j` at the j-th step, which is the bound on the row. That is
      the one thing that is not shown: it is the hypothesis `|a_k| <= C rho^(-k)`.

    Then, with `D` for `series_tail`, `W` for `series_tail_bound`, and `T` for `series_term_bound`,
    after any number of terms of the tail, `D` is `sum a_(n+j) x^(n+j)` for j below
    that number, and `W` is its bound. These hold:

        -W <= D <= W,    (1 - q s) W + T == m p,    so    (1 - q s) W <= m p.

    That is `|D| <= C (q s)^n / (1 - q s)`: the sum of the sizes of the terms, which are at most
    `C (q s)^k`. So the tail of the series, after `n` terms and any number of terms more, is at
    most that. The theorem has to be given `size >= 0`, `shrink >= 0`, `-size <= point <= size`,
    `majorant >= 0`, `power_size >= 0`, and `-power_size <= power <= power_size`, and `repeats`
    refuses it if one is not there. The word asks for `shrink * size < 1` too, and refuses
    without it: the proof does not need it, but with `q s >= 1` the bound has no meaning, as
    `(1 - q s) W <= m p` is then true and says nothing.

    **What it does not show.** That `power` is `x^n`, that `majorant` is `C q^n`, that
    `power_size` is `s^n`, and that `D` is the sum of a series that exists, are joins that this
    does not check: n is not a number here. It shows what holds of any tail, from the numbers
    named. It shows no limit. A partial sum that has a bound on its tail is `sum` up to a term,
    with a bound on what is after, which is what a certified truncation has to say.

    The unknowns that this makes are `series_tail`, `series_tail_bound`, `series_term_bound`,
    `series_majorant`, `series_power`, and `series_power_size`. The search for a state that meets
    the claims is short, so name one with `example`: a number for each unknown that the theorem
    has, among them `coefficient`. All 0 is one, when what is given allows it. The state at the
    start is worked out from it, for the unknowns that this makes.
    """
    x, s = _mine("point", point), _mine("size", size)
    q, m = _mine("shrink", shrink), _mine("majorant", majorant)
    z0, p0 = _mine("power", power), _mine("power_size", power_size)
    own = _alone(coefficient) if isinstance(coefficient, Unknown) else None
    if not isinstance(coefficient, Unknown) or own is None or not _is_ordinary_name(own):
        raise ChemError("`coefficient` is one ordinary unknown, such as unknown('a')")
    # Each generated unknown has the unit of what it stands for, so that unitful inputs compare.
    d = unknown_like("series_tail", coefficient * z0)
    w = unknown_like("series_tail_bound", coefficient * z0)
    t = unknown_like("series_term_bound", m * p0)
    g, p, z = (
        unknown_like("series_majorant", m),
        unknown_like("series_power_size", p0),
        unknown_like("series_power", z0),
    )
    zero = _mine("zero", 0)
    _given(q * s < 1, f"'{q * s} < 1'", "the sum of the sizes of the terms needs it to be below 1")
    for word, value in (
        ("point", x),
        ("size", s),
        ("shrink", q),
        ("majorant", m),
        ("power", z0),
        ("power_size", p0),
    ):
        if _mentions(value, {own.number}):
            raise ChemError(f"`{word}` is fixed, so it cannot be about the coefficient")
    return _repeats(
        sys._getframe(1).f_code,
        [
            (d, d + coefficient * z),
            (w, w + t),
            (z, x * z),
            (p, s * p),
            (g, q * g),
            (t, q * s * t),
        ],
        [(d, 0), (w, 0), (z, z0), (p, p0), (g, m), (t, m * p0)],
        [
            g >= 0,
            p >= 0,
            t >= 0,
            -p <= z,
            z <= p,
            t == g * p,
            (1 - q * s) * w + t == m * p0,
            -w <= d,
            d <= w,
        ],
        [coefficient],
        [-g <= coefficient, coefficient <= g],
        using,
        _example(
            example,
            [(d, zero), (w, zero), (z, z0), (p, p0), (g, m), (t, m * p0)],
        ),
    )
