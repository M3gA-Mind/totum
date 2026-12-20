"""Claims about a motion in time: `eventually`, `happens`, `returns`, and the claims in proportion.

`eventually` shows that a claim is true from some moment on, `happens` that it is true at some
moment, and `returns` that the motion comes back to where it was. `InProportion` records what
`_in_proportion` shows of two quantities that change in the same ratio.
"""

import sys
from totum.errors import ChemError
from totum.prover.core.claims import Claim
from totum.numbers.units import Dimension
from fractions import Fraction
from collections.abc import Mapping
from totum.prover.polynomials import Monomial
from totum.prover.polynomials import ONE
from totum.prover.polynomials import Polynomial
from totum.prover.proofs import Proof
from collections.abc import Sequence
from totum.prover.core.unknowns import Unknown
from totum.prover.core.arithmetic import _Below
from totum.prover.core.arithmetic import _NO_PARTS
from totum.prover.core.state import _PLAIN
from totum.prover.core.cases import _a_case
from totum.prover.motion import _about_motion
from totum.prover.core.unknowns import _all_names_in
from totum.prover.core.unknowns import _alone
from totum.prover.core.given import _as_claims
from totum.prover.core.given import _ask_for_a_start
from totum.prover.core.claims import _choices_hold
from totum.prover.core.unknowns import _formula
from totum.prover.core.search import _found_but_for
from totum.prover.core.given import _has_a_case
from totum.prover.core.domains import _is_defined
from totum.prover.core.unknowns import _is_plain_zero
from totum.prover.core.unknowns import _is_unknown
from totum.prover.core.placement import _itself
from totum.prover.core.unknowns import _mentions
from totum.prover.core.arithmetic import _multiply
from totum.prover.core.state import _names
from totum.prover.core.unknowns import _names_in
from totum.prover.core.state import _now
from totum.prover.core.given import _proof_with
from totum.prover.core.substitution import _put_in
from totum.prover.core.cases import _spoken
from totum.prover.core.given import _use_if_defined
from totum.prover.core.given import _use_if_shown
from totum.prover.core.arithmetic import _written_out
from totum.prover.polynomials import add
from totum.checking.evidence import assume
from dataclasses import dataclass
from totum.checking.evidence import keep_shown
from totum.prover.polynomials import over
from totum.prover.motions.system import _rates, _said_of_fixed, _taken_as_fixed, change


@dataclass(frozen=True, eq=False)
class InProportion:
    """Why `p > 0` lasts: its change is at least `share` times p, and `share` has a value.

    `rest` shows that the change, less `share` times p, is not below zero, while all claims of
    `always` are true. `given` is what is true at the first moment at which one is only just true,
    and `share` has a value with it. That is rule 2a and 2b of `lasts`. What is in `share` and has
    no rate is taken as fixed, so that it cannot grow without bound.
    """

    claim: Claim
    share: Unknown
    rest: Proof
    given: tuple[Claim, ...]


def _in_proportion(
    claim: Claim,
    changing: Mapping[int, Unknown],
    while_true: Sequence[Claim],
    helpers: Sequence[Claim],
) -> InProportion | str:
    """Whether `x > 0` lasts as its change is x times a share, plus a rest that is not below zero.

    `while_true` is what is given while every claim in `always` is true, and what is given now is
    so where they are only just true. It gives why it lasts, or else why not, which is empty for a
    claim that cannot be taken this way.

    For one unknown, the share is what is left of each term with it in it. For a claim about more,
    such as `T - room > 0`, a search looks for it, in `_in_proportion_of_many`.
    """
    if claim.kind != ">" or claim.of.below or not claim.of.top:
        return ""
    [(monomial, number)] = claim.of.top.items() if len(claim.of.top) == 1 else [(ONE, 0)]
    if number <= 0 or len(monomial) != 1 or monomial[0][1] != 1:
        return _in_proportion_of_many(claim, changing, while_true, helpers)
    name = _names[monomial[0][0]]
    if (
        name.square is not None
        or name.inverse is not None
        or name.exp is not None
        or name.log is not None
    ):
        return _in_proportion_of_many(claim, changing, while_true, helpers)
    change = claim.of.change(changing)
    share: dict[frozenset[tuple[_Below, int]], Polynomial] = {}
    rest: dict[frozenset[tuple[_Below, int]], Polynomial] = {}
    for under, top in change.pieces.items():
        # With the square of each root written out, sqrt(x)^3 is x sqrt(x), and so a share.
        for term, times_ in _written_out(top).items():
            lower = over(term, ((name.number, 1),))
            if lower is None:
                rest[under] = add(rest.get(under, {}), {term: times_})
            else:
                share[under] = add(share.get(under, {}), {lower: times_})
    text = name.text
    now = _now.given[:]
    _now.given[:] = while_true
    try:
        try:
            left = _from_pieces(rest, change.dimension, change.needs)
        except ChemError:
            return f": its change, but for {text} times a share, may have no value"
        proof = _proof_with(Claim(left, ">="), helpers)
        if not proof:
            case = _a_case([*_now.given, Claim(left, ">=").opposite()])
            return f": its change is {text} times a share, plus {left}, which may be below zero" + (
                f", as for {_spoken(case)}" if case else ""
            )
    finally:
        _now.given[:] = now
    dimension = tuple(a - b for a, b in zip(change.dimension, name.dimension, strict=True))
    try:
        part = _from_pieces(share, dimension, change.needs)
        bounded = _is_defined(part)
    except ChemError:
        bounded = False
    if not bounded:
        return (
            f": it changes at {text} times a share that may have no value where {text} is 0, so "
            f"it may reach 0 in a finite time"
        )
    return InProportion(claim, part, proof, tuple(_now.given))


def _in_proportion_of_many(
    claim: Claim,
    changing: Mapping[int, Unknown],
    while_true: Sequence[Claim],
    helpers: Sequence[Claim],
) -> InProportion | str:
    """Whether `p > 0` lasts as its change is at least g times p, for some polynomial g.

    The change is a polynomial N over a product D that is above zero where it has a value. So N at
    least h p, for a polynomial h, makes the change at least g p with g = h / D. That is 2a. And g
    has a value wherever D has one, so 2b asks that the change has one where the claims are only
    just true.
    """
    change = claim.of.change(changing)
    p = claim.of.top
    under = frozenset(change.below.items())
    now = _now.given[:]
    _now.given[:] = while_true
    try:
        _use_if_shown(helpers)
        _use_if_shown(helpers, quickly=False)
        h = _found_but_for(change.top, p)
        if h is None:
            wrong = Claim(-change, ">")
            case = _a_case([*now, Claim(claim.of, "=="), wrong])
            if case is None:
                share = f"'{claim.of}' times a share, plus what is not below zero"
                return f": its change, {change}, was not shown to be {share}"
            return (
                f": where '{claim.of}' is 0, its change can be below zero, as for {_spoken(case)}"
            )
        # The share was found with the parts of a proof, and the rest is proved again with it
        # claim like any other, so that it can be written down and checked.
        rest = Claim(
            _from_pieces({under: add(change.top, _multiply(h, p), -1)}, change.dimension), ">="
        )
        proof = _proof_with(rest, helpers)
        if not proof:
            share = f"'{claim.of}' times a share"
            return f": its change is at least {share}, and no proof of the rest was found"
    finally:
        _now.given[:] = now
    if not _is_defined(change):
        return (
            f": its change, {change}, may have no value where '{claim.of}' is only just true, so "
            "it may reach 0 in a finite time"
        )
    dimension = tuple(a - b for a, b in zip(change.dimension, claim.of.dimension, strict=True))
    return InProportion(claim, _from_pieces({under: h}, dimension), proof, tuple(_now.given))


def _from_pieces(
    pieces: Mapping[frozenset[tuple[_Below, int]], Polynomial],
    dimension: Dimension,
    needs: frozenset[int] = _NO_PARTS,
) -> Unknown:
    """The sum of these fractions, divided by what they say, as is open now. `needs` is what the
    formula that they come from was made of."""
    result = Unknown({}, {}, _PLAIN, True, None, True)
    for under, top in pieces.items():
        part = _put_in(top, {})
        for key, power in under:
            part = part / _put_in(key.base, {}) ** power
        result = result + part
    needs = needs | result.needs
    return Unknown(result.top, result.below, dimension, pieces=result.pieces, needs=needs)


def eventually(
    goal: object,
    rates: object,
    by: object,
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that something becomes true in the end and stays true.

    `rates` says how the unknowns change. `goal` is a claim that eventually becomes true
    and then stays true for the rest of the motion. The distance to the goal is how far it is
    from true: `-f` for a goal `f >= 0` or `f > 0`, and `f` for `f <= 0` or `f < 0`. `by` is a
    rate that does not change with time. This shows:

    1. `by` is above zero.
    2. In every state in which `goal` is not yet true, the distance falls at a rate of at least
       `by`.

    **Why that is enough.** While the goal is not true, the distance is at least zero, and by 2
    it has fallen by at least `by` times the time gone. So the goal is true at some moment no
    later than the distance at the start over `by`. Once it is true it stays true: to leave it,
    the distance would have to rise while above zero, where 2 says it falls. Falling alone would
    not do: x' = -x falls and never reaches 0. For a goal that is only reached in the limit,
    such as x <= 0 there, state it as x <= eps with `by` = eps, as near as you like.

    `throughout` holds what is true at every moment until then. It is assumed, and not
    shown. It can be what `lasts` showed, or a fact of nature. The evidence of the theorem
    lists it.

    **An unknown without a rate is taken to be fixed** if it is in the goal, if something
    is given about it, or if it is `above` a number. The evidence names each of those.
    Any other without a rate may be another number at each moment.

    The motion may end before the goal is met. Or something in `throughout` stops being
    true first. So with a goal that no motion can meet, this says that one of these two
    comes. What is given about an unknown that changes is not used, nor what such an
    unknown is `above`, as both may be true only at the start. `using` holds claims that
    help, and `example` names one state in which all of `throughout` is true and `goal`
    is not.
    """
    if not isinstance(goal, Claim):
        raise ChemError(f"the goal is one claim about unknown numbers, such as x <= 0, not {goal}")
    changing = _rates(rates)
    nature, helpers = _as_claims(throughout, "throughout"), _as_claims(using, "using")
    _choices_hold("eventually", changing, nature)
    assumed = [f"at every moment until then: '{claim}'" for claim in nature]
    seen = [goal.of, *(claim.of for claim in nature)]
    rate = _formula(by)
    if rate is None:
        raise ChemError("`by` takes a formula or an exact number")
    if _mentions(rate, changing):
        raise ChemError(f"'{rate}' changes with time, and `by` has to be a fixed rate")
    still = _taken_as_fixed(changing, [goal.of, rate], seen)
    assumed += _said_of_fixed(still)
    assume(assumed, sys._getframe(1).f_code)
    _ask_for_a_start(nature, _as_claims(example, "example"), changing, "all claims of `throughout`")
    before, was_moving = _now.given[:], _now.moving
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.given[:] = fixed
    _now.moving = was_moving | changing.keys()
    try:
        waiting = [*nature, goal.opposite()]
        for _ in waiting:  # One may divide by what another says is not zero.
            _use_if_defined(waiting)
        for claim in waiting:
            if not _is_defined(claim.of):
                raise ChemError(f"'{claim}' may divide by zero, so say in `throughout` why not")
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no state was found that meets all claims of `throughout` before the goal is met. "
                "If there is one, name it with example=[x == 2, ...]. If the goal is always true, "
                "`show` it"
            )
        # The gap is the amount by which the goal is not yet met.
        # For a claim f >= 0, gap = -f (positive when goal not met: f < 0).
        # For a claim f <= 0, gap = f (positive when goal not met: f > 0).
        of = goal.of
        if goal.kind in (">=", ">"):
            gap = -of
        elif goal.kind in ("<=", "<"):
            gap = of
        else:
            raise ChemError(
                f"eventually takes a comparison such as x <= 0 or x >= 0, not '{goal.kind}'"
            )
        falls = gap.change(changing) if _is_defined(gap) else None
        fits = falls is None or falls.dimension == rate.dimension
        if not fits and not any(_is_plain_zero(one) for one in (falls, rate) if one is not None):
            raise ChemError(
                f"`by` has the wrong unit: it is how much '{gap}' falls in each unit of time, so "
                f"it has the unit of its change, which is '{falls}'"
            )
        steady = _proof_with(Claim(rate, ">"), helpers) if _is_defined(rate) else None
        if not steady:
            raise ChemError(f"cannot show that '{rate}' is above zero, and `by` has to be")
        if falls is None or not _is_defined(falls):
            raise ChemError(f"'{gap}' or its change may have no value before the goal is met")
        # Falling alone is not enough (x' = -x never reaches 0): the distance to the goal has
        # to fall at least as fast as the fixed rate `by` until the goal is met.
        falling = _proof_with(Claim(-falls - rate, ">="), helpers)
        if not falling:
            raise ChemError(
                f"'{gap}' may fall more slowly than '{rate}' before the goal is met: "
                f"its change is {falls}"
            )
    finally:
        _now.given[:], _now.moving = before, was_moving
    keep_shown(
        _about_motion(
            "eventually",
            changing,
            still,
            fixed,
            throughout=nature,
            goal=[goal],
            proofs=[steady, falling],
            counts=(gap, rate),
        )
    )
    return True


def happens(
    goal: object,
    rates: object,
    counts_down: object,
    by: object,
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that something comes true in the end, as `lasts` shows that something stays true.

    `rates` says how the unknowns change. `counts_down` is a formula, and `by` a rate that does not
    change with time. Take the time `counts_down / by`, as it is at the start. If the motion goes on
    for longer than that, then `goal` has been true at some moment before any later time. It need
    not be true by that time itself: with y' = -1 from y = 5, y < 0 comes just after 5. This shows,
    for every state in which `goal` is not true:

    1. `counts_down` is at least zero.
    2. It falls at a rate of at least `by`, which is above zero.

    **Why that is enough.** Say that `goal` is not true up to a time t. By 2, `counts_down` has
    fallen by at least `by` times t, and by 1 it has not fallen below zero. So t is at most what it
    was at the start, over `by`. Falling alone would not do: x' = -x falls and never reaches 0.

    `throughout` holds what is true at every moment until then. It is assumed, and not shown. It can
    be what `lasts` showed, or a fact of nature. The evidence of the theorem lists it.

    **An unknown without a rate is taken to be fixed** if it is in `counts_down` or `by`, if
    something is given about it, or if it is `above` a number. The evidence names each of those. If
    one of them moves in a way nobody knows, it needs a rate too, as in `(v, unknown("a", "m
    s^-2"))`. Any other without a rate may be another number at each moment.

    There are two other ways out. The motion may end first, as at a collision. Or something in
    `throughout` stops being true first. So with a goal that no motion can meet, this says that one
    of these two comes. Nor does it say that the goal stays true: that is for
    `lasts`. What is given about an unknown that changes is not used, nor what such an unknown is
    `above`, as both may be true only at the start. `using` holds claims that help, and `example`
    names one state in which all of `throughout` is true and `goal` is not.
    """
    if not isinstance(goal, Claim):
        raise ChemError(f"the goal is one claim about unknown numbers, such as x <= 0, not {goal}")
    changing = _rates(rates)
    count, rate = _formula(counts_down), _formula(by)
    if count is None or rate is None:
        raise ChemError("`counts_down` and `by` take formulas or exact numbers")
    if _mentions(rate, changing):
        raise ChemError(f"'{rate}' changes with time, and `by` has to be a fixed rate")
    nature, helpers = _as_claims(throughout, "throughout"), _as_claims(using, "using")
    _choices_hold("happens", changing, nature)
    assumed = [f"at every moment until then: '{claim}'" for claim in nature]
    seen = [goal.of, *(claim.of for claim in nature)]
    still = _taken_as_fixed(changing, [count, rate], seen)
    assumed += _said_of_fixed(still)
    assume(assumed, sys._getframe(1).f_code)
    _ask_for_a_start(nature, _as_claims(example, "example"), changing, "all claims of `throughout`")
    before, was_moving = _now.given[:], _now.moving
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.given[:] = fixed
    _now.moving = was_moving | changing.keys()
    try:
        waiting = [*nature, goal.opposite()]
        for _ in waiting:  # One may divide by what another says is not zero.
            _use_if_defined(waiting)
        for claim in waiting:
            if not _is_defined(claim.of):
                raise ChemError(f"'{claim}' may divide by zero, so say in `throughout` why not")
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no state was found that meets all claims of `throughout` before the goal is met. "
                "If there is one, name it with example=[x == 2, ...]. If the goal is always true, "
                "`show` it"
            )
        falls = count.change(changing) if _is_defined(count) else None
        fits = falls is None or falls.dimension == rate.dimension
        if not fits and not any(_is_plain_zero(one) for one in (falls, rate) if one is not None):
            raise ChemError(
                f"`by` has the wrong unit: it is how much '{count}' falls in each unit of time, so "
                f"it has the unit of its change, which is '{falls}'"
            )
        steady = _proof_with(Claim(rate, ">"), helpers) if _is_defined(rate) else None
        if not steady:
            raise ChemError(f"cannot show that '{rate}' is above zero, and `by` has to be")
        if falls is None or not _is_defined(falls):
            raise ChemError(f"'{count}' or its change may have no value before the goal is met")
        left = _proof_with(Claim(count, ">="), helpers)
        if not left:
            raise ChemError(f"'{count}' may be below zero before the goal is met, so it has no end")
        falling = _proof_with(Claim(-falls - rate, ">="), helpers)
        if not falling:
            raise ChemError(f"'{count}' may fall more slowly than '{rate}': its change is {falls}")
    finally:
        _now.given[:], _now.moving = before, was_moving
    keep_shown(
        _about_motion(
            "happens",
            changing,
            still,
            fixed,
            throughout=nature,
            goal=[goal],
            proofs=[steady, left, falling],
            counts=(count, rate),
            example_start=(claim for claim in before if _mentions(claim.of, changing)),
        )
    )
    return True


def returns(
    goal: object,
    rates: object,
    cycles: object,
    by: object,
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that a variable returns to its starting value after a complete cycle.

    `rates` says how the unknowns change. `cycles` names the variable that goes through the cycle,
    starting at `by` and decreasing to 0. The goal is a claim like `x == 0` that says what x equals
    at the start. After the cycle (when the cycle variable reaches 0), x has returned to its
    starting value.

    Take the scallop theorem: q changes at rate -1, so q goes from Q to 0. x changes at a rate
    that integrates to zero over [0, Q], so x returns to its starting value:

        returns(x == 0, [(q, -1), (x, -k * (q - Q / 2))], cycles=q, by=Q)

    **Why that is enough.** The cycle variable q starts at Q (the `by` parameter) and decreases at
    rate -1 to 0. The net change in x over the cycle is the integral of dx/dt with respect to q
    from 0 to Q. When this integral is zero, x returns to its starting value.

    For polynomial rates f(q) = sum(a_i * q^i), the integral from 0 to Q is
    sum(a_i * Q^(i+1)/(i+1)). The prover verifies this is zero.

    `throughout` holds what is true at every moment. It is assumed, and not shown, as in
    `happens`. Unknowns without a rate are taken as fixed as they are there, and `using` and
    `example` help in the same way.
    """
    if not isinstance(goal, Claim) or goal.kind != "==":
        raise ChemError(f"the goal is one claim of equality, such as x == 0, not {goal}")
    changing = _rates(rates)
    cycle = _formula(cycles)
    cycle_name = _alone(cycle) if cycle is not None else None
    if cycle is None or cycle_name is None or cycle_name.number not in changing:
        raise ChemError(f"`cycles` takes a single unknown that changes, such as q, not {cycles!r}")
    start = _formula(by)
    if start is None:
        raise ChemError(f"`by` takes a formula or an exact number, not {by!r}")
    start_name = _alone(start)
    if start_name is None or not _is_unknown(start_name):
        raise ChemError(f"`by` takes a single unknown, such as Q, not {by!r}")
    if start_name.number in changing:
        raise ChemError("the length of the cycle has to be fixed, so leave it out of the rates")
    at_start = [cycle == start, start >= 0, goal]
    dq_dt = changing[cycle_name.number]
    if dq_dt.top != {(): Fraction(-1)} or dq_dt.below:
        raise ChemError(f"the cycle variable '{cycles}' must change at the rate -1, not {dq_dt}")
    return_var = goal.of
    dx_dt = return_var.change(changing)
    if dx_dt is None or not dx_dt.top:
        raise ChemError(
            f"'{return_var}' does not change in this motion, so it has nothing to return to"
        )
    turning = cycle_name.number
    if any(one.number == turning for one in _all_names_in(*(key.base for key in dx_dt.below))):
        raise ChemError(
            "keep the cycle variable out of the denominator of the rate that is added up"
        )
    other_moving = {n for n, rate in changing.items() if n != turning and rate.top}
    if _mentions(dx_dt, other_moving):
        raise ChemError(
            "the rate that is added up depends on another moving unknown; hold it fixed"
        )
    if any(
        name.number != turning and _mentions(_itself(name), {turning})
        for name in _names_in(dx_dt.top)
    ):
        raise ChemError("write the rate as a polynomial in the cycle variable")
    nature, helpers = _as_claims(throughout, "throughout"), _as_claims(using, "using")
    _choices_hold("returns", changing, nature)
    assumed = [f"at every moment: '{claim}'" for claim in nature]
    seen = [goal.of, *(claim.of for claim in nature)]
    still = _taken_as_fixed(changing, [cycle, start, return_var, dx_dt], seen)
    assumed += _said_of_fixed(still)
    assume(assumed, sys._getframe(1).f_code)
    _ask_for_a_start(
        [*at_start, *nature],
        _as_claims(example, "example"),
        changing,
        "the start of the cycle and all claims of `throughout`",
    )
    before, was_moving = _now.given[:], _now.moving
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.given[:] = fixed
    _now.moving = was_moving | changing.keys()
    try:
        for _ in nature:
            _use_if_defined(nature)
        for claim in nature:
            if not _is_defined(claim.of):
                raise ChemError(f"'{claim}' may divide by zero, so say in `throughout` why not")
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no state was found that meets all claims of `throughout`. If there is one, name "
                "it with example=[x == 2, ...]"
            )
        # Compute the net change over the cycle: Δx = ∫_0^Q (dx/dt) dq when dq/dt = -1.
        integral_poly = _integrate_wrt_q(dx_dt.top, cycle_name.number, start_name.number)
        net_change = Unknown(integral_poly, dx_dt.below, return_var.dimension)
        if not _is_defined(dx_dt):
            raise ChemError("the rate that is added up must have a value throughout the cycle")
        zero = Claim(net_change, "==")
        proof = _proof_with(zero, helpers)
        if not proof:
            raise ChemError(
                f"cannot show that the net change of '{return_var}' over the cycle is zero; "
                f"the integral from 0 to {start_name.text} of its rate is {net_change}"
            )
    finally:
        _now.given[:], _now.moving = before, was_moving
    keep_shown(
        _about_motion(
            "returns",
            changing,
            still,
            fixed,
            start=at_start,
            throughout=nature,
            goal=[cycle == 0, goal],
            proofs=[proof],
            counts=(cycle, start),
        )
    )
    return True


def _integrate_wrt_q(poly: Polynomial, q_num: int, Q_num: int) -> Polynomial:
    """Integrate a polynomial in unknowns w.r.t. q from 0 to Q.

    For each term a * q^n * rest, the definite integral from 0 to Q is
    a * Q^(n+1) / (n+1) * rest, where rest is the part of the monomial without q.

    poly: the Polynomial representing dx/dt
    q_num: the number of the cycle variable
    Q_num: the number of Q (the upper limit, a simple unknown)
    """
    result: dict[Monomial, Fraction] = {}
    for monomial, coeff in poly.items():
        q_exp = 0
        rest: dict[int, int] = {}
        for num, exp in monomial:
            if num == q_num:
                q_exp = exp
            else:
                rest[num] = rest.get(num, 0) + exp
        # Integrate: ∫_0^Q q^n * rest dq = Q^(n+1)/(n+1) * rest
        new_coeff = coeff * Fraction(1, q_exp + 1)
        rest[Q_num] = rest.get(Q_num, 0) + (q_exp + 1)
        new_monomial = tuple(sorted((num, exp) for num, exp in rest.items() if exp))
        if new_monomial in result:
            result[new_monomial] += new_coeff
        else:
            result[new_monomial] = new_coeff
    return {k: v for k, v in result.items() if v != 0}
