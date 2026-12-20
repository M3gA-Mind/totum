"""How a motion ends: `hits`, `settles`, and `settles_at`.

`hits` shows when the motion reaches a value, `settles` that it comes to one, and `settles_at`
that it comes to a given one, with the convergence proofs that both use.
"""

import sys
from totum.errors import ChemError
from totum.prover.core.claims import Claim
from totum.prover.motion import Convergence
from fractions import Fraction
from totum.checking.evidence import Limit
from collections.abc import Mapping
from totum.prover.polynomials import ONE
from totum.prover.proofs import Proof
from collections.abc import Sequence
from totum.prover.motion import Settling
from totum.prover.motion import Shown
from totum.prover.core.unknowns import Unknown
from totum.prover.core.state import _PLAIN
from totum.prover.motion import _about_motion
from totum.prover.core.unknowns import _alone
from totum.prover.core.given import _as_claims
from totum.prover.core.given import _ask_for_a_start
from totum.prover.core.claims import _choices_hold
from totum.prover.core.unknowns import _formula
from totum.prover.core.given import _has_a_case
from totum.prover.core.domains import _is_defined
from totum.prover.core.unknowns import _is_plain
from totum.prover.core.unknowns import _is_plain_zero
from totum.prover.core.placement import _itself
from totum.prover.core.unknowns import _key
from totum.prover.core.given import _listed
from totum.prover.core.unknowns import _mentions
from totum.prover.core.state import _names
from totum.prover.core.given import _new_number
from totum.prover.core.state import _now
from totum.prover.core.given import _proof_with
from totum.prover.core.substitution import _replaced
from totum.prover.core.given import _use_if_defined
from totum.prover.core.arithmetic import _written_out
from totum.checking.evidence import assume
from totum.checking.evidence import forget_shown
from totum.checking.evidence import keep_shown
from totum.prover.polynomials import over
from totum.checking.evidence import settle
from totum.checking.evidence import shown_here
from totum.prover.motions.lasting import _lasts
from totum.prover.motions.system import _not_at_each_moment, _rates, _said_of_fixed, _taken_as_fixed


def hits(
    level: object,
    rates: object,
    rising_by: object,
    clock: object = None,
    deadline: object = None,
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that something below zero first comes to zero, and by when: a first hit.

    `rates` says how the unknowns change. `level` is a formula that starts below zero, and
    `rising_by` is a rate that does not change with time. This shows, for every state in which
    `level` is below zero:

    1. `rising_by` is above zero.
    2. `level` rises at a rate of at least `rising_by`.
    3. `level` has a value at every moment, also at one where it is not below zero.

    **Why that is enough.** Take the first moment at which `level` is not below zero. Until then,
    by 2, `level` has risen by at least `rising_by` times the time that went by, and by 1 that has
    no end. So if the motion goes on for at least `-level / rising_by` from the start, that moment
    comes. By 3, `level` has no jump, so at that moment it is not below zero, and it was below zero
    just before, so it is exactly zero. (A goal that was a bare `level >= 0` could not say that.)

    With `clock` and `deadline`, the theorem also says when. `clock` is an unknown whose rate is 1,
    and `deadline` is a formula that does not change. If at the start `level + rising_by *
    (deadline - clock) >= 0`, then `-level / rising_by` is at most `deadline - clock`, so at that
    moment the `clock` is at most the `deadline`. Both are shown at the same moment. The first
    claim of `goal` is `level == 0`, and the second is `deadline - clock >= 0`.

    Both claims after "at the start" are taken from the start and are not assumed by the proof: a
    user of this theorem, such as `joined`, has to show them at the moment where this one begins.
    The evidence of a theorem lists them, as the claim rests on them. As with
    `happens`, the motion may end first, and what is in `throughout` is assumed, and not shown. It
    is true at every moment, also at the first one at which `level` is zero, so that the proof can
    rest on `level` having no jump there. This says nothing about what happens after that moment.
    """
    height, rise = _formula(level), _formula(rising_by)
    if height is None or rise is None:
        raise ChemError("`level` and `rising_by` take formulas or exact numbers")
    changing = _rates(rates)
    if _mentions(rise, changing):
        raise ChemError(f"'{rise}' changes with time, and `rising_by` has to be a fixed rate")
    if (clock is None) != (deadline is None):
        raise ChemError("`clock` and `deadline` go together: say both, or neither")
    timer, late = None, None
    if clock is not None:
        late, timer = _formula(deadline), clock if isinstance(clock, Unknown) else None
        name = None if timer is None else _alone(timer)
        if late is None or timer is None or name is None:
            raise ChemError("`clock` is one unknown, and `deadline` a formula or an exact number")
        ticks = changing.get(name.number)
        if ticks is None or ticks.below or dict(ticks.top) != {ONE: Fraction(1)}:
            raise ChemError(f"'{timer}' is a clock only if its rate is exactly 1")
        if ticks.dimension != _PLAIN:
            raise ChemError(f"the rate of the clock '{timer}' is a number without a unit")
        if _mentions(late, changing):
            raise ChemError(f"'{late}' changes with time, and `deadline` has to be fixed")
        if late.dimension != timer.dimension:
            raise ChemError(f"`deadline` has to have the unit of the clock '{timer}'")
    nature, helpers = _as_claims(throughout, "throughout"), _as_claims(using, "using")
    _choices_hold("hits", changing, nature)
    assumed = [f"at every moment until then: '{claim}'" for claim in nature]
    # Both are shown by whoever uses this, such as `joined`, but a theorem on its own rests on them.
    assumed.append(f"at the start: '{Claim(-height, '>')}'")
    if late is not None and timer is not None:
        assumed.append(f"at the start: '{Claim(height + rise * (late - timer), '>=')}'")
    followed = [height, rise] + ([late] if late is not None else [])
    still = _taken_as_fixed(changing, followed, [height, *(claim.of for claim in nature)])
    assumed += _said_of_fixed(still)
    assume(assumed, sys._getframe(1).f_code)
    unmet = Claim(-height, ">")
    started = (
        [unmet] if late is None or timer is None else [unmet, height + rise * (late - timer) >= 0]
    )
    what = "all claims of `throughout`, and the level below zero"
    _ask_for_a_start([*nature, *started], _as_claims(example, "example"), changing, what)
    before, was_moving = _now.given[:], _now.moving
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.given[:] = fixed
    _now.moving = was_moving | changing.keys()
    try:
        for _ in nature:  # One may divide by what another says is not zero.
            _use_if_defined(nature)
        for claim in nature:
            if not _is_defined(claim.of):
                raise ChemError(f"'{claim}' may divide by zero, so say in `throughout` why not")
        if not _is_defined(height) or (late is not None and not _is_defined(late)):
            raise ChemError(
                f"'{height}' or its deadline may have no value at a moment, also one at which it "
                "is zero or above, so say in `throughout` why it has"
            )
        # This is shown before `level < 0` is taken: it has to hold at the moment that it ends.
        exists = _proof_with(Claim(height * height, ">="), helpers)
        if not exists:
            raise ChemError(f"cannot show that '{height}' has a value at every moment")
        _use_if_defined([unmet])
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no state was found that meets all claims of `throughout` with the level below "
                "zero. If there is one, name it with example=[x == 2, ...]"
            )
        rises = height.change(changing) if _is_defined(height) else None
        fits = rises is None or rises.dimension == rise.dimension
        if not fits and not any(_is_plain_zero(one) for one in (rises, rise) if one is not None):
            raise ChemError(
                f"`rising_by` has the wrong unit: it is how much '{height}' rises in each unit of "
                f"time, so it has the unit of its change, which is '{rises}'"
            )
        steady = _proof_with(Claim(rise, ">"), helpers) if _is_defined(rise) else None
        if not steady:
            raise ChemError(f"cannot show that '{rise}' is above zero, and `rising_by` has to be")
        if rises is None or not _is_defined(rises):
            raise ChemError(f"'{height}' or its change may have no value before it is zero")
        rising = _proof_with(Claim(rises - rise, ">="), helpers)
        if not rising:
            raise ChemError(f"'{height}' may rise more slowly than '{rise}': its change is {rises}")
        starts, goals = [unmet], [Claim(height, "==")]
        if late is not None and timer is not None:
            left = late - timer
            starts.append(Claim(height + rise * left, ">="))
            goals.append(Claim(left, ">="))
    finally:
        _now.given[:], _now.moving = before, was_moving
    keep_shown(
        _about_motion(
            "hits",
            changing,
            still,
            fixed,
            start=starts,
            throughout=nature,
            goal=goals,
            proofs=[steady, rising, exists],
            counts=(height, rise),
            clocked=None if late is None or timer is None else (timer, late),
        )
    )
    return True


def settles(
    formula: object,
    rates: object,
    at: object,
    within: object,
    never_below: object = None,
    never_above: object = None,
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that what only falls, and has a floor, comes as near as you like to one number.

    `at` names that number, which nobody knows, and `within` a margin that is `above` 0. A puck
    slides on ice that slows it down by as much as it likes, and never turns it round:

        settles(v, [(x, v), (v, -drag)], at=last, within=margin, never_below=0,
                throughout=[v >= 0, drag >= 0])

    This shows two things, for every state in which all of `throughout` is true:

    1. `formula` does not rise: its change is at most zero.
    2. It is at least `never_below`, which does not change with time.

    Then there is one number `at` such that, at every moment, `formula` is at least `at`, and `at`
    is at least `never_below`. And for each margin there is a moment from which on `formula` is
    less than `at + within`. With `never_above` in place of `never_below`, it is for what only
    rises, and all of it is the other way round.

    **Why that is enough.** Take all the numbers that `formula` is at some moment of the motion. By
    2 they have a floor, so they have a greatest one, as the real numbers have no gaps. That is
    `at`. With a margin above zero, `at + within` is more than the greatest floor, so it is not a
    floor, and at some moment `formula` is below it. By 1 it is so from then on.

    So nothing here asks that the motion goes on for ever. If it ends, `at` is what `formula` comes
    near to as it ends.

    **What it does not say.** It gives no time: the moment depends on the margin, and may come
    later than any that you name. `formula` need not ever be `at`, and `at` may be `never_below`
    itself, even if `formula` is always above that. It does not say which number `at` is.

    **`at` is one number, and not any number.** So it has to be a new unknown, with no bound of its
    own, and nothing may be given or assumed about it here. Nor about the margin, or it would not
    be any margin. `joined` keeps what `at` stands for: there it cannot be used for anything else,
    and only another unknown can be put in for it. Nor can one theorem use it for two things that
    settle, as in `a() and b()`, as that would read as if both came to the same number.

    `throughout` holds what is true at every moment. It is assumed, and not shown, as in `happens`,
    and often `lasts` shows it. Unknowns without a rate are taken as fixed as they are there, and
    `using` and `example` help in the same way.
    """
    value, changing = _formula(formula), _rates(rates)
    if value is None:
        raise ChemError(f"settles takes a formula in unknown numbers, not {formula!r}")
    if (never_below is None) == (never_above is None):
        raise ChemError(
            "say what it never falls below, as in never_below=0, or what it never rises above, as "
            "in never_above=1, and not both"
        )
    falls = never_below is not None
    bound = _formula(never_below if falls else never_above)
    if bound is None:
        raise ChemError("`never_below` and `never_above` take a formula or an exact number")
    limit, margin = _new_number(at, "at"), _new_number(within, "within")
    if limit.above is not None:
        raise ChemError(
            f"{limit.text} is above {limit.above} by its own bound, and nothing is known of where "
            "it settles; make it without `above`"
        )
    if margin.above is None or margin.above < 0:
        raise ChemError(f"the margin has to be above zero, as in unknown('{margin.text}', above=0)")
    if _mentions(bound, changing):
        raise ChemError(f"'{bound}' changes with time, and what it never passes has to be fixed")
    nature, helpers = _as_claims(throughout, "throughout"), _as_claims(using, "using")
    _choices_hold("settles", changing, nature)
    before, was_moving = _now.given[:], _now.moving
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    taken = {limit.number, margin.number}
    about = [claim.of for claim in (*nature, *fixed)]
    if len(taken) < 2 or taken & changing.keys():
        raise ChemError("`at` and `within` are two numbers that do not change with time")
    for one in (value, bound, *changing.values(), *about):
        if _mentions(one, taken):
            raise ChemError(
                f"'{one}' has {limit.text} or {margin.text} in it. What settles, its bound, the "
                "rates, and all that is assumed have to be without them. To assume something about "
                f"{limit.text}, use this theorem in `joined`"
            )
    assumed = [f"at every moment: '{claim}'" for claim in nature]
    still = _taken_as_fixed(changing, [value, bound, _itself(margin)], about)
    assumed += _said_of_fixed(still)
    assumed += _said_of_limits({limit.number: value})
    assume(assumed, sys._getframe(1).f_code)
    settle(_as_limits({limit.number: value}))
    _ask_for_a_start(nature, _as_claims(example, "example"), changing, "all claims of `throughout`")
    _now.given[:] = fixed
    _now.moving = was_moving | changing.keys()
    try:
        for _ in nature:  # One may divide by what another says is not zero.
            _use_if_defined(nature)
        for claim in nature:
            if not _is_defined(claim.of):
                raise ChemError(f"'{claim}' may divide by zero, so say in `throughout` why not")
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no state was found that meets all claims of `throughout`. If there is one, name "
                "it with example=[x == 2, ...]"
            )
        rate = value.change(changing) if _is_defined(value) and _is_defined(bound) else None
        if rate is None or not _is_defined(rate):
            raise ChemError(f"'{value}', its change, or its bound may have no value at some moment")
        gap = value - bound if falls else bound - value
        kept = Claim(gap, ">=")
        floor = _proof_with(kept, helpers)
        if not floor:
            raise _not_at_each_moment(f"that '{value}' never passes '{bound}'", kept)
        turns = Claim(-rate if falls else rate, ">=")
        steady = _proof_with(turns, helpers)
        if not steady:
            way = "rises" if falls else "falls"
            raise _not_at_each_moment(f"that '{value}' never {way}: its change is {rate}", turns)
    finally:
        _now.given[:], _now.moving = before, was_moving
    last, most = _itself(limit), _itself(margin)
    over = value - last if falls else last - value
    near = Claim(most - over, ">")
    beyond = Claim(last - bound if falls else bound - last, ">=")
    keep_shown(
        _about_motion(
            "settles",
            changing,
            [*still, limit],
            fixed,
            throughout=nature,
            goal=[near],
            always=[Claim(over, ">="), near, beyond],
            proofs=[floor, steady],
            limits={limit.number: value},
            settling=Settling(margin.number, bound, falls),
            example_start=(claim for claim in before if _mentions(claim.of, changing)),
        )
    )
    return True


def settles_at(
    formula: object,
    rates: object,
    *,
    at: Sequence[object],
    within: object,
    lyapunov: object,
    box: Sequence[object],
    always: Sequence[object] = (),
    never_falls: Sequence[object] = (),
    order: int = 0,
    at_limit: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Prove that a polynomial motion continues forever and approaches a named equilibrium.

    Give each moving unknown a target in `at=[(x, target), ...]` and closed bounds in
    `box=[(x, lower, upper), ...]`. The targets and bounds are fixed polynomials. From
    `always` and `never_falls` at the start, `lasts` shows that the motion stays in the box.
    Unknowns without rates are fixed.

    On the box, the Lyapunov polynomial must be least at the target and never increase.
    Where its rate and the next `order` derivatives all vanish, the state must be the target.
    Use 0 for strict decrease away from the target or up to 4 for LaSalle's invariance
    principle. Every accumulation point lies on a path where the Lyapunov polynomial is
    constant, so these polynomial equalities must hold at each accumulation point.

    The formula eventually stays within every positive margin of its value at the target.
    Use a fresh `unknown(..., above=0)` for `within`, in the formula's units. Each weak
    inequality or equality in `at_limit` must hold along the motion by `lasts`. Its value
    at the target follows by continuity, taking the margin to zero.
    """
    caller = sys._getframe(1).f_code
    changing = _rates(rates)
    if not changing or type(order) is not int or not 0 <= order <= 4:
        raise ChemError("settles_at needs rates and an order from 0 through 4")
    margin = _new_number(within, "within")
    if margin.above != 0 or margin.below is not None or margin.between is not None:
        raise ChemError("within needs a fresh margin declared with only above=0")
    value = _convergence_polynomial(formula)
    energy = _convergence_polynomial(lyapunov)
    bounds = _convergence_coordinates(box, changing, "box", 2)
    point = {
        number: target
        for number, (target,) in _convergence_coordinates(at, changing, "at", 1).items()
    }
    region = {number: (low, high) for number, (low, high) in bounds.items()}
    faces = [
        face
        for number, (low, high) in region.items()
        for face in (_itself(_names[number]) >= low, _itself(_names[number]) <= high)
    ]
    strict, weak = _as_claims(always, "always"), _as_claims(never_falls, "never_falls")
    closed = _as_claims(at_limit, "at_limit")
    if any(claim.kind not in (">=", "==") for claim in closed):
        raise ChemError("at_limit takes closed comparisons with >=, <=, or ==")
    fixed = [claim for claim in _now.given if not _mentions(claim.of, changing)]
    polynomials = [
        *changing.values(),
        value,
        energy,
        *point.values(),
        *(bound for pair in region.values() for bound in pair),
        *(claim.of for claim in [*strict, *weak, *closed, *fixed]),
    ]
    for polynomial in polynomials:
        _convergence_polynomial(polynomial)
    if margin.number in changing or any(
        _mentions(polynomial, {margin.number})
        for polynomial in [*polynomials, *(claim.of for claim in _now.given)]
    ):
        raise ChemError(
            "within must be a fresh margin, separate from the motion and its assumptions"
        )
    target_value = _replaced(value, point)
    delta = value - target_value
    near = (Claim(_itself(margin) - delta, ">"), Claim(_itself(margin) + delta, ">"))
    proofs = _convergence_proofs(
        changing, point, fixed, faces, energy, order, _as_claims(using, "using")
    )
    earlier = len(shown_here())
    try:
        _lasts(caller, rates, strict, weak, using=using, example=example, so=[*faces, *closed])
        (invariant,) = shown_here()[earlier:]
        assert isinstance(invariant, Shown)
    finally:
        forget_shown(earlier)
    still = _taken_as_fixed(changing, [*polynomials, _itself(margin)], [])
    fixed_names = still + [_names[number] for number in sorted(invariant.fixed)]
    assume(_said_of_fixed(fixed_names), caller)
    keep_shown(
        _about_motion(
            "settles_at",
            changing,
            fixed_names,
            fixed,
            start=invariant.start,
            goal=near,
            always=(*near, *(Claim(_replaced(c.of, point), c.kind) for c in closed)),
            proofs=proofs,
            convergence=Convergence(
                invariant, region, point, value, margin.number, energy, order, tuple(closed)
            ),
        )
    )
    return True


def _convergence_polynomial(value: object) -> Unknown:
    found = _formula(value)
    if found is None or not _is_plain(found):
        raise ChemError("settles_at takes only polynomials in ordinary unknowns and exact numbers")
    return found


def _convergence_coordinates(
    entries: Sequence[object], changing: Mapping[int, Unknown], word: str, size: int
) -> dict[int, tuple[Unknown, ...]]:
    coordinates = {}
    for entry in _listed(entries, word, "coordinate tuples"):
        if not isinstance(entry, tuple) or len(entry) != size + 1:
            raise ChemError(f"{word} needs one tuple for each moving unknown")
        name = _new_number(entry[0], word)
        if name.number not in changing or name.number in coordinates:
            raise ChemError(f"{word} needs each moving unknown exactly once")
        values = tuple(_convergence_polynomial(one) for one in entry[1:])
        for value in values:
            if _mentions(value, changing):
                raise ChemError(f"{word} needs fixed bounds or targets")
            _itself(name) - value  # Check the units, allowing a plain zero.
        coordinates[name.number] = values
    if coordinates.keys() != changing.keys():
        raise ChemError(f"{word} needs each moving unknown exactly once")
    return {number: coordinates[number] for number in changing}


def _convergence_proofs(
    changing: Mapping[int, Unknown],
    point: Mapping[int, Unknown],
    fixed: Sequence[Claim],
    faces: Sequence[Claim],
    energy: Unknown,
    order: int,
    helpers: Sequence[Claim],
) -> list[Proof]:
    def prove(claim: Claim, what: str) -> Proof:
        proof = _proof_with(claim, helpers)
        if proof is None:
            raise _not_at_each_moment(what, claim)
        return proof

    before, was_moving = _now.given[:], _now.moving
    _now.given[:] = fixed
    _now.moving = was_moving | changing.keys()
    try:
        proofs = [
            prove(Claim(_replaced(rate, point), "=="), "that the target is an equilibrium")
            for rate in changing.values()
        ]
        _now.given[:] = [*fixed, *faces]
        proofs.append(
            prove(Claim(energy - _replaced(energy, point), ">="), "that the target is least")
        )
        rate = energy.change(changing)
        proofs.append(prove(Claim(-rate, ">="), "that the Lyapunov function never increases"))
        zeros = [Claim(rate, "==")]
        for _ in range(order):
            rate = rate.change(changing)
            zeros.append(Claim(rate, "=="))
        _now.given[:] = [*fixed, *faces, *zeros]
        proofs.extend(
            prove(
                Claim(_itself(_names[number]) - target, "=="),
                "that the zero derivatives isolate the target",
            )
            for number, target in point.items()
        )
        return proofs
    finally:
        _now.given[:], _now.moving = before, was_moving


def _as_limits(limits: Mapping[int, Unknown]) -> dict[int, Limit]:
    """What the evidence keeps of each limit, so that no claim gives one name to two."""
    return {
        x: Limit(
            _names[x].text,
            str(of),
            (_key(_written_out(of.top)), frozenset((k.terms, n) for k, n in of.below.items())),
        )
        for x, of in limits.items()
    }


def _said_of_limits(limits: Mapping[int, Unknown]) -> list[str]:
    """How the evidence says that an unknown is no longer any number."""
    return [f"'{_names[x].text}' is the number at which '{of}' settles" for x, of in limits.items()]
