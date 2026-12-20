"""Continuous rates, invariants, timed goals, and convergence proofs."""

import sys
from collections.abc import Container, Iterable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from types import CodeType, NotImplementedType

from totum.checking.evidence import (
    Limit,
    assume,
    forget_shown,
    keep_shown,
    settle,
    shown_here,
)
from totum.errors import ChemError
from totum.numbers.dimensions import Dimension
from totum.prover.core import (
    _NO_PARTS,
    _PLAIN,
    Claim,
    Unknown,
    _a_case,
    _all_names_in,
    _alone,
    _as_claims,
    _ask_for_a_start,
    _Below,
    _choices_hold,
    _formula,
    _found_but_for,
    _has_a_case,
    _help_from,
    _is_defined,
    _is_ordinary_name,
    _is_plain,
    _is_plain_zero,
    _is_unknown,
    _itself,
    _key,
    _listed,
    _mentions,
    _multiply,
    _Name,
    _names,
    _names_in,
    _new_number,
    _now,
    _parts_of,
    _proof_with,
    _put_in,
    _refuse_wave_placement,
    _replaced,
    _spoken,
    _unknowns_in,
    _use_if_defined,
    _use_if_shown,
    _wave_angles_in,
    _written_out,
    wave,
)
from totum.prover.events import (
    _events,
    _keep_through,
)
from totum.prover.motion import (
    Convergence,
    Jump,
    Settling,
    Shown,
    _about_motion,
)
from totum.prover.polynomials import (
    ONE,
    Monomial,
    Polynomial,
    add,
    over,
)
from totum.prover.proofs import (
    ByRates,
    Proof,
)


@dataclass(frozen=True)
class Motion:
    """A named set of states and their rates of change.

    The rates are formulas in the states and any fixed parameters. Adding motions sums rates for
    shared states and keeps rates for distinct states. The same value can be passed to `lasts`,
    `happens`, `settles`, and the other words that take rates. For affine rates in at most six
    states, `equilibrium(state)` derives that coordinate of the unique point where every rate is
    zero, when the rate matrix is provably nonsingular.
    """

    rates: tuple[tuple[Unknown, Unknown], ...]

    @property
    def states(self) -> tuple[Unknown, ...]:
        """The unknowns that have rates in this motion."""
        return tuple(state for state, _ in self.rates)

    def equilibrium(self, state: Unknown) -> Unknown:
        """Derive one coordinate of a unique affine equilibrium, if it exists."""
        return _motion_equilibrium(self, state)

    def __add__(self, other: object) -> Motion | NotImplementedType:
        """Combine motions by adding rates of shared states."""
        if not isinstance(other, Motion):
            return NotImplemented
        rates: dict[int, tuple[Unknown, Unknown]] = {}
        for state, rate in (*self.rates, *other.rates):
            name = _alone(state)
            if name is None:
                raise ChemError(f"a motion can only combine rates for one state, not {state!r}")
            previous = rates.get(name.number)
            rates[name.number] = (state, rate if previous is None else previous[1] + rate)
        return motion(tuple(rates.values()))


def motion(rates: object) -> Motion:
    """Name a motion once, then use it wherever a rate list is accepted.

    `rates` has the same pairs as `lasts`, such as `motion([(x, k * (total - x) - d * x)])`.
    Add motion values with `+` to sum rates for shared states and keep rates for distinct states.
    The states and rates are checked when the motion is made or combined. Its equilibrium can be
    derived when a state has one affine rate, as `motion.equilibrium(x)`.
    """
    pairs = list(rates) if isinstance(rates, list | tuple) else [rates]
    changing = _rates(pairs)
    kept: list[tuple[Unknown, Unknown]] = []
    for pair in pairs:
        if isinstance(pair, tuple) and len(pair) == 2 and isinstance(pair[0], Unknown):
            name = _alone(pair[0])
            if name is not None:
                kept.append((pair[0], changing[name.number]))
    return Motion(tuple(kept))


def _motion_equilibrium(moving: Motion, state: Unknown) -> Unknown:
    """Solve affine motion rates for their zero, keeping all parameters exact."""
    name = _alone(state)
    if name is None:
        raise ChemError(f"an equilibrium needs one state unknown, not {state!r}")
    state_numbers = set()
    for variable, _ in moving.rates:
        variable_name = _alone(variable)
        if variable_name is not None:
            state_numbers.add(variable_name.number)
    if name.number not in state_numbers:
        raise ChemError(f"'{state}' is not a state in this motion")
    if len(state_numbers) > 1:
        return _coupled_motion_equilibrium(moving, name.number)
    rate = None
    for variable, candidate in moving.rates:
        variable_name = _alone(variable)
        if variable_name is not None and variable_name.number == name.number:
            rate = candidate
            break
    assert rate is not None
    if rate.below:
        raise ChemError(
            f"cannot derive an equilibrium from '{rate}', which has a denominator; "
            "use an affine rate"
        )
    constant: dict[Monomial, Fraction] = {}
    slope: dict[Monomial, Fraction] = {}
    changing: set[int] = set()
    for variable, _ in moving.rates:
        variable_name = _alone(variable)
        if variable_name is not None:
            changing.add(variable_name.number)
    for monomial, coefficient in rate.top.items():
        powers = dict(monomial)
        power = powers.pop(name.number, 0)
        if power not in (0, 1):
            raise ChemError(f"cannot derive an equilibrium from nonlinear rate '{rate}'")
        if changing & powers.keys():
            raise ChemError(
                f"cannot derive an equilibrium for '{state}' while its rate depends on "
                "another state"
            )
        if power:
            slope[tuple(sorted(powers.items()))] = coefficient
        else:
            constant[monomial] = coefficient
    if not slope:
        raise ChemError(f"the rate of '{state}' is constant, so it has no unique equilibrium")
    slope_unit = tuple(a - b for a, b in zip(rate.dimension, state.dimension, strict=True))
    intercept = Unknown(constant, {}, rate.dimension)
    gradient = Unknown(slope, {}, slope_unit)
    if _mentions(intercept, changing) or _mentions(gradient, changing):
        raise ChemError(
            f"cannot derive an equilibrium for '{state}' while a rate coefficient depends "
            "on a changing state"
        )
    try:
        return -intercept / gradient
    except ChemError as error:
        raise ChemError(
            f"cannot derive an equilibrium because the rate's slope '{gradient}' may be zero"
        ) from error


def _coupled_motion_equilibrium(moving: Motion, requested: int) -> Unknown:
    """Solve and check a small affine system of rates with Cramer's rule."""
    from totum.algebra.vectors import Matrix, det

    states = [_alone(state) for state, _ in moving.rates]
    if any(state is None for state in states):
        raise ChemError("a coupled equilibrium needs one unknown per motion state")
    names = [state.number for state in states if state is not None]
    if len(names) != len(set(names)):
        raise ChemError("cannot derive a coupled equilibrium from repeated state rates")
    if len(names) > 6:
        raise ChemError("cannot derive a coupled equilibrium for more than 6 states")
    by_state = {number: column for column, number in enumerate(names)}
    rows: list[list[Unknown]] = []
    constants: list[Unknown] = []
    for state, rate in moving.rates:
        if not _is_plain(rate):
            raise ChemError(
                f"cannot derive a coupled equilibrium from non-polynomial rate '{rate}'"
            )
        state_name = _alone(state)
        assert state_name is not None
        constant: dict[Monomial, Fraction] = {}
        coefficients: list[dict[Monomial, Fraction]] = [{} for _ in names]
        for monomial, coefficient in rate.top.items():
            powers = dict(monomial)
            present = [(number, powers.pop(number)) for number in names if number in powers]
            if len(present) > 1 or (present and present[0][1] != 1):
                raise ChemError(f"cannot derive a coupled equilibrium from nonlinear rate '{rate}'")
            if present:
                number, _ = present[0]
                reduced = tuple(sorted(powers.items()))
                column = by_state[number]
                coefficients[column][reduced] = (
                    coefficients[column].get(reduced, Fraction(0)) + coefficient
                )
            else:
                constant[monomial] = coefficient
        intercept = Unknown(constant, {}, rate.dimension)
        if _mentions(intercept, names):
            raise ChemError(
                f"cannot derive a coupled equilibrium for '{state}': a rate coefficient depends "
                "on a changing state"
            )
        constants.append(-intercept)
        row = []
        for coefficient_terms, (variable, _) in zip(coefficients, moving.rates, strict=True):
            value = Unknown(
                coefficient_terms,
                {},
                tuple(a - b for a, b in zip(rate.dimension, variable.dimension, strict=True)),
            )
            if _mentions(value, names):
                raise ChemError(
                    f"cannot derive a coupled equilibrium for '{state}': a rate coefficient "
                    "depends on a changing state"
                )
            row.append(value)
        rows.append(row)
    determinant = det(Matrix(rows))
    solutions: list[Unknown] = []
    for column, (state, _) in enumerate(moving.rates):
        replaced = [
            [*row[:column], constant, *row[column + 1 :]]
            for row, constant in zip(rows, constants, strict=True)
        ]
        try:
            value = det(Matrix(replaced)) / determinant
        except ChemError as error:
            raise ChemError(
                "cannot derive a coupled equilibrium because its rate matrix may be singular"
            ) from error
        if value.dimension != state.dimension and not _is_plain_zero(value):
            raise ChemError(
                f"cannot derive a coupled equilibrium for '{state}': the units do not match"
            )
        solutions.append(value)
    substitutions = dict(zip(names, solutions, strict=True))
    for _, rate in moving.rates:
        residual = _replaced(rate, substitutions)
        if residual.top or not _is_defined(residual):
            raise ChemError(
                f"cannot verify the coupled equilibrium: '{rate}' does not vanish there"
            )
    return solutions[by_state[requested]]


def _rates(rates: object) -> dict[int, Unknown]:
    found = {}
    if isinstance(rates, Motion):
        rates = rates.rates
    pairs = list(rates) if isinstance(rates, list | tuple) else [rates]
    time = None
    for pair in pairs:
        if not isinstance(pair, tuple) or len(pair) != 2 or not isinstance(pair[0], Unknown):
            raise ChemError("say how each unknown changes as pairs, such as [(place, speed)]")
        one, rate = pair[0], _formula(pair[1])
        one._without_partial("give a rate to")
        name = _alone(one)
        if rate is None or name is None:
            raise ChemError(f"only a single unknown has a rate of its own, and not {one}")
        if name.trig is not None:
            raise ChemError(
                f"give the rate of the angle whose wave {one} is, and not of the wave itself"
            )
        if name.analytic is not None:
            raise ChemError(f"give a rate for the argument of {one}, not for the function itself")
        if name.pi_symbol or name.whole or name.whole_turn:
            raise ChemError(f"{one} is a fixed number, and has no rate")
        if name.number in found:
            raise ChemError(f"{one} has two rates")
        if not _is_plain_zero(rate):
            unit = tuple(a - b for a, b in zip(one.dimension, rate.dimension, strict=True))
            if time not in (None, unit):
                raise ChemError(f"the rate of {one} is for another unit of time than the others")
            time = unit
        found[name.number] = rate
    return found


def _taken_as_fixed(
    changing: Mapping[int, Unknown], followed: Sequence[Unknown], seen: Sequence[Unknown]
) -> list[_Name]:
    """The unknowns that have no rate, and have to be fixed for a claim about motion to hold.

    `followed` holds the formulas whose change is worked out, and a rate that has to be fixed. An
    unknown in them without a rate counts as one that never changes. So does one that something is
    given about, or that is `above` a number, as that is used at every moment.

    Any other is only in the rates, or in what is `seen` at one moment at a time. Each step of the
    proof is about one moment, and takes the unknown for any number that fits what is said of that
    moment. So it may be another number at the next, and the claim covers that.
    """
    # An unknown may be in what is given and nowhere else, and still lend the proof its bound.
    given = [claim.of for claim in _now.given if not _mentions(claim.of, changing)]
    everything = [*changing.values(), *followed, *seen, *given]
    given_about = {one.number for one in _unknowns_in(given)}
    matters = {one.number for one in _unknowns_in(followed)} | given_about
    return [
        one
        for one in _unknowns_in(everything)
        if one.number not in changing and (one.number in matters or one.above is not None)
    ]


def _said_of_fixed(names: Iterable[_Name]) -> list[str]:
    """How the evidence lists the unknowns that are taken as fixed."""
    still = sorted({one.text for one in names})
    return ["taken as fixed, having no rate: " + ", ".join(still)] if still else []


def change(formula: object, rates: object) -> Unknown:
    """How fast a formula changes, if each unknown changes at the rate that is given for it.

    `rates` is a list of pairs, such as `[(place, speed), (speed, force / mass)]`. An unknown that
    is not in it stays the same.
    """
    value = _formula(formula, partials=True)
    if value is None:
        raise ChemError(f"change takes a formula, not {formula!r}")
    value._without_partial("take the directional rate of")
    return value.change(_rates(rates))


def lasts(
    rates: object,
    always: Sequence[object],
    never_falls: Sequence[object] = (),
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
    events: Sequence[object] = (),
    so: Sequence[object] = (),
) -> bool:
    """Show that something true at the start stays true for as long as the motion goes on.

    `rates` says how the unknowns change. `always` holds claims with `>`, and `never_falls` claims
    with `>=`. If all are true at the start, then they are true at every later time. This shows:

    1. While every claim in `always` is true, what is in `never_falls` does not fall: its change is
       at least zero. Each may build on those before it.
    2. If every claim in `always` were only just true, with `>=` for `>`, then those in
       `never_falls` would make it true with room to spare.

    **Why that is enough.** Take the first time at which a claim in `always` is not true. Until
    then nothing in `never_falls` fell, so each is still true at that time, as it changes without a
    jump. At that time those in `always` are at least just true, for the same reason. So by 2 they
    are true. And each still has a value a moment later, as it has one from `throughout` and from
    those before it in `always`, which this puts in such an order. As each is above zero then and
    changes without a jump, all stay true a while longer, so there is no such time. A claim in
    `never_falls` gives none of them a value, as it may be true at that time only: with
    `-x^2 >= 0`, `1 + sqrt(-x^2) > 0` is true where x is 0 and has no value anywhere else. An
    integral whose value is not known may not move in a claim of `always`, as it may jump.

    A claim `p > 0` in `always`, such as `a > 0` for an amount that a reaction uses up, or
    `T - room > 0` for a cup that cools, may last in another way. Its change is written as `p`
    times a share, plus a rest: `-k a b` is `a` times `-k b`, plus nothing, and `-k (T - room)` is
    `T - room` times `-k`. It lasts if

    2a. while every claim in `always` is true, the rest is at least zero, and
    2b. the share has a value even where the claims in `always` are only just true.

    **Why that is enough.** Until the first time at which a claim in `always` is not true, `p`
    changes at least at its share of itself. So it is at least what it was at the start, times e to
    the sum of its share over that time. The share has a value up to that time and changes without a
    jump, so the sum is a number, and `p` is still above zero there. For this, what is in the share
    and has no rate is taken to be fixed: with `v' = -d v` and a `d` that may be any number at each
    moment, `v = (1 - t)^2` would get to zero. So would one with an integral in it whose value is
    not known, and that moves. Its share being only bounded where `p` is near zero
    is what 2b asks: a change of `-sqrt(x)`, or `-1/x`, empties `x` in a finite time. This is the
    rule for Darboux inequalities of differential dynamic logic (Platzer and Tan, J. ACM 67, 2020).
    For one unknown, the share is what is left of each term with it in it. For a claim about more,
    a search looks for a share, as it looks for any other proof, and nothing trusts what it finds.

    `throughout` holds what nature makes true at every moment, such as a bound on a force. It is
    assumed, and not shown. An unknown that moves in a way nobody knows needs a rate too, such as
    `(width, unknown("width'", "m/s"))`, and is taken to change without a jump. One without a rate
    is taken to be fixed if it is in `always`, in `never_falls`, or in a share, if something is
    given about it, or if it is `above` a number. Any other may be another number at each moment.

    `using` holds claims that help. Each is shown first, wherever it can be, from those before it.
    With `r != 0` there, for an `r` that a rate divides by, `r > 0` may last where it else would
    not: a motion obeys its rates for as long as it goes on, so it ends before `r` gets to zero.
    That is why one has to ask for it. With `x' = -1/x`, what lasts is true, and soon over.

    At least one state has to meet all of these at once, or they would show anything. It is looked
    for, and `example` names one as it does for `given`.

    What is given and has an unknown that changes is not used, as it may be true only at the start.
    Nor is what such an unknown is `above`. If nature keeps it there, say so in `throughout`.

    `events` holds sudden changes, each made by `event`, such as a bounce. The motion is then a row
    of flights. In a flight the unknowns change at their rates, without a jump. Between two flights
    one event happens, and the next flight starts from what it makes of the last state. For each
    event this shows one more thing:

    3. If every claim is true just before the event, with all of `throughout` and of its `when`,
       then every claim is true of what the event makes of that state.

    **Why that is enough.** The claims are true at the start of the first flight. By 1 and 2 they
    are true at every moment of a flight that starts with them true, its last moment too. By 3 the
    next flight starts with them true. So they hold in every flight, after any number of events.

    This says nothing about whether or when an event happens: it holds for every mix of flights and
    events. All of `throughout` is assumed at every moment of every flight, the first and the last
    too. So what keeps a flight inside its bounds, such as a floor, is in `throughout`. If events
    pile up, as the bounces of a ball that comes to rest do, the claims hold at every moment before
    they have all happened, and nothing is said of what comes after. An unknown that an event
    changes needs a rate, which can be 0.

    `so` holds claims that follow from the others at every moment, such as a height that is at most
    what the energy allows. Each is shown from `always`, `never_falls`, and `throughout`, which are
    true at every moment. It does not have to be true with room to spare, or to never fall.

    The evidence of the theorem says what has to be true at the start, what is assumed, and which
    unknowns are taken to be fixed.
    """
    return _lasts(
        sys._getframe(1).f_code, rates, always, never_falls, throughout, using, example, events, so
    )


_LASTS = "all claims of `always`, `never_falls`, and `throughout`"


def _lasts(
    caller: CodeType,
    rates: object,
    always: Sequence[object],
    never_falls: Sequence[object] = (),
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
    events: Sequence[object] = (),
    so: Sequence[object] = (),
) -> bool:
    """`lasts`, for the theorem that `caller` is in: a rule that is built on it asks in its name."""
    changing = _rates(rates)
    strict, weak = _as_claims(always, "always"), _as_claims(never_falls, "never_falls")
    if any(c.kind != ">" for c in strict) or any(c.kind != ">=" for c in weak):
        raise ChemError("`always` takes claims with > or <, and `never_falls` those with >= or <=")
    if not strict and not weak:
        raise ChemError("say what lasts, as in always=[x > 0]")
    nature, helpers = _as_claims(throughout, "throughout"), _as_claims(using, "using")
    _choices_hold("lasts", changing, nature)
    helpers, divided_by = _not_zero_by_rates(helpers, changing)
    follows = _as_claims(so, "so")
    _ask_for_a_start([*nature, *strict, *weak], _as_claims(example, "example"), changing, _LASTS)
    starts = [f"at the start: '{claim}'" for claim in [*strict, *weak]]
    starts += [f"at every moment: '{claim}'" for claim in nature]
    jumps = _events(events, changing)
    event_claims = [
        *strict,
        *weak,
        *nature,
        *follows,
        *helpers,
        *_now.given,
        *(claim for one in jumps for claim in one.when),
    ]
    event_angles = _wave_angles_in(*event_claims, *changing.values(), *(one.steps for one in jumps))
    for one in jumps:
        _refuse_wave_placement(one.steps, event_angles, "events")
    starts += [f"just before the event '{one}': '{claim}'" for one in jumps for claim in one.when]
    followed = [claim.of for claim in [*strict, *weak]]
    # What an event makes, and what holds just before it, is about one moment, as `throughout` is.
    # So is what follows at each moment.
    seen = [claim.of for claim in [*nature, *follows]]
    seen += [part for one in jumps for part in [*one.steps.values(), *(c.of for c in one.when)]]
    assume(starts, caller)
    was_moving = _now.moving
    before = _now.given[:]
    _now.given[:] = [claim for claim in before if not _mentions(claim.of, changing)]
    fixed = _now.given[:]
    _now.moving = was_moving | changing.keys()
    both = (*strict, *weak)
    kept: list[Jump] = []
    try:
        _now.given.extend([*nature, *strict, *weak])
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no state was found that meets all claims of `always`, `never_falls`, and "
                "`throughout`. If there is one, name it with example=[x == 2, ...]"
            )
        # Each claim with > has a value from those before it, and they are written in that order.
        strict = _in_order_of_values(strict, fixed, nature, changing)
        both = (*strict, *weak)
        _now.given[:] = [*fixed, *divided_by]
        _now.given.extend(strict)
        _use_if_defined(nature)
        proofs: list[Proof | InProportion] = []
        for claim in weak:
            rate = Claim(claim.of.change(changing), ">=")
            proof = _proof_with(rate, helpers) if _is_defined(claim.of) else None
            if not proof:
                raise ChemError(
                    f"cannot show that '{claim}' does not fall: its change is {rate.of}"
                )
            proofs.append(proof)
            _now.given.append(claim)
            _use_if_defined(nature)
        while_true = _now.given[:]
        # At that one time, a formula may divide by what has just become zero. It says nothing then.
        _now.given[:] = [*fixed, *divided_by]
        just_true = [Claim(claim.of, ">=") for claim in strict]
        for _ in range(len(strict) + len(weak) + len(nature)):
            _use_if_defined([*just_true, *weak, *nature])
        if not all(_is_defined(claim.of) for claim in strict):
            raise ChemError("a claim in `always` may come to divide by zero, so multiply it out")
        waiting = [*strict]
        while waiting:
            tried = [(claim, claim.proof(quickly=True)) for claim in waiting]
            if not any(proof for _, proof in tried):
                tried = [(claim, _proof_with(claim, helpers)) for claim in waiting]
            settled = [claim.once_shown(proof) for claim, proof in tried if proof]
            proofs += [proof for _, proof in tried if proof]
            done = [claim for claim, proof in tried if proof]
            if not settled:
                why = {id(c): _in_proportion(c, changing, while_true, helpers) for c in waiting}
                shares = [one for one in why.values() if isinstance(one, InProportion)]
                for found in shares:
                    # It is added up over time, so it may not jump.
                    _refuse_moving_integrals(found.share, changing)
                # Such a claim is taken as it is by those after it, which the checker allows.
                done = [one.claim for one in shares]
                proofs += shares
                if not done:
                    # One that cannot be shown may be why another cannot, so all of them are named.
                    more = "".join(f"; nor that '{c}' lasts{why[id(c)]}" for c in waiting[1:])
                    raise ChemError(
                        f"cannot show that '{waiting[0]}' lasts{why[id(waiting[0])]}{more}"
                    )
                settled = done
            _now.given.extend(settled)
            waiting = [claim for claim in waiting if not any(claim is one for one in done)]
        # All that is given now was shown from what is true at each moment of a flight, the last
        # one too. What follows is shown from that, as it is written down: from each claim, and
        # from all of `throughout` that has a value.
        _now.given[:] = fixed
        _now.given.extend([*strict, *weak])
        _use_if_defined(nature)
        for claim in follows:
            if not _is_defined(claim.of):
                raise ChemError(
                    f"'{claim}' may divide by zero, so say in `always` or `throughout` why not"
                )
            proof = _proof_with(claim, helpers)
            if not proof:
                case = _a_case([*_now.given, claim.opposite()])
                raise ChemError(
                    f"cannot show that '{claim}' follows at every moment"
                    + (f": it fails for {_spoken(case)}" if case else "")
                )
            proofs.append(proof)
            _now.given.append(claim.once_shown(proof))
        at_each_moment = _now.given[:]
        for one in jumps:
            _now.given[:] = at_each_moment
            kept.append(_keep_through(one, both, nature, helpers))
    finally:
        _now.given[:], _now.moving = before, was_moving
    # A share is added up over time, so what is in it is followed as well. One that could be any
    # number at each moment could grow without bound, and the sum with it.
    followed += [proof.share for proof in proofs if isinstance(proof, InProportion)]
    still = _taken_as_fixed(changing, followed, seen)
    assume(_said_of_fixed(still), caller)
    ends = [str(claim.of) for claim in divided_by]
    assume(
        [f"the motion ends before '{one}' gets to zero, as a rate divides by it" for one in ends],
        caller,
    )
    keep_shown(
        _about_motion(
            "lasts",
            changing,
            still,
            fixed,
            start=both,
            throughout=nature,
            always=(*both, *follows),
            proofs=proofs,
            events=kept,
        )
    )
    return True


def _not_zero_by_rates(
    helpers: Sequence[Claim], changing: Mapping[int, Unknown]
) -> tuple[list[Claim], list[Claim]]:
    """The claims that help, without those that the rates show, and then these.

    The rates show that what moves and is divided by in them is not zero at any moment. A rate of 0
    divides by nothing, however it was written: `0 / x` has a value where `x` is zero.
    """
    dividing = [rate for rate in changing.values() if rate.top]
    bases = {_key(key.base): key.base for rate in dividing for key in rate.below}
    others, shown = [], []
    for claim in helpers:
        base = bases.get(_key(claim.of.top)) if claim.kind == "!=" and not claim.of.below else None
        if base is None or not _mentions(claim.of, changing):
            others.append(claim)
        else:
            shown.append(Claim(Unknown(base, {}, _PLAIN), "!=").once_shown(ByRates()))
    return others, shown


def _in_order_of_values(
    strict: Sequence[Claim],
    fixed: Sequence[Claim],
    nature: Sequence[Claim],
    changing: Mapping[int, Unknown],
) -> list[Claim]:
    """The claims of `always` in an order in which each has a value where those before it are true.

    Just after the first moment at which a claim is only just true, each claim with > has to have
    a value, or being true then says nothing of a moment later: `1 + sqrt(-x^2) > 0` is true where
    x is 0, and has no value anywhere else. So the first has a value from what is true at every
    moment, the next also from the first, and so on. None from itself, from one after it, or from
    one in `never_falls`, which may be true at that moment only. Of those that can come next, the
    first in `always` does. And no integral in one whose value is not known moves, as it may jump.
    """
    ordered: list[Claim] = []
    waiting = list(strict)
    while waiting:
        _now.given[:] = [*fixed, *ordered]
        _use_if_defined(nature)
        found = next((claim for claim in waiting if _is_defined(claim.of)), None)
        if found is None:
            raise ChemError(
                f"cannot show that '{waiting[0]}' has a value at every moment, from `throughout` "
                "and the other claims in `always`. Without one, it may stop being true just after "
                "one of them is only just true. Add a claim that gives it one, as x > 0 does for "
                "1 / x"
            )
        _refuse_moving_integrals(found.of, changing)
        ordered.append(found)
        waiting = [claim for claim in waiting if claim is not found]
    return ordered


def _refuse_moving_integrals(formula: Unknown, changing: Mapping[int, Unknown]) -> None:
    """Refuse an integral whose value is not known, in a formula, if the motion moves it.

    Its rate is refused in the same way, so this asks for that rate and drops it.
    """
    for name in _all_names_in(formula.top, *(key.base for key in formula.below)):
        if name.integral is not None or name.opened is not None:
            Unknown({((name.number, 1),): Fraction(1)}, {}, name.dimension).change(changing)


def gronwall(
    formula: object,
    rates: object,
    grows_by: object,
    adds: object,
    starts_below: object,
    growth: object,
    total: object,
    always: Sequence[object] = (),
    never_falls: Sequence[object] = (),
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that a formula grows at most as Gronwall's inequality says, if it starts below a number.

    Say `g` is the formula. At every moment `g' <= K g + c`, with `K = grows_by` and `c = adds`,
    both fixed. Then, if `g` starts below `a = starts_below`, it stays below `a E + W`. `E` is
    `growth` and `W` is `total`: two unknowns that this gives the rates `E' = K E` and `W' = c E`.
    With `E = 1` and `W = 0` at the start, `E` is e^(K t) and `W` is (c / K) (e^(K t) - 1), or c t
    if K is 0. So `g(t) < a e^(K t) + (c / K) (e^(K t) - 1)`, which is the bound of Gronwall (1919)
    and of Lean's `gronwallBound`. Nothing here divides by K, and K may be 0.

    `g' <= K g + c` is not told to this rule. The rates of `rates` give the change of `g`, and
    what makes it at most `K g + c` is shown from `throughout` and `using`, as `lasts` shows any
    rest: a bound on a force, or that a law is Lipschitz.

    **Why it is sound.** It is `lasts`, and the second checker takes it as that. In `E' = K E` and
    `W' = c E`, `c (E - 1) - K W` has the change 0, so it is kept, which `never_falls` has for
    both directions. Take `p = a E + W - g`. Its change is
    `K p + (K g + c - g') - (c (E - 1) - K W)`. The first part is `K` times `p`, which is what
    rule 2a of `lasts` asks, with a share that is fixed. The rest is at least 0 by `throughout`
    and by the kept claim. So `p`, which is above 0 at the start, never gets to 0: `p e^(-K t)`
    does not fall. This is the proof of Gronwall, with `E` for the exponential in place of a
    function that the prover does not have. **Nothing needs K or c to be above 0**, nor g to be:
    the bound holds for any fixed numbers.

    What it does not say. That `E` is e^(K t) rests on `E = 1` and `W = 0` at the start, which is
    for you to show, in `joined`, and on a linear equation having one answer, which is not shown
    here. The bound is strict: for `g <= a` at the start, take `a` a little more. It says nothing
    for a `K`, `c`, or `a` that changes, so one with a rate is refused, and so is a formula in
    which an unknown has one.

    `always`, `never_falls`, `using`, and `example` are as in `lasts`, for what else is needed.
    """
    changing = _rates(rates)
    _choices_hold("gronwall", changing, _as_claims(throughout, "throughout"))
    made = {"formula": formula, "grows_by": grows_by, "adds": adds, "starts_below": starts_below}
    mine: dict[str, Unknown] = {}
    for word, value in made.items():
        found = _formula(value)
        if found is None:
            raise ChemError(f"`{word}` takes a formula or a number, not {value!r}")
        mine[word] = found
    for word in ("grows_by", "adds", "starts_below"):
        if _mentions(mine[word], changing):
            raise ChemError(
                f"`{word}` has to be fixed, for the bound to be e^(K t) and not another function: "
                f"'{mine[word]}' has an unknown in it that has a rate"
            )
    ours: list[Unknown] = []
    for word, one in (("growth", growth), ("total", total)):
        name = _alone(one) if isinstance(one, Unknown) else None
        if name is None or not isinstance(one, Unknown):
            raise ChemError(f'`{word}` is one unknown of its own, such as unknown("E")')
        if name.number in changing:
            raise ChemError(f"`{word}` gets its rate here, so it cannot have one in `rates`")
        ours.append(one)
    e, s = ours
    if _alone(e) is _alone(s):
        raise ChemError("`growth` and `total` are two unknowns")
    claims = [
        *_as_claims(always, "always"),
        *_as_claims(never_falls, "never_falls"),
        *_as_claims(throughout, "throughout"),
        *_as_claims(using, "using"),
    ]
    numbers = {name.number for name in (_alone(e), _alone(s)) if name is not None}
    if any(_mentions(one, numbers) for one in [*mine.values(), *(c.of for c in claims)]):
        raise ChemError(
            f"'{e}' and '{s}' are made here, so nothing else can be about them: "
            "leave them out of the formula, of the numbers, and of what is given"
        )
    k, c, a, g = mine["grows_by"], mine["adds"], mine["starts_below"], mine["formula"]
    kept = c * (e - 1) - k * s
    return _lasts(
        sys._getframe(1).f_code,
        [*(list(rates) if isinstance(rates, list | tuple) else [rates]), (e, k * e), (s, c * e)],
        [*always, a * e + s - g > 0],
        [kept >= 0, -kept >= 0, *never_falls],
        throughout,
        using,
        example,
    )


def lift_angle(
    x: object,
    z: object,
    rates: object,
    theta: object,
    throughout: Sequence[object],
    always: Sequence[object] = (),
    never_falls: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
    so: Sequence[object] = (),
) -> bool:
    """Show that a point `(x, z)` that never reaches the origin has an angle that moves with it.

    Along the motion `rates`, `theta` is given the rate `(x z' - z x') / (x^2 + z^2)`, with `x'` and
    `z'` the changes of `x` and `z`. If `theta` matches `(x, z)` exactly at the start, so that
    `x = e cos(theta)` and `z = e sin(theta)` with `e = sqrt(x^2 + z^2)`, then it matches at every
    later moment, and `e > 0`. So `theta` is a continuous angle of the point, as the point goes
    round the origin any number of times. It is the lift of a path in the plane without the origin.

    `throughout` has to show that `x^2 + z^2` is above 0: say `x^2 + z^2 >= c` with `c > 0`
    given. **It is assumed, and not shown**, as in `lasts`. Nothing says when or whether it holds.

    **Why it is sound.** It is `lasts`, and the second checker takes it as that. It has no rule of
    its own. With `c = cos(theta)`, `s = sin(theta)`, take

    ```text
    F = (x c + z s) / e - 1        G = (x s - z c) / e
    ```

    They are `cos(a - theta) - 1` and `sin(a - theta)`, for `a` the angle of the point. Where
    `x^2 + z^2` is above 0, the chain rule, `c' = -s theta'`, `s' = c theta'`, `s^2 + c^2 = 1`, and
    `e^2 = x^2 + z^2` make the change of both exactly 0, as a formula. The checker works that out
    itself. So `lasts` has `F >= 0`, `-F >= 0`, `G >= 0`, and `-G >= 0` in `never_falls`, and each
    does not fall. At the start `F = G = 0` is the same as `x = e c` and `z = e s`. Then at every
    moment `F = G = 0` and `x - e c = c e F + s e G`, `z - e s = s e F - c e G`, which are 0.

    **The start is not found.** The match at the start is what the theorem takes for true, as the
    first claims of `lasts`: `at first: F >= 0` and the rest. Nothing says that an angle that
    matches exists, that is, that every point other than the origin is `e (cos a, sin a)` for some
    `a`. Say that it does match in `joined`, with `start=[x == e cos(theta), ...]`.

    `theta` is one unknown of its own: it has no rate in `rates`, and it is not in `x` or `z`. It
    may be in the rates of other unknowns. `always`, `never_falls`, `using`, `example`, and `so` are
    as in `lasts`, for what else is needed. They may use `theta` and its rate.
    """
    changing = _rates(rates)
    xs, zs = _formula(x), _formula(z)
    if xs is None or zs is None:
        raise ChemError(f"`lift_angle` takes two formulas for the point, not {x!r} and {z!r}")
    name = _alone(theta) if isinstance(theta, Unknown) else None
    if (
        name is None
        or name.trig is not None
        or name.pi_symbol
        or name.whole
        or name.whole_turn
        or name.square is not None
        or name.inverse is not None
        or name.integral is not None
        or name.above is not None
        or not isinstance(theta, Unknown)
    ):
        raise ChemError('`theta` is one unknown angle of its own, such as angle("theta")')
    if name.number in changing:
        raise ChemError(f"'{theta}' gets its rate here, so it cannot have one in `rates`")
    if _mentions(xs, {name.number}) or _mentions(zs, {name.number}):
        raise ChemError(f"'{theta}' is the angle of the point, so it cannot be in the point")
    if xs.dimension != zs.dimension:
        raise ChemError(f"the point '({xs}, {zs})' has two units, and no angle")
    nature = _as_claims(throughout, "throughout")
    _choices_hold("lift_angle", {*changing, name.number}, nature)
    # The nonvanishing has to come from what is true at every moment, as `lasts` takes it, and not
    # from what is given of an unknown that moves, which may be true only at the start.
    moving = {*changing, name.number}
    before = _now.given[:]
    _now.given[:] = [claim for claim in before if not _mentions(claim.of, moving)]
    try:
        _now.given.extend(nature)
        size = xs * xs + zs * zs
        if not Claim(size, ">").holds():
            raise ChemError(
                f"cannot show that '{size}' is above 0 from `throughout`. Say why the point never "
                "reaches the origin, as in throughout=[x**2 + z**2 >= c] with c > 0 given"
            )
        root = size.square_root()
        cosine, sine = wave(theta, "cos"), wave(theta, "sin")
        assert cosine is not None and sine is not None
        rate = (xs * zs.change(changing) - zs * xs.change(changing)) / size
        along = (xs * cosine + zs * sine) / root - 1
        across = (xs * sine - zs * cosine) / root
        kept = [along >= 0, -along >= 0, across >= 0, -across >= 0]
        follows = [
            xs - root * cosine >= 0,
            root * cosine - xs >= 0,
            zs - root * sine >= 0,
            root * sine - zs >= 0,
            root > 0,
        ]
        above = size > 0
    finally:
        _now.given[:] = before
    return _lasts(
        sys._getframe(1).f_code,
        [*(list(rates) if isinstance(rates, list | tuple) else [rates]), (theta, rate)],
        always,
        [*kept, *never_falls],
        [*nature, above],
        using,
        example,
        (),
        [*follows, *so],
    )


def _linear_in_the_plane(claim: Claim, plane: Container[int]) -> bool:
    """Whether a claim is a half-plane of the two names in `plane`: at most degree 1 in them, and
    nothing else in it made of them."""
    if claim.kind not in (">", ">=") or claim.of.below:
        return False
    names = _all_names_in(*_parts_of(claim.of))
    for name in names:
        if name.number not in plane and (
            name.square is not None
            or name.inverse is not None
            or name.exp is not None
            or name.log is not None
            or name.trig is not None
            or name.integral is not None
            or name.opened is not None
            or name.least is not None
            or name.whole
            or name.pi_symbol
            or name.whole_turn
        ):
            return False
    for monomial in claim.of.top:
        if sum(power for number, power in monomial if number in plane) > 1:
            return False
    return True


def no_closed_orbit(
    rates: object,
    weight: object = 1,
    where: Sequence[object] = (),
    using: Sequence[object] = (),
) -> bool:
    """Show that a motion in the plane has no closed orbit in a region (Bendixson and Dulac).

    `rates` is `[(x, p), (y, q)]`: how fast `x` and `y` change, as formulas of both. `weight` is a
    formula `B` of both, one by default. The divergence is the slope of `B p` in `x` plus the
    slope of `B q` in `y`. If it is above zero at every place of the region, or below zero at
    every one, then no closed orbit lies in the region. `where` says what the region is: each claim
    is a half-plane, such as `x > 0`, or `x + y <= c`, linear in `x` and `y`, and what else is in
    it is a number that does not change. What is given of those numbers is taken as it stands.

        no_closed_orbit([(x, y), (y, -x - x**3 - drag * y)])

    **Why it is sound.** A path that closes is the boundary of a patch of the plane, and a patch
    inside a region that has no holes lies in the region. A half-plane is convex, and so is their
    overlap, so the region has none. Along a closed orbit, the field `(B p, B q)` has no part
    across the path, as the path goes along `(p, q)`. Green's theorem turns that flux into the
    integral of the divergence over the patch. If the divergence is above zero everywhere in it,
    the integral is above zero, and the flux is zero: a contradiction. Likewise below zero. `B`,
    `p`, and `q` have to have a value and be smooth where they are used, which is asked here as for
    `lasts`, and `B` is not asked to be above zero.

    **What is assumed, and not shown.** Green's theorem is the usual one of analysis, and the
    second checker takes it as a rule of its own, `_check_no_closed_orbit`. Its divergence is
    worked out there again, from the formulas that it was written with. The region has to be
    given by half-planes, so that it has no hole: a ring, or a plane with a hole, is refused. The
    divergence has to have a sign that is shown for every case: zero somewhere, or both signs, is
    refused, as the search then finds no proof.
    """
    caller = sys._getframe(1).f_code
    changing = _rates(rates)
    if len(changing) != 2:
        raise ChemError("`no_closed_orbit` takes the rates of two unknowns, as [(x, p), (y, q)]")
    (xn, p), (yn, q) = changing.items()
    for number in (xn, yn):
        name = _names[number]
        if not _is_ordinary_name(name) or name.above is not None:
            raise ChemError(
                f"{name.text} is a place of the plane: give an unknown without a bound, and say "
                "where it may be in `where`"
            )
    weighed = _formula(weight)
    if weighed is None:
        raise ChemError(f"`weight` is a formula of x and y, and not {weight!r}")
    region = _as_claims(where, "where")
    plane = {xn, yn}
    for claim in region:
        if not _linear_in_the_plane(claim, plane):
            raise ChemError(
                f"'{claim}' is not a half-plane: each claim of `where` is `>` or `>=` and linear "
                "in the two places, so that the region has no hole"
            )
    _choices_hold("no_closed_orbit", plane)
    before = _now.given[:]
    fixed = [claim for claim in before if not _mentions(claim.of, plane)]
    _now.given[:] = fixed
    try:
        _now.given.extend(region)
        for formula in (p, q, weighed):
            if not _is_defined(formula):
                raise ChemError(
                    f"'{formula}' may have no value somewhere in the region, as it divides by what "
                    "could be zero, or takes a root of what could be below it. Say in `where` "
                    "why not"
                )
        one = _formula(1)
        assert one is not None
        spread = (weighed * p).change({xn: one}) + (weighed * q).change({yn: one})
        if not _is_defined(spread):
            raise ChemError("the divergence may have no value somewhere in the region")
        squares = _help_from(using, caller)
        found = None
        for claim in (Claim(spread, ">"), Claim(-spread, ">")):
            proof = claim.proof(squares)
            if proof:
                found = claim, proof
                break
        if found is None:
            case = _a_case([*_now.given, Claim(spread, ">=").opposite()])
            raise ChemError(
                f"the divergence '{spread}' is not above zero everywhere in the region, or below "
                "it"
                + (f": it is not so at {_spoken(case)}" if case else ", or that cannot be shown")
            )
    finally:
        _now.given[:] = before
    claim, proof = found
    keep_shown(
        Shown(
            "no_closed_orbit",
            given=tuple(fixed),
            always=(claim,),
            rates=changing,
            throughout=tuple(region),
            proofs=(proof,),
            weight=weighed,
        )
    )
    return True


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


def _not_at_each_moment(what: str, claim: Claim) -> ChemError:
    case = _a_case([*_now.given, claim.opposite()])
    return ChemError(f"cannot show {what}" + (f"; it fails for {_spoken(case)}" if case else ""))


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
