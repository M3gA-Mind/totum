"""The least or greatest of a formula over a window of a motion, and its two steps (ADR 148).

A motion that defines numbers (ADR 119) with `at_time` may name extremes: `low.m(u, t)` is the
greatest number that a formula f is not below at any moment of the motion from its start at the
arguments up to the moment at which the clock is the time, while the motion goes on (a least), or
the least number that f is not above (a greatest). It need not be reached, and it is neither
smooth nor continuous in the arguments: so it is only in what `show` claims (`follows`), and every
reader that differentiates a number refuses it by name (`formulas._follow_steps`).

Two steps give it its value and its facts: `over`, from a `lasts` about the motion over the whole
window, and `inside`, from a `lasts_for` that shows a moment of it. What they cite is read as
written (`follow_steps._cited`), and what they carry is made again by `follow_keys._carried`.

Each look through the atoms of a statement for one that is there is charged `work._TERM` an atom
before it is made (ADR 129).

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING

from .atoms import Atom, _atoms_in
from .core import Json, Polynomial, _ask
from .follow_keys import _carried
from .follow_steps import _arguments, _ask_fact, _ask_given, _ask_start_has_values, _cited
from .follows import _VALUE_KINDS, _time
from .formulas import _reachable, _unknowns
from .polynomials import _add, _atom
from .statements import Definition, Extreme, Statement
from .work import _TERM, _spend

if TYPE_CHECKING:
    from .steps import Run


_INSIDE_NO_EVENTS = (
    "`inside` cites a lasts_for of a motion without events, as the motion of a definition has none"
)


def _rates_needed(atoms: Sequence[Atom], d: Definition) -> list[int]:
    """Each root, log and one over something of the rates of the motion itself, at any depth,
    inner ones first: what `rates` of `over` speaks of, as `values` of `ends` speaks of those of
    the start and the time (ADR 126)."""
    found = _reachable(atoms, *(d.rate(x) for x in d.base()))
    return sorted(atom for atom in found if atoms[atom].kind in _VALUE_KINDS)


def _definition_and_extreme(
    run: Run, number: Json, place: Json
) -> tuple[int, int, Definition, Extreme]:
    _ask(
        type(number) is int and 0 <= number < len(run.definitions),
        "the statement has no such motion that defines numbers",
    )
    assert isinstance(number, int)
    d = run.definitions[number]
    _ask(
        type(place) is int and 0 <= place < len(d.extremes),
        f"the motion {d.name} has no such least or greatest",
    )
    assert isinstance(place, int)
    return number, place, d, d.extremes[place]


def _extreme_at(run: Run, number: int, place: int, at: Sequence[Polynomial]) -> int | None:
    """The atom of a least or greatest of a definition at these arguments, if there is one."""
    _spend(_TERM * len(run.atoms))
    for n, one in enumerate(run.atoms):
        follow = one.follow
        if (
            follow is not None
            and (follow.definition, follow.extreme) == (number, place)
            and all(_atoms_in(member) <= run.exist for member in one.members)
            and all(run.same(mine, theirs) for mine, theirs in zip(one.members, at, strict=True))
        ):
            return n
    return None


def _ask_rates_have_values(
    run: Run, d: Definition, at: Mapping[int, Polynomial], facts: Json
) -> None:
    """`rates` of `over`: at the start, each atom of `_rates_needed` has a value, and a derivative.

    One fact for each, in their order, with the start and the arguments put in: of what a root or
    a log is of, that it is above zero; of what one over something is of, that it is above zero or
    not zero. A root of 0 has a value and no derivative, so `>=` does not do.

    **Why.** Then the rates have a value at the start, and are C^1 near it (`_check_motion` puts
    each atom that a derivative needs into the rates, or it always has a value): so a motion
    begins there, and it is the only one (Picard and Lindelof). Without it the window could be
    empty, and a `lasts` about it would say nothing.
    """
    wanted = _rates_needed(run.atoms, d)
    _ask(
        isinstance(facts, list) and len(facts) == len(wanted),
        "`rates` has one fact for each root, one over something and log of the rates of the "
        "motion, at its start, in their order",
    )
    assert isinstance(facts, list)
    for atom, number in zip(wanted, facts, strict=True):
        one = run.atoms[atom]
        known, shown = run.fact(number)
        _ask(
            known in _VALUE_KINDS[one.kind]
            and run.same(shown, _carried(run.atoms, run.atoms, one.of, at)),
            "the rates may have no value at the start: show that each root and log there is of "
            "what is above zero, and each one over something of what is not zero, at the start",
        )


def _carried_start(
    run: Run,
    other: Statement,
    which: dict[int, int],
    start: Mapping[int, Polynomial],
    at: Mapping[int, Polynomial],
    claims: Sequence[tuple[str, Polynomial]],
    facts: Json,
) -> None:
    """Each claim of the start of what a step cites, at the start of the definition, is a fact."""
    put = {which[x]: start[x] for x in which if x in start}
    put |= {which[a]: value for a, value in at.items() if a in which}
    _ask(
        isinstance(facts, list) and len(facts) == len(claims),
        "each claim that is needed has to be shown",
    )
    assert isinstance(facts, list)
    for (kind, of), fact in zip(claims, facts, strict=True):
        _ask_fact(run, kind, _carried(other.atoms, run.atoms, of, put), fact)


def _other_side(
    run: Run,
    d: Definition,
    extreme: Extreme,
    other: Statement,
    which: dict[int, int],
    claim: tuple[str, Polynomial],
    sign: int,
    at: Mapping[int, Polynomial],
) -> Polynomial:
    """c(A) of a claim P of what a step cites: c = f + sign P, made of the arguments alone, at A.

    P is made again here, of the definition's own unknowns (`_carried`, which takes `_OWN`
    alone), so c is a formula of the definition that holds no moving unknown, and each of its
    atoms at A has a value already."""
    mine = {theirs: _atom(own) for own, theirs in which.items()}
    here = _carried(other.atoms, run.atoms, claim[1], mine)
    c = _add(extreme.formula, here, sign)
    _ask(
        _unknowns(run.atoms, c) <= set(d.arguments),
        "what a step cites says no number of the arguments alone on one side of the formula of "
        "the least or greatest: the claim less the formula, or plus it, is made of the arguments",
    )
    found = _carried(run.atoms, run.atoms, c, at)
    _ask(_atoms_in(found) <= run.exist, "it uses what may have no value")
    return found


def _over(run: Run, step: Sequence[Json]) -> None:
    """`["over", d, k, at, cited, names, given, start, which, window, values, rates]` (ADR 148).

    The least or greatest number k of the definition d at the arguments `at` (A) gets a value, and
    two facts, with sigma 1 for a least and -1 for a greatest, f its formula and m the number:
    `sigma (m - c(A)) >= 0` and `sigma (f(s(A)) - m) >= 0`, where s(A) is the start at A.

    `cited` is a shown `lasts` about the motion as written (`_cited`), with no event, `when` or
    derivative in its start, which takes for true at every moment nothing, or exactly the window
    `-until >= 0` as written. `which` names a claim P of its `always` of the kind `>=`, `>` or
    `==`, and c = f - sigma P must be made of the arguments alone. Shown here, at A: what the
    `lasts` is given (`given`), each claim of its start at s(A) (`start`), that the time is not
    below 0 (`window`), that the start and the time have a value (`values`, as for `ends`), and
    that the rates have one at s(A) (`rates`).

    **Why that is enough.** By `values` s(A) has a value, and by `rates` the rates have a value at
    s(A) and are C^1 near it: so there is one motion x from s(A), on its largest stretch
    [0, tau). The window W(A) is the moments t of it with t <= T(A), the time; by `window` 0 is in
    it, so it is not empty. The `lasts` has the rates as written and the arguments as its fixed
    numbers, its given holds at A, and its start at s(A), so it speaks of x. With the window in
    `throughout` it speaks of x cut where T(A) - t >= 0 first fails, which is W(A) also when x
    ends inside it; without it, of all of x. So P holds at each moment of W(A), and
    sigma (f(x(t)) - c(A)) = P >= 0 there, as f - sigma P = c as written. f has a value at each
    moment (`follows._check_extremes`), so its greatest lower bound (or least upper bound) over the
    non-empty W(A) is a number m with sigma (m - c(A)) >= 0. As 0 is in W(A),
    sigma (f(s(A)) - m) >= 0. A strict P gives `>=` alone: the bound of numbers above c may be c.
    Nothing says that m is reached, nor that the window reaches T(A).
    """
    _ask(len(step) == 12, "the step `over` has eleven parts")
    _, number, place, at, cited, names, given, begins, which, window, values, rates = step
    index, k, d, extreme = _definition_and_extreme(run, number, place)
    arguments = _arguments(run, d, at)
    atom = _extreme_at(run, index, k, arguments)
    _ask(
        atom is not None,
        f"{d.name}.{extreme.name} at these arguments is not in the list of atoms",
    )
    assert atom is not None
    at_args = dict(zip(d.arguments, arguments, strict=True))
    _ask_start_has_values(run, d, at_args, values)
    start = {x: _carried(run.atoms, run.atoms, d.begins(x), at_args) for x in d.unknowns}
    _ask_rates_have_values(run, d, {**at_args, **start}, rates)
    _ask_fact(run, ">=", _carried(run.atoms, run.atoms, _time(d), at_args), window)
    other, which_map, _ = _cited(run, d, cited, names, "over", window=True)
    _ask(
        other.rule == "lasts"
        and not other.events
        and other.must is None
        and not other.so_when
        and other.in_start is None,
        "`over` cites a lasts about the motion, with no events, no `when`, and no derivatives in "
        "its start",
    )
    _ask_given(run, other, which_map, at_args, given)
    _carried_start(run, other, which_map, start, at_args, other.start, begins)
    _ask(type(which) is int and 0 <= which < len(other.always), "it says no such thing")
    assert isinstance(which, int)
    claim = other.always[which]
    _ask(claim[0] in (">=", ">", "=="), "`over` takes a claim with >=, > or ==")
    sigma = 1 if extreme.least else -1
    c = _other_side(run, d, extreme, other, which_map, claim, -sigma, at_args)
    at_start = _carried(run.atoms, run.atoms, extreme.formula, {**at_args, **start})
    # The formula has a value at the start, as each of its atoms is in the rates, which have a
    # value there by `rates`, or always has one; and so has the number, once the window is shown.
    run.exist |= _reachable(run.atoms, at_start) | {atom}
    run._waves_follow()
    run.facts.append((">=", _add({}, _add(_atom(atom), c, -1), sigma)))
    run.facts.append((">=", _add({}, _add(at_start, _atom(atom), -1), sigma)))


def _inside(run: Run, step: Sequence[Json]) -> None:
    """`["inside", d, k, at, cited, names, given, start, which, late]` (ADR 148).

    The least or greatest number k of the definition d at the arguments `at` (A) has a value
    already (`over`). This gives the fact on its other side: `sigma (c(A) - m) >= 0`, or `> 0` when
    the claim is strict, with sigma 1 for a least and -1 for a greatest.

    `cited` is a shown `lasts_for` about the motion as written (`_cited`), with no event, whose
    clock is the definition's: the motion goes on at least until its clock is its time h, and then
    each claim of its `at_end` holds. A `lasts_for` with an event (ADR 144) follows the motion with
    its jumps, and its `at_end` is of the state after them, which the definition's motion never
    reaches. `which` names one, Q, of the kind `>=`, `>` or `==`, and c = f + sigma Q
    must be made of the arguments alone. Shown here, at A: what it is given (`given`), each claim
    of its start but the clock at s(A) (`start`), and `late`, that h is not past the time.

    **Why that is enough.** The `lasts_for` starts at s(A), and its clock is the definition's,
    which starts at 0: so it speaks of the one motion x from s(A) (`over`), which goes on at least
    until the clock is h(A), and h(A) > 0 by its given. By `late`, h(A) <= T(A), so the moment
    t = h(A) is in the window. There sigma (c(A) - f(x(t))) = Q >= 0, strict if Q is, and
    sigma (f(x(t)) - m) >= 0 as m is the bound over the window. The two add up to the fact. A Q
    with `!=` says nothing on one side, and is refused.
    """
    _ask(len(step) == 10, "the step `inside` has nine parts")
    _, number, place, at, cited, names, given, begins, which, late = step
    index, k, d, extreme = _definition_and_extreme(run, number, place)
    arguments = _arguments(run, d, at)
    atom = _extreme_at(run, index, k, arguments)
    _ask(
        atom is not None and atom in run.exist,
        f"{d.name}.{extreme.name} at these arguments has no value: show it with `over` first",
    )
    assert atom is not None
    at_args = dict(zip(d.arguments, arguments, strict=True))
    other, which_map, _ = _cited(run, d, cited, names, "inside")
    _ask(
        other.rule == "lasts_for" and other.stretch is not None,
        "`inside` cites a lasts_for, that the motion goes on for a time",
    )
    # A lasts_for with an event (ADR 144) follows the motion with its jumps, and what it says at its
    # end is of the state after them; the definition's motion has none (the code review's B1).
    _ask(not other.events and other.must is None, _INSIDE_NO_EVENTS)
    assert other.stretch is not None
    clock, time = other.stretch
    _ask(clock == which_map.get(d.clock), "the clock of what `inside` cites is the clock")
    _ask_given(run, other, which_map, at_args, given)
    start = {x: _carried(run.atoms, run.atoms, d.begins(x), at_args) for x in d.unknowns}
    # The first claim of its start is that the clock is 0, which `_check_lasts_for` asks
    # (stretches.py), and the clock starts at 0 here too. Each other one is shown.
    _ask(
        bool(other.start) and other.start[0] == ("==", _atom(clock)),
        "what `inside` cites starts with its clock at 0",
    )
    _carried_start(run, other, which_map, start, at_args, other.start[1:], begins)
    _ask(type(which) is int and 0 <= which < len(other.goal), "it says no such thing")
    assert isinstance(which, int)
    claim = other.goal[which]
    _ask(claim[0] in (">=", ">", "=="), "`inside` takes a claim with >=, > or ==")
    sigma = 1 if extreme.least else -1
    c = _other_side(run, d, extreme, other, which_map, claim, sigma, at_args)
    put = {which_map[x]: start[x] for x in which_map if x in start}
    put |= {which_map[a]: value for a, value in at_args.items() if a in which_map}
    deadline = _carried(other.atoms, run.atoms, time, put)
    ending = _carried(run.atoms, run.atoms, _time(d), at_args)
    _ask_fact(run, ">=", _add(ending, deadline, -1), late)
    kind = ">" if claim[0] == ">" else ">="
    run.facts.append((kind, _add({}, _add(c, _atom(atom), -1), sigma)))
