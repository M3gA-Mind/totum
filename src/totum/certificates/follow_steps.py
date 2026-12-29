"""The steps of a proof about numbers that a motion defines: `ends`, `at_end` and `jet` (ADR 119).

`_ends` gives the numbers a value and what a `joined` with `first` says of that moment, `_at_end`
what more such statements say, and `_jet` the derivative of a number in an argument, with the
moment moving. What they cite is read as written (`follow_keys`), and what they carry is made
again by `follow_keys._carried`.

Each look through the atoms of a statement for one that is there (`_number_at`, `_jets`) is charged
`work._TERM` an atom before it is made (ADR 129).

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING

from .atoms import _atoms_in
from .core import Json, Polynomial, _ask
from .formulas import (
    _change,
    _reachable,
    _unknowns,
    _vanishes,
)
from .polynomials import _add, _atom, _number, _times
from .statements import Definition, Statement
from .words import _said
from .work import _TERM, _spend

if TYPE_CHECKING:
    from .steps import Run
from .follow_keys import _carried, _places, _written
from .follows import _VALUE_KINDS, _values_needed

# --- The steps. ---


def _definition(run: Run, number: Json) -> tuple[int, Definition]:
    _ask(
        type(number) is int and 0 <= number < len(run.definitions),
        "the statement has no such motion that defines numbers",
    )
    return number, run.definitions[number]


def _arguments(run: Run, d: Definition, at: Json) -> tuple[Polynomial, ...]:
    _ask(
        isinstance(at, list) and len(at) == len(d.arguments),
        "a number of a motion is at one formula for each of its arguments",
    )
    values = tuple(run.read(one) for one in at)
    _ask_not_inside(run, *values)
    return values


_AT_ITS_OWN = (
    "a step is about a number at the unknowns of a motion that defines numbers, which only that "
    "motion's own rates speak of"
)


def _ask_not_inside(run: Run, *formulas: Polynomial) -> None:
    """No step is about a number at the unknowns of a definition whose rates hold another's
    numbers (ADR 145). Such numbers are in the list of atoms, inside that definition; a fact
    about one would be sound, as nothing else speaks of those unknowns, but nothing needs it,
    and this is the safe side."""
    if run.nested:
        _ask(not _reachable(run.atoms, *formulas) & run.nested, _AT_ITS_OWN)


def _number_at(
    run: Run, number: int, unknown: int, at: Sequence[Polynomial], by: int | None
) -> int | None:
    """The atom of the number of a definition's unknown at these arguments, if there is one.

    With `by` None, the number itself, and with an int, its first derivative: a derivative of a
    higher order holds a tuple, which is neither (ADR 149)."""
    _spend(_TERM * len(run.atoms))
    for n, one in enumerate(run.atoms):
        follow = one.follow
        if (
            follow is not None
            and (follow.definition, follow.unknown, follow.by) == (number, unknown, by)
            and all(_atoms_in(member) <= run.exist for member in one.members)
            and all(run.same(mine, theirs) for mine, theirs in zip(one.members, at, strict=True))
        ):
            return n
    return None


def _at_the_end(
    run: Run, number: int, d: Definition, at: Sequence[Polynomial]
) -> dict[int, Polynomial]:
    """Each unknown of a definition as its number at these arguments, and each argument as its
    formula, for those that the list of atoms has."""
    put: dict[int, Polynomial] = dict(zip(d.arguments, at, strict=True))
    for k, x in enumerate(d.unknowns):
        found = _number_at(run, number, k, at, None)
        if found is not None:
            put[x] = _atom(found)
    return put


def _cited(
    run: Run, d: Definition, number: Json, names: Json, word: str, window: bool = False
) -> tuple[Statement, dict[int, int], dict[int, object]]:
    """A statement that a step cites about the motion of a definition, and which unknown is which.

    `names` has, for each unknown of the definition and then each argument, the unknown there, or
    null for one that is not there. The unknowns that are there are those of the base or all of
    them, and their rates are the definition's as written. Its fixed unknowns are the arguments that
    are there, nothing else is in it, and none has a bound. It takes nothing for true at every
    moment, and no premise at every point; with `window` (`extremes._over`, ADR 148), it may take
    one claim for true at every moment, exactly `-until >= 0` as written, the window itself.
    """
    _ask(type(number) is int and 0 <= number < len(run.statements), "no such statement yet")
    other = run.statements[number]
    # What `goes` cites follows a motion with no jumps, as a definition's motion has none (ADR 144).
    _ask(word != "goes" or not other.events, "`goes` cites a lasts_for of a motion without events")
    own = (*d.unknowns, *d.arguments)
    _ask(
        isinstance(names, list) and len(names) == len(own),
        f"`{word}` names the unknown there of each unknown and argument of the motion",
    )
    which: dict[int, int] = {}
    for mine, theirs in zip(own, names, strict=True):
        if theirs is None:
            continue
        _ask(
            type(theirs) is int
            and 0 <= theirs < len(other.atoms)
            and other.atoms[theirs].kind == "unknown"
            and other.atoms[theirs].above is None
            and other.atoms[theirs].below is None
            and other.atoms[theirs].range is None,
            f"`{word}` names unknowns there that are plain unknowns with no bound",
        )
        which[mine] = theirs
    _ask(len(set(which.values())) == len(which), f"`{word}` names one unknown there twice")
    moving = [x for x in d.unknowns if x in which]
    _ask(
        set(moving) in (set(d.base()), set(d.unknowns)),
        f"what `{word}` cites is about the motion itself, or about it with its derivatives",
    )
    named = {which[x]: place for x, place in _places(d).items() if x in which}
    _ask(
        other.rates.keys() == {which[x] for x in moving},
        f"what `{word}` cites is about another motion: it has other unknowns that move",
    )
    there, here = _written(other.atoms, named), _written(run.atoms, _places(d))
    for x in moving:
        _ask(
            there.formula(other.rates[which[x]]) == here.formula(d.rate(x)),
            f"what `{word}` cites is about another motion, as written: the rate of "
            f"{run.atoms[x].name} is another",
        )
    _ask(
        other.fixed == {which[a] for a in d.arguments if a in which},
        f"what `{word}` cites holds other numbers fixed than the arguments of the motion",
    )
    said = [*_said(other), *([other.stretch[1]] if other.stretch is not None else [])]
    _ask(
        _unknowns(other.atoms, *said) <= set(named),
        f"what `{word}` cites speaks of an unknown that is not of the motion",
    )
    if window and other.throughout:
        # The window, as written: with `at_time`, the time less the clock, which is not below 0
        # from the start to the moment at which the clock is the time.
        [(kind, of), *rest] = other.throughout
        _ask(
            not rest and kind == ">=" and there.formula(of) == here.formula(_add({}, d.until, -1)),
            f"what `{word}` cites takes for true at every moment nothing but the window, "
            "exactly as the motion ends: the time less the clock, not below 0",
        )
    _ask(
        (window or not other.throughout)
        and not other.everywhere
        and not other.limits
        and not other.at_once,
        f"what `{word}` cites takes something for true at every moment",
    )
    _ask(not other.open, f"what `{word}` cites is not shown")
    return other, which, named


def _ask_given(
    run: Run, other: Statement, which: dict[int, int], at: Mapping[int, Polynomial], facts: Json
) -> None:
    """What the cited statement is given, with the arguments put in, is a fact here."""
    put = {which[a]: value for a, value in at.items() if a in which}
    _ask(
        isinstance(facts, list) and len(facts) == len(other.given),
        "each claim that is needed has to be shown",
    )
    for (kind, of), number in zip(other.given, facts, strict=True):
        _ask_fact(run, kind, _carried(other.atoms, run.atoms, of, put), number)


def _ask_fact(run: Run, kind: str, formula: Polynomial, number: Json) -> None:
    known, here = run.fact(number)
    good = known == kind or (known, kind) in ((">", ">="), ("==", ">="), (">", "!="))
    _ask(good and run.same(formula, here), "a claim that is needed is missing")


def _ask_first(run: Run, d: Definition, other: Statement, named: dict[int, object]) -> None:
    """A `joined` with `first`, from exactly the start of the definition, at its end formula."""
    _ask(
        other.rule == "joined" and other.first is not None and other.first[0] == ">=",
        "`ends` cites a joined with first=g >= 0 about the moment at which the motion ends",
    )
    assert other.first is not None
    mine = _places(d)
    theirs, ours = _written(other.atoms, named), _written(run.atoms, mine)
    _ask(
        theirs.formula(other.first[1]) == ours.formula(d.until),
        "what `ends` cites is about the first moment of another formula",
    )
    moving = [x for x in d.unknowns if mine[x] in named.values()]
    sides = [
        (
            ours.formula(_add(_atom(x), d.begins(x), -1)),
            ours.formula(_add(d.begins(x), _atom(x), -1)),
        )
        for x in moving
    ]
    begun: set[int] = set()
    for kind, of in other.start:
        found = theirs.formula(of)
        which = [k for k, pair in enumerate(sides) if found in pair]
        _ask(
            kind == "==" and bool(which), "what `ends` cites starts somewhere else than the motion"
        )
        begun.add(which[0])
    _ask(
        len(other.start) == len(moving) == len(begun),
        "what `ends` cites starts somewhere else than the motion",
    )


_NO_ENDS_NESTED = (
    "a definition whose rates hold another's numbers has no `ends` yet: its `goes` would be a "
    "lasts_for with such a rate, which takes none"
)

_NO_ENDS_FIELD = (
    "a definition that holds a field has no `ends` yet: its `goes` would be a lasts_for with a "
    "field, which takes none"
)


def _ends(run: Run, step: Sequence[Json]) -> None:
    """`["ends", d, at, first, names, given, goes, names, given, start, below]` (ADR 119).

    The numbers of the definition at the arguments `at` get a value, and the facts are: the clock
    at the end is above 0, and not past the time h of `goes`; and each claim of `first` at that
    moment, with the numbers put in for the unknowns.

    `first` is a `joined` with `first=g >= 0`, where g is `until`, about the motion as written
    (`_cited`), from exactly its start, with one claim of what is so at the moment that is, as
    written there, the rate of g above zero. `goes` is a `lasts_for` about it, as written, whose
    clock is the clock, with `g >= 0` among what is so when the clock is its time h. The given of
    each, with the arguments put in, is a fact here, and so is each claim of the start of `goes`
    (but that the clock is 0), at the start of the definition at `at`; `below` is the fact that g
    is below zero at that start.

    **Why that is enough.** Let A be `at`. The start of the definition at A is one state, and the
    motion from it is the only one (`_check_definitions`). By `goes`, it goes on at least until
    the clock is h, and g >= 0 then. At the start g < 0. The moments at which g >= 0 are closed,
    as g has a value along the motion and no jump (its atoms are in the rates), so there is a
    first one, t*, with 0 < t* <= h. `first` speaks of this motion: its rates, start and g are the
    definition's as written, so its motion is this one, and is not one that goes on where this
    one ends. It takes nothing for true at every moment, so at t* its claims hold, and one says
    that g rises there: g crosses zero and does not only touch it. So A is where the numbers have
    a value, and each is what its unknown is at t*. The tangents go on as long as the motion does
    (ADR 116). Each claim is made of the unknowns and arguments, with atoms of `_OWN` (`_carried`
    refuses others), so with the numbers put in it says of them what it said of the motion at t*.
    Each atom of such a claim has a value at t*, as it has one in its proof there.
    """
    _ask(len(step) in (11, 12), "the step `ends` has ten parts, or eleven with `values`")
    _, number, at, first, names, given, goes, goes_names, goes_given, begins, below = step[:11]
    index, d = _definition(run, number)
    # Its `goes` would be a `lasts_for` with such a rate, which takes none (ADR 145, 146).
    _ask("follow" not in d.holds, _NO_ENDS_NESTED)
    _ask(not d.fields, _NO_ENDS_FIELD)
    values = _arguments(run, d, at)
    at_args = dict(zip(d.arguments, values, strict=True))
    _ask_start_has_values(run, d, at_args, step[11] if len(step) == 12 else None)
    other, which, named = _cited(run, d, first, names, "ends")
    _ask_first(run, d, other, named)
    _ask_given(run, other, which, at_args, given)
    rate = _change(run.atoms, d.until, {x: d.rate(x) for x in d.base()}, set())
    # With `timed`, the rate of `until` is what the clock is times, which is 1 wherever the time
    # has a value (`_check_motion`), and `values` shows that it has one at `at`.
    steady = d.timed and _vanishes(run.atoms, _add(rate, _number(1), -1))
    if not (set(rate) == {()} and rate[()] > 0) and not steady:
        mine = {theirs: _atom(own) for own, theirs in which.items()}
        crossing = [
            of
            for kind, of in other.goal
            if kind == ">"
            and _vanishes(run.atoms, _add(_carried(other.atoms, run.atoms, of, mine), rate, -1))
        ]
        _ask(
            bool(crossing),
            "the first moment has to be a crossing: say in `once` that the rate of the formula "
            "is above zero then",
        )
    lasting, lasting_which, lasting_named = _cited(run, d, goes, goes_names, "goes")
    _ask(
        lasting.rule == "lasts_for" and lasting.stretch is not None,
        "`goes` cites a lasts_for, that the motion goes on for a time",
    )
    assert lasting.stretch is not None
    clock, time = lasting.stretch
    _ask(clock == lasting_which[d.clock], "the clock of what `goes` cites is the clock")
    theirs, ours = _written(lasting.atoms, lasting_named), _written(run.atoms, _places(d))
    _ask(
        any(
            kind == ">=" and theirs.formula(of) == ours.formula(d.until)
            for kind, of in lasting.goal
        ),
        "what `goes` cites says that the formula at which the motion ends is not below zero when "
        "the clock is its time",
    )
    _ask_given(run, lasting, lasting_which, at_args, goes_given)
    start = {x: _carried(run.atoms, run.atoms, d.begins(x), at_args) for x in d.unknowns}
    put = {lasting_which[x]: start[x] for x in lasting_which if x in start}
    put |= {lasting_which[a]: value for a, value in at_args.items() if a in lasting_which}
    # The first claim of its start is that the clock is 0, which `_check_lasts_for` asks
    # (stretches.py), and the clock starts at 0 here too. Each other claim is shown below.
    _ask(
        bool(lasting.start) and lasting.start[0] == ("==", _atom(clock)),
        "what `goes` cites starts with its clock at 0",
    )
    _ask(
        isinstance(begins, list) and len(begins) == len(lasting.start) - 1,
        "each claim that is needed has to be shown",
    )
    for (kind, of), fact in zip(lasting.start[1:], begins, strict=True):
        _ask_fact(run, kind, _carried(lasting.atoms, run.atoms, of, put), fact)
    level = _carried(run.atoms, run.atoms, d.until, {**at_args, **start})
    _ask_fact(run, ">", _add({}, level, -1), below)
    deadline = _carried(lasting.atoms, run.atoms, time, put)
    found = {
        n
        for k in range(len(d.unknowns))
        if (n := _number_at(run, index, k, values, None)) is not None
    }
    run.exist |= found
    run._waves_follow()
    end = _number_at(run, index, d.unknowns.index(d.clock), values, None)
    _ask(
        end is not None,
        f"the moment at which it ends, {d.name}.{run.atoms[d.clock].name}, is not in the list of "
        "atoms",
    )
    assert end is not None
    run.facts.append((">", _atom(end)))
    run.facts.append((">=", _add(deadline, _atom(end), -1)))
    _put_claims(run, other, which, _at_the_end(run, index, d, values))


def _ask_start_has_values(
    run: Run, d: Definition, at: Mapping[int, Polynomial], facts: Json | None
) -> None:
    """`values` of `ends`: at the arguments, each atom of `_values_needed` has a value (ADR 126).

    One fact for each, in their order: of what a root or a log is of, that it is above zero; of
    what one over something is of, that it is above zero or not zero. Each is compared with what
    the atom is of, with the arguments put in, as it is written: a root of an exact 0 is still
    asked for `0 > 0`, which no proof shows. A file whose start and time have none has no
    `values`, as before.

    **Why.** These are strict and continuous, so they hold near the arguments, and there the start
    and the time, and their derivatives, are smooth: so the set where the numbers have a value is
    open, and the numbers are C^1 on it, as ADR 119 argues for a start that is a polynomial.
    """
    wanted = _values_needed(run.atoms, d)
    if not wanted:
        _ask(facts is None, "a start and a time without roots, one over or logs need no `values`")
        return
    _ask(
        isinstance(facts, list) and len(facts) == len(wanted),
        "`values` has one fact for each root, one over something and log of the start and the "
        "time, in their order",
    )
    assert isinstance(facts, list)
    for atom, number in zip(wanted, facts, strict=True):
        one = run.atoms[atom]
        known, shown = run.fact(number)
        _ask(
            known in _VALUE_KINDS[one.kind]
            and run.same(shown, _carried(run.atoms, run.atoms, one.of, at)),
            "the start or the time may have no value at these arguments: show that each root and "
            "log there is of what is above zero, and each one over something of what is not zero",
        )


def _put_claims(
    run: Run, other: Statement, which: dict[int, int], put: dict[int, Polynomial]
) -> None:
    """Each claim of what a `joined` with `first` says at the moment, of the numbers here."""
    there = {which[x]: value for x, value in put.items() if x in which}
    for kind, of in other.goal:
        claim = _carried(other.atoms, run.atoms, of, there)
        # It holds at the end, where each atom of it had a value in its proof.
        run.exist |= _reachable(run.atoms, claim)
        run._waves_follow()
        run.facts.append((kind, claim))


def _at_end(run: Run, step: Sequence[Json]) -> None:
    """`["at_end", d, at, first, names, given]`: what more a `joined` with `first` says.

    The numbers at `at` have a value already (`_ends`). `first` is about the motion as written,
    from its start, at the moment at which it ends, as for `_ends`, but with no claim of a
    crossing: that moment is the one that `_ends` showed to be the first. Its claims are facts,
    with the numbers put in.
    """
    _ask(len(step) == 6, "the step `at_end` has five parts")
    _, number, at, first, names, given = step
    index, d = _definition(run, number)
    values = _arguments(run, d, at)
    end = _number_at(run, index, d.unknowns.index(d.clock), values, None)
    _ask(
        end is not None and end in run.exist,
        "the numbers of the motion at these arguments have no value: show that it ends first",
    )
    other, which, named = _cited(run, d, first, names, "at_end")
    _ask_first(run, d, other, named)
    _ask_given(run, other, which, dict(zip(d.arguments, values, strict=True)), given)
    _put_claims(run, other, which, _at_the_end(run, index, d, values))


def _jet(run: Run, step: Sequence[Json]) -> None:
    """`["jet", atom]`: the derivative of a number in an argument, with the moment moving.

    Let t*(a) be the moment at which the motion ends, x(t, a) the unknown at the time t after the
    start at the arguments a, f the rates, G the gradient of g in the state, and w the tangents
    along the argument a_i. The derivative of x(t*(a), a) in a_i is w_x + f_x dt*/da_i, and g = 0
    at t* gives (G . f) dt*/da_i + G . w + dg/da_i = 0. So the fact is, at the end:

    - for the clock, whose number is t*: `J (G . f) + G . w + dg/da_i == 0`;
    - for another unknown: `J - w_x - f_x J_s == 0`, with J_s that of the clock, which has to have
      a value first.

    **Why.** The numbers have a value at A (`_ends`), so A is in the set where they do, which is
    open, and on it they are continuously differentiable: the rates and g are C^1 in the state and
    the arguments together (`_check_definitions`), the flow is C^1 in the start and the arguments
    (Hartman, ODE, V, Theorem 3.1), and G . f is above zero at t*, so the implicit function theorem
    gives t* as a C^1 function near A. The derivative of the flow in a_i at a fixed time is the
    tangent w, from the derivative of the start, as the rates of w are the variational equations
    with the term df/da_i (`_check_tangents`). The chain rule gives the formulas. At the end, each
    atom of the rates has a value, as the motion obeys them there, and each atom that the
    derivative of g needs is in the rates or always has one, so each atom of the facts has one.
    """
    _ask(len(step) == 2 and type(step[1]) is int and 0 <= step[1] < len(run.atoms), "no such atom")
    atom = step[1]
    one = run.atoms[atom]
    follow = one.follow
    _ask(
        follow is not None and follow.by is not None, "a jet step is of a derivative in an argument"
    )
    assert follow is not None and follow.by is not None
    # Of order 2 or more (ADR 149): its fact would need the derivatives of the motion of that
    # order, which no definition has.
    _ask(
        isinstance(follow.by, int),
        "the jet step gives a first derivative: one of a higher order has no step, so far",
    )
    assert isinstance(follow.by, int)
    _ask_not_inside(run, *one.members)
    index, d = _definition(run, follow.definition)
    values = tuple(one.members)
    _ask(all(_atoms_in(member) <= run.exist for member in values), "it uses what may have no value")
    end = _number_at(run, index, d.unknowns.index(d.clock), values, None)
    _ask(
        end is not None and end in run.exist,
        "the numbers of the motion at these arguments have no value: show that it ends first",
    )
    put = _at_the_end(run, index, d, values)
    i, base = follow.by, d.base()
    moved = [x for x in base if x != d.clock]
    tangents = {x: w for x, j, w in d.tangents if j == i}
    _ask(
        all(y in put for y in base) and all(tangents[x] in put for x in moved),
        "the numbers of the motion and of its derivatives at the end are not all in the list of "
        "atoms",
    )
    along = {x: _atom(tangents[x]) for x in moved}
    along[d.arguments[i]] = _number(1)
    # A least or greatest over a window has no `by` (`atom_reader._read_follow`), so this is a
    # number at the end.
    assert follow.unknown is not None
    x = d.unknowns[follow.unknown]
    if x == d.clock:
        crossing = _change(run.atoms, d.until, {y: d.rate(y) for y in base}, set())
        moves = _change(run.atoms, d.until, along, set())
        fact = _add(_times(_atom(atom), crossing), moves)
    else:
        moment = _number_at(run, index, d.unknowns.index(d.clock), values, i)
        _ask(
            moment is not None and moment in run.exist,
            "the derivative of a number needs that of the moment at which it ends first",
        )
        assert moment is not None
        fact = _add(_atom(atom), _atom(tangents[x]), -1)
        fact = _add(fact, _times(d.rate(x), _atom(moment)), -1)
    shown = _carried(
        run.atoms, run.atoms, fact, put | {atom: _atom(atom)} | _jets(run, index, i, values)
    )
    # The fact says what the derivative is only if it is in it: the rate of g is not 0 at the end.
    _ask(atom in _atoms_in(shown), "the derivative is not in what it would be")
    run.exist |= _reachable(run.atoms, shown) | {atom}
    run._waves_follow()
    run.facts.append(("==", shown))


def _jets(run: Run, index: int, by: int, at: Sequence[Polynomial]) -> dict[int, Polynomial]:
    """Each derivative atom in the argument at `by`, at these arguments, as itself."""
    _spend(_TERM * len(run.atoms))
    return {
        n: _atom(n)
        for n, one in enumerate(run.atoms)
        if one.follow is not None
        and (one.follow.definition, one.follow.by) == (index, by)
        and all(run.same(mine, theirs) for mine, theirs in zip(one.members, at, strict=True))
    }
