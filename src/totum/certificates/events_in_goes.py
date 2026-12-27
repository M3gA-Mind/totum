"""One event that has to happen, in `goes` (ADR 143): what such a statement is, and its links.

A `goes` may have one event made with `first`, which may choose (ADR 142). Its motions are those
of ADR 117: flights that obey the rates, and the event at the first moment after the start, and
after each event, at which the level g is not below zero. A motion's life ends where a flight ends,
where it is cut, where events pile up, or at an event after which the level is not left; at the
moment of an event, the values are what the event makes.

`_ask_goes_event` holds a `goes` with an event, shown or open, to what it may say. `_ask_event_link`
says which links the joined of one of its ways takes: a `lasts` with this event, at the start
(L1), or a link that carries nothing that the event steps (L2). Assumed parts (L3) name nothing
that the event steps, so that what they say holds just before each event too (the review's B-1).

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

from .atoms import _atoms_in
from .core import Claim, _ask
from .formulas import _ask_held_still, _change, _has_a_value, _reachable, _unknowns_and_wholes
from .placed import Placed, _lone_atom
from .polynomials import _add
from .statements import Statement


def _stepped(s: Statement) -> set[int]:
    """Each unknown that some case of an event of the statement steps."""
    return {atom for jump in s.events for atom in jump.moved()}


_NO_VALUE = (
    "in `goes`, the level of an event, its change and each guard have a value whatever is true, as "
    "a polynomial of unknowns does, so far"
)
"""Why a level or a guard that may have no value is refused: an open `goes`, or what a question
asks, has no proof that it has one (ADR 143, the review's M-4)."""


def _ask_goes_event(s: Statement) -> None:
    """What a `goes` with an event says has to mean something, shown or open.

    - One event, which has to happen; no premise at every point, no derivative in the start, no
      number that a motion defines (each would need its own argument across the jumps).
    - The level, its change and each guard have a value whatever is true, and each unknown in them
      has a rate or is fixed. So the level has no jump in a flight, its change is its derivative,
      and each guard has a value just before an event. In an open statement and in what a question
      asks, no proof is there to show more (the review's M-4).
    - What holds at every moment names nothing that the event steps, so a cut never falls on a jump.
    - An assumption says only `always`, and names nothing that the event steps (B-1): then what it
      says has the same value just before an event as at it, and holds there too.
    - A way says no deadline, no first moment and no moments one after another, and its `when`
      names nothing that the event steps (M-1): the moments of `when` are not the moments of events.
    """
    _ask(
        len(s.events) == 1 and s.must is not None,
        "a motion of `goes` has at most one event, and it has to happen",
    )
    _ask(
        not s.everywhere and s.in_start is None and not s.follows,
        "a motion of `goes` with an event takes no premise at every point, no derivative in the "
        "start, and no number that a motion defines, so far",
    )
    level = s.must
    assert level is not None
    [jump] = s.events
    stepped = jump.moved()
    _ask(stepped <= s.rates.keys(), "only what has a rate jumps at an event")
    guards = [of for _, of in jump.guards]
    _ask(
        all(
            _has_a_value(s.atoms, atom, s.values)
            for one in (level, *guards)
            for atom in _atoms_in(one)
        ),
        _NO_VALUE,
    )
    _ask_held_still(s.atoms, s.rates, level, *guards)
    needed: set[int] = set()
    change = _change(s.atoms, level, s.rates, needed)
    valued = {atom for atom in _atoms_in(change)} | needed
    _ask(all(_has_a_value(s.atoms, atom, s.values) for atom in valued), _NO_VALUE)
    _ask(
        _unknowns_and_wholes(s.atoms, level, change, *guards) <= s.fixed | s.rates.keys(),
        "an unknown in the level of an event, its change or a guard has a rate or is fixed",
    )
    cut = _reachable(s.atoms, *(of for _, of in s.throughout))
    _ask(
        not cut & stepped,
        "in `goes`, what holds at every moment names nothing that the event steps, so far",
    )
    for one in s.assumed:
        for part in one.says:
            _ask(
                not (part.goal or part.moments or part.so or part.sure)
                and part.by is None
                and part.first is None,
                "with an event, an assumption says only what is so at every moment, so far",
            )
            _ask(
                not _reachable(s.atoms, *(of for _, of in part.always)) & stepped,
                "with an event, an assumption names nothing that the event steps: what it says "
                "would be so of the state that each event makes, and not just before it, where "
                "the proofs about the event take it",
            )
    for way in s.endings:
        for part in way.says:
            _ask(
                part.by is None and part.first is None and not part.moments,
                "with an event, a way has no deadline, no first moment and no moments one after "
                "another, so far",
            )
            _ask(
                not _reachable(s.atoms, *(of for _, of in part.when)) & stepped,
                "with an event, the `when` of a way names nothing that the event steps",
            )


def _ask_event_link(s: Statement, other: Statement, placed: Placed, advanced: bool) -> None:
    """A link of the joined of a way of a `goes` with an event: L1 or L2, or refused.

    **L1**, a `lasts` with this event. Its level, put in, is this one; its guards are these, in
    order; each of its atoms that is put in for a formula that names a stepped atom is put in for
    exactly one stepped atom here, and is stepped in each case as that one is here; each other atom
    of it is not stepped there. It is a link only at the start of the joined, where the level is
    below zero by the start. Seen through its atoms, each motion here is then a motion of its kind,
    and its claims hold by ADR 117's induction, until the life of the motion ends.

    **L2**, a link with no event, each of whose atoms is put in for a formula that names, at any
    depth, nothing that the event steps. What it follows has no jump, and obeys its rates in each
    flight, so it is a motion of its kind until the life of the motion here ends. Every formula
    that `into` gives is looked at, also for an input and for a root (the review's m-6).
    """
    stepped = _stepped(s)
    if not other.events:
        for value in placed.by:
            if value is not None:
                _ask(
                    not _reachable(s.atoms, value) & stepped,
                    "a link with no event carries what the event here steps, and would say that it "
                    "has no jump",
                )
        return
    _ask(
        other.rule == "lasts" and other.must is not None and len(other.events) == 1,
        "a link with an event is a lasts with the event that has to happen here",
    )
    _ask(not advanced, "a lasts with the event is a link only at the start, where its level is")
    [mine] = s.events
    [theirs] = other.events
    assert s.must is not None and other.must is not None
    _ask(placed.put(other.must) == s.must, "a link has another event than this one")
    _ask(
        len(theirs.guards) == len(mine.guards)
        and all(
            kind == known and placed.put(of) == here
            for (kind, of), (known, here) in zip(theirs.guards, mine.guards, strict=True)
        ),
        "a link has another event than this one",
    )
    moved = theirs.moved()
    for atom, value in enumerate(placed.by):
        if value is None:
            _ask(atom not in moved, "a link has another event than this one")
            continue
        if not _reachable(s.atoms, value) & stepped:
            _ask(atom not in moved, "a link has an event that steps what does not jump here")
            continue
        here = _lone_atom(value)
        _ask(
            here is not None and here in stepped,
            "a link puts what jumps here in for one of its unknowns, and not one that jumps alone",
        )
        assert here is not None
        for case, ours in zip(theirs.cases, mine.cases, strict=True):
            _ask(
                atom in case and here in ours and placed.put(case[atom]) == ours[here],
                "a link has another event than this one",
            )


def _below_at_first(s: Statement) -> list[Claim]:
    """That the level of the event is below zero at the start, which the statement assumes, as
    ADR 117 prints it under "at first"."""
    return [] if s.must is None else [(">", _add({}, s.must, -1))]
