"""The one event of a `goes`, as the prover reads it (ADR 143).

`goes(..., events=[event(steps, first=g >= 0)])` gives each motion one event that has to happen,
which may choose (ADR 142). This reads it, and refuses what `certificates/` refuses of it, in the
prover's own words: another number of events, or one that may happen; derivatives in the start; a
level, its change or a guard that is not a polynomial of plain unknowns; what holds at every moment,
or what is assumed, that names what the event steps; an assumption that says more than what is so
at every moment; and a way with a deadline, a first moment, or moments one after another.
"""

from collections.abc import Mapping, Sequence

from totum.errors import ChemError
from totum.motions.methods import Ending
from totum.prover.core.claims import Claim
from totum.prover.core.unknowns import Unknown, _all_names_in, _is_ordinary_name, _mentions
from totum.prover.events import _events
from totum.prover.motion import InStartShown, Jump
from totum.prover.motions.lasting import _has_to_happen


def _event_of_goes(
    events: Sequence[object],
    changing: Mapping[int, Unknown],
    nature: Sequence[Claim],
    assumed: Sequence[Ending],
    endings: Sequence[Ending],
    tangent: InStartShown | None,
) -> Jump | None:
    """The event of a `goes`, with its level and its `when`, or None if it has none."""
    if not events:
        return None
    jumps = _events(list(events), dict(changing))
    if len(jumps) != 1 or jumps[0].first is None:
        raise ChemError(
            "a `goes` takes one event, and one that has to happen: event(steps, first=g >= 0)"
        )
    if tangent is not None:
        raise ChemError(
            "a `goes` with an event takes no derivatives in the start, so far: after an event "
            "they would not be derivatives of the motion with its jumps"
        )
    level, [one] = _has_to_happen(jumps, changing, nature)
    assert level is not None
    rate = one.when[1].of
    for formula, what in [(level, "its level"), (rate, "the change of its level")] + [
        (guard.of, f"its guard '{guard}'") for guard in one.guards
    ]:
        if not _plain(formula):
            raise ChemError(
                f"in `goes`, {what} is a polynomial of plain unknowns, so far, so that it has a "
                "value whatever is true: a stated `goes` has no proof that it has one"
            )
    stepped = set(one.steps) | set(one.chosen)
    if any(_mentions(claim.of, stepped) for claim in nature):
        raise ChemError(
            "in `goes`, what holds at every moment names nothing that the event steps, so far"
        )
    for ending in assumed:
        for part in ending.parts:
            if part.once or part.so or part.moments or part.sure:
                raise ChemError(
                    "with an event, an assumption says only what is so at every moment, so far"
                )
            _ask_assumed_without_jumps(part.always, stepped)
    for ending in endings:
        for part in ending.parts:
            if part.by is not None or part.first is not None or part.moments:
                raise ChemError(
                    "with an event, a way has no deadline, no first moment and no moments one "
                    "after another, so far"
                )
            if any(_mentions(claim.of, stepped) for claim in part.when):
                raise ChemError("with an event, the `when` of a way names nothing that it steps")
    return Jump(one.steps, one.when, (), {}, level=level, guards=one.guards, chosen=one.chosen)


def _ask_assumed_without_jumps(always: Sequence[Claim], stepped: set[int]) -> None:
    """What is assumed names nothing that the event steps (ADR 143, the review's B-1)."""
    if any(_mentions(claim.of, stepped) for claim in always):
        raise ChemError(
            "with an event, an assumption names nothing that the event steps: what it says would "
            "be so of the state that each event makes, and not just before it, where the proofs "
            "about the event take it"
        )


def _plain(formula: Unknown) -> bool:
    """Whether a formula is a polynomial of plain unknowns, which has a value whatever is true."""
    return (
        not formula.below
        and not formula.needs
        and all(_is_ordinary_name(name) for name in _all_names_in(formula.top))
    )
