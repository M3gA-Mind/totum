"""Sudden changes in a motion and proofs across each jump."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from totum.errors import ChemError
from totum.prover.core.cases import _a_case, _spoken
from totum.prover.core.claims import Claim
from totum.prover.core.domains import _is_defined
from totum.prover.core.given import _as_claims, _case_for, _has_a_case, _proof_with, _use_if_defined
from totum.prover.core.placement import _pairs
from totum.prover.core.state import _names, _now
from totum.prover.core.substitution import _replaced
from totum.prover.core.unknowns import Unknown, _is_plain_zero
from totum.prover.motion import (
    Jump,
)


@dataclass(frozen=True, eq=False)
class Event:
    """A sudden change in a motion, as `event` makes it. `lasts` takes these in `events`."""

    steps: Mapping[int, Unknown]
    when: tuple[Claim, ...]
    example: tuple[Claim, ...]
    labels: Mapping[int, str] = field(default_factory=dict, compare=False, repr=False)
    first: Claim | None = None
    """If the event has to happen: at the first moment at which this is true, and at no other."""

    def __str__(self) -> str:
        """Show each changed state and the formula that replaces it."""
        return ", ".join(
            f"{self.labels.get(number, str(number))} -> {value}"
            for number, value in self.steps.items()
        )


def event(
    steps: Sequence[object],
    when: Sequence[object] = (),
    example: Sequence[object] = (),
    first: object = None,
) -> Event:
    """A sudden change in a motion, such as a bounce, for `lasts` to take in `events`.

    `steps` says what the event makes of the unknowns, all at once, as in `repeats`. An unknown that
    is not in it stays as it is:

        bounce = event([(speed, -speed)], when=[height == 0])

    `when` holds what is true just before the event happens. It is assumed, and not shown: this does
    not say that the event happens, only what is so if it does. The evidence of the theorem lists
    it. With no `when`, the event may happen at any moment.

    With `first`, a comparison with `>=` or `<=`, the event has to happen: at the first moment after
    the start at which `first` is true, and again at the first moment after each event, and at no
    other moment. So a clock that it sets to 0 is the time since the last such moment:

        landing = event([(speed, -share * speed), (clock, 0)], first=height <= 0)

    Write it as g >= 0. Then g is below zero at the start, and `lasts` shows that g is not above
    zero in any flight, and below zero just after each event. See `lasts`.

    `example` names one state in which the event can happen, as it does for `given`, if none is
    found.
    """
    after = _pairs(steps, "steps")
    if not after:
        raise ChemError("say what the event does, as in event([(speed, -speed)])")
    must = None
    if first is not None:
        found = _as_claims([first], "first")
        must = found[0] if found else None
        if must is None or must.kind != ">=":
            raise ChemError(
                "`first` takes one comparison with >= or <=, such as first=height <= 0: the first "
                "moment at which a formula is above zero may never come, and one with == or != "
                "does not say from which side it comes. A sign that the event turns round does"
            )
        if when:
            raise ChemError(
                "an event with `first` happens where its level comes to zero, so it takes no `when`"
            )
    return Event(
        after,
        tuple(_as_claims(when, "when")),
        tuple(_as_claims(example, "example")),
        {number: _names[number].text for number in after},
        must,
    )


def _events(events: Sequence[object], changing: Mapping[int, Unknown]) -> list[Event]:
    found = []
    for one in events:
        if not isinstance(one, Event):
            raise ChemError(f"`events` takes what `event` makes, not {one!r}")
        for number, value in one.steps.items():
            text = _names[number].text
            if number not in changing:
                # What is given about it would be used as if it were the same number all along.
                raise ChemError(f"{text} jumps at an event, so give it a rate, as in ({text}, 0)")
            if not _is_plain_zero(value) and value.dimension != _names[number].dimension:
                raise ChemError(f"{text} would change its unit at an event")
        # The level of an event that has to happen says when it happens, as `when` does.
        said = [*one.when, *([one.first] if one.first is not None else [])]
        if any(value.has_field for value in one.steps.values()) or any(
            claim.of.has_field for claim in said
        ):
            raise ChemError(
                f"the event '{one}' has a field in what it makes or in when it happens, which is "
                "not taken yet; a field may be in the claims that it keeps"
            )
        found.append(one)
    return found


def _keep_through(
    one: Event, kept: Sequence[Claim], nature: Sequence[Claim], helpers: Sequence[Claim]
) -> Jump:
    """Show that an event keeps every claim. What is given now is true just before it happens."""
    for _ in one.when:  # One may divide by what another says is not zero.
        _use_if_defined(one.when)
    for claim in one.when:
        if not any(claim is used for used in _now.given):
            raise ChemError(
                f"'{claim}' may divide by zero just before the event '{one}', so say in "
                "`throughout` why not"
            )
    for number, value in one.steps.items():
        if not _is_defined(value):
            raise ChemError(
                f"{_names[number].text} may have no value after the event '{one}', as {value} "
                "divides by what could be zero, or takes a root of what could be below it. Say in "
                "`always` or `throughout` why not"
            )
    example = list(one.example)
    if not _has_a_case(example):
        raise ChemError(
            f"no state was found in which the event '{one}' can happen, with all claims of "
            "`always`, `never_falls`, and `throughout` true. If there is one, name it with "
            "event(..., example=[x == 2, ...])"
        )
    # The next flight starts where the event ends, and all of `throughout` is assumed there too.
    # That is not used below. An event that cannot be followed would keep any claim at all.
    before = len(_now.given)
    _now.given.extend(_after(claim, one, "`throughout`") for claim in nature)
    lands = _case_for(example)
    del _now.given[before:]
    if lands is None:
        raise ChemError(
            f"no state was found from which the event '{one}' leads to one where all of "
            "`throughout` is true, so no flight could follow it. If there is one, name it with "
            "event(..., example=[x == 2, ...])"
        )
    proofs = []
    for claim in kept:
        later = _after(claim, one, "`always` or `throughout`")
        proof = _proof_with(later, helpers)
        if not proof:
            case = _a_case([*_now.given, later.opposite()])
            raise ChemError(
                f"'{claim}' is not kept by the event '{one}'"
                + (
                    f": it fails if the event happens at {_spoken(case)}"
                    if case
                    else ", or that cannot be shown"
                )
            )
        proofs.append(proof)
        _now.given.append(later.once_shown(proof))
    return Jump(one.steps, one.when, tuple(proofs), lands)


def _after(claim: Claim, one: Event, where: str) -> Claim:
    """The claim about what an event makes of a state, which has to have a value there."""
    try:
        # A field is the same function after the event, at the state that the event makes.
        later = Claim(_replaced(claim.of, one.steps, specialize_jets=True), claim.kind)
        defined = _is_defined(later.of)
    except ChemError as error:
        raise ChemError(
            f"'{claim}' may have no value after the event '{one}': {error}. Say in {where} why it "
            "does"
        ) from error
    if not defined:
        raise ChemError(
            f"'{claim}' may have no value after the event '{one}', as it divides by what could be "
            f"zero, or takes a root of what could be below it. Say in {where} why it does"
        )
    return later
