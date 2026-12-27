"""Sudden changes in a motion and proofs across each jump."""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace

from totum.errors import ChemError
from totum.prover.core.cases import _a_case, _spoken
from totum.prover.core.claims import Claim
from totum.prover.core.domains import _is_defined
from totum.prover.core.given import (
    _as_claims,
    _case_for,
    _has_a_case,
    _listed,
    _proof_with,
    _use_if_defined,
)
from totum.prover.core.placement import _pairs
from totum.prover.core.state import _names, _now
from totum.prover.core.substitution import _replaced
from totum.prover.core.unknowns import (
    Unknown,
    _all_names_in,
    _is_ordinary_name,
    _is_plain_zero,
    _the_same,
)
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
    guards: tuple[Claim, ...] = ()
    """If it chooses (ADR 142): the guards that every `choose` of its steps shares."""
    chosen: Mapping[int, tuple[Unknown, ...]] = field(default_factory=dict)
    """If it chooses: for each unknown that it chooses for, its formula in each case."""

    def __str__(self) -> str:
        """Show each changed state and the formula that replaces it."""
        made = [
            f"{self.labels.get(number, str(number))} -> {value}"
            for number, value in self.steps.items()
        ]
        made += [
            f"{self.labels.get(number, str(number))} -> one of "
            + " or ".join(str(one) for one in values)
            for number, values in self.chosen.items()
        ]
        return ", ".join(made)

    def case(self, number: int) -> Event:
        """The event as it is in one of its cases: the steps that they share and this case's
        formula for each unknown that it chooses for, with nothing to choose."""
        steps = {**self.steps, **{n: values[number] for n, values in self.chosen.items()}}
        return replace(self, steps=steps, guards=(), chosen={})

    def facts(self, number: int) -> tuple[Claim, ...]:
        """What is so just before the event in one case, beside `when`: the other side of each
        guard before it, and its own guard. These are the claims that `certificates/` takes."""
        before = tuple(guard.opposite() for guard in self.guards[:number])
        return (*before, *self.guards[number : number + 1])

    def formulas(self) -> list[Unknown]:
        """What it makes of the unknowns in every case, and its guards."""
        found = [*self.steps.values(), *(one for values in self.chosen.values() for one in values)]
        return [*found, *(guard.of for guard in self.guards)]


@dataclass(frozen=True, eq=False)
class Choice:
    """A step of an event that depends on the state just before it, as `choose` makes it."""

    guards: tuple[Claim, ...]
    formulas: tuple[object, ...]


_MOST_GUARDS = 8
"""How many guards `choose` takes, as `certificates/` reads no more (ADR 142)."""


def choose(cases: Sequence[object], otherwise: object) -> Choice:
    """A step of an event that depends on the state just before it (ADR 142).

        turn = event([(side, choose([(push >= 0, 1)], otherwise=-1)), (clock, 0)], first=...)

    `cases` holds pairs of a guard and a formula. The event makes the formula of the first pair
    whose guard is true just before it, or `otherwise` if none is. A guard is one comparison with
    `>=`, `<=`, `>` or `<`, of unknowns that have a rate or are fixed, with no root or division,
    so that it has a value at every moment. Every `choose` of one event has the same guards, in the
    same order. `lasts` then shows that the event keeps each claim once for each case.
    """
    listed = list(cases) if isinstance(cases, (list, tuple)) else None
    if not listed or not all(isinstance(one, tuple) and len(one) == 2 for one in listed):
        raise ChemError(
            "`choose` takes pairs of a guard and a formula, as in "
            "choose([(push >= 0, 1)], otherwise=-1)"
        )
    if len(listed) > _MOST_GUARDS:
        raise ChemError(f"`choose` takes at most {_MOST_GUARDS} guards")
    guards = []
    for guard, _ in listed:
        found = _as_claims([guard], "choose")
        if len(found) != 1 or found[0].kind not in (">=", ">"):
            raise ChemError(
                "a guard of `choose` is one comparison with >=, <=, > or <: one with == or != "
                f"does not have the other side that the next case takes, not {guard!r}"
            )
        guards.append(found[0])
    return Choice(tuple(guards), (*(formula for _, formula in listed), otherwise))


def event(
    steps: Iterable[object],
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
    # Gone through twice, so taken once: what gives them one at a time gives them only once.
    pairs = _listed(steps, "steps", "pairs")
    plain = [pair for pair in pairs if not _chooses(pair)]
    choices = [pair for pair in pairs if _chooses(pair)]
    after = _pairs(plain, "steps") if plain else {}
    chosen: dict[int, tuple[Unknown, ...]] = {}
    guards: tuple[Claim, ...] = ()
    for pair in choices:
        assert isinstance(pair, tuple)
        name, choice = pair
        assert isinstance(choice, Choice)
        if guards and not _same_guards(guards, choice.guards):
            raise ChemError(
                "every `choose` of one event has the same guards, in the same order, so that the "
                "event has one choice of cases"
            )
        guards = choice.guards
        made = [_pairs([(name, formula)], "steps") for formula in choice.formulas]
        number = next(iter(made[0]))
        if number in after or number in chosen:
            raise ChemError(f"{_names[number].text} has two steps")
        chosen[number] = tuple(one[number] for one in made)
    if not after and not chosen:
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
        {number: _names[number].text for number in [*after, *chosen]},
        must,
        guards,
        chosen,
    )


def _chooses(pair: object) -> bool:
    """Whether a pair of `steps` makes its formula by `choose`."""
    return isinstance(pair, tuple) and len(pair) == 2 and isinstance(pair[1], Choice)


def _same_guards(one: Sequence[Claim], other: Sequence[Claim]) -> bool:
    """Whether two lists of guards are the same claims, in the same order."""
    return len(one) == len(other) and all(
        a.kind == b.kind and _the_same(a.of, b.of) for a, b in zip(one, other, strict=True)
    )


def _events(events: Sequence[object], changing: Mapping[int, Unknown]) -> list[Event]:
    found = []
    for one in events:
        if not isinstance(one, Event):
            raise ChemError(f"`events` takes what `event` makes, not {one!r}")
        made = [*one.steps.items(), *((n, v) for n, vs in one.chosen.items() for v in vs)]
        for number, value in made:
            text = _names[number].text
            if number not in changing:
                # What is given about it would be used as if it were the same number all along.
                raise ChemError(f"{text} jumps at an event, so give it a rate, as in ({text}, 0)")
            if not _is_plain_zero(value) and value.dimension != _names[number].dimension:
                raise ChemError(f"{text} would change its unit at an event")
        for guard in one.guards:
            # It has a value just before the event, as the limit of the flight (ADR 142).
            if (
                guard.of.below
                or guard.of.needs
                or not all(_is_ordinary_name(name) for name in _all_names_in(guard.of.top))
            ):
                raise ChemError(
                    "a guard of `choose` is a polynomial of plain unknowns, so far, so that it "
                    f"has a value at every moment, not '{guard}'"
                )
        # The level of an event that has to happen says when it happens, as `when` does.
        said = [*one.when, *([one.first] if one.first is not None else []), *one.guards]
        if any(value.has_field for _, value in made) or any(claim.of.has_field for claim in said):
            raise ChemError(
                f"the event '{one}' has a field in what it makes or in when it happens, which is "
                "not taken yet; a field may be in the claims that it keeps"
            )
        found.append(one)
    return found


def _keep_through(
    one: Event,
    kept: Sequence[Claim],
    nature: Sequence[Claim],
    helpers: Sequence[Claim],
    facts: Sequence[Claim] = (),
) -> Jump:
    """Show that an event keeps every claim. What is given now is true just before it happens.

    `facts` are what one case of an event that chooses takes for true beside that (ADR 142): they
    are given once the event is known to be able to happen, and kept in the jump that it makes.
    """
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
    _now.given.extend(facts)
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
    return Jump(one.steps, one.when, tuple(proofs), lands, facts=tuple(facts))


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
