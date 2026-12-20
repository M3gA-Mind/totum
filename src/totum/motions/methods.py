"""One method that tells how a motion ends, for every exact start: `tells`.

`lasts`, `happens`, and `joined` say what follows from a start that something is known of. A
question such as "does it come back?" is another one. The answer is not the same for every start,
and what is asked is whether there is a way to find it: one method, for all starts, that always
stops, and is never wrong.

`ending` says what an answer means, with `says` for each thing that it says of the motion. `asks`,
`goes_on`, `goes_by`, and `answers` are what a method is made of. `tells` shows that the method
stops, and that each answer is true when it is given.

**What has to be trusted.** Beside the prover, `joined`, and the rule in `tells`.
"""

import sys
from collections.abc import Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from types import CodeType

from totum.checking.evidence import assume, keep_shown, stating, use_theorem
from totum.errors import ChemError
from totum.motions.joins import _is_one_formula, _placed, put_together
from totum.prover import (
    Claim,
    Placed,
    Proof,
    Shown,
    Unknown,
    Usable,
    _alone,
    _as_claims,
    _ask_for_a_start,
    _choices_hold,
    _formula,
    _help_from,
    _is_defined,
    _is_ordinary_name,
    _is_plain_zero,
    _itself,
    _listed,
    _mentions,
    _Name,
    _names,
    _need,
    _now,
    _pairs,
    _rates,
    _replaced,
    _said_of_fixed,
    _unknowns_in,
)

# --- What an answer means. ---


@dataclass(frozen=True)
class Says:
    """One thing that an ending says of a motion. Make it with `says`."""

    once: tuple[Claim, ...]
    always: tuple[Claim, ...]
    for_each: tuple[int, ...]


@dataclass(frozen=True, eq=False)
class Ending:
    """One way in which a motion can go, as an answer of a method. Make it with `ending`."""

    name: str
    parts: tuple[Says, ...]
    some: tuple[int, ...]

    def __repr__(self) -> str:
        return f"ending({self.name!r})"


def _free_unknowns(found: object, word: str) -> tuple[int, ...]:
    """The unknowns that stand for numbers of an ending: plain ones, with no bound."""
    numbers = []
    for one in _listed(found, word, "unknowns"):
        name = _alone(one) if isinstance(one, Unknown) else None
        if name is None or not _is_ordinary_name(name):
            raise ChemError(f"`{word}` takes ordinary unknowns, as in {word}=[N], and not {one!r}")
        if name.above is not None:
            raise ChemError(
                f"{name.text} is above {name.above} by its own bound. A number of an ending is "
                "any number, or one that the method chooses, so make it without a bound"
            )
        if name.number in numbers:
            raise ChemError(f"`{word}` has {name.text} twice")
        numbers.append(name.number)
    return tuple(numbers)


def says(
    once: Sequence[object] = (), always: Sequence[object] = (), for_each: Sequence[object] = ()
) -> Says:
    """One thing that an ending says of the motion from its start on.

    All claims in `once` come true together, at the start or at a later moment, and all in `always`
    are true from that moment on. Without `once`, they are true from the start on. Each unknown in
    `for_each` may be any number, and it is said for each of them. So this says that `r` goes past
    every number, and stays past it:

        says(once=[r > N], always=[r > N], for_each=[N])

    As with `happens`, the motion may end before the moment of `once` comes, as at a collision.
    """
    first, later = _as_claims(once, "once"), _as_claims(always, "always")
    if not first and not later:
        raise ChemError("say what is then so, as in says(always=[x > 0])")
    numbers = _free_unknowns(for_each, "for_each")
    for number in numbers:
        if not any(_mentions(claim.of, {number}) for claim in (*first, *later)):
            raise ChemError(
                f"{_names[number].text} is in `for_each`, and nothing that is said is about it"
            )
    return Says(tuple(first), tuple(later), numbers)


def ending(name: object, *parts: object, some: Sequence[object] = ()) -> Ending:
    """One way in which a motion can go, which a method may give as its answer.

    `name` is plain words, such as "it comes back". Each of `parts` is a `says`, and the ending says
    all of them. An unknown in `some` is a number that there is, such as a size that a motion
    never gets past. It is the same number in all parts, and it is there before any number in
    `for_each` is chosen:

        ending("it stays near", says(always=[r <= R]), some=[R])
    """
    plain = isinstance(name, str) and len(name) <= 80 and name.isascii()
    if not (plain and isinstance(name, str) and name[:1].isalpha() and _is_plain_words(name)):
        raise ChemError(
            f"an ending has a name of plain words, such as 'it comes back', and not {name!r}"
        )
    if not parts or not all(isinstance(one, Says) for one in parts):
        raise ChemError("say what an ending means, as in ending('it stays', says(always=[x > 0]))")
    found = tuple(one for one in parts if isinstance(one, Says))
    numbers = _free_unknowns(some, "some")
    for number in numbers:
        text = _names[number].text
        if any(number in one.for_each for one in found):
            raise ChemError(f"{text} cannot be both some number and any number")
        if not any(_mentions(c.of, {number}) for one in found for c in (*one.once, *one.always)):
            raise ChemError(f"{text} is in `some`, and nothing that is said is about it")
    return Ending(name, found, numbers)


def _is_plain_words(name: str) -> bool:
    return all(word.isalnum() for word in name.split(" "))


# --- What a method is made of. ---


@dataclass(frozen=True, eq=False)
class Asks:
    """A question that a method asks of its numbers. Make it with `asks`."""

    claim: Claim
    yes: Step
    no: Step


@dataclass(frozen=True, eq=False)
class GoesOn:
    """A step that changes what a method keeps in mind. Make it with `goes_on`."""

    after: Mapping[int, Unknown]
    using: tuple[object, ...]


@dataclass(frozen=True, eq=False)
class Answers:
    """The end of a method: an ending, and why it is true. Make it with `answers`."""

    ending: Ending
    because: tuple[object, ...]
    some: Mapping[int, Unknown]
    using: tuple[object, ...]


@dataclass(frozen=True, eq=False)
class GoesBy:
    """A method that goes on as another theorem's method does. Make it with `goes_by`."""

    theorem: Usable
    using: tuple[object, ...]


Step = Asks | GoesOn | GoesBy | Answers


def _is_step(one: object) -> bool:
    return isinstance(one, Asks | GoesOn | GoesBy | Answers)


def asks(claim: object, yes: object, no: object) -> Asks:
    """A method asks whether a comparison of its numbers is true, and takes one of two ways.

    `yes` and `no` are each an `asks`, a `goes_on`, a `goes_by`, or an `answers`. What is shown on
    each way may use the answer.
    """
    if not isinstance(claim, Claim):
        raise ChemError(
            f"a method asks for a comparison of unknowns, such as asks(x > 0, ...), not {claim!r}"
        )
    for one in (yes, no):
        if not _is_step(one):
            raise ChemError(
                f"a method goes on with `asks`, `goes_on`, `goes_by`, or `answers` after a "
                f"question, and not with {one!r}"
            )
    assert isinstance(yes, Asks | GoesOn | GoesBy | Answers)
    assert isinstance(no, Asks | GoesOn | GoesBy | Answers)
    return Asks(claim, yes, no)


def goes_on(to: Sequence[object], using: Sequence[object] = ()) -> GoesOn:
    """A method changes what it keeps in mind, all at once, and begins again at the top.

    `to` has a pair for each number that changes, as in `goes_on([(n, n - 1)])`. `using` holds
    claims and theorems about numbers that help to show what the step has to keep, as for `show`.
    """
    after = _pairs(to, "to")
    if not after:
        raise ChemError("say what the step changes, as in goes_on([(n, n - 1)])")
    return GoesOn(after, tuple(_listed(using, "using", "claims and theorems")))


def goes_by(theorem: object, using: Sequence[object] = ()) -> GoesBy:
    """A method goes on as that of another theorem does, and gives what that one gives.

    `theorem` is one that used `tells` about the same motion, from the same start, with the same
    unknowns. What it was given has to follow from what is known by then. So a hard question can be
    split by what a method can ask: one theorem for each side, and one that puts them together. Each
    ending of that theorem has to be one here too. `using` is as for `answers`.
    """
    if isinstance(theorem, Placed):
        raise ChemError("`goes_by` takes a theorem as it is, without `where`")
    if not isinstance(theorem, Usable):
        raise ChemError(f"`goes_by` takes a theorem by name, without calling it, not {theorem!r}")
    return GoesBy(theorem, tuple(_listed(using, "using", "claims and theorems")))


def answers(
    which: object,
    because: Sequence[object] = (),
    some: Sequence[object] = (),
    using: Sequence[object] = (),
) -> Answers:
    """A method stops, and says which ending it is.

    `because` holds the theorems that show it, in the order in which `joined` would take them. If
    the ending has several parts, it holds a list of theorems for each part. `some` has a pair for
    each number that the ending says there is, as in `some=[(R, 2 * a)]`. `using` holds claims and
    theorems about the numbers of the method, as for `show`. They are shown first, so they may say
    why a number in `some` has a value, and then count for all of `because`.
    """
    if not isinstance(which, Ending):
        raise ChemError(f"a method answers with an `ending`, and not with {which!r}")
    return Answers(
        which,
        tuple(_listed(because, "because", "theorems")),
        _pairs(some, "some"),
        tuple(_listed(using, "using", "claims and theorems")),
    )


# --- A method with its proofs. ---


@dataclass(frozen=True)
class Asked:
    """A question with what was known when it was asked, and what follows either answer."""

    known: tuple[Claim, ...]
    claim: Claim
    yes: Place
    no: Place


@dataclass(frozen=True)
class Went:
    """A step with its proofs: that it keeps what it has to, and that what counts down falls."""

    known: tuple[Claim, ...]
    after: Mapping[int, Unknown]
    keeps: tuple[Proof, ...]
    count: Proof
    falls: Proof


@dataclass(frozen=True)
class Answered:
    """An answer with a theorem about the motion for each thing that it says."""

    known: tuple[Claim, ...]
    which: int
    some: Mapping[int, Unknown]
    named: tuple[Claim, ...]
    """That each number in `some` is the one that was chosen for it, in the same order."""
    parts: tuple[Shown, ...]


@dataclass(frozen=True)
class WentBy:
    """The method of another theorem, and that what it was given is so."""

    known: tuple[Claim, ...]
    shown: Shown
    given: tuple[Proof, ...]


Place = Asked | Went | WentBy | Answered
"""One place in a method, with all that can follow."""


@dataclass(frozen=True)
class Method:
    """What `tells` was told of the method, with its proofs."""

    begins: Mapping[int, Unknown]
    keeps: tuple[Claim, ...]
    first: tuple[Proof, ...]
    """That what it keeps is so of the first numbers."""
    count: tuple[Unknown, Unknown] | None
    sure: Proof | None
    """That what it counts down by is above zero."""
    tree: Place


@dataclass
class _Going:
    """What is needed on the way through a method."""

    changing: dict[int, Unknown]
    begun: list[Claim]
    endings: list[Ending]
    begins: dict[int, Unknown]
    keeps: list[Claim]
    count: tuple[Unknown, Unknown] | None
    known: set[int]
    """The unknowns that the method has: the exact numbers of the start, and what it keeps."""
    caller: CodeType
    waits: list[str]

    def steps(self, node: Step, facts: list[Claim]) -> Place:
        """Go through a method from one place on, with what is known there."""
        if isinstance(node, Asks):
            return self._asked(node, facts)
        if isinstance(node, GoesOn):
            return self._went(node, facts)
        if isinstance(node, GoesBy):
            return self._went_by(node, facts)
        return self._answered(node, facts)

    def _asked(self, node: Asks, facts: list[Claim]) -> Asked:
        what = f"it asks whether '{node.claim}'"
        self.has([node.claim.of], what)
        _ask_computable([node.claim.of], what)
        with _given(facts):
            if not _is_defined(node.claim.of):
                raise ChemError(
                    f"{what}, and that may divide by zero there. Ask first whether it would, or "
                    "say in `keeps` why it does not"
                )
            other = node.claim.opposite()
        yes = self.steps(node.yes, [*facts, node.claim])
        return Asked(tuple(facts), node.claim, yes, self.steps(node.no, [*facts, other]))

    def _went(self, node: GoesOn, facts: list[Claim]) -> Went:
        for number, value in node.after.items():
            name = _names[number]
            what = f"{name.text} becomes '{value}'"
            if number not in self.begins:
                raise ChemError(
                    f"{what}, and it is not a number that the method keeps in mind. Say in "
                    f"`begins` what it is at first, as in begins=[({name.text}, 0)]"
                )
            self.has([value], what)
            _ask_computable([value], what)
            _ask_unit(name, value)
        if self.count is None:
            raise ChemError(
                "a method that goes on has to stop some day. Say in `counts_down` what falls with "
                "each step, and in `by` how much at least, as in counts_down=n, by=1"
            )
        count, least = self.count
        with _given(facts):
            known = self._with_help(node.using)
            for number, value in node.after.items():
                if not _is_defined(value):
                    raise ChemError(
                        f"{_names[number].text} may have no value after a step, as '{value}' may "
                        "divide by zero there"
                    )
            why = "each step has to keep it"
            kept = [
                _need(Claim(_replaced(one.of, node.after), one.kind), why) for one in self.keeps
            ]
            low = _need(Claim(count, ">="), "what counts down is not below zero")
            less = Claim(count - _replaced(count, node.after) - least, ">=")
            falls = _need(less, "what counts down has to fall by that much")
        return Went(tuple(known), node.after, tuple(kept), low, falls)

    def _went_by(self, node: GoesBy, facts: list[Claim]) -> WentBy:
        name = node.theorem.name
        found = [one for one in node.theorem.shown if isinstance(one, Shown)]
        shown = next((one for one in found if one.rule == "tells"), None)
        if shown is None:
            raise ChemError(f"theorem '{name}' does not say that a method tells anything")
        if not _is_one_motion(shown, self.changing, self.begun):
            raise ChemError(
                f"theorem '{name}' is about another motion, or another start. `goes_by` takes one "
                "with the same rates and the same `start`"
            )
        for one in shown.endings:
            if not any(_is_one_ending(one, other) for other in self.endings):
                raise ChemError(
                    f"theorem '{name}' may answer {one!r}, which is not in `endings` here"
                )
        use_theorem(name, node.theorem.evidence, self.caller, assumed=False)
        with _given(facts):
            known = self._with_help(node.using)
            given = [_need(claim, f"theorem '{name}' was given it") for claim in shown.given]
        return WentBy(tuple(known), shown, tuple(given))

    def _answered(self, node: Answers, facts: list[Claim]) -> Answered:
        which = next((n for n, one in enumerate(self.endings) if one is node.ending), None)
        if which is None:
            raise ChemError(f"the method answers {node.ending!r}, which is not in `endings`")
        what = f"for the answer '{node.ending.name}'"
        if node.some.keys() != set(node.ending.some):
            missing = [_names[n].text for n in node.ending.some if n not in node.some]
            more = [_names[n].text for n in node.some if n not in node.ending.some]
            raise ChemError(
                f"{what}, say in `some` which number each of these is: "
                f"{', '.join(missing or ['none'])}" + (f"; and not {', '.join(more)}" * bool(more))
            )
        named = []
        with _given(facts):
            # What helps may say why a number of the ending has a value.
            known = self._with_help(node.using)
            for number, value in node.some.items():
                text = _names[number].text
                self.has([value], f"{what}, {text} is '{value}'")
                _ask_unit(_names[number], value)
                if not _is_defined(value):
                    raise ChemError(f"{what}, {text} is '{value}', which may have no value there")
                named.append(Claim(_itself(_names[number]) - value, "=="))
        parts = node.ending.parts
        nested = [isinstance(one, list | tuple) for one in node.because]
        if any(nested) and not (all(nested) and len(nested) == len(parts)):
            raise ChemError(
                f"{what}, give `because` a list of theorems for each of its {len(parts)} parts"
            )
        if len(parts) > 1 and not all(nested):
            raise ChemError(
                f"{what}, give `because` a list of theorems for each of its {len(parts)} parts"
            )
        each = node.because if any(nested) else (node.because,)
        shown = [
            self._part(part, why, [*known, *named], what, frozenset(node.some))
            for part, why in zip(parts, each, strict=True)
        ]
        return Answered(tuple(known), which, node.some, tuple(named), tuple(shown))

    def _with_help(self, using: Sequence[object]) -> list[Claim]:
        """What is given now, with what helps, which is shown from that."""
        if _help_from(using, self.caller):
            raise ChemError("`using` takes claims and theorems here, and no formula by itself")
        return _now.given[:]

    def _part(
        self, part: Says, because: object, facts: list[Claim], what: str, some: frozenset[int]
    ) -> Shown:
        """Show one thing that an ending says, from the theorems for it."""
        placed: list[Placed] = []
        for one in _listed(because, "because", "theorems"):
            if not isinstance(one, Usable | Placed):
                raise ChemError(
                    f"{what}, `because` takes theorems by name, without calling them, and not "
                    f"{one!r}"
                )
            placed.append(_placed(one))
        for one in placed:
            use_theorem(one.of.name, one.of.evidence, self.caller, assumed=False)
        with _given(facts):
            try:
                shown, said = put_together(
                    placed, self.changing, self.begun, [], part.always, part.once, []
                )
            except ChemError as error:
                raise ChemError(f"{what}: {error}") from error
        taken = {_names[n].text for n in shown.limits if n in self.known}
        if taken:
            raise ChemError(
                f"{what}, {', '.join(sorted(taken))} stands for where something settles, so it "
                "cannot also be a number that the method has"
            )
        spoken = {*self.known, *part.for_each, *some, *shown.limits}
        loose = sorted(_names[n].text for n in shown.fixed if n not in spoken)
        if loose:
            raise ChemError(
                f"{what}, a theorem in `because` is about {', '.join(loose)}, of which neither the "
                f"ending nor the method speaks. Say which number it is, as in "
                f"theorem.where([({loose[0]}, 0)]), or leave that theorem out"
            )
        self.waits += [f"{what}, {one}" for one in said if one.startswith("the motion goes on")]
        return shown

    def has(self, formulas: Sequence[Unknown], what: str) -> None:
        """Refuse a formula with an unknown that the method knows nothing of."""
        for one in _unknowns_in(formulas):
            if one.number not in self.known:
                why = (
                    "moves, and the method has only its start"
                    if one.number in self.changing
                    else "is no number that the method has"
                )
                raise ChemError(f"{what}, but {one.text} {why}")


def _is_one_claim(one: Claim, other: Claim) -> bool:
    return one is other or (one.kind == other.kind and _is_one_formula(one.of, other.of))


def _is_one_motion(shown: Shown, changing: Mapping[int, Unknown], begun: Sequence[Claim]) -> bool:
    """Whether a theorem is about this motion, from this start."""
    rates = shown.rates or {}
    return (
        rates.keys() == changing.keys()
        and all(_is_one_formula(rates[n], changing[n]) for n in changing)
        and all(any(_is_one_claim(one, other) for other in begun) for one in shown.start)
    )


def _is_one_ending(one: Ending, other: Ending) -> bool:
    """Whether two endings have one name, and say the same in the same order."""
    if one is other:
        return True
    parts = [
        [(set(part.for_each), len(part.once), len(part.always)) for part in ending.parts]
        for ending in (one, other)
    ]
    if one.name != other.name or set(one.some) != set(other.some) or parts[0] != parts[1]:
        return False
    claims = [[c for part in e.parts for c in (*part.once, *part.always)] for e in (one, other)]
    return all(_is_one_claim(a, b) for a, b in zip(*claims, strict=True))


@contextmanager
def _given(facts: Iterable[Claim]) -> Iterator[None]:
    """Take these for given, and nothing else."""
    before = _now.given[:]
    _now.given[:] = list(facts)
    try:
        yield
    finally:
        _now.given[:] = before


def _ask_computable(formulas: Sequence[Unknown], what: str) -> None:
    """Refuse what cannot be worked out exactly with sums, products, and divisions."""
    for formula in formulas:
        parts = [formula.top, *(key.base for key in formula.below)]
        names = [_names[n] for part in parts for monomial in part for n, _ in monomial]
        for name in names:
            if not _is_ordinary_name(name):
                raise ChemError(
                    f"{what}, and a method cannot work out '{name.text}' exactly. It has only "
                    "sums, products, and divisions. Compare squares in place of a root"
                )


def _ask_unit(name: _Name, value: Unknown) -> None:
    if not _is_plain_zero(value) and value.dimension != name.dimension:
        raise ChemError(f"'{value}' has another unit than {name.text}")


def tells(
    rates: object,
    start: Sequence[object],
    endings: Sequence[object],
    method: object = None,
    begins: Sequence[object] = (),
    keeps: Sequence[object] = (),
    counts_down: object = None,
    by: object = None,
    example: Sequence[object] = (),
) -> bool:
    """Show that one method tells how a motion ends, for every exact start.

    `rates` says how the unknowns change, as in `lasts`. `start` says where each of them begins,
    with one claim for each, as in `[r == a, v == u]`. Every unknown in `start`, in the rates, or
    given, that has no rate, is an exact number of the start: a fraction. `endings` holds each
    `ending` that the method may give as its answer. Then `method` is a tree:

        asks(u**2 * a >= 2 * g, answers(leaves, [it_gets_away]), answers(falls, [it_turns]))

    The method has only the exact numbers of the start, and what it keeps in mind. It can add,
    subtract, multiply, divide, and compare. `goes_on([(n, n - 1)])` changes what it keeps, and
    begins again at the top. `goes_by(theorem)` goes on as the method of another theorem does.
    `begins` says what each number that it keeps is at first. `keeps` holds
    claims that are so of them at first and after every step. `counts_down` is a formula that is
    never below zero where the method goes on, and falls by at least `by` each time. `by` is fixed,
    and above zero. `example` names one start, as it does for `given`.

    **What it shows.** There is one method, the same for every start of which all that is given is
    true. It always stops, and gives one of the endings, and what that ending says is true. What it
    says of a later moment is so unless the motion ends first, as for `happens`.

    **Why.** The method begins with fractions and makes only fractions, so each of its steps can be
    carried out exactly. What it keeps is so at first, and each step keeps it, so it is so at every
    step. What counts down cannot fall for ever, so the method gets to an answer. There, all that
    was given, kept, and answered on the way is true of its numbers, and the theorems in `because`
    show from that what the ending says. `certificates.py` has the rule.

    What is given about what moves, or about what the method keeps, is not used.

    A motion chain can use a claim that holds from the start in every ending and is about the
    motion's own numbers. Put an exact rational constant in for each fixed unknown of the method.

    Inside `stated` it has no `method`, and nothing that a method keeps or counts: it says only that
    there is such a method, and shows nothing.
    """
    caller = sys._getframe(1).f_code
    open_why = stating()
    changing = _rates(rates)
    if not changing:
        raise ChemError("nothing moves; say how each unknown changes, such as [(place, speed)]")
    begun = _as_claims(start, "start")
    ways = [one for one in _listed(endings, "endings", "endings") if isinstance(one, Ending)]
    if not ways or len(ways) != len(list(endings)):
        raise ChemError("`endings` takes what `ending` makes, as in endings=[it_falls, it_leaves]")
    if len({one.name.lower() for one in ways}) != len(ways):
        raise ChemError("two endings have the same name")
    if open_why:
        if method is not None or begins or keeps or counts_down is not None or by is not None:
            raise ChemError(
                "a stated method has no method: give only the rates, `start`, `endings`, and an "
                "`example`, and show it later"
            )
    elif method is None:
        raise ChemError(
            "say how, in `method`, or state it without one inside `stated`, for others to show"
        )
    elif not isinstance(method, Asks | GoesOn | GoesBy | Answers):
        raise ChemError(
            f"a method is made of `asks`, `goes_on`, `goes_by`, and `answers`, and not {method!r}"
        )
    first = _pairs(begins, "begins")
    kept = _as_claims(keeps, "keeps")
    numbers = {n for one in ways for part in one.parts for n in part.for_each}
    named = {n for one in ways for n in one.some}
    _ask_for_one_part_each(changing, first, numbers, named)
    not_exact = {*changing, *first, *numbers, *named}
    _choices_hold("tells", not_exact)
    fixed = [claim for claim in _now.given if not _mentions(claim.of, not_exact)]
    exact = _exact_numbers(changing, begun, ways, fixed, not_exact)
    _ask_for_one_start(changing, begun, not_exact)
    what = "all claims of `start`"
    _ask_for_a_start(begun, _as_claims(example, "example"), not_exact, what, checked_later=False)
    if open_why:
        assume(_said_of_fixed([_names[number] for number in sorted(exact)]), caller)
        keep_shown(
            Shown(
                "tells",
                given=tuple(fixed),
                rates=dict(changing),
                fixed=frozenset(exact),
                start=tuple(begun),
                endings=tuple(ways),
                open=open_why,
            )
        )
        return True
    # Only a stated method is without one, and that has returned above.
    assert isinstance(method, Asks | GoesOn | GoesBy | Answers)
    count = _count(counts_down, by, first, exact)
    going = _Going(changing, begun, ways, first, kept, count, {*exact, *first}, caller, waits=[])
    for number, value in first.items():
        text = f"{_names[number].text} is '{value}' at first"
        for one in _unknowns_in([value]):
            if one.number not in exact:
                raise ChemError(f"{text}, but {one.text} is no exact number of the start")
        _ask_computable([value], text)
        _ask_unit(_names[number], value)
    going.has([claim.of for claim in kept], "the method keeps something in `keeps`")
    was_moving = _now.moving
    _now.moving = was_moving | not_exact
    try:
        with _given(fixed):
            for number, value in first.items():
                if not _is_defined(value):
                    raise ChemError(
                        f"{_names[number].text} may have no value at first, as '{value}' may "
                        "divide by zero"
                    )
            why = "the method keeps it, so it has to be so at first"
            begin = [_need(Claim(_replaced(one.of, first), one.kind), why) for one in kept]
            sure = None
            if count is not None:
                sure = _need(Claim(count[1], ">"), "`by` has to be above zero")
        with _given([*fixed, *kept]):
            for claim in kept:
                if not _is_defined(claim.of):
                    raise ChemError(f"'{claim}' may divide by zero, so say in `keeps` why not")
        tree = going.steps(method, [*fixed, *kept])
    finally:
        _now.moving = was_moving
    names = [_names[number] for number in sorted(exact)]
    assume([*_said_of_fixed(names), *dict.fromkeys(going.waits)], caller)
    keep_shown(
        Shown(
            "tells",
            given=tuple(fixed),
            rates=dict(changing),
            fixed=frozenset(exact),
            start=tuple(begun),
            endings=tuple(ways),
            method=Method(first, tuple(kept), tuple(begin), count, sure, tree),
        )
    )
    return True


def _ask_for_one_part_each(
    changing: Mapping[int, Unknown],
    first: Mapping[int, Unknown],
    numbers: set[int],
    named: set[int],
) -> None:
    """No unknown may be two of these: what moves, what is kept, any number, or some number."""
    parts = (
        (set(changing), "it has a rate"),
        (set(first), "the method keeps it in mind"),
        (numbers, "it is any number in an ending"),
        (named, "it is some number in an ending"),
    )
    for n, (one, why) in enumerate(parts):
        for other, also in parts[n + 1 :]:
            for number in sorted(one & other):
                raise ChemError(f"{_names[number].text} cannot be both: {why}, and {also}")
    for number in sorted(first):
        name = _names[number]
        if not _is_ordinary_name(name) or name.above is not None:
            raise ChemError(
                f"{name.text} is kept in mind by the method, so it is an ordinary unknown with no "
                "bound. Say in `keeps` what is true of it"
            )


def _exact_numbers(
    changing: Mapping[int, Unknown],
    begun: Sequence[Claim],
    ways: Sequence[Ending],
    fixed: Sequence[Claim],
    not_exact: set[int],
) -> set[int]:
    """The exact numbers of the start: every unknown that is spoken of and has no other part."""
    spoken = [*changing.values(), *(claim.of for claim in (*begun, *fixed))]
    spoken += [c.of for one in ways for part in one.parts for c in (*part.once, *part.always)]
    found = {one.number for one in _unknowns_in(spoken)} - not_exact
    for number in sorted(found):
        if not _is_ordinary_name(_names[number]):
            raise ChemError(f"{_names[number].text} is no plain unknown, so it is no exact number")
    for one in ways:
        for part in one.parts:
            for claim in (*part.once, *part.always):
                for name in _unknowns_in([claim.of]):
                    free = name.number in not_exact and name.number not in changing
                    if free and name.number not in (*part.for_each, *one.some):
                        raise ChemError(
                            f"the ending '{one.name}' speaks of {name.text}, so put it in "
                            "`for_each` or in `some`"
                        )
    return found


def _ask_for_one_start(
    changing: Mapping[int, Unknown], begun: Sequence[Claim], not_exact: set[int]
) -> None:
    """`start` says exactly where each unknown begins, with one claim for each."""
    found: set[int] = set()
    for claim in begun:
        moves = [n for n in changing if ((n, 1),) in claim.of.top]
        rest = {m: c for m, c in claim.of.top.items() if m not in [((n, 1),) for n in moves]}
        others = Unknown(rest, {}, claim.of.dimension)
        one_of_them = claim.kind == "==" and len(moves) == 1 and not claim.of.below
        if not one_of_them or _mentions(others, not_exact) or moves[0] in found:
            raise ChemError(
                f"'{claim}' does not say where one unknown begins. `start` has one claim for each "
                "that moves, such as x == a, with a made of exact numbers of the start"
            )
        found.add(moves[0])
    for number in changing:
        if number not in found:
            raise ChemError(
                f"say in `start` where {_names[number].text} begins. A method has to have all of "
                "the start"
            )


def _count(
    counts_down: object, by: object, first: Mapping[int, Unknown], exact: set[int]
) -> tuple[Unknown, Unknown] | None:
    """What counts down, and by how much at least."""
    if counts_down is None and by is None:
        return None
    count, least = _formula(counts_down), _formula(by)
    if count is None or least is None:
        raise ChemError("`counts_down` and `by` go together, as in counts_down=n, by=1")
    for one in _unknowns_in([count]):
        if one.number not in exact and one.number not in first:
            raise ChemError(f"`counts_down` has {one.text} in it, which the method has not")
    for one in _unknowns_in([least]):
        if one.number not in exact:
            raise ChemError(
                f"`by` has {one.text} in it. How much a step counts down at least has to be the "
                "same at every step"
            )
    return count, least
