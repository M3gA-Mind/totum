"""Putting theorems about one motion together, with each place where they meet checked.

A proof about a motion has several steps: something never falls, so something else stays true, so
a third thing happens. Each step is a theorem of its own. `a() and b()` says that both are true, and
not that the second is about what the first has shown. `joined` checks that.

**What has to be trusted.** Beside the prover, the rule in `joined`, and what `Shown` says that
each kind of theorem means.

`comes_back` takes one such theorem, which says that a motion is where it began at a later moment,
and says that it then goes round for ever. It trusts one more thing: that one start has one motion.
"""

import sys
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, field
from types import CodeType

from totum.certificates import check
from totum.certificates.rounds import _HANDED_FIRST, _HANDED_SECOND, _follows_from_one
from totum.checking.evidence import assume, keep_shown, settle, use_theorem
from totum.errors import ChemError
from totum.prover import (
    NUMBER_PREMISES,
    Claim,
    Link,
    Placed,
    Proof,
    Shown,
    Unknown,
    Usable,
    _about_motion,
    _all_that_fit,
    _alone,
    _as_claims,
    _as_limits,
    _ask_for_a_start,
    _check_formulas,
    _check_placement,
    _choices_hold,
    _fitted,
    _formula,
    _has_a_case,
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
    _number_alone,
    _put_into,
    _rates,
    _replaced,
    _said_of_fixed,
    _said_of_limits,
    _taken_as_fixed,
    _unknowns_in,
    _use_if_defined,
    _written_out,
)


@dataclass
class _Told:
    """What is known of the motion so far, while its theorems are gone through in turn."""

    rates: dict[int, Unknown]
    ever: list[Claim]
    """True at each moment from the one that we have come to."""
    now: list[Claim]
    """True at that moment, and perhaps at no other."""
    helpers: list[Claim]
    followed: list[Unknown] = field(default_factory=list)
    """Formulas whose change was worked out, so that what has no rate in them has to be fixed."""
    limits: dict[int, Unknown] = field(default_factory=dict)
    """The unknowns that stand for where something settles, as far as that was shown."""
    waiting: set[int] = field(default_factory=set)
    """Those of which it was not shown yet that there is such a number."""

    def known(self, moment: bool) -> list[Claim]:
        """What is true at this `moment`, or only what is true at every one.

        What is said of a limit does not count before it was shown that there is one. Otherwise
        that could rest on what was assumed of it.
        """
        found = [*self.ever, *(self.now if moment else [])]
        if not self.waiting:
            return found
        return [claim for claim in found if not _mentions(claim.of, self.waiting)]

    @contextmanager
    def at(self, moment: bool) -> Iterator[None]:
        """Take for given what is true at this `moment`, or only what is true at every one."""
        before = _now.given[:]
        _now.given[:] = self.known(moment)
        try:
            yield
        finally:
            _now.given[:] = before

    links: list[Link] = field(default_factory=list)
    later: bool = False
    """Whether the moment that we have come to is a later one than the first."""

    def need(self, claim: Claim, by: Placed, why: str, moment: bool = False) -> Proof:
        """Show what a theorem rests on, put in terms of this motion."""
        with self.at(moment):
            return _need(_put_into(claim, by.by), why, self.helpers)


def joined(
    theorems: Sequence[object],
    rates: object,
    always: Sequence[object] = (),
    once: Sequence[object] = (),
    start: Sequence[object] = (),
    throughout: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Put theorems together to one about a motion, and check that each builds on those before it.

    `rates` says how the unknowns change, as in `lasts`. `theorems` are gone through in the order
    given. Each uses `show`, `lasts`, `happens`, `settles`, `settles_at`, `joined`, or `encloses`.
    Use `theorem.where([(x, r - a)])` to put formulas in for its unknowns. For each motion
    theorem, this shows that:

    - its unknowns change here as they do there, and what it takes as fixed is fixed here,
    - what it was given, and what it says is true at every moment, is true at every moment here,
    - what it needs at the start is true at the moment that we have come to.

    Then what it says is known from here on. After one that used `happens`, we have come to the
    moment at which its goal is met. What was true at each moment is still so, and what was
    only true at the moment before is forgotten.

    An `encloses` theorem may be the first link that waits. Its exact `goal` and its `always`
    claims are available at the certified end time. The `always` claims are not known after that
    instant. Put the enclosure before any link that waits. A `comes_back` theorem supplies its
    goal at the moment of return. A `tells` theorem supplies claims shared by every ending from
    the start onward, with exact rational constants in for its fixed unknowns.

    Numeric premises apply wherever their hypotheses hold. For `for_each_n`, show `given`,
    `each`, and `large` at the chosen values. For `repeats`, the claim is about the initial state.

    `always` is what is then to be shown for every moment from the last one on, and `once` for that
    moment itself. `start` is what is true at the start, and `throughout` at every moment. **Both
    are assumed, and not shown.** The evidence lists them, and nothing else that the theorems assume
    is left over. `using` holds claims that help, and `example` names one state in which all that is
    assumed is true.

    **Why that is enough.** Each theorem is about every motion that obeys its rates and meets what
    it assumes. From any moment on, this motion is one of those, so what the theorem says is true
    of it.

    After one that used `settles`, the unknown that it names for a limit stands for that number, and
    for nothing else. So it may not be in the rates, nor stand for where two things settle. What is
    assumed of it counts only from there on, so that no limit is there only because something was
    assumed of it. Then some state has to fit all that is assumed and shown, and `example` can name
    one. Only another unknown, with no bound of its own, can be put in for it.

    As with `happens`, the motion may end before the moment comes. The evidence says what it waits
    for.
    """
    return _joined(
        sys._getframe(1).f_code, theorems, rates, always, once, start, throughout, using, example
    )


def _joined(
    caller: CodeType,
    theorems: Sequence[object],
    rates: object,
    always: Sequence[object],
    once: Sequence[object],
    start: Sequence[object],
    throughout: Sequence[object],
    using: Sequence[object],
    example: Sequence[object],
) -> bool:
    """Join a chain for the caller of either public proof word."""
    changing = _rates(rates)
    if not changing:
        raise ChemError("`joined` is about a motion; for numbers, use `show(..., using=[...])`")
    placed = [_placed(one) for one in _listed(theorems, "theorems", "theorems")]
    wanted, at_last = _as_claims(always, "always"), _as_claims(once, "once")
    if not wanted and not at_last:
        raise ChemError("say what follows from all of it, as in always=[x > 0]")
    begun, nature = _as_claims(start, "start"), _as_claims(throughout, "throughout")
    _choices_hold("joined", changing, nature)
    assume(
        [
            *(f"at the start: '{claim}'" for claim in begun),
            *(f"at every moment: '{claim}'" for claim in nature),
        ],
        caller,
    )
    for one in placed:
        use_theorem(one.of.name, one.of.evidence, caller, assumed=False)
    what = "all claims of `start` and `throughout`"
    _ask_for_a_start([*begun, *nature], _as_claims(example, "example"), changing, what)
    shown, said = put_together(
        placed,
        changing,
        begun,
        nature,
        wanted,
        at_last,
        _as_claims(using, "using"),
        _as_claims(example, "example"),
    )
    assume(said, caller)
    settle(_as_limits(shown.limits))
    keep_shown(shown)
    return True


def put_together(
    placed: Sequence[Placed],
    changing: dict[int, Unknown],
    begun: Sequence[Claim],
    nature: Sequence[Claim],
    wanted: Sequence[Claim],
    at_last: Sequence[Claim],
    helpers: list[Claim],
    example: list[Claim] | None = None,
) -> tuple[Shown, list[str]]:
    """What `joined` does once it has read what it was told: what is shown, and what that assumes.

    What is given now is given of the motion too. `tells` asks for this as well, for each answer of
    a method, and has no `example` then: what is known of the numbers by then may fit no start, if
    the method never gets there. Then what is shown is true of no motion, and harms nothing. It
    also has only the claims that the answer says, and not all that is known of their moment.
    """
    before, was_moving = _now.given[:], _now.moving
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.moving = was_moving | changing.keys()
    try:
        _now.given[:] = fixed
        _take(nature, "throughout")
        ever = _now.given[:]
        _take(begun, "start")
        if example is not None and not _has_a_case(example):
            raise ChemError(
                "no state was found that meets all claims of `start` and `throughout`. If there is "
                "one, name it with example=[x == 2, ...]"
            )
        told = _Told(changing, ever, _now.given[len(ever) :], helpers)
        told.waiting = {
            _limit_here(number, one).number
            for one in placed
            for shown in one.of.shown
            if isinstance(shown, Shown)
            for number in shown.limits
        }
        for number in told.waiting:
            _ask_for_a_limit(number, changing)
        said = [claim for claim in [*begun, *nature, *fixed] if _mentions(claim.of, told.waiting)]
        for claim in begun:
            if any(claim is one for one in said):
                raise ChemError(
                    f"'{claim}' is about where something settles, so say it in `given` or "
                    "`throughout`. What is so at the start is forgotten by then"
                )
        waited: list[Claim] = []
        for one in placed:
            waited += _follow(told, one)
        # What was reached by waiting is a goal too. It is known, so showing it again is quick.
        goal = [*told.now, *at_last] if told.later and example is not None else [*at_last]
        if told.later and not goal:
            raise ChemError(
                "that is shown only from a later moment on, and it has to be so from the start on"
            )
        if told.limits and said and example is not None:
            _ask_for_a_case(told, example)
        proofs = [
            told.need(claim, Placed(Usable()), "it is what is to be shown", moment)
            for claims, moment in ((wanted, False), (goal, True))
            for claim in claims
        ]
    finally:
        _now.given[:], _now.moving = before, was_moving

    # What was given is about every moment, and so is each bound that an unknown is `above`.
    seen = [claim.of for claim in (*begun, *nature, *wanted, *at_last, *fixed)]
    still = _taken_as_fixed(changing, told.followed, seen)
    goes_on = [f"the motion goes on until: '{claim}'" for claim in waited]
    unnamed = [name for name in still if name.number not in told.limits]
    shown = _about_motion(
        "joined",
        changing,
        still,
        fixed,
        start=begun,
        throughout=nature,
        always=wanted,
        goal=goal,
        at_once=not told.later,
        proofs=proofs,
        links=told.links,
        limits=told.limits,
    )
    return shown, [*_said_of_fixed(unnamed), *goes_on, *_said_of_limits(told.limits)]


def handed_over(first: object, second: object) -> bool:
    """Put two motions with different rates together: the second goes on from where the first ends.

        @theorem
        def a_stone_falls_into_a_pond():
            return handed_over(it_falls, it_sinks)

    `first` and `second` are theorems by name, each of which used `reaches`, one after the other
    and in the same order if they used it several times. The motion that they show is: follow
    the rates of the first, from its start, to its goal; then follow the rates of the second from
    the state that has been reached, to its goal. A law that changes at a moment, as at a surface
    or a jump in density, is two laws, and each is followed by `reaches` as it is.

    What the second takes for its `start`, and for `given`, has to follow from the first. Each
    claim has to follow from *one* claim of the first's `goal`, or of what the first is given or
    starts at about what does not move in it: it is a number more than a positive multiple of it,
    as `x > 3` follows from `x > 4` and `x >= 3`, and `x == 2` from `x == 2`, and from nothing else.
    Nothing is searched for or combined, so write the goal of the first as the second wants its
    start. A claim of what the second is given, about unknowns that the first has nothing to do
    with, is not shown, and stays assumed. The evidence lists it, and no longer lists what is shown.

    The result is a motion with no rates of its own, that has the start and the given of the first,
    and the goal of the second. It can be the `second` of another `handed_over`, but not the first,
    and it is not for `joined`.

    It does not say that the hand-over is at the first moment at which the goal of the first is
    met, as `reaches` does not say that either: that is for a law that changes where something
    crosses a mark, and only holds where the motion crosses it once. See `docs/specs/orbits.md`.
    """
    caller = sys._getframe(1).f_code
    one, two = _placed(first), _placed(second)
    if one.by or two.by:
        raise ChemError("`handed_over` takes theorems as they are, without `where`")
    wanted = [(one, _HANDED_FIRST), (two, _HANDED_SECOND)]
    parts = []
    for placed, allowed in wanted:
        found = [item for item in placed.of.shown if isinstance(item, Shown)]
        bad = [item.rule for item in found if item.rule not in allowed]
        if not found or bad:
            raise ChemError(
                f"theorem '{placed.of.name}' shows {', '.join(bad) or 'nothing about a motion'}, "
                f"and `handed_over` takes {' or '.join(f'`{word}`' for word in allowed)} there"
            )
        parts.append(found)
    if len(parts[0]) != len(parts[1]):
        raise ChemError(
            f"theorem '{one.of.name}' followed {len(parts[0])} motions and theorem "
            f"'{two.of.name}' {len(parts[1])}. They are put together one by one, in order"
        )
    from totum.prover.witness import Book

    results = [
        _hand_over(a, b, one.of.name, two.of.name, number)
        for number, (a, b) in enumerate(zip(*parts, strict=True))
    ]
    book = Book()
    for shown, _ in results:
        number = book.number(shown)
        book.theorems.append({"name": "it", "file": "", "shows": [number]})
    problems = check(book.data()).problems
    if problems:
        raise ChemError(f"these two do not fit together: {problems[0]}")
    use_theorem(one.of.name, one.of.evidence, caller, assumed=False)
    use_theorem(two.of.name, two.of.evidence, caller, assumed=False)
    discharged: set[str] = set()
    fresh: list[str] = []
    for (_, discharge), (a, b) in zip(results, zip(*parts, strict=True), strict=True):
        discharged |= discharge
        names = [n for n in b.fixed if n not in a.fixed and n not in (a.rates or {})]
        fresh += _said_of_fixed(_names[n] for n in names)
    lines = [
        *one.of.evidence.assumed,
        *(line for line in two.of.evidence.assumed if line not in discharged),
    ]
    assume([*lines, *(line for line in fresh if line not in lines)], caller)
    for shown, _ in results:
        keep_shown(shown)
    return True


def _hand_over(a: Shown, b: Shown, first: str, second: str, number: int) -> tuple[Shown, set[str]]:
    """Two motions as one that is handed over, and the lines of the evidence that it shows."""
    where = f"theorems '{first}' and '{second}', motion {number + 1}"
    for shown in (a, b):
        if shown.throughout or shown.section is not None:
            raise ChemError(
                f"{where}: a motion that is taken for true at every moment is not taken"
            )
        for claim in (*shown.given, *shown.start, *shown.goal):
            if not _is_polynomial(claim.of):
                raise ChemError(f"{where}: '{claim}' is not of plain unknowns")
    moving = set(a.rates or {})
    facts = [*a.goal]
    facts += [c for c in (*a.given, *a.start) if not _mentions(c.of, moving)]
    known = {
        name.number for claim in (*a.given, *a.start, *a.goal) for name in _unknowns_in([claim.of])
    }
    known |= set(a.rates or {}) | set(a.fixed)
    carried: list[Claim] = []
    discharged: set[str] = set()
    for word, claims in (("start", b.start), ("given", b.given)):
        for claim in claims:
            if any(
                _follows_from_one((f.kind, dict(f.of.top)), (claim.kind, dict(claim.of.top)))
                for f in facts
            ):
                discharged.add(
                    f"at the start: '{claim}'" if word == "start" else f"given: '{claim}'"
                )
                continue
            about = {name.number for name in _unknowns_in([claim.of])}
            if word == "given" and not about & known:
                carried.append(claim)
                continue
            raise ChemError(
                f"{where}: the second motion needs '{claim}' "
                f"{'at its start' if word == 'start' else 'of what it is given'}, and "
                f"the first does not give that. It gives: "
                f"{'; '.join(f"'{f}'" for f in facts) or 'nothing'}. Make its goal say it, "
                "with one claim, as the second wants it"
            )
    shown = Shown(
        "handover",
        given=(*a.given, *carried),
        start=a.start,
        goal=b.goal,
        parts=(a, b),
    )
    return shown, discharged


_WAITS = ("happens", "hits", "joined", "reaches", "eventually")
"""The rules that say that something is so at a later moment, and nothing of where it settles."""


def comes_back(theorem: object, rates: object, clock: object = None) -> bool:
    """Show that a motion goes round for ever, from a theorem that it is back where it began.

        comes_back(it_is_back, [(x, v), (v, -2 * x**3), (t, 1)], clock=t)

    `theorem` is one about this motion that used `joined` with `once`, or `reaches`. Its `start`
    says exactly where each unknown begins, as in `x == x0`, with `x0` an unknown that never
    changes or a number. What it shows for the later moment has each of those claims again. That
    is the hard part, and it is all in that theorem: often `reaches` follows the motion until it
    crosses a line again, something that the motion keeps pins it down on that line, and `joined`
    puts the two together.

    Give a theorem from `periodic_orbit` without a clock to extend its existential return.
    For an exact return from a given start, `clock` changes at rate 1 and is in no other rate.
    The theorem starts it at 0 and shows `clock > 0` for the later moment.

    `rates` is as for `lasts`, and the same as in the theorem. Each rate is a polynomial: sums and
    products of unknowns and exact numbers, with no division and no root.

    **What it shows.** Call the time to that moment a turn. From then on, each unknown but the
    clock is at each moment what it was one turn before. And then nothing ends the motion: there is
    one from that start that goes on for ever.

    **Why.** From the later moment on, the motion obeys the same rates, from the same place. The
    rates do not have the time in them, and one start has one motion where the rates are
    polynomials (Picard and Lindelof). So what follows is what followed before. `certificates.py`
    has the rule, and reads no proof for it: it asks only that the theorem says all of this.

    It takes for true all that the theorem does. With a clock, a chain can use its goal at
    the return moment.
    """
    caller = sys._getframe(1).f_code
    if isinstance(theorem, Placed) and theorem.by:
        raise ChemError("`comes_back` takes a theorem as it is, without `where`")
    if not isinstance(theorem, Usable):
        raise ChemError(
            f"`comes_back` takes a theorem by name, without calling it, and not {theorem!r}"
        )
    changing = _rates(rates)
    if not changing:
        raise ChemError("nothing moves; say how each unknown changes, such as [(place, speed)]")
    _choices_hold("comes_back", changing)
    if clock is None:
        for one in theorem.shown:
            if (
                isinstance(one, Shown)
                and one.rule == "periodic_orbit"
                and one.rates is not None
                and changing.keys() == one.rates.keys()
                and all(
                    not rate.needs and _is_one_formula(rate, one.rates[n])
                    for n, rate in changing.items()
                )
            ):
                use_theorem(theorem.name, theorem.evidence, caller)
                keep_shown(Shown("comes_back", given=(), rates=changing, back=one))
                return True
        raise ChemError("give the clock, or a periodic_orbit theorem about these rates")
    timer = _clock(clock, changing)
    for number, rate in changing.items():
        name = _names[number].text
        if not _is_polynomial(rate):
            raise ChemError(
                f"{name} changes at '{rate}', which is no polynomial. That one start has one "
                "motion is only known here for rates that are sums and products of unknowns and "
                "exact numbers"
            )
        if number != timer.number and _mentions(rate, {timer.number}):
            raise ChemError(
                f"{name} changes at '{rate}', which has the clock {timer.text} in it. Then the "
                "same place at another time is another start, and nothing says that the motion "
                "goes round"
            )
    about = [one for one in theorem.shown if isinstance(one, Shown) and one.rates is not None]
    if not about:
        raise ChemError(f"theorem '{theorem.name}' is not about a motion")
    why: ChemError | None = None
    for one in about:
        try:
            _ask_that_it_is_back(theorem.name, one, changing, timer)
        except ChemError as error:
            why = why or error
            continue
        use_theorem(theorem.name, theorem.evidence, caller)
        keep_shown(
            Shown(
                "comes_back",
                given=one.given,
                rates=dict(one.rates or {}),
                fixed=one.fixed,
                start=one.start,
                throughout=one.throughout,
                goal=one.goal,
                back=one,
            )
        )
        return True
    assert why is not None
    raise why


def _clock(clock: object, changing: Mapping[int, Unknown]) -> _Name:
    """The unknown that tells the time: it changes at the rate 1."""
    formula = _formula(clock)
    name = None if formula is None else _alone(formula)
    if name is None:
        raise ChemError("`clock` takes one unknown that changes at the rate 1, as in clock=t")
    if name.number not in changing:
        raise ChemError(f"{name.text} is no clock: it has no rate, and a clock changes at 1")
    rate = changing[name.number]
    if rate.below or dict(rate.top) != {(): 1}:
        raise ChemError(
            f"{name.text} is no clock: it changes at '{rate}', and a clock changes at 1"
        )
    return name


def _is_polynomial(formula: Unknown) -> bool:
    """Whether a formula is sums and products of plain unknowns and exact numbers."""
    return not formula.below and all(
        _is_ordinary_name(_names[number]) for monomial in formula.top for number, _ in monomial
    )


def _is_said(claims: Sequence[Claim], kind: str, of: Unknown) -> bool:
    """Whether one of the claims is this one. `a == 0` and `-a == 0` are one claim."""
    sides = [dict(of.top), dict((-of).top)] if kind == "==" else [dict(of.top)]
    return any(
        claim.kind == kind and not claim.of.below and dict(claim.of.top) in sides
        for claim in claims
    )


def _ask_that_it_is_back(
    theorem: str, shown: Shown, changing: Mapping[int, Unknown], clock: _Name
) -> None:
    """Refuse a theorem that does not say that this motion is back where it began, later."""
    there = shown.rates or {}
    if shown.rule not in _WAITS or not shown.goal or shown.at_once:
        raise ChemError(
            f"theorem '{theorem}' does not say that anything is so at a later moment. "
            "`comes_back` takes a theorem that used `joined` with `once`, or `reaches`"
        )
    if shown.limits or shown.events:
        raise ChemError(f"theorem '{theorem}' is about what settles or jumps, which is not taken")
    for number in {*there, *changing}:
        name = _names[number].text
        if number not in there or number not in changing:
            only = "there" if number in there else "here"
            raise ChemError(
                f"theorem '{theorem}' is about another motion: {name} has a rate {only} only"
            )
        if not _is_one_formula(changing[number], there[number]):
            raise ChemError(
                f"theorem '{theorem}' is about another motion: {name} changes at "
                f"'{there[number]}' there, and at '{changing[number]}' here"
            )
    claims = (*shown.given, *shown.throughout, *shown.start, *shown.goal)
    inside = [*changing.values(), *(claim.of for claim in claims)]
    for one in _unknowns_in(inside):
        if one.number not in changing and one.number not in shown.fixed:
            raise ChemError(
                f"{one.text} has no rate, and theorem '{theorem}' does not take it as fixed. If "
                "it may be another number at each moment, it pushes the motion from outside, and "
                f"nothing says that the motion goes round. Say something of {one.text} in `given`"
            )
    for claim in claims:
        if not _is_polynomial(claim.of):
            raise ChemError(
                f"theorem '{theorem}' says '{claim}', which is not of plain unknowns. "
                "`comes_back` takes a theorem that says nothing with a division or a root"
            )
    for claim in shown.throughout:
        if any(one.number == clock.number for one in _unknowns_in([claim.of])):
            raise ChemError(
                f"theorem '{theorem}' takes '{claim}' as true at every moment, and that is about "
                "the clock. A motion that goes round goes on for ever, and its clock with it: "
                "take that out of `throughout`"
            )
    time = _itself(clock)
    if not _is_said(shown.start, "==", time):
        raise ChemError(
            f"theorem '{theorem}' does not start the clock at 0: put `{clock.text} == 0` into "
            "its `start`"
        )
    if not _is_said(shown.goal, ">", time):
        raise ChemError(
            f"theorem '{theorem}' does not say that the moment is a later one. The clock starts "
            f"at 0, so put `{clock.text} > 0` into `once`, or into the goal"
        )
    for number in changing:
        if number != clock.number:
            _ask_that_one_is_back(theorem, shown, number, changing)


def _ask_that_one_is_back(
    theorem: str, shown: Shown, number: int, changing: Mapping[int, Unknown]
) -> None:
    """Refuse a theorem that does not start this unknown at one place, and bring it back there."""
    name, alone = _names[number].text, ((number, 1),)
    begins = [
        claim
        for claim in shown.start
        if claim.kind == "=="
        and alone in claim.of.top
        and not any(
            x in changing for monomial in claim.of.top if monomial != alone for x, _ in monomial
        )
    ]
    if not begins:
        raise ChemError(
            f"theorem '{theorem}' does not say exactly where {name} starts. Put a claim such as "
            f"`{name} == a` into its `start`, with a number or an unknown that never changes"
        )
    if not any(_is_said(shown.goal, "==", claim.of) for claim in begins):
        raise ChemError(
            f"theorem '{theorem}' does not say that {name} is back where it began. It starts "
            f"with '{begins[0]}', so that has to be true again at the later moment: put it into "
            "`once`, or into the goal"
        )


def _limit_here(number: int, placed: Placed) -> _Name:
    """The unknown that stands here for a limit that a theorem speaks of."""
    value = placed.by.get(number)
    name = _names[number] if value is None else _alone(value)
    if name is None:
        raise ChemError(
            f"{_names[number].text} is the number at which something settles, and not any number, "
            f"so only another unknown can be put in for it, and not '{value}'"
        )
    return name


def _ask_for_a_limit(number: int, changing: Mapping[int, Unknown]) -> None:
    """An unknown that stands for a limit is one that nothing is known of by itself."""
    name = _names[number]
    if name.above is not None:
        raise ChemError(
            f"{name.text} is above {name.above} by its own bound, so it cannot stand for the "
            "number at which something settles"
        )
    if number in changing or any(_mentions(rate, {number}) for rate in changing.values()):
        raise ChemError(
            f"{name.text} stands for where something settles, so it cannot change, or be in the "
            "rates"
        )


def _ask_for_a_case(told: _Told, example: list[Claim]) -> None:
    """Some state has to meet what was assumed of the limits, with all that was shown of them.

    Before they were shown, nothing was known of them, so any assumption fitted. If it says that a
    limit is below the floor, anything would follow from it.
    """
    with told.at(True):
        if not _has_a_case(example):
            names = ", ".join(sorted(_names[x].text for x in told.limits))
            raise ChemError(
                f"no state was found in which what is assumed of {names} fits what was shown of "
                "where it settles. If there is one, name it with example=[x == 2, ...]"
            )


def _settled(told: _Told, placed: Placed, limits: Mapping[int, Unknown]) -> dict[int, Unknown]:
    """What the limits of a theorem stand for here. Each can be told from those before it."""
    found = dict(told.limits)
    for number, of in limits.items():
        name = _limit_here(number, placed)
        here = _replaced(of, placed.by, True)
        early = told.waiting - found.keys()
        if _mentions(here, early):
            raise ChemError(f"'{here}' has a limit in it that was not shown to be there before")
        known = found.get(name.number)
        if known is not None and _written_out((known - here).top):
            raise ChemError(
                f"{name.text} already stands for where '{known}' settles, so give another name to "
                f"where '{here}' does, as in theorem.where([({name.text}, unknown(...))])"
            )
        found[name.number] = here
    return found


def _placed(one: object) -> Placed:
    if isinstance(one, Usable):
        return Placed(one)
    if not isinstance(one, Placed):
        raise ChemError(f"`joined` takes theorems by name, without calling them, and not {one!r}")
    return one


def _take(claims: Sequence[Claim], word: str) -> None:
    """Take claims as given, each of which may divide by what another says is not zero."""
    for _ in claims:
        _use_if_defined(claims)
    for claim in claims:
        if not _is_defined(claim.of):
            raise ChemError(f"'{claim}' may divide by zero, so say in `{word}` why it does not")


def _follow(told: _Told, placed: Placed) -> list[Claim]:
    """Add what one theorem says to what is known. Gives the goals that it waits for."""
    waited: list[Claim] = []

    def one(shown: Shown) -> list[Claim]:
        if shown.rule in NUMBER_PREMISES:
            return _about_numbers(told, placed, shown)
        if shown.rule == "encloses" and told.later:
            raise ChemError(
                f"theorem '{placed.of.name}' encloses a motion from its exact start, so put "
                "it before any theorem that waits for a later moment"
            )
        try:
            goal, always = _about_this_motion(told, placed, shown)
        except ChemError as error:
            raise ChemError(f"{error}{_why_so_early(told, placed, shown)}") from error
        if shown.rule == "encloses":
            told.now.clear()
            told.later = True
            waited.extend(goal)
            # `always` includes the certified endpoint, but says nothing after it. Keep these
            # claims only at this moment so a following theorem may use them in its start.
            told.now += [*goal, *always]
            return [*goal, *always]
        if shown.goal and not shown.at_once:
            told.now.clear()  # That was true at an earlier moment.
            told.later = True
            if shown.rule != "settles":  # That comes, however soon the motion ends.
                waited.extend(goal)
        told.now += goal
        told.ever += always
        return [*goal, *always]

    about = [one for one in placed.of.shown if isinstance(one, Shown)]
    if not about:
        raise ChemError(
            f"theorem '{placed.of.name}' keeps nothing to build on; "
            "state what it shows with `show`, `lasts`, `happens`, or `settles`"
        )
    _all_that_fit(placed, about, one)
    return waited


def _why_so_early(told: _Told, placed: Placed, shown: Shown) -> str:
    """A hint, where a theorem needs something of a limit that was not shown to be there yet."""
    instead = {x for x, value in placed.by.items() if _mentions(value, told.waiting)}
    needs = [claim.of for claim in (*shown.given, *shown.start, *shown.throughout)]
    if not any(_mentions(one, told.waiting | instead) for one in needs):
        return ""
    names = ", ".join(sorted(_names[x].text for x in told.waiting))
    return (
        f". What is assumed of {names} counts only after a theorem that shows that there is such a "
        "number, so put one first that needs nothing of it"
    )


def _about_numbers(told: _Told, placed: Placed, shown: Shown) -> list[Claim]:
    """What a theorem about numbers says: of every moment if it can, and otherwise of this one."""
    why: ChemError | None = None
    for moment, known in ((False, told.ever), (True, told.now)):
        try:
            with told.at(moment):
                found = _fitted(placed, shown, told.helpers)
        except ChemError as error:
            why = error
            continue
        known += found
        return found
    assert why is not None
    raise why


def _method_initial_claims(shown: Shown) -> list[Claim]:
    """The claims that every ending gives from the start, in the motion's own unknowns."""
    allowed = (shown.rates or {}).keys() | shown.fixed
    endings: list[dict[object, Claim]] = []
    for ending in shown.endings:
        claims: dict[object, Claim] = {}
        for part in ending.parts:
            if part.once:
                continue
            for claim in part.always:
                if all(name.number in allowed for name in _unknowns_in([claim.of])):
                    key = (
                        claim.kind,
                        frozenset(claim.of.top.items()),
                        frozenset(claim.of.below.items()),
                    )
                    claims.setdefault(key, claim)
        endings.append(claims)
    first, *others = endings
    return [claim for key, claim in first.items() if all(key in other for other in others)]


def _about_this_motion(
    told: _Told, placed: Placed, shown: Shown
) -> tuple[list[Claim], list[Claim]]:
    """What a theorem about a motion says of this one: its goal, and what is true from then on."""
    if shown.rule == "periodic_orbit" or (
        shown.rule == "comes_back"
        and shown.back is not None
        and shown.back.rule == "periodic_orbit"
    ):
        raise ChemError("an existential return cannot be used for every start")
    _check_placement(placed, shown)
    rates, known = shown.rates or {}, tuple(told.known(False))
    lasting: Sequence[Claim] = shown.always
    if shown.rule == "tells":
        lasting = _method_initial_claims(shown)
        if not lasting:
            raise ChemError("the method's endings have no common claim that holds from the start")
        if any(_number_alone(_in_place_of(_names[n], placed)) is None for n in shown.fixed):
            raise ChemError("put an exact fraction in for each fixed unknown of the method")
    claims = (*shown.given, *shown.start, *shown.throughout, *lasting, *shown.goal)
    inside = _unknowns_in([*rates.values(), *(claim.of for claim in claims)])
    names = {name.number: name for name in (*inside, *(_names[x] for x in (*rates, *shown.fixed)))}
    followed, changes = [], {}
    with told.at(False):
        # What it takes as fixed may be `above` a number. It never used that of what moves.
        bounds = _check_formulas(placed, names.values(), bounded=shown.fixed)
        for number, name in names.items():
            if number in rates or number in shown.fixed:
                value = _in_place_of(name, placed)
                followed.append(value)
                here = value.change(told.rates)
                there = _replaced(rates[number], placed.by, True) if number in rates else here * 0
                if not _is_one_formula(here, there):
                    why = _why_the_rate(name, number in rates)
                    changes[number] = _need(_same(here, there, name), why, told.helpers)
    given = [told.need(claim, placed, "it was given") for claim in shown.given]
    every = "it is taken for true at every moment"
    throughout = [told.need(claim, placed, every) for claim in shown.throughout]
    begins = "it has to be true when that begins"
    start = [told.need(claim, placed, begins, moment=True) for claim in shown.start]
    if shown.rule == "encloses":
        # The independent enclosure checker proves these at the exact endpoint; they need not
        # already follow from facts at the start of the trajectory.
        goal = [_put_into(claim, placed.by) for claim in shown.goal]
        always = [_put_into(claim, placed.by) for claim in shown.always]
    else:
        goal = _known_from_then_on(told, placed, shown.goal)
        always = _known_from_then_on(told, placed, lasting)
    with told.at(False):
        limits = _settled(told, placed, shown.limits)
    told.limits = limits
    told.waiting -= limits.keys()
    told.followed += followed  # Only now is it sure that it fits.
    told.links.append(
        Link(
            shown,
            placed.by,
            rates=changes,
            bounds=bounds,
            given=tuple(given),
            throughout=tuple(throughout),
            start=tuple(start),
            always=tuple(always),
            goal=tuple(goal),
            known=known,
        )
    )
    return goal, always


def _in_place_of(name: _Name, placed: Placed) -> Unknown:
    return placed.by.get(name.number, _itself(name))


def _is_one_formula(here: Unknown, there: Unknown) -> bool:
    """Whether both are written in the same way, so that they are the same wherever they mean it.

    That needs no proof that they have a value. The theorem showed that where it used its rate.
    """
    return (
        here.dimension == there.dimension
        and dict(here.below) == dict(there.below)
        and dict(here.top) == dict(there.top)
    )


def _same(here: Unknown, there: Unknown, name: _Name) -> Claim:
    if _is_plain_zero(here) or _is_plain_zero(there) or here.dimension == there.dimension:
        return here == there
    raise ChemError(f"{name.text} changes at '{there}' there, which has another unit here")


def _why_the_rate(name: _Name, moves: bool) -> str:
    if moves:
        return f"{name.text} changes at that rate there"
    return f"{name.text} is taken as fixed there"


def _known_from_then_on(told: _Told, placed: Placed, claims: Sequence[Claim]) -> list[Claim]:
    """Claims put in terms of this motion. One may say why another has a value."""
    found: list[Claim] = []
    waiting = list(claims)
    with told.at(False):
        while waiting:
            left, why = [], None
            for claim in waiting:
                try:
                    found.append(_put_into(claim, placed.by))
                    _now.given.append(found[-1])
                except ChemError as error:
                    left.append(claim)
                    why = error
            if why is not None and len(left) == len(waiting):
                raise why
            waiting = left
    return found
