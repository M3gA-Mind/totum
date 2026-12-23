"""The words that state and check a claim: `theorem`, `Theorem`, `sorry`, `stated`, and
`same_for_all`.

`_speaks_of_unknowns` reads a theorem's code to refuse one that talks of unknowns but shows
nothing. `_PROVING` lists the words that prove something about unknowns.
"""

import dis
import sys
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from dataclasses import field as dataclass_field
from fractions import Fraction
from inspect import CO_ASYNC_GENERATOR, CO_COROUTINE, CO_GENERATOR
from types import CodeType, FunctionType
from typing import overload

from totum.checking.evidence import (
    Evidence,
    begin_stating,
    body_of,
    declarations_here,
    end_stating,
    forget_shown,
    gather,
    keep_shown,
    leave_out,
    shown_here,
    stating,
    use_theorem,
)
from totum.errors import ChemError, TheoremError
from totum.motions.flows import _check_motion_example
from totum.prover import (
    Claim,
    Field,
    Unknown,
    Usable,
    _as_claims,
    _case_for_example,
    _instance_counterexample,
    _mentions,
    _unknown_evidence,
)
from totum.prover.branches import every_path, reached_by
from totum.prover.core.cases import _a_case
from totum.prover.core.domains import _is_defined
from totum.prover.core.given import _listed
from totum.prover.core.placement import _itself, _named, _need, _numbers_givens, _put_into
from totum.prover.core.show import _witness_bounds
from totum.prover.core.state import _Name, _names, _now
from totum.prover.core.unknowns import (
    _all_names_in,
    _alone,
    _formula,
    _is_ordinary_name,
    _is_plain_zero,
    _is_unknown,
    _names_in,
    _parts_of,
)
from totum.prover.motion import Shown
from totum.prover.proofs import Proof


@dataclass(frozen=True)
class Theorem(Usable):
    """A statement that was checked and holds, but for the steps that its evidence says are missing.

    Call it inside another claim to build on it. That claim then rests on all that this one does.
    Nothing then checks that the two speak of the same things. `show(..., using=[theorem])` and
    `joined` do check that.
    """

    name: str
    statement: str
    evidence: Evidence
    shown: tuple[object, ...] = dataclass_field(default=(), compare=False, repr=False)
    """The checked statements made by `show` and the rules for motions."""
    instance_checked: bool = dataclass_field(default=False, compare=False, repr=False)
    """That an exact example checked a goal; this does not stand in for a proof."""

    def __call__(self) -> bool:
        """Use this theorem as a step of another claim."""
        use_theorem(self.name, self.evidence, sys._getframe(1).f_code)
        return True


def sorry(why: str = "") -> bool:
    """Stand in for a step of a proof that nobody has found yet, and say what it has to show.

    It counts as true, so that the rest of a proof can be written and checked before it is
    complete. The claim, and each one that uses it, then says that it rests on `sorry`. Write it in
    the claim itself, and not in a helper:

        @theorem
        def no_orbit_lasts():
            return falls_inwards() and sorry("it also has to lose energy")
    """
    caller = sys._getframe(1)
    leave_out(why, caller.f_code, caller.f_lineno)
    return True


# A claim is stated in a plain function: one that stops part way could leave it stated after it.
_STOPS = CO_GENERATOR | CO_COROUTINE | CO_ASYNC_GENERATOR


class stated:  # A word of the language, written in lower case as the others are.
    """Say a claim for every case without showing it, so that other claims can be shown from it.

    `show`, `tells`, and `whether` inside the block state what they say, and look for no proof.
    A stated `whether` poses a question with no side yet; nothing can be built on it. The claim is
    a gap, as with `sorry(why)`, and each claim that builds on it rests on it. Written down with
    `--proofs`, it is a statement that is open: the second checker shows the rest from it, and says
    which open statements each theorem rests on. So a plan can be checked to give its goal from its
    pieces, before any piece is shown:

        @theorem
        def for_a_fast_one():
            with stated("a fast one goes past every mark"):
                with given(w > 0):
                    return tells(slide, [x == a], [gets_away])

    A method that is stated has no `method`: it says only that there is one.
    """

    def __init__(self, why: str) -> None:
        """Remember what is still to be shown."""
        self.why = why

    def __enter__(self) -> None:
        """Begin: what the claim says from here is stated, and it rests on that."""
        caller = sys._getframe(1)
        if caller.f_code.co_flags & _STOPS:
            raise ChemError("`stated` cannot be used in a generator or a coroutine")
        if stating():
            raise ChemError("a claim is stated once: write one `stated` around what it says")
        leave_out(self.why, caller.f_code, caller.f_lineno)
        begin_stating(self.why)

    def __exit__(self, *_: object) -> None:
        """End: what is said after it is shown again."""
        end_stating()


_SAME_FOR_ALL = (
    "numbers",
    "cases",
    "lasts",
    "happens",
    "hits",
    "eventually",
    "settles",
    "joined",
    "tells",
    "goes",
)
"""What `same_for_all` may say there are numbers for: the rules that its `show` may use."""


def same_for_all(
    numbers: Sequence[object], *, of: Sequence[object], show: Callable[[], object]
) -> bool:
    """Show that there are numbers, each made of its list alone, with which what `show` says is so.

    `numbers` pairs each number with its formula. `of` is one list for all of them, or a pair of
    each number with its own list. `show` is a function that says one claim, with `show`,
    `lasts`, `happens`, `hits`, `eventually`, `settles`, `joined`, `tells`, or `goes`. It runs
    with each number given as its formula:

        @theorem
        def one_bound_for_every_start():
            with given(k > 0):
                return same_for_all(
                    [(C, 1 + 1 / k)],
                    of=[k],
                    show=lambda: joined(
                        [it_keeps_its_energy], spring, start=[x == x0, v == v0],
                        always=[C * (x0**2 + v0**2) - x**2 >= 0],
                    ),
                )

    What the theorem says has no formula in it. So two proofs with two formulas print one text,
    and a goal can be stated before it is shown: inside `stated`, `numbers` are the numbers alone,
    as in `[C]`, and `show` states its claim.

    - A formula is made of the unknowns of its list by sums, products, and divisions, and has to
      have a value wherever what is given of the lists alone holds.
    - What is given that names numbers, and nothing outside their lists, is said of the numbers,
      and so is the bound of a number. Each is shown with the formulas put in, from what is given
      of the lists alone. Write each number in it as a plain factor.
    - A number, and what a list holds, is a plain unknown that does not move. A list holds no
      number: write out what an earlier one is made of.
    - What the theorem says cannot be used by another theorem yet.
    """
    why = stating()
    if not callable(show):
        raise ChemError(
            "`show` takes a function that says one claim, as in show=lambda: show(C * k >= 1)"
        )
    if _now.formulas:
        raise ChemError("numbers the same for all are not said inside what others are said of")
    order, formulas = _numbers_of(numbers, bool(why))
    lists = _lists_of(of, order)
    listed = {member.number for members in lists.values() for member in members}
    for number in [*(one.number for one in order), *listed]:
        if number in _now.moving:
            raise ChemError(f"{_names[number].text} moves here, so it is not one number for all")
    for one in order:
        if one.number in formulas:
            _ask_formula(one, formulas[one.number], lists[one.number])
    _ask_values(order, formulas, listed)
    inner, choice = _said_by(show, order, formulas)
    _ask_no_defined_numbers(inner)
    _ask_said(inner, {one.number for one in order}, listed, choice)
    chosen = tuple(
        (one.number, tuple(member.number for member in lists[one.number])) for one in order
    )
    shown = Shown("same_for_all", (), inner=inner, chosen=chosen, choice=choice, open=why)
    proofs = () if why else _claimed(shown, order, formulas, listed)
    forget_shown(len(shown_here()) - 1)
    keep_shown(replace(shown, proofs=proofs))
    return True


def _ask_no_defined_numbers(inner: Shown) -> None:
    """Refuse a number that a motion defines in what numbers the same for all are said of.

    `certificates/` reads such a number in no statement of "same_for_all" (ADR 119): a number
    that a list is made of would then rest on a motion, and nothing argues for that yet.
    """
    said = [*inner.given, *inner.always, *inner.start, *inner.throughout, *inner.goal]
    formulas = [*(inner.rates or {}).values(), *(claim.of for claim in said)]
    parts = [part for one in formulas for part in _parts_of(one)]
    if any(name.follow is not None for name in _all_names_in(*parts)):
        raise ChemError(
            "numbers the same for all are not said of what speaks of a number that a motion "
            "defines, yet"
        )


def _ask_values(order: Sequence[_Name], formulas: Mapping[int, Unknown], listed: set[int]) -> None:
    """Each formula has a value wherever what is given of the lists alone holds."""
    around = _now.given[:]
    _now.given[:] = [claim for claim in around if _named(claim.of) <= listed]
    try:
        for one in order:
            if one.number in formulas and not _is_defined(formulas[one.number]):
                raise ChemError(
                    f"'{formulas[one.number]}', the formula of {one.text}, may have no value where "
                    "what is given of its list alone holds; give what rules that out in a "
                    "`with given(...):` block around it"
                )
    finally:
        _now.given[:] = around


def _ask_said(
    inner: Shown, numbered: set[int], listed: set[int], choice: Sequence[tuple[Unknown, Claim]]
) -> None:
    """What `show` said speaks of the numbers as `certificates/` asks. Each is one number for all
    of it: none moves or is where something settles, and in a motion each is fixed. Each number is
    named by more than its formula. And what is taken for true of the motion and names a number
    names what moves too, and so does what `first` says the moment is of."""
    moving = set(inner.rates or ())
    top = numbered | listed
    wrong = sorted((top & (moving | set(inner.limits))) | (top - inner.fixed if moving else set()))
    if wrong:
        raise ChemError(
            f"{_names[wrong[0]].text} moves, or is where something settles, in what `show` says, "
            "so it is not one number of `same_for_all`, nor what one is made of"
        )
    for _, claim in choice:
        if not any(claim is given for given in inner.given):
            raise ChemError(f"what `show` says does not take '{claim}' as given")
    witnessed = {id(claim) for _, claim in choice}
    said = [
        *(inner.rates or {}).values(),
        *(one.of for one in inner.given if id(one) not in witnessed),
    ]
    said += [one.of for one in (*inner.always, *inner.start, *inner.throughout, *inner.goal)]
    said += [one.of for ending in inner.endings for part in ending.parts for one in part.always]
    said += [one.of for ending in inner.endings for part in ending.parts for one in part.once]
    said += [one.of for ending in inner.endings for part in ending.parts for one in part.claims()]
    assumed = [one for ending in inner.assuming for part in ending.parts for one in part.always]
    assumed += [one for ending in inner.assuming for part in ending.parts for one in part.once]
    said += [one.of for one in assumed]
    said += [one.of for jump in inner.events for one in jump.when]
    said += [one.of for one in inner.so_when]
    # The words of a moment by a deadline, and of the first moment of something, name these too.
    said += [*(inner.by or ()), *([inner.first[0].of] if inner.first is not None else [])]
    named = set().union(*(_named(one) for one in said))
    unnamed = sorted(numbered - named)
    if unnamed:
        raise ChemError(
            f"what `show` says never names {_names[unnamed[0]].text}, beside its formula"
        )
    taken = [*inner.throughout, *inner.start, *(one for j in inner.events for one in j.when)]
    # And the moments of `so` in `lasts`, and each flight before an event that has to happen.
    taken += [*inner.so_when, *(j.below for j in inner.events if j.below is not None)]
    # And what `goes` assumes of each motion, which is taken for true of it as `throughout` is.
    taken += assumed
    for claim in taken:
        if _named(claim.of) & numbered and not _named(claim.of) & moving:
            raise ChemError(
                f"'{claim}' is taken for true at every moment, at first, or at an event, and names "
                "a number and nothing that moves: say it in a `given` around `same_for_all`, "
                "where it is claimed and shown"
            )
    firsts = [inner.first[0]] if inner.first is not None else []
    firsts += [part.first for one in inner.endings for part in one.parts if part.first is not None]
    for first in firsts:
        if not _named(first.of) & numbered or _named(first.of) & moving:
            continue
        raise ChemError(
            f"'{first}' says which moment is the first, and names a number and nothing that moves, "
            "so the moment may never come: say it in a `given` around `same_for_all`, where it is "
            "claimed and shown"
        )


def _claimed(
    shown: Shown, order: Sequence[_Name], formulas: Mapping[int, Unknown], listed: set[int]
) -> tuple[Proof, ...]:
    """Show the bound of each number, and what is claimed of the numbers, with the formulas in.

    Each is shown from what is given of the lists alone, in the order that `certificates/` asks
    for them: the bounds of the numbers in their order, then what is claimed, as it is given.
    """
    about, claimed, _ = _numbers_givens(shown)
    numbered = {one.number for one in order}
    for claim in claimed:
        if any(name.number in numbered for name in _inside(claim.of)):
            raise ChemError(
                f"'{claim}' is claimed of the numbers, and one of them is inside a root, a "
                "division, or another formula there, so far: write each as a plain factor"
            )
    wanted = [bound for one in order for bound in _witness_bounds(one, formulas[one.number])]
    around = _now.given[:]
    _now.given[:] = about
    try:
        wanted += [_put_into(claim, formulas) for claim in claimed]
        names = ", ".join(sorted({_names[number].text for number in listed})) or "nothing"
        why = f"it is claimed of the numbers, from what is given of {names} alone"
        return tuple(_need(claim, why) for claim in wanted)
    finally:
        _now.given[:] = around


def _numbers_of(numbers: Sequence[object], stated: bool) -> tuple[list[_Name], dict[int, Unknown]]:
    """The numbers of `same_for_all` in their order, and the formula of each, if it is shown."""
    order: list[_Name] = []
    formulas: dict[int, Unknown] = {}
    for one in _listed(numbers, "numbers", "numbers"):
        if stated:
            name = _alone(one) if isinstance(one, Unknown) else None
            if name is None:
                raise ChemError(
                    f"inside `stated`, `numbers` takes the numbers alone, as in [C], not {one!r}"
                )
        else:
            if not (isinstance(one, tuple) and len(one) == 2 and isinstance(one[0], Unknown)):
                raise ChemError(
                    "`numbers` takes pairs of a number and its formula, as in [(C, 1 + 1 / k)], "
                    f"not {one!r}; the numbers alone are for `stated`"
                )
            name, formula = _alone(one[0]), _formula(one[1])
            if name is None:
                raise ChemError(f"a number of `same_for_all` is one unknown, not '{one[0]}'")
            if formula is None:
                raise ChemError(f"the formula of {name.text} is a formula, not {one[1]!r}")
            formulas[name.number] = formula
        if not _is_ordinary_name(name):
            raise ChemError(f"{name.text} is not a plain unknown, so it is not a number here")
        if any(name.number == other.number for other in order):
            raise ChemError(f"{name.text} is named twice in `numbers`")
        order.append(name)
    if not order:
        raise ChemError("`numbers` names at least one number")
    return order, formulas


def _lists_of(of: Sequence[object], order: Sequence[_Name]) -> dict[int, list[_Name]]:
    """The list of each number: one for all, or one of its own for each."""
    items = _listed(of, "of", "unknowns")
    pairs = [one for one in items if isinstance(one, tuple)]
    if not pairs:
        members = _members(items, order)
        return {one.number: members for one in order}
    if len(pairs) != len(items):
        raise ChemError(
            "`of` is one list for all the numbers, as in [k, m], or a pair of each number with "
            "its own list, as in [(C, [k]), (D, [k, m])], and not both"
        )
    found: dict[int, list[_Name]] = {}
    for pair in pairs:
        number = _alone(pair[0]) if len(pair) == 2 and isinstance(pair[0], Unknown) else None
        if number is None or all(number.number != one.number for one in order):
            raise ChemError(f"`of` gives a list for {pair[0]!r}, which is not a number here")
        if number.number in found:
            raise ChemError(f"`of` gives {number.text} two lists")
        found[number.number] = _members(_listed(pair[1], "of", "unknowns"), order)
    missing = [one.text for one in order if one.number not in found]
    if missing:
        raise ChemError(f"`of` gives no list for {', '.join(missing)}")
    return {one.number: found[one.number] for one in order}


def _plain_or_whole(name: _Name) -> bool:
    """Whether a name is a plain unknown or a whole number, which may be in a list."""
    return _is_ordinary_name(name) or (name.whole and _is_unknown(name))


def _members(values: Sequence[object], order: Sequence[_Name]) -> list[_Name]:
    """What one list holds: plain unknowns and whole numbers, each once, and no number."""
    found: list[_Name] = []
    for value in values:
        name = _alone(value) if isinstance(value, Unknown) else None
        if name is None or not _plain_or_whole(name):
            raise ChemError(f"a list of `of` holds plain unknowns and whole numbers, not {value!r}")
        if any(name.number == one.number for one in order):
            raise ChemError(
                f"a list holds {name.text}, which is a number here, so far: list what it is "
                "made of instead"
            )
        if any(name.number == one.number for one in found):
            raise ChemError(f"a list holds {name.text} twice")
        found.append(name)
    return found


def _ask_formula(name: _Name, formula: Unknown, members: Sequence[_Name]) -> None:
    """A formula is made of its list alone, by sums, products, and divisions, in its unit."""
    allowed = {one.number for one in members}
    for one in _all_names_in(*_parts_of(formula)):
        if not _plain_or_whole(one):
            raise ChemError(
                f"{name.text} is made of sums, products, and divisions of its list, so far, and "
                f"'{formula}' has {one.text} in it"
            )
        if one.number not in allowed:
            raise ChemError(
                f"'{formula}', the formula of {name.text}, is made of {one.text}, which is not in "
                "its list"
            )
    if formula.dimension != name.dimension and not _is_plain_zero(formula):
        raise ChemError(f"{name.text} has another unit than its formula '{formula}'")


def _inside(formula: Unknown) -> list[_Name]:
    """The names inside a formula: below its line, in what its atoms are made of, and in each root
    or log that it was made of. Not those that are plain factors of its top."""
    atoms = [
        *formula.needs,
        *(one.number for one in _names_in(formula.top) if not _is_unknown(one)),
    ]
    parts = [key.base for key in formula.below]
    parts += [{((number, 1),): Fraction(1)} for number in atoms]
    return _all_names_in(*parts)


def _said_by(
    show: Callable[[], object], order: Sequence[_Name], formulas: Mapping[int, Unknown]
) -> tuple[Shown, tuple[tuple[Unknown, Claim], ...]]:
    """Run `show` with each formula given, and take the one claim that it says.

    Each number is worked out from its formula in the cases that are tried meanwhile. Each choice
    that was made then is asked again without the formulas, as the theorem says what it says
    without them.
    """
    choice = tuple(
        (formulas[one.number], Claim(_itself(one) - formulas[one.number], "=="))
        for one in order
        if one.number in formulas
    )
    claims = [claim for _, claim in choice]
    before, path, case = len(shown_here()), _now.path[:], _now.given_case
    chose = len(_now.choices) if _now.choices is not None else 0
    _now.given.extend(claims)
    _now.formulas = dict(formulas)
    try:
        if claims:
            found = _a_case(_now.given, 5000)
            if found is None:
                raise ChemError(
                    "no case was found in which all that is given holds with each number its "
                    "formula, so what `show` says would be about nothing"
                )
            _now.given_case = found
        said = show()
    finally:
        _now.formulas, _now.given_case = {}, case
        first = len(_now.given) - len(claims)
        if first >= 0 and all(a is b for a, b in zip(_now.given[first:], claims, strict=True)):
            del _now.given[first:]
        else:
            _now.given.clear()
    if len(_now.path) != len(path) or any(a is not b for a, b in zip(_now.path, path, strict=True)):
        raise ChemError(
            "the function in `show` of `same_for_all` takes no cases, as the formulas are given "
            "there and a side could rest on them: take cases around `same_for_all`"
        )
    if said is not True:
        raise ChemError(
            f"the function in `show` gives what the word in it gives, True, not {said!r}"
        )
    made = list(shown_here()[before:])
    if len(made) != 1 or not isinstance(made[0], Shown):
        raise ChemError(
            f"the function in `show` says one claim, with one word that proves, and it said "
            f"{len(made)}. A comparison that it asks, as in `if` or `max`, says one too: ask it "
            "around `same_for_all`"
        )
    inner = made[0]
    if inner.rule not in _SAME_FOR_ALL:
        raise ChemError(
            "numbers the same for all are said of what `show`, `lasts`, `happens`, `hits`, "
            "`eventually`, `settles`, `joined`, `tells`, or `goes` says, so far, and not of "
            f"'{inner.rule}'"
        )
    for made_then in (_now.choices or [])[chose:] if claims else ():
        moving = frozenset(inner.rates or ())
        kept, was_moving = _now.given[:], _now.moving
        _now.given[:] = [claim for claim in kept if not _mentions(claim.of, moving)]
        _now.given.extend(inner.throughout)
        _now.moving = was_moving | moving
        try:
            holds = made_then.shown.proof() is not None
        except ChemError:
            holds = False  # It has no value without the formulas.
        finally:
            _now.given[:], _now.moving = kept, was_moving
        if not holds:
            raise ChemError(
                f"{made_then.what}. That may rest on the formula of a number, which is given "
                "only while `show` runs, and what is said of the numbers leaves the formulas out. "
                "Choose by what is given around `same_for_all`, or write a formula with no choice "
                "in it"
            )
    return inner, choice


@overload
def theorem(
    claim: Callable[[], bool], *, example: Iterable[object] = (), example_time: object = None
) -> Theorem: ...


@overload
def theorem(
    claim: None = None, *, example: Iterable[object] = (), example_time: object = None
) -> Callable[[Callable[[], bool]], Theorem]: ...


def theorem(
    claim: Callable[[], bool] | None = None,
    *,
    example: Iterable[object] = (),
    example_time: object = None,
) -> Theorem | Callable[[Callable[[], bool]], Theorem]:
    """Check a claim, raising `TheoremError` unless it returns `True`.

    Use it as a decorator. A claim about unknowns may name an exact instance to check too. That
    catches a false goal, but does not show it for every possible value:

        @theorem
        def water_is_neutral():
            return charge(H * 2 + O) == 0

        @theorem(example=[x == 2])
        def two_is_above_one():
            with stated("x is above 1"):
                return show(x > 1)

    For `happens` or `settles`, `example_time` gives the duration of a verified run from
    the exact start. `happens` checks its goal at the end. `settles` checks the direction
    of change and the floor or ceiling over the run.
    """
    examples = _as_claims(example, "example")
    if example_time is not None and not examples:
        raise ChemError("`example_time` needs an exact start in `example`")

    def check(function: Callable[[], bool]) -> Theorem:
        name, body = getattr(function, "__name__", repr(function)), body_of(function)
        if body is None:
            raise ChemError(
                f"a theorem is a plain function, so take the other decorator away from '{name}'"
            )

        def wrong(result: object) -> str | None:
            if not isinstance(result, bool):
                return f"theorem '{name}' must return True or False, not {result!r}"
            return None if result else f"theorem '{name}' is false"

        with gather(f"theorem '{name}'", body) as evidence:
            every_path(f"theorem '{name}'", body, evidence, function, wrong, reached_by(function))
            shown = shown_here()
            declarations = declarations_here()
        evidence.unknowns = _unknown_evidence(
            function, shown, declarations, frozenset(evidence.fixed_unknowns)
        )
        checked = False
        ran_motion = False
        if examples:
            for said in shown:
                # Numbers the same for all are checked at an example as what is said of them: the
                # example gives the numbers values too.
                statement = said.inner if isinstance(said, Shown) and said.inner else said
                if isinstance(statement, Shown) and statement.rule in {"happens", "settles"}:
                    premises = (*statement.given, *statement.example_start, *statement.throughout)
                    case = _case_for_example(examples, premises)
                    if case is None:
                        continue
                    if example_time is None:
                        raise ChemError(
                            f"theorem '{name}' needs `example_time` for a {statement.rule} example"
                        )
                    try:
                        _check_motion_example(statement, case, example_time)
                    except ChemError as error:
                        raise ChemError(f"theorem '{name}' motion example: {error}") from error
                    ran_motion = checked = True
                    continue
                if (
                    isinstance(statement, Shown)
                    and statement.rule == "whether"
                    and statement.side != "yes"
                ):
                    # A question answered no, or still open, says nothing of each case: only that
                    # one case fails, or nothing yet. So an example has no goal to check there.
                    continue
                givens = getattr(statement, "given", ())
                goals = (*getattr(statement, "always", ()), *getattr(statement, "goal", ()))
                motion = getattr(statement, "rates", None) is not None
                if motion:
                    if getattr(statement, "rule", "") not in {"encloses", "reaches"} or not getattr(
                        statement, "path", None
                    ):
                        raise ChemError(
                            f"theorem '{name}' has a motion goal that no exact-instance "
                            "checker can follow through time"
                        )
                    # These rules already checked a bounded path and its goal independently.
                    # Require the example to meet the exact start (`encloses`) or the starting
                    # box (`reaches`) of that verified path.
                    givens = (*givens, *getattr(statement, "start", ()))
                    goals = ()
                elif not goals:
                    continue
                if isinstance(statement, Shown) and statement.witness_terms:
                    givens = tuple(
                        one
                        for one in statement.given
                        if not _mentions(one.of, statement.witness_terms)
                    )
                    goals = tuple(one.claim for one in statement.proofs if isinstance(one, Proof))
                elif isinstance(statement, Shown) and statement.rule == "refutes":
                    goals = tuple(goal.opposite() for goal in statement.always)
                matches, failure = _instance_counterexample(examples, givens, goals)
                if not matches:
                    continue
                checked = True
                if failure is not None:
                    raise TheoremError(f"theorem '{name}' fails at its example: {failure}")
            if not checked:
                raise ChemError(
                    f"theorem example {examples!r} does not meet any path's givens in '{name}'"
                )
        if example_time is not None and not ran_motion:
            raise ChemError("`example_time` is for an example of `happens` or `settles`")
        if not shown and _speaks_of_unknowns(function):
            raise ChemError(
                f"theorem '{name}' speaks of unknowns, or of a word that proves, "
                "but shows nothing: no "
                "claim about unknowns was shown on any way through it. Show one, as in "
                "`return show(x != y)`, or say it with numbers"
            )
        if examples and not checked and _speaks_of_unknowns(function):
            raise ChemError(f"theorem '{name}' gives an example but shows no goal to check there")
        # A method that tells how a motion ends is about every start at once, and so is how each
        # motion goes for the rest of its life (`goes`). No exact-instance checker follows one
        # through time, so a theorem that shows nothing else cannot be given a checked instance:
        # it stays a gap, which the plan lists, as `stated` says.
        # A question that is stated has no side yet, so no example can check it either.
        only_methods = bool(shown) and all(
            isinstance(one, Shown)
            and (
                (one.inner or one).rule in ("tells", "goes") or (one.rule == "whether" and one.open)
            )
            for one in shown
        )
        if evidence.sorry and _speaks_of_unknowns(function) and not checked and not only_methods:
            raise ChemError(
                f"unproved theorem '{name}' speaks of unknowns but has no checked instance; "
                "give one with `@theorem(example=[x == 2, ...])`"
            )
        return Theorem(name, (function.__doc__ or "").strip(), evidence, shown, checked)

    return check if claim is None else check(claim)


_PROVING = (
    "show",
    "same_for_all",
    "partial",
    "first_order",
    "measured_unknown",
    "there_is",
    "refutes",
    "whether",
    "lasts",
    "lasts_for",
    "happens",
    "hits",
    "returns",
    "settles",
    "settles_at",
    "reaches",
    "encloses",
    "emerges",
    "eventually",
    "joined",
    "repeats",
    "comes_back",
    "handed_over",
    "periodic_orbit",
    "hopf_at",
    "tells",
    "goes",
    "gronwall",
    "lift_angle",
    "no_closed_orbit",
    "for_each_n",
    "increases",
    "root_between",
    "mean_value",
    "taylor_bound",
    "optimum",
    "infeasible",
    "show_gene_reaction",
    "geometric_sum",
    "counted_geometric_sum",
    "power_series_tail",
    "indexed",
    "sum_prefix",
    "product_prefix",
)
"""The words that prove something about unknowns. A theorem that names one has meant to."""
_LOADS = frozenset({"LOAD_GLOBAL", "LOAD_NAME", "LOAD_DEREF", "LOAD_FROM_DICT_OR_GLOBALS"})


def _speaks_of_unknowns(claim: Callable[[], bool]) -> bool:
    """Whether a theorem speaks of unknowns: whether its code, or code that it calls, reads a name
    that holds an unknown or a claim about them, or one of the words that prove.

    This reads the code, and does not run it. So `x is not y` speaks of `x` and `y`, though it
    makes no claim, and `all(show(q > 5) for q in [])` speaks of `show`, though it never calls it.
    A function of the program that the theorem calls is read too, as far as three calls down. Its
    own local names are not looked up, so a local function called `joined` is not the word.
    """
    import totum

    words = {id(getattr(totum, word)) for word in _PROVING}

    def holds(value: object, depth: int = 0) -> bool:
        if isinstance(value, Unknown | Claim | Field) or id(value) in words:
            return True
        if depth < 2 and isinstance(value, list | tuple | set | frozenset):
            return any(holds(one, depth + 1) for one in value)
        if depth < 2 and isinstance(value, dict):
            return any(holds(one, depth + 1) for one in value.values())
        return False

    seen: set[int] = set()

    def reads(function: FunctionType, depth: int) -> bool:
        if id(function.__code__) in seen:
            return False
        seen.add(id(function.__code__))
        cells: dict[str, object] = {}
        for text, cell in zip(
            function.__code__.co_freevars, function.__closure__ or (), strict=True
        ):
            try:
                cells[text] = cell.cell_contents
            except ValueError:  # Not yet set.
                continue
        names = function.__globals__
        builtins = names.get("__builtins__", {})
        codes, read = [function.__code__], set[tuple[bool, str]]()
        while codes:
            code = codes.pop()
            for one in dis.get_instructions(code):
                if one.opname in _LOADS:
                    read.add((one.opname == "LOAD_DEREF", one.argval))
            codes += [one for one in code.co_consts if isinstance(one, CodeType)]
        for inner, text in read:
            # A name read from an enclosing function is the function's own if it was given in a
            # closure, and else a local of the function itself, of which nothing is known here.
            if inner:
                value = cells.get(text)
            elif text in names:
                value = names[text]
            else:
                value = builtins.get(text) if isinstance(builtins, dict) else None
            if holds(value):
                return True
            if (
                isinstance(value, FunctionType)
                and not value.__module__.startswith("totum")
                and depth < 3
                and reads(value, depth + 1)
            ):
                return True
        return False

    return isinstance(claim, FunctionType) and reads(claim, 0)
