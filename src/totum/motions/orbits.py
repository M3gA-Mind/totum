"""Following every motion that starts in a box, with a bound on all that is rounded or left out.

Most motions have no formula. `reaches` shows what they come to all the same: it follows them in
steps of time, and each number on the way has a bound on its error.

**How.** Each number that changes, including roots, reciprocals, exponentials, and logs, gets
a polynomial in the time within a step and in the places of the start within its box. A tube
around it holds the number itself. The polynomials come from the rates, one power of time after
the other, as
Taylor did it. As they keep where in the box a motion began, a box that is stretched and turned does
not have to grow for that, and only what is bent too much for the polynomials is an error.

Errors are stretched and turned too. If each number had its own bound, the box around them would
have to grow with each turn. So there is a second box for the errors, which turns with them. After
each step `_turn` lays it along the directions in which they grew most, as Lohner did it.

**Nothing here is trusted.** It guesses polynomials, steps, and widths. `_check_reaches` in
`certificates/` then goes through every step with whole numbers, and says why a step is right.
`reaches` is only true once that has passed. So an error here can lose a proof, but not make one.
"""

import sys
from collections.abc import Mapping, Sequence
from dataclasses import replace
from fractions import Fraction

from totum.certificates import Tube, check
from totum.certificates.tubes import _value
from totum.checking.evidence import assume, keep_shown
from totum.errors import ChemError
from totum.motions.gaps import write_with_gaps
from totum.motions.orbit_crossings import _crossing
from totum.motions.orbit_steps import _begin, _bounds, _Guess, _Motion, _spread, _step
from totum.motions.orbit_turns import _turn
from totum.numbers.units import Quantity
from totum.prover import (
    Claim,
    Shown,
    Unknown,
    _above,
    _as_claims,
    _ask_for_a_start,
    _choices_hold,
    _formula,
    _is_met,
    _is_plain_zero,
    _itself,
    _listed,
    _mentions,
    _Name,
    _names,
    _now,
    _rates,
    _said_of_fixed,
    _unknowns_in,
)
from totum.prover import (
    _value as _value_of,
)
from totum.prover.witness.book import Book
from totum.prover.witness.paths import Path, atoms_to_follow

_MOST_STEPS = 100_000
"""The most that `steps` can be. Each step is kept until the last, and is in the certificate, so
this bounds the memory and the file. See `docs/specs/orbits.md` for what that many steps took."""
_MUCH_SHORTER = 65536
"""A step this many times shorter than the longest one before it is taken for one of a row that
gets shorter without an end, as towards a moment at which something has no value."""


def reaches(
    rates: object,
    start: Sequence[object],
    goal: object,
    within: object,
    digits: int = 12,
    bends: int = 3,
    steps: int = 10_000,
) -> bool:
    """Show that every motion that starts in a box comes to a goal, by following all of them.

        reaches([(x, v), (v, -x)], start=[x == 1, v == 0], goal=[x == 0, v < -exact("0.99")],
                within=2)

    `rates` is as for `lasts`, with sums, products, division, roots, exp, and log. A log
    argument must stay positive along the path. `start` says where each unknown with a rate
    begins: between two numbers, as in `x >= 1, x <= 2`, or at a formula in unknowns that
    do not change, as in `x == x0`. Those need two numbers as well, in a `with given(...):`
    block around this.

    `goal` is one claim or several, which are all true at one moment. One of them can be an
    equality, and then that is the moment at which it comes true. To say when, add a clock:
    `(t, 1)` to the rates, `t == 0` to the start, and `t == 5` to the goal. `within` is how long
    to look.

    This also shows that no such motion ends before the goal, as at a collision. It does not say
    that it is the first time that the goal is met, nor what comes after.

    `digits` is about how exact each step is. `bends` is the highest power of the place within the
    box that is kept. More of either takes longer, and can follow for longer or from a wider box.

    `steps` is the most steps to take. A step is as long as `digits` allows, so this does not make
    one shorter, as `steps` of `encloses` does. It is there so that a motion with no end in sight
    is given up, and it says so when it is: a long motion needs more of them.
    """
    motion = _read("reaches", rates, start, within, digits, bends, steps)
    claims = _as_claims(goal if isinstance(goal, list | tuple) else [goal], "goal")
    _check_goal(claims)
    still = motion.still(claims)
    assume(
        [*(f"at the start: '{claim}'" for claim in motion.start), *_said_of_fixed(still)],
        sys._getframe(1).f_code,
    )
    shown = motion.shown(claims, still)
    path, _ = _follow(motion, shown, claims, [])
    shown = replace(shown, path=path)
    book = Book()
    number = book.number(shown)
    book.theorems.append({"name": "it", "file": "", "shows": [number]})
    problems = check(book.data()).problems
    if problems:
        raise ChemError(
            f"this was followed to the goal, but not closely enough to show it ({problems[0]}); "
            "ask for more digits or bends, or begin in a smaller box"
        )
    keep_shown(shown)
    return True


def arrival(
    rates: object,
    start: Sequence[object],
    goal: object,
    within: object,
    of: Sequence[object] = (),
    digits: int = 12,
    bends: int = 3,
    steps: int = 10_000,
) -> list[Claim]:
    """What `reaches` can show about the moment at which a goal is met, as a list of claims.

        arrival([(x, v), (v, -x)], start=[x == 1, v == 0], goal=x == 0, within=2)

    It bounds each formula in `of` from both sides, or else each unknown that has a rate. It shows
    nothing by itself: give the claims to `reaches`, or rounder ones that you can read.

    `digits`, `bends`, and `steps` are as for `reaches`.
    """
    motion = _read("arrival", rates, start, within, digits, bends, steps)
    claims = _as_claims(goal if isinstance(goal, list | tuple) else [goal], "goal")
    _check_goal(claims)
    asked = [_formula(one) for one in _listed(of, "of", "formulas")]
    if any(one is None for one in asked):
        raise ChemError("`of` takes formulas")
    formulas = [one for one in asked if one is not None] or motion.moving()
    shown = motion.shown(claims, motion.still([*claims, *(Claim(one, ">=") for one in formulas)]))
    _, bounds = _follow(motion, shown, claims, formulas)
    found = []
    for one, (low, high) in zip(formulas, bounds, strict=True):
        found.append(Claim(one - Quantity(low, one.dimension), ">="))
        found.append(Claim(-(one - Quantity(high, one.dimension)), ">="))
    return found


def _read(
    word: str, rates: object, start: object, within: object, digits: int, bends: int, steps: int
) -> _Motion:
    changing = _rates(rates)
    _choices_hold(word, changing)
    if not changing:
        raise ChemError("nothing moves; say how each unknown changes, such as [(place, speed)]")
    if type(digits) is not int or not 1 <= digits <= 100:
        raise ChemError("`digits` is a whole number from 1 to 100")
    if type(bends) is not int or not 1 <= bends <= 10:
        raise ChemError("`bends` is a whole number from 1 to 10")
    if type(steps) is not int or not 1 <= steps <= _MOST_STEPS:
        raise ChemError(f"`steps` is a whole number from 1 to {_MOST_STEPS}")
    begins = _as_claims(_listed(start, "start", "claims"), "start")
    # What is given about something that moves may be true only at the start, so it goes there.
    fixed = [claim for claim in _now.given if not _mentions(claim.of, changing)]
    if not _has_a_state([*fixed, *begins], changing):
        raise ChemError(
            "no state was found that meets all claims of `start`. Say for each unknown that "
            "moves between which numbers it starts, as in x >= 1, x <= 2, or where, as in x == x0"
        )
    _refuse_what_cannot_start(begins, changing)
    return _Motion(changing, begins, fixed, _how_long(within, changing), digits, bends, steps)


def _refuse_what_cannot_start(begins: Sequence[Claim], changing: Mapping[int, Unknown]) -> None:
    """Refuse a start that cannot meet all that is given, and what each unknown is `above`.

    What is given about what moves is not used later, but the theorem rests on it, so it has to be
    true at the start. The middle of the box is tried first, and then any state at all.
    """
    formulas = [*changing.values(), *map(_itself, map(_names.__getitem__, changing))]
    formulas += [claim.of for claim in [*begins, *_now.given]]
    bounds = [_above(name) for name in _unknowns_in(formulas) if name.above is not None]
    if not _has_a_state([*_now.given, *begins, *bounds], changing):
        what = "all claims of `start`"
        _ask_for_a_start(begins, [], changing, what, takes_example=False, checked_later=False)


def _has_a_state(claims: Sequence[Claim], changing: Mapping[int, Unknown]) -> bool:
    """Whether a motion can begin like this at all, as anything could be said of none.

    The first equality for an unknown that has no numbers of its own says what it is, and can be met
    whatever the others are. All other claims have to be true in the middle of the box.
    """
    claims, case = list(claims), {}
    rough: set[int] = set()
    waiting = [name for name in _unknowns_in([claim.of for claim in claims])]
    for name in [*waiting]:
        alone, low, high, ruled_out = ((name.number, 1),), [], [], []
        if name.above is not None and name.number not in changing:
            low.append(name.above)
        for claim in claims:
            top = claim.of.top
            if alone in top and not claim.of.below and set(top) <= {alone, ()}:
                number = -top.get((), Fraction(0)) / top[alone]
                if claim.kind == "!=":  # Not a bound: only a number that it may not be.
                    ruled_out.append(number)
                    continue
                low += [number] if claim.kind == "==" or top[alone] > 0 else []
                high += [number] if claim.kind == "==" or top[alone] < 0 else []
        if low and high:
            point = _avoiding(max(low), min(high), ruled_out)
            if point is None:
                return False
            case[name.number] = point
            waiting.remove(name)
    while waiting:
        for name in waiting:
            says = next((claim for claim in claims if _says_what(claim, name, case)), None)
            if says is not None:
                break
        else:
            return False
        value = _value_of(says.of, {**case, name.number: Fraction(0)})
        if value.ball is not None or rough & {one.number for one in _unknowns_in([says.of])}:
            rough.add(name.number)
        case[name.number] = -value.value / says.of.top[((name.number, 1),)]
        waiting.remove(name)
        claims = [claim for claim in claims if claim is not says]
    if any(_mentions(claim.of, rough) for claim in claims):
        return False  # It is only nearly that number, so nothing can be told from it.
    return _is_met(claims, case)


def _avoiding(low: Fraction, high: Fraction, ruled_out: Sequence[Fraction]) -> Fraction | None:
    """A number from `low` to `high` that is none of `ruled_out`, the middle one if it can be.

    Of the `len(ruled_out) + 2` equal parts of the box, the points between them are more than
    the numbers ruled out, so one of them is not ruled out.
    """
    parts = len(ruled_out) + 2
    points = [(low + high) / 2, *(low + (high - low) * n / parts for n in range(1, parts))]
    return next((point for point in points if point not in ruled_out), None)


def _says_what(claim: Claim, name: _Name, case: Mapping[int, Fraction]) -> bool:
    """Whether an equality gives an unknown as a formula in others that are known."""
    alone = ((name.number, 1),)
    if claim.kind != "==" or claim.of.below or alone not in claim.of.top:
        return False
    rest = Unknown({m: n for m, n in claim.of.top.items() if m != alone}, {}, claim.of.dimension)
    return all(one.number in case for one in _unknowns_in([rest]))


def _how_long(within: object, changing: Mapping[int, Unknown]) -> Fraction:
    time = _formula(within)
    if time is None or set(time.top) != {()} or time.below or time.top[()] <= 0:
        raise ChemError("`within` is how long to look for the goal: an exact time above zero")
    for number, rate in changing.items():
        pairs = zip(_names[number].dimension, rate.dimension, strict=True)
        if not _is_plain_zero(rate) and tuple(a - b for a, b in pairs) != time.dimension:
            raise ChemError("`within` has another unit than the time in `rates`")
    return time.top[()]


def _check_goal(claims: Sequence[Claim]) -> None:
    if not claims:
        raise ChemError("say what is reached, as in goal=[x == 0, v < 0]")
    if any(claim.kind == "!=" for claim in claims):
        raise ChemError("a goal takes claims with <, <=, ==, >=, or >")
    if sum(claim.kind == "==" for claim in claims) > 1:
        raise ChemError(
            "only one claim of a goal can be an equality, as that says which moment is meant; "
            "bound the others from both sides"
        )


def _follow(
    motion: _Motion, shown: Shown, goal: Sequence[Claim], of: Sequence[Unknown]
) -> tuple[Path, list[tuple[Fraction, Fraction]]]:
    """Steps that lead to the goal, and what the formulas in `of` are between there."""
    table, changes = atoms_to_follow(shown, of)
    count = len(table.atoms)
    unknowns = [n for n, atom in enumerate(table.atoms) if atom.kind == "unknown"]
    gaps, formulas = write_with_gaps(count, unknowns, [*changes, *(a.of for a in table.atoms)])
    changes, made = formulas[:count], formulas[count:]
    guess = _Guess(
        motion,
        [(atom.kind, atom.of) for atom in table.atoms],
        gaps,
        changes,
        made,
        [(claim.kind, table.formula(claim.of)) for claim in [*motion.given, *motion.start]],
    )
    wanted = [(claim.kind, table.formula(claim.of)) for claim in goal]
    formulas = [table.formula(one) for one in of]
    prefixes = {
        tuple(atoms[: n + 1])
        for change in changes
        for atoms in map(_spread, change)
        for n in range(len(atoms))
    }
    guess.products = sorted(prefixes, key=lambda atoms: (len(atoms), atoms))
    guess.order = motion.digits + 4
    guess.moving = frozenset(table.name(_names[number]) for number in motion.rates)
    texts = [atom.name for atom in table.atoms]
    tubes = _begin(guess, texts)
    path = Path(
        len(guess.nothing) - 1, guess.most, guess.bits, [], gaps=gaps, changes=changes, of=made
    )
    back: list[list[int]] | None = None
    scale: list[int] = []
    crossed = next((formula for kind, formula in wanted if kind == "=="), None)
    others = [one for one in wanted if one[0] != "=="]
    time, long, longest = Fraction(0), motion.within / 16, Fraction(0)
    missed = ""
    apart, unsure, outgrown = False, "", ""
    while time < motion.within:
        if len(path.steps) == motion.steps:
            raise _out_of_steps(motion, time, missed + outgrown)
        rest = motion.within - time
        long = min(_short(long), rest)
        step = _step(guess, tubes, long)
        # Towards a moment at which something has no value, the steps get shorter without an end.
        # How short is too short is told from the motion, and not from how long one looks. A step
        # that ends with the time is as short as what was left, which says nothing of the motion.
        if step is None:
            raise _lost(time, missed)
        if step.time < rest and step.time * _MUCH_SHORTER < longest:
            raise _too_short(time, missed)
        step = replace(step, turned=back)
        scale = scale or [max(1, tube.size()) for tube in step.start]
        sooner = None
        if crossed is None:
            ready = [tube.at(1) for tube in step.tubes()]
            if all(_is_shown(kind, _value(of, ready, guess.most)) for kind, of in others):
                path.steps.append(step)
                return path, _bounds(guess, formulas, ready)
        else:
            when, sooner, near = _crossing(guess, tubes, step, crossed)
            if when:
                there = [tube.when(when, guess.most) for tube in step.tubes()]
                if all(_is_shown(kind, _value(of, there, guess.most)) for kind, of in others):
                    path.steps.append(step)
                    return replace(path, when=when), _bounds(guess, formulas, there)
                before = _about(time + step.time)
                missed = f" The equality came true before {before}, but the rest was not shown."
            elif near and apart and not unsure:
                unsure = _about(time)
            # A motion may begin where the equality holds. It has to leave before it can come there.
            apart = apart or not near
        long = step.time if sooner else step.time * 5 / 4
        step = replace(sooner, turned=back) if sooner else step
        path.steps.append(step)
        time += step.time
        longest = max(longest, step.time)
        turned = _turn(guess, [tube.at(1) for tube in step.tubes()], scale)
        if turned is None:
            raise _lost(time, missed)
        tubes, back, out = turned
        if out and not outgrown:
            # If track is lost, that says so already. Else the steps get short, or the goal is
            # missed, and neither says why.
            outgrown = (
                f" From {_about(time)} on, an error was too wide for the box of the errors, and "
                "grew faster than the motions do. More digits keep it in for longer, and so does a "
                "start in a smaller box."
            )
    if missed or crossed is None:
        told = (
            f"the goal was not met by all of the motions at one moment within the time.{missed} "
            "Look at `arrival(...)` for what can be shown, begin in a smaller box, or raise "
            "`within`"
        )
    elif unsure:
        told = (
            f"the equality in the goal may have come true after {unsure} of the time in `rates`, "
            "but the tube of the motions was too wide to show when for all of them; ask for more "
            "digits, begin in a smaller box, or raise `within`"
        )
    else:
        told = (
            "the equality in the goal did not surely come true within the time; raise `within`, "
            "begin in a smaller box, or check the goal"
        )
    raise ChemError(told + outgrown)


def _lost(time: Fraction, missed: str) -> ChemError:
    return ChemError(
        f"lost track of the motions after {_about(time)} of the time in `rates`: their tube grew "
        "too wide, or they came close to where something has no value. Begin in a smaller box, or "
        f"ask for more digits or bends.{missed}"
    )


def _too_short(time: Fraction, missed: str) -> ChemError:
    """A wide tube asks for short steps, and so does a collision. This cannot tell which it was."""
    return ChemError(
        f"lost track of the motions after {_about(time)} of the time in `rates`: the steps had to "
        f"be more than {_MUCH_SHORTER} times shorter than the longest one before. That is so near "
        "a moment at which something has no value, such as a collision, and once the tube of the "
        "motions has grown wide. More digits, more bends, or a smaller box keep the tube narrow, "
        f"but do not help at a collision.{missed}"
    )


def _out_of_steps(motion: _Motion, time: Fraction, missed: str) -> ChemError:
    """Nothing went wrong with the motion: it is only longer than the steps that were allowed.

    So this does not advise what `_lost` does. More digits would make each step cost more, and get
    no further.
    """
    needed = _rounded_up(motion.steps * motion.within / time)
    more = (
        f": ask for more with `steps={needed}`, or lower `within` if the goal comes sooner"
        if needed <= _MOST_STEPS
        else f", which is more than the {_MOST_STEPS} that `steps` can be: lower `within`"
    )
    return ChemError(
        f"ran out of steps after {_about(time)} of the time in `rates`: {motion.steps} steps were "
        "taken, and the motions were still followed. With steps as long as these, all of `within` "
        f"takes about {needed} steps{more}.{missed}"
    )


def _rounded_up(number: Fraction) -> int:
    """The next whole number that has two digits and then zeros."""
    whole, unit = number.__ceil__(), 1
    while whole > 99 * unit:
        unit *= 10
    return -(-whole // unit) * unit


def _short(time: Fraction) -> Fraction:
    """A little less time, as a number that is short to write down."""
    unit = Fraction(1, 4096)
    while unit * 4096 > time:
        unit /= 2
    while unit * 8192 < time:
        unit *= 2
    return (time / unit).__floor__() * unit


def _about(number: Fraction) -> str:
    return str(Quantity(Fraction(round(number * 1000), 1000)))


def _is_shown(kind: str, value: Tube) -> bool:
    least = value.least()
    return least > 0 or (kind == ">=" and least == 0)
