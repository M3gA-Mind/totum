"""Claims for each step and each n: `repeats`, `for_each_n`, and the induction behind them.

`repeats` shows that claims hold after any number of steps, by induction: they hold at the start,
and each step keeps them. `for_each_n` shows a claim from what is true for each `n`, with one `n`
that is large enough. `_IterationRuntime` hands the few operations that `iterations.py` needs to
it without a reverse import.
"""

import sys
from totum.errors import ChemError
from types import CodeType
from totum.numbers.units import Dimension
from totum.prover.motion import Indexed
from totum.prover.proofs import Kept
from collections.abc import Mapping
from totum.prover.polynomials import Polynomial
from totum.prover.proofs import Proof
from collections.abc import Sequence
from totum.prover.motion import Shown
from totum.prover.motion import Steps
from totum.prover.iterations import for_each_n as _for_each_n
from totum.checking.evidence import assume
from totum.checking.evidence import keep_shown
from totum.checking.evidence import use_theorem
from totum.prover.core.arithmetic import _written_out
from totum.prover.core.cases import _a_case, _spoken
from totum.prover.core.claims import Claim, _choices_hold, _not_shown
from totum.prover.core.domains import _is_defined
from totum.prover.core.given import _as_claims, _ask_for_a_start, _has_a_case, _listed, _new_number, _use_if_defined, given
from totum.prover.core.placement import Placed, Usable, _above, _help_from, _need, _pairs, _refuse_wave_placement, _wave_angles_in
from totum.prover.core.state import _Name, _PLAIN, _names, _now
from totum.prover.core.substitution import _replaced
from totum.prover.core.unknowns import Unknown, _all_names_in, _alone, _is_ordinary_name, _is_plain_zero, _mentions


# --- For each n, and an n that is large enough. ---
class _IterationRuntime:
    """The core number-proof operations used by `prover_iterations` without a reverse import."""

    @property
    def given(self) -> list[Claim]:
        return _now.given

    @property
    def plain_dimension(self) -> Dimension:
        return _PLAIN

    def new_number(self, value: object, word: str) -> _Name:
        return _new_number(value, word)

    def listed(self, values: object, word: str, what: str) -> list[object]:
        return _listed(values, word, what)

    def is_claim(self, value: object) -> bool:
        return isinstance(value, Claim)

    def as_claims(self, values: Sequence[object], word: str) -> list[Claim]:
        return _as_claims(values, word)

    def mentions(self, formula: Unknown, numbers: set[int]) -> bool:
        return _mentions(formula, numbers)

    def is_defined(self, formula: Unknown) -> bool:
        return _is_defined(formula)

    def all_names_in(self, *polynomials: Polynomial) -> list[_Name]:
        return _all_names_in(*polynomials)

    def written_out(self, polynomial: Polynomial) -> Polynomial:
        return _written_out(polynomial)

    def with_dimension(self, polynomial: Polynomial, like: Unknown) -> Unknown:
        return Unknown(polynomial, {}, like.dimension)

    def has_a_case(self, example: list[Claim]) -> bool:
        return _has_a_case(example)

    def help_from(self, using: Sequence[object], caller: CodeType) -> list[Polynomial]:
        return _help_from(using, caller)

    def prove_claim(self, claim: object, hints: Sequence[Polynomial]) -> Proof | None:
        if not isinstance(claim, Claim):
            raise ChemError("for_each_n takes a comparison of unknowns, such as x > 0")
        return claim.proof(hints)

    def not_shown(self, claim: Claim) -> ChemError:
        return _not_shown(claim)

    def assume_each_n(self, claims: Sequence[Claim], caller: CodeType) -> None:
        assume([f"for each n: '{one}'" for one in claims], caller)

    def keep_each_n(
        self,
        given: Sequence[Claim],
        claim: Claim,
        proof: Proof,
        each: Sequence[Claim],
        large: Sequence[Claim],
        changing: set[int],
        grows: int,
    ) -> None:
        keep_shown(
            Shown(
                "each_n",
                given=tuple(given),
                always=(claim,),
                proofs=(proof,),
                each=tuple(each),
                large=tuple(large),
                varies=frozenset(changing),
                grows=grows,
            )
        )


_ITERATION_RUNTIME = _IterationRuntime()


def for_each_n(
    count: object,
    claim: object,
    each: Sequence[object],
    large: Sequence[object],
    varying: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show a claim from what is true for each n, with one n that is large enough.

    A number that is at most `c / 2^n` for each n is at most 0. Here `count` is the number `2^n`,
    `each` is what is true for each n, and `large` says how large `count` has to be:

        if G > 0:
            for_each_n(count, G <= 0, each=[G * count <= c], large=[G * count - 2 * c >= 0])
        else:
            show(G <= 0)

    `each` is true for each n, in numbers that may be other numbers for each n. `count` is one of
    them, and `varying=[...]` names the others, such as the n-th term of a row. All else stands
    for one number, which is the same for each n, as `claim` and what is given do.

    `large` is a claim of the first degree in `count`, `count * a + b >= 0`, with `a` and `b` made
    of numbers that do not change with n, such as `G * count - 2 * c >= 0`. It has to be given that
    `a` is above 0, as in `G > 0` above. Then `count >= -b / a` is enough. There is such an n, as
    2^n passes every number (Archimedes). Where `a` may be 0 or below, there may be none, and
    so that is asked for. Taking cases at an `if` gives the other side.

    The claim is shown from all of `given`, `each`, and `large`, as `show` does: for the n that is
    large enough. It cannot be about what changes with n. A theorem that used this cannot be used
    by another, as there is no claim about one number to give it. It has to be shown again, in
    one that says what it takes for each n. A case that meets `given` and `each` is looked for, so
    that a row is possible, and `example=[...]` names one. **That is no proof that there is a
    row for each n.** If there is none, the claim is true and says nothing, as with `given`.
    """
    return _for_each_n(
        count,
        claim,
        each,
        large,
        varying,
        using,
        example,
        runtime=_ITERATION_RUNTIME,
        caller=sys._getframe(1).f_code,
    )


# --- Steps. ---
def repeats(
    steps: Sequence[object],
    start: Sequence[object],
    keeps: Sequence[object],
    new: Sequence[object] = (),
    each: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that claims hold after any number of steps, such as for a sum of any length.

    `steps` says what each step makes of the unknowns, all at once, and `start` what they are
    before the first one:

        repeats(
            [(total, total + size * part), (bound, bound + size)],
            start=[(total, 0), (bound, 0)],
            keeps=[total <= bound],
            new=[size, part],
            each=[size >= 0, part <= 1],
        )

    `new` names unknowns that are other numbers at each step, such as the next term. `each` holds
    what is true of them at every step. It is assumed, and not shown. It may speak of
    what changes as well, such as of how far a step goes. Then that is assumed of every step too,
    so take care that it is not what you set out to show. An unknown in neither `steps` nor `new`
    is the same number all along.

    This shows that each claim in `keeps` holds at the start. Then it takes all of them as given,
    for numbers that nobody has chosen, and shows each for what one step makes of those numbers.

    **Why that is enough.** The claims hold before the first step, so also after it, so also after
    the second, and so on up to any step. This is proof by induction.

    What is given about an unknown that changes, or is new, is not used, as it may be true of one
    of its numbers only. Nor is what an unknown that changes is `above`. `using` holds what helps,
    as in `show`, and is asked for after `keeps` and `each` are given. At least one step has to be
    possible, and `example` names one as it does for `given`.

    **An earlier induction.** `using` may also hold a theorem that `repeats` showed about some of
    the same unknowns. Each of those has to start here where it started there, and be made by the
    same step; what was fixed there has to be fixed here. Then what it keeps is given at the
    start, before each step, and after it. That is what lets one invariant rest on another, as in
    `keeps=[travelled * (1 - r) <= top * (1 + r)]` once `h >= 0` was shown by itself. What it was
    given has to be shown here, and so, at a step, does all of its `each`, from what is known
    before the step and nothing that it keeps. For now it has to be plain: its steps and claims are
    polynomials, without roots and without dividing by unknowns.

    **Why that is enough.** The steps here pass through the states that its steps pass through.
    What it keeps holds in each of them, as long as its `each` held at every step before, and that
    is shown here at each step from what holds then.
    """
    return _repeats(sys._getframe(1).f_code, steps, start, keeps, new, each, using, example)


def _repeats(
    caller: CodeType,
    steps: Sequence[object],
    start: Sequence[object],
    keeps: Sequence[object],
    new: Sequence[object] = (),
    each: Sequence[object] = (),
    using: Sequence[object] = (),
    example: Sequence[object] = (),
    *,
    indexed: Indexed | None = None,
) -> bool:
    """`repeats`, for the theorem whose code is `caller`, so that words built on it can use it."""
    after = _pairs(steps, "steps")
    first = _pairs(start, "start")
    fresh = _fresh(new, after)
    for number, value in after.items():
        text = _names[number].text
        if number not in first:
            raise ChemError(f"say where {text} starts, as in start=[({text}, 0)]")
        for result in (first[number], value):
            if not _is_plain_zero(result) and result.dimension != _names[number].dimension:
                raise ChemError(f"{text} would change its unit, from one step to the next")
    for number, value in first.items():
        if number not in after:
            raise ChemError(f"{_names[number].text} has a start and no step")
        if _mentions(value, after):
            raise ChemError(
                f"{_names[number].text} cannot start at {value}, as that changes with the steps"
            )
    kept, true = _as_claims(keeps, "keeps"), _as_claims(each, "each")
    if not kept:
        raise ChemError("say what each step keeps, as in keeps=[x >= 0]")
    wave_angles = _wave_angles_in(*kept, *true, *_now.given, *after.values(), *first.values())
    _refuse_wave_placement(after, wave_angles, "steps")
    _refuse_wave_placement(first, wave_angles, "start")
    if any(name.number in wave_angles for name in fresh):
        raise ChemError("a wave's angle cannot be another number at each step")
    for formula in (*first.values(), *(claim.of for claim in kept)):
        for name in fresh:
            if _mentions(formula, {name.number}):
                raise ChemError(
                    f"{name.text} is another number at each step, so it cannot be in `start` or "
                    "`keeps`"
                )
    earlier, using = _inductions(using, first, after, fresh, caller)
    assumed = [f"'{claim}'" for claim in true]
    assumed += [f"'{name.text} > {name.above}'" for name in fresh if name.above is not None]
    assume([f"at every step: {claim}" for claim in assumed], caller)
    # What is given of what changes, and what it is above, is so of its first number at least.
    bounds = [_above(_names[n]) for n in after if _names[n].above is not None]
    at_first = [
        Claim(_replaced(claim.of, first), claim.kind)
        for claim in [*_now.given, *bounds]
        if _mentions(claim.of, after)
    ]
    _ask_for_a_start(at_first, [], after, "all claims of `start`", False, checked_later=False)
    before, was_moving = _now.given[:], _now.moving
    changing = {*after, *(name.number for name in fresh)}
    _choices_hold("repeats", changing)
    fixed = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.moving = was_moving | after.keys()
    try:
        _now.given[:] = fixed
        for number, value in first.items():
            if not _is_defined(value):
                raise ChemError(
                    f"{_names[number].text} may have no value at the start, as {value} divides by "
                    "what could be zero, or takes a root of what could be below it"
                )
        _keep_earlier(earlier, first, after, "start")
        proofs: list[Proof] = []
        initial = tuple(Claim(_replaced(claim.of, first), claim.kind) for claim in kept)
        for claim, at_start in zip(kept, initial, strict=True):
            proof = at_start.proof()
            if not proof:
                raise ChemError(f"'{claim}' is not so at the start, or that cannot be shown")
            proofs.append(proof)
        for _ in range(len(kept) + len(true)):
            _use_if_defined([*kept, *true])
        for claim in [*kept, *true]:
            if not _is_defined(claim.of):
                raise ChemError(f"'{claim}' may divide by zero, so say in `keeps` why it does not")
        for number, value in after.items():
            if not _is_defined(value):
                raise ChemError(
                    f"{_names[number].text} may have no value after a step, as {value} divides by "
                    "what could be zero, or takes a root of what could be below it. Say in `keeps` "
                    "why not"
                )
        if not _has_a_case(_as_claims(example, "example")):
            raise ChemError(
                "no step was found that meets all claims of `keeps` and `each`. If there is one, "
                "name it with example=[x == 2, ...]"
            )
        _now.given[:] = [claim for claim in _now.given if not isinstance(claim.shown_by, Kept)]
        _keep_earlier(earlier, first, after, "step")
        squares = _help_from(using, caller)
        for claim in kept:
            later = Claim(_replaced(claim.of, after), claim.kind)
            proof = later.proof(squares)
            if not proof:
                case = _a_case([*_now.given, later.opposite()])
                raise ChemError(
                    f"'{claim}' is not kept by every step"
                    + (f": it fails after {_spoken(case)}" if case else ", or that cannot be shown")
                )
            proofs.append(proof)
            _now.given.append(later.once_shown(proof))
    finally:
        _now.given[:], _now.moving = before, was_moving
    in_steps = Steps(first, after, tuple(name.number for name in fresh), indexed)
    keep_shown(
        Shown(
            "repeats",
            given=tuple(fixed),
            always=tuple(kept),
            throughout=tuple(true),
            proofs=tuple(proofs),
            steps=in_steps,
            initial=initial,
        )
    )
    return True


def _inductions(
    using: Sequence[object],
    first: Mapping[int, Unknown],
    after: Mapping[int, Unknown],
    fresh: Sequence[_Name],
    caller: CodeType,
) -> tuple[list[Shown], list[object]]:
    """The earlier inductions in `using` that fit these steps, and the rest of what helps."""
    earlier: list[Shown] = []
    rest: list[object] = []
    for one in _listed(using, "using", "claims, formulas, and theorems"):
        theorem = one.of if isinstance(one, Placed) else one
        about = [s for s in getattr(theorem, "shown", ()) if isinstance(s, Shown)]
        if not isinstance(theorem, Usable) or not about or about[0].rule != "repeats":
            rest.append(one)
            continue
        if isinstance(one, Placed):
            raise ChemError(
                f"theorem '{theorem.name}' holds after any number of steps, so use it as it is, "
                "without `where`: it is about the same unknowns"
            )
        use_theorem(theorem.name, theorem.evidence, caller, assumed=False)
        why = ""
        for shown in about:
            why = _misfit(shown, first, after, {name.number for name in fresh})
            if not why:
                earlier.append(shown)
                break
        if why:
            raise ChemError(f"theorem '{theorem.name}' does not fit these steps: {why}")
    return earlier, rest


def _misfit(
    shown: Shown, first: Mapping[int, Unknown], after: Mapping[int, Unknown], fresh: set[int]
) -> str:
    """Why an earlier induction cannot be kept by these steps, or nothing if it can."""
    steps = shown.steps
    if shown.rule != "repeats" or steps is None:
        return "it is not about steps"
    formulas = [*steps.first.values(), *steps.after.values()]
    formulas += [claim.of for claim in (*shown.given, *shown.always, *shown.throughout)]
    for formula in formulas:
        if formula.below or any(
            name.square is not None
            or name.least is not None
            or name.exp is not None
            or name.log is not None
            for name in _all_names_in(formula.top)
        ):
            return f"'{formula}' has a root or divides by an unknown, which is not yet allowed"
    for number, value in steps.after.items():
        text = _names[number].text
        if number not in after:
            return f"{text} changes there, and not here"
        here = (first[number], after[number])
        if any(
            one.below or one.top != two.top
            for one, two in zip(here, (steps.first[number], value), strict=True)
        ):
            return f"{text} does not start or change here as it does there"
    moving = {*steps.after, *steps.fresh}
    for name in _all_names_in(*(formula.top for formula in formulas)):
        if name.number not in moving and (name.number in after or name.number in fresh):
            return f"{name.text} is fixed there, and changes here"
    return ""


def _keep_earlier(
    earlier: Sequence[Shown], first: Mapping[int, Unknown], after: Mapping[int, Unknown], at: str
) -> None:
    """Give what earlier inductions keep, once all that they need is shown from what is known.

    All of that is shown first, so that none of it rests on what they keep.
    """
    needs = []
    for shown in earlier:
        wanted = [*shown.given, *(shown.throughout if at == "step" else ())]
        needs.append(tuple(_need(claim, "the induction that is used needs it") for claim in wanted))
    for shown, need in zip(earlier, needs, strict=True):
        for which, claim in enumerate(shown.always):
            states = [("start", first)] if at == "start" else [("now", {}), ("next", after)]
            for word, values in states:
                one = Claim(_replaced(claim.of, values), claim.kind)
                _now.given.append(one.once_shown(Kept(shown, which, word, need)))


def _fresh(new: Sequence[object], after: Mapping[int, Unknown]) -> list[_Name]:
    found = []
    for one in _listed(new, "new", "unknowns"):
        name = _alone(one) if isinstance(one, Unknown) else None
        if name is None:
            raise ChemError(f"`new` takes unknowns, not {one!r}")
        if not _is_ordinary_name(name):
            raise ChemError(f"`new` takes ordinary unknowns, and {name.text} is not one")
        if name.number in after:
            raise ChemError(f"{name.text} changes in steps, so it cannot be new")
        found.append(name)
    return found
