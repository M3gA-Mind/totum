"""Reductions: short formulas that stand in for a long simulation of what really happens.

E = m c^2 is worth having because nobody needs to follow the light inside a body to use it. But
a formula that was never held against what it replaces is only a claim. So a reduction names the
raw physics it replaces, and cases to try. Both are worked out, once, when the program is checked.
After that the formula answers alone, however often it is used.
"""

import sys
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field, replace
from fractions import Fraction
from functools import partial
from inspect import CO_VARARGS
from time import perf_counter
from types import CodeType, FunctionType, MethodType

from totum import certificates
from totum.checking.evidence import gather, left_out, note, shown_here
from totum.checking.library_inputs import boolean_number, check_case
from totum.errors import ChemError
from totum.language.laws import in_range
from totum.language.theorems import Theorem, theorem
from totum.motions.joins import joined
from totum.numbers.printing import printed
from totum.numbers.units import Quantity, as_quantity
from totum.prover import (
    _PLAIN,
    NUMBER_PREMISES,
    Claim,
    Guard,
    Placed,
    Unknown,
    _all_names_in,
    _alone,
    _formula,
    _is_defined,
    _is_plain,
    _number_alone,
    _parts_of,
    _put_into,
    _rates,
    _replaced,
    given,
    set_aside,
    show,
)
from totum.prover.core.placement import _builds_on_none
from totum.prover.motion import Shown
from totum.prover.witness.book import Book
from totum.prover.witness.table import NotWritten

_LOOSEST = Fraction(1, 10)
"""The largest `within` there can be. A formula further off than this replaces nothing."""

Formula = Callable[..., Quantity | Fraction | int | Unknown]
Model = Callable[
    ..., tuple[object, Sequence[tuple[Unknown, object]], tuple[Unknown, object], object]
]
MotionProof = Theorem | Placed
ProofSource = MotionProof | Callable[..., MotionProof]


def _formula_codes(formula: Formula) -> dict[CodeType, object | None]:
    """Code and receiver identity for a formula and its common Python wrappers."""
    codes: dict[CodeType, object | None] = {}
    seen: set[tuple[int, ...]] = set()
    pending: list[object] = [formula]
    while pending:
        current = pending.pop()
        identity = (
            (id(current.__func__), id(current.__self__))
            if isinstance(current, MethodType)
            else (id(current),)
        )
        if identity in seen:
            continue
        seen.add(identity)
        if isinstance(current, FunctionType):
            codes[current.__code__] = None
            # Function attributes live in its own dictionary, so this does not run a descriptor.
            wrapped = current.__dict__.get("__wrapped__")
            if wrapped is not None:
                pending.append(wrapped)
        elif isinstance(current, MethodType):
            codes[current.__func__.__code__] = current.__self__
            wrapped = current.__func__.__dict__.get("__wrapped__")
            if wrapped is not None:
                if isinstance(wrapped, FunctionType):
                    bound = MethodType(wrapped, current.__self__)
                else:
                    bound = wrapped
                pending.append(bound)
        elif isinstance(current, partial):
            # functools.partial exposes .func as a real stored attribute, unlike arbitrary
            # callables that may define a .func descriptor with side effects. Its target has no
            # Python frame for the partial itself, so uses of that same target are conservative.
            pending.append(current.func)
        elif callable(current) and not isinstance(current, type):
            call = type(current).__call__
            if isinstance(call, FunctionType):
                codes[call.__code__] = current
    return codes


def _watch_formula(formula: Formula) -> Callable[[], bool]:
    """Monitor only starts of this formula's Python callables and return a live call flag."""
    receivers = _formula_codes(formula)
    monitoring = sys.monitoring
    tool_id = next((number for number in range(6) if monitoring.get_tool(number) is None), None)
    if tool_id is None:
        raise ChemError("no monitoring tool is free to check a reduction's raw physics")
    monitoring.use_tool_id(tool_id, "totum.reduction")
    called = False
    enabled: list[CodeType] = []

    def started(code: CodeType, _offset: int) -> None:
        nonlocal called
        receiver = receivers[code]
        if receiver is None:
            called = True
            return
        frame_locals = sys._getframe(1).f_locals
        if code.co_argcount:
            argument = frame_locals.get(code.co_varnames[0])
        elif code.co_flags & CO_VARARGS:
            arguments = frame_locals.get(code.co_varnames[code.co_kwonlyargcount], ())
            argument = arguments[0] if arguments else None
        else:
            return
        if argument is receiver:
            called = True

    event = monitoring.events.PY_START
    active = True
    try:
        monitoring.register_callback(tool_id, event, started)
        for code in receivers:
            monitoring.set_local_events(tool_id, code, event)
            enabled.append(code)
    except Exception:
        for code in enabled:
            monitoring.set_local_events(tool_id, code, monitoring.events.NO_EVENTS)
        monitoring.register_callback(tool_id, event, None)
        monitoring.free_tool_id(tool_id)
        raise

    def stop() -> bool:
        """Remove this tool's callbacks and local events, then say whether it fired."""
        nonlocal active
        if not active:
            return called
        active = False
        for code in enabled:
            monitoring.set_local_events(tool_id, code, monitoring.events.NO_EVENTS)
        monitoring.register_callback(tool_id, event, None)
        monitoring.free_tool_id(tool_id)
        return called

    return stop


@dataclass(frozen=True)
class Trial:
    """One case that was worked out both ways."""

    case: tuple[object, ...]
    gap: Quantity
    """How far the formula is from the raw physics, as a share of the latter."""
    raw_seconds: float
    """How long the raw physics took. Only for printing, as it differs from run to run."""
    seconds: float
    """How long the formula took."""


@dataclass(frozen=True)
class Reduction:
    """A formula that was seen to give what the raw physics gives. Call it to use the formula.

    `raw` works out the same thing the long way, and takes the same case.
    """

    name: str
    statement: str
    formula: Formula
    raw: Formula
    within: Fraction
    when: Callable[..., object] | None = None
    trials: list[Trial] = field(default_factory=list, compare=False)
    _bound: _Bound | None = field(default=None, repr=False, compare=False)

    @property
    def proof(self) -> Theorem | None:
        """The independently checked error bound, if the reduction gives one."""
        return None if self._bound is None else self._bound.proof

    @property
    def made_in(self) -> str | None:
        """The file that states this reduction."""
        code = getattr(self.formula, "__code__", None)
        return code.co_filename if code else None

    def applies(self, *case: object) -> bool:
        """Whether a concrete case is inside the range of this reduction."""
        if boolean_number(self.formula, case) is not None:
            return False
        if self._bound is not None:
            arguments = self._bound.bind(case)
            return all(bool(_put_into(claim, arguments)) for claim in self._bound.domain)
        return in_range(self.name, self.when, case)

    def __call__(self, *case: object) -> Quantity | Fraction | int:
        """Work out a case with the formula. It is an error outside the range."""
        check_case(self.formula, case)
        with Guard() as range_check:  # Outside the range it is refused, and picks no formula.
            inside = range_check.passed(self.applies(*case))
        if not inside:
            reason = " ".join(((self.when and self.when.__doc__) or "").split())
            raise ChemError(
                f"reduction '{self.name}' does not cover this case; it holds when: {reason}"
            )
        note(reduction=self._bound is None, proved_reduction=self._bound is not None)
        return self._short(case)

    def _short(self, case: tuple[object, ...]) -> Quantity | Fraction | int:
        if self._bound is None:
            value = self.formula(*case)
            if isinstance(value, Unknown):
                raise ChemError(f"'{self.name}' needs a number from its formula, not {value!r}")
            return value
        value = _replaced(self._bound.formula, self._bound.bind(case))
        number = _number_alone(value)
        if number is None:
            raise ChemError(f"the formula of '{self.name}' has no exact value here")
        return Quantity(number, value.dimension)

    def gap(self, *case: object) -> Quantity:
        """How far the formula is from the raw physics, as a share of the latter.

        This works outside the range too, to show why the range is there.
        """
        check_case(self.formula, case)
        return self._try(case).gap

    @property
    def speedup(self) -> float:
        """How many times faster the formula was than the raw physics, over every case tried."""
        raw = sum(trial.raw_seconds for trial in self.trials)
        return raw / max(sum(trial.seconds for trial in self.trials), 1e-9)

    def _try(self, case: tuple[object, ...]) -> Trial:
        start = perf_counter()
        stop_watching = _watch_formula(self.formula)
        try:
            raw_value = self.raw(*case)
        except Exception as error:
            if stop_watching():
                message = f"the raw physics of '{self.name}' calls its own formula"
                raise ChemError(message) from error
            raise
        finally:
            called_formula = stop_watching()
        if called_formula:
            raise ChemError(f"the raw physics of '{self.name}' calls its own formula")
        raw = self._number(raw_value, "its raw physics")
        middle = perf_counter()
        short = self._number(self._short(case), "its formula")
        end = perf_counter()
        if abs(raw.value) <= raw.error:
            raise ChemError(
                f"the raw physics of '{self.name}' gave {raw}, which could be zero, "
                "so nothing says how far off the formula is"
            )
        return Trial(case, abs(short - raw) / abs(raw), middle - start, end - middle)

    def _number(self, value: object, source: str) -> Quantity:
        number = as_quantity(value)
        if number is None:
            raise ChemError(f"'{self.name}' needs a number from {source}, not {value!r}")
        return number


def reduction(
    *,
    of: Formula,
    tried: Iterable[tuple[object, ...]],
    within: int | Fraction,
    when: Callable[..., object] | None = None,
    over: Sequence[Unknown] = (),
    model: Model | None = None,
    proof: ProofSource | None = None,
    example: Sequence[Claim] = (),
) -> Callable[[Formula], Reduction]:
    """State a formula that replaces a simulation, and check it against that simulation.

    `of` is the raw physics. It takes the same case as the formula. Each case in `tried` is worked
    out both ways on the spot, and the two may differ by at most `within`, as a share of the raw
    answer. The raw physics may not call the formula, directly or through another function. If the
    range of the formula can be computed, give it as `when`, as for a law.

        @reduction(of=add_up_the_pieces, tried=[(3,), (10,)], within=0)
        def sum_up_to(n):
            "The whole numbers up to n add up to n (n + 1) / 2."
            return n * (n + 1) / 2

    To prove a bound against an exact motion, also give `over` (the input unknowns), `model`
    (the rates, initial values, clock and reading time, and exact observable), and `proof`
    (a theorem of invariants). The checker proves the relative bound from those invariants at
    the reading time. If needed, `example` names a state that meets the invariants at that time.
    The numerical trials still compare with `of` separately.
    """
    cases = [case if isinstance(case, tuple) else (case,) for case in tried]

    def state(formula: Formula) -> Reduction:
        """Check the docstrings and `within`, then try every case, and return the `Reduction`.

        Raises `ChemError` if one is missing or invalid, or if a case is outside the range or
        differs from the raw physics by more than `within`.
        """
        name = formula.__name__
        statement = (formula.__doc__ or "").strip()
        if not statement:
            raise ChemError(f"reduction '{name}' needs a docstring saying what it claims")
        if not (of.__doc__ or "").strip():
            raise ChemError(f"the raw physics of '{name}' needs a docstring saying what it does")
        if when is not None and not (when.__doc__ or "").strip():
            raise ChemError(f"the range of reduction '{name}' needs a docstring naming it")
        if (
            isinstance(within, bool)
            or not isinstance(within, int | Fraction)
            or not 0 <= within <= _LOOSEST
        ):
            raise ChemError(f"`within` of '{name}' must be an exact number from 0 to 1/10")
        if not cases:
            raise ChemError(f"reduction '{name}' was never tried against its raw physics")
        bound = None
        if proof is not None or model is not None or over or example:
            if proof is None or model is None or not over:
                raise ChemError(f"reduction '{name}' needs over=, model= and a checked proof=")
            try:
                bound = _prove_bound(
                    formula, when, over, model, proof, Fraction(within), cases[0], example
                )
            except (ChemError, NotWritten) as error:
                raise ChemError(f"reduction '{name}' error bound: {error}") from error
        result = Reduction(name, statement, formula, of, Fraction(within), when, _bound=bound)
        # What the trials rest on says nothing about any claim that happens to be open.
        with gather(f"reduction '{name}'"):
            for case in cases:
                _check(result, case)
        return result

    return state


@dataclass(frozen=True)
class _Bound:
    parameters: tuple[tuple[int, Unknown], ...]
    domain: tuple[Claim, ...]
    formula: Unknown
    proof: Theorem

    def bind(self, case: tuple[object, ...]) -> dict[int, Unknown]:
        return _arguments(self.parameters, case)


def _arguments(
    parameters: tuple[tuple[int, Unknown], ...], case: tuple[object, ...]
) -> dict[int, Unknown]:
    if len(case) != len(parameters):
        raise ChemError(f"the proved reduction takes {len(parameters)} arguments")
    values = {}
    for (number, parameter), argument in zip(parameters, case, strict=True):
        quantity = as_quantity(argument)
        if quantity is None or quantity.error or quantity.measured:
            raise ChemError(f"the proved reduction needs an exact number for {parameter}")
        value = _formula(quantity)
        assert value is not None
        if value.dimension != parameter.dimension:
            raise ChemError(f"the argument for {parameter} has the wrong unit")
        values[number] = value
    return values


def _number_of(variable: Unknown) -> int:
    name = _alone(variable) if isinstance(variable, Unknown) else None
    if (
        name is None
        or not _is_plain(variable)
        or name.above is not None
        or name.below is not None
        or name.between is not None
    ):
        raise ChemError("use plain unknowns without implicit bounds for inputs and model states")
    return name.number


def _expression(value: object, allowed: set[int], divisors: set[int]) -> Unknown:
    formula = _formula(value)
    if formula is None:
        raise ChemError("use an exact formula in the reduction model")
    if any(name.number not in allowed for name in _all_names_in(*_parts_of(formula))):
        raise ChemError("the formula uses unknowns outside the declared inputs and states")
    if any(
        name.number not in divisors for name in _all_names_in(*(key.base for key in formula.below))
    ):
        raise ChemError("a reduction model may divide only by fixed expressions in its inputs")
    return formula


def _prove_bound(
    formula: Formula,
    when: Callable[..., object] | None,
    over: Sequence[Unknown],
    model: Model,
    proof: ProofSource,
    within: Fraction,
    first_case: tuple[object, ...],
    reading_example: Sequence[Claim],
) -> _Bound:
    parameters = tuple((_number_of(value), value) for value in over)
    inputs = {number for number, _ in parameters}
    if len(inputs) != len(over):
        raise ChemError("use distinct inputs in over=")
    values = _arguments(parameters, first_case)
    example = tuple(parameter == values[number] for number, parameter in parameters)
    with (
        left_out(),
        set_aside() as choices,
        gather("reduction model", _prove_bound.__code__) as evidence,
    ):
        answer = () if when is None else when(*over)
        domain = (answer,) if isinstance(answer, Claim) else answer
        if not isinstance(domain, tuple) or not all(isinstance(one, Claim) for one in domain):
            raise ChemError("when= must give an exact comparison or a tuple of comparisons")
        for condition in domain:
            if not _is_plain(condition.of):
                raise ChemError("the proved range must use polynomial comparisons")
            _expression(condition.of, inputs, set())
        with given(*domain, example=example):
            premise = proof if isinstance(proof, Theorem | Placed) else proof(*over)
            if not isinstance(premise, Theorem | Placed):
                raise ChemError("proof= must give a theorem of the exact motion")
            # Work out the declarations once. Concrete calls read these same formulas.
            short = _expression(formula(*over), inputs, inputs)
            stop_watching = _watch_formula(formula)
            try:
                rates, initial, (clock, stop), reference = model(*over)
            finally:
                if stop_watching():
                    raise ChemError("the exact model calls its own reduction formula")
            changing = _rates(rates)
            starts = {
                _number_of(state): _expression(value, inputs, inputs) for state, value in initial
            }
            states = set(changing)
            if len(starts) != len(initial) or starts.keys() != states or inputs & states:
                raise ChemError("initialize every model state once, apart from the fixed inputs")
            time = _number_of(clock)
            if (
                clock.dimension != _PLAIN
                or time not in states
                or _number_alone(changing[time]) != 1
                or _number_alone(starts[time]) != 0
            ):
                raise ChemError("the model clock must start at 0 and run at rate 1")
            end = _expression(stop, inputs, inputs)
            raw = _expression(reference, inputs | states, inputs)
            for rate in changing.values():
                _expression(rate, inputs | states, inputs)
        if (
            choices
            or evidence.measured
            or evidence.agreement
            or evidence.steps
            or evidence.reduction
        ):
            raise ChemError("declare the exact formula, model and range without taking cases")
        start = tuple(state == value for state, value in initial)
        time_domain = (clock >= 0 * clock, clock <= end)
        start_example = (
            *example,
            *(state == _replaced(starts[_number_of(state)], values) for state, _ in initial),
        )

    placed = premise if isinstance(premise, Placed) else Placed(premise)
    source = placed.of
    if not isinstance(source, Theorem) or source.evidence.sorry:
        raise ChemError("the proof must be a theorem with no open steps")
    _builds_on_none(source.name, source.shown, "reduction")
    motion = tuple(
        statement
        for statement in source.shown
        if isinstance(statement, Shown) and statement.rates is not None
    )
    # What a `lasts` says only at the moments of its `when` is no invariant.
    invariants = tuple(
        claim
        for statement in motion
        if not statement.goal
        for claim in (
            statement.always[: len(statement.start)] if statement.so_when else statement.always
        )
    )
    if not invariants:
        raise ChemError("proof= must show invariants from the start of the motion")
    motion_premise = Placed(replace(source, shown=motion), placed.by)
    numbers = tuple(
        statement
        for statement in source.shown
        if isinstance(statement, Shown) and statement.rule in NUMBER_PREMISES
    )
    endpoint_lemmas = [Placed(replace(source, shown=numbers), placed.by)] if numbers else []

    with left_out(), set_aside():

        @theorem
        def error_bound() -> bool:
            """Carry the model invariants to the reading time and bound the relative error."""
            with given(*domain, example=example):
                if not all(
                    _is_defined(item)
                    for item in (short, raw, end, *changing.values(), *starts.values())
                ):
                    raise ChemError("the range must give all formulas and rates a value")
                show(end >= 0 * end)
                placed_invariants = tuple(_put_into(claim, placed.by) for claim in invariants)
                joined(
                    [motion_premise],
                    rates,
                    always=placed_invariants,
                    start=start,
                    throughout=time_domain,
                    example=start_example,
                )
                motion_bound = shown_here()[-1]
                if not isinstance(motion_bound, Shown) or not motion_bound.at_once:
                    raise ChemError("the motion proof must establish its invariants from the start")
                at_reading = (*example, *reading_example) if reading_example else ()
                with given(*placed_invariants, clock == end, example=at_reading):
                    return (
                        show(raw > 0 * raw, using=endpoint_lemmas)
                        and show(short - raw <= within * raw, using=endpoint_lemmas)
                        and show(raw - short <= within * raw, using=endpoint_lemmas)
                    )

        error_bound = replace(error_bound, name=f"{formula.__name__}_error_bound")
        book = Book()
        book.add(error_bound)
        checked = certificates.check(book.data())
        if checked.problems or not checked.theorems or checked.resting:
            raise ChemError(
                f"the error proof could not be checked independently: {checked.problems}"
            )
    return _Bound(parameters, domain, short, error_bound)


def _shown(value: object) -> str:
    """A case as a program would write it, without what Python prints inside a tuple."""
    if isinstance(value, tuple):
        return f"({', '.join(map(_shown, value))})"
    return str(value)


def _check(result: Reduction, case: tuple[object, ...]) -> None:
    shown = _shown(case)
    if not result.applies(*case):
        raise ChemError(f"reduction '{result.name}' was tried on {shown}, outside its own range")
    trial = result._try(case)
    if trial.gap.most > result.within:
        raise ChemError(
            f"reduction '{result.name}' is off by {trial.gap} of the raw physics for {shown}, "
            f"and `within` allows {printed(result.within, 2)}"
        )
    result.trials.append(trial)
