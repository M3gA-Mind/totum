"""Reductions: short formulas that stand in for a long simulation of what really happens.

E = m c^2 is worth having because nobody needs to follow the light inside a body to use it. But
a formula that was never held against what it replaces is only a claim. So a reduction names the
raw physics it replaces, and cases to try. Both are worked out, once, when the program is checked.
After that the formula answers alone, however often it is used.
"""

import sys
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from fractions import Fraction
from time import perf_counter
from types import CodeType

from totum.errors import ChemError
from totum.evidence import gather, note
from totum.language import in_range
from totum.prover import Guard
from totum.units import Quantity, as_quantity, printed

_LOOSEST = Fraction(1, 10)
"""The largest `within` there can be. A formula further off than this replaces nothing."""

Formula = Callable[..., Quantity | Fraction | int]


def _formula_codes(formula: Formula) -> frozenset[CodeType]:
    """The Python callables that make up a formula, including wrapped functions."""
    codes: set[CodeType] = set()
    seen: set[int] = set()
    current: object = formula
    while id(current) not in seen:
        seen.add(id(current))
        code = getattr(current, "__code__", None)
        if isinstance(code, CodeType):
            codes.add(code)
        current = getattr(current, "__wrapped__", None)
        if current is None:
            break
    return frozenset(codes)


def _watch_formula(formula: Formula) -> Callable[[], bool]:
    """Monitor only starts of this formula's Python callables and return a live call flag."""
    monitoring = sys.monitoring
    tool_id = next((number for number in range(6) if monitoring.get_tool(number) is None), None)
    if tool_id is None:
        raise ChemError("no monitoring tool is free to check a reduction's raw physics")
    monitoring.use_tool_id(tool_id, "totum.reduction")
    called = False
    enabled: list[CodeType] = []

    def started(code: CodeType, _offset: int) -> None:
        nonlocal called
        called = True

    event = monitoring.events.PY_START
    active = True
    try:
        monitoring.register_callback(tool_id, event, started)
        for code in _formula_codes(formula):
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
    when: Callable[..., bool] | None = None
    trials: list[Trial] = field(default_factory=list, compare=False)

    @property
    def made_in(self) -> str | None:
        """The file that states this reduction."""
        code = getattr(self.formula, "__code__", None)
        return code.co_filename if code else None

    def applies(self, *case: object) -> bool:
        """Whether a concrete case is inside the range of this reduction."""
        return in_range(self.name, self.when, case)

    def __call__(self, *case: object) -> Quantity | Fraction | int:
        """Work out a case with the formula. It is an error outside the range."""
        with Guard() as range_check:  # Outside the range it is refused, and picks no formula.
            inside = range_check.passed(self.applies(*case))
        if not inside:
            reason = " ".join(((self.when and self.when.__doc__) or "").split())
            raise ChemError(
                f"reduction '{self.name}' does not cover this case; it holds when: {reason}"
            )
        note(reduction=True)
        return self.formula(*case)

    def gap(self, *case: object) -> Quantity:
        """How far the formula is from the raw physics, as a share of the latter.

        This works outside the range too, to show why the range is there.
        """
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
        short = self._number(self.formula(*case), "its formula")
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
    when: Callable[..., bool] | None = None,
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

    This shows that the two agree in those cases, and not that they always do.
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
        result = Reduction(name, statement, formula, of, Fraction(within), when)
        # What the trials rest on says nothing about any claim that happens to be open.
        with gather(f"reduction '{name}'"):
            for case in cases:
                _check(result, case)
        return result

    return state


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
