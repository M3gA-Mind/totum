"""Declare exact laws as formulas and prove their implications from named premises.

`declare` freezes the formulas of a law, with the laws and theorems it depends on, and checks
the derivation in isolation, so a law cannot rest on anything that it did not name.
"""

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from inspect import signature
from typing import TYPE_CHECKING

from totum.checking.evidence import gather
from totum.errors import ChemError
from totum.laws.values import agrees_on, condition
from totum.numbers.units import Quantity, as_quantity
from totum.prover import (
    NUMBER_PREMISES,
    Claim,
    Placed,
    Proof,
    Shown,
    Unknown,
    Use,
    _all_names_in,
    _all_that_fit,
    _alone,
    _as_claims,
    _fitted,
    _forgotten,
    _formula,
    _is_defined,
    _is_plain,
    _is_plain_zero,
    _is_unknown,
    _need,
    _now,
    _number_premises,
    _parts_of,
    _put_into,
    _replaced,
    given,
    set_aside,
)
from totum.prover.core.placement import _builds_on_none

if TYPE_CHECKING:
    from totum.language.laws import Law
    from totum.language.theorems import Theorem


@dataclass(frozen=True)
class LawApplication:
    """A dependency with formulas substituted for its arguments."""

    law: Law
    arguments: tuple[Unknown, ...]
    range: tuple[Claim, ...]
    claim: Claim


@dataclass(frozen=True)
class TheoremApplication:
    """A checked scalar claim and its instantiation in the law's range."""

    theorem: Theorem
    claim: Claim
    use: Use


@dataclass(frozen=True)
class LawDeclaration:
    """A frozen law and, for a derived law, both kinds of implication proof."""

    parameters: tuple[Unknown, ...]
    range: tuple[Claim, ...]
    claim: Claim
    applications: tuple[LawApplication, ...]
    theorems: tuple[TheoremApplication, ...]
    range_proofs: tuple[Proof, ...]
    proof: Proof | None
    argument_count: int
    caller_ranges: int
    agreement: tuple[Unknown, Unknown] | None

    def bind(self, case: Sequence[object], prove: Callable[[Claim], None]) -> Claim:
        """Prove the instantiated public range before substituting into the proposition."""
        by = self._arguments(case)
        for claim in self.range[: self.caller_ranges]:
            prove(_law_put(claim, by))
        return _law_put(self.claim, by)

    def _arguments(self, case: Sequence[object]) -> dict[int, Unknown]:
        return _binding(self.parameters[: self.argument_count], case)[1]

    def applies(self, case: Sequence[object]) -> bool:
        """Test the concrete range, including bounds if this is an agreement law."""
        if self.agreement is not None:
            inputs = self._quantities(case)
            return all(condition(claim, inputs) for claim in self.range[: self.caller_ranges])
        by = self._arguments(case)
        return all(bool(_law_put(claim, by)) for claim in self.range[: self.caller_ranges])

    def evaluate(self, case: Sequence[object]) -> bool:
        """Evaluate the frozen comparison on concrete arguments."""
        if self.agreement is not None:
            return agrees_on(self.agreement, self._quantities(case))
        if self.theorems and not self.applications and self.argument_count == len(self.parameters):
            # The caller checked the range. Every premise is proved on that range, even
            # when a symbolic function in the conclusion has no numerical evaluator.
            return True
        return bool(_law_put(self.claim, self._arguments(case)))

    def _quantities(self, case: Sequence[object]) -> dict[int, Quantity]:
        parameters = self.parameters[: self.argument_count]
        if len(parameters) != len(case):
            raise ChemError(f"the law takes {len(parameters)} arguments, got {len(case)}")
        inputs = {}
        for parameter, value in zip(parameters, case, strict=True):
            argument = as_quantity(value)
            if argument is None:
                raise ChemError(f"a law argument must be a number or quantity, not {value!r}")
            if argument.dimension != parameter.dimension:
                raise ChemError(f"the argument for {parameter} has the wrong unit")
            inputs[_parameter_number(parameter)] = argument
        return inputs


def declare(
    test: Callable[..., object],
    when: Callable[..., object] | None,
    parameters: Sequence[object],
    premises: Sequence[object],
    example: Sequence[object],
    *,
    context: Sequence[object],
    assuming: Callable[..., object] | None,
    agreement: bool,
) -> LawDeclaration:
    """Capture the declared formulas once and check the derivation in isolation."""
    from totum.language.theorems import Theorem

    name = test.__name__
    arguments = tuple(_formal(argument) for argument in parameters)
    formal = (*arguments, *(_formal(argument) for argument in context))
    names = {_parameter_number(argument) for argument in formal}
    input_names = {_parameter_number(argument) for argument in arguments}
    if len(names) != len(formal):
        raise ChemError(f"law '{name}' needs distinct unknowns in over=")
    try:
        signature(test).bind(*arguments)
    except TypeError as error:
        raise ChemError(f"the arguments in over= do not match law '{name}': {error}") from error

    with gather(f"law '{name}'", declare.__code__), set_aside() as choices:
        caller_range = _law_range(None if when is None else when(*arguments), name, when is None)
        assumptions = _law_range(
            None if assuming is None else assuming(*formal), name, assuming is None
        )
        for claim in caller_range:
            _law_formula(claim.of, input_names, name, agreement)
        for claim in assumptions:
            _law_formula(claim.of, names, name, agreement)
            if _free_names(claim.of) & input_names:
                raise ChemError(
                    f"the proof context of law '{name}' cannot constrain its public arguments; "
                    "put those conditions in when="
                )
        valid = (*caller_range, *assumptions)
        with given(*valid, example=example):
            value = test(*arguments)
            sides = _sides(value, name) if agreement else None
            proposition = _comparison(sides[0] == sides[1] if sides is not None else value, name)
            _law_formula(proposition.of, input_names, name, agreement)
            for side in sides or ():
                _law_formula(side, input_names, name, agreement)
            applications = tuple(
                _application(premise, formal, names, name)
                for premise in premises
                if not isinstance(premise, Theorem)
            )
            ranges = tuple(
                _need(claim, f"the range of law '{name}' must imply the range of '{one.law.name}'")
                for one in applications
                for claim in one.range
            )
            theorems = tuple(
                application
                for premise in premises
                if isinstance(premise, Theorem)
                for application in _theorem_applications(premise, names, name)
            )
            proof = None
            if premises:
                polynomial = [one.claim for one in applications if _is_plain(one.claim.of)]
                analytic = [one.claim for one in applications if not _is_plain(one.claim.of)]
                with given(*polynomial, example=example):
                    # A symbolic premise can have a proof without a numerical evaluator.
                    before = len(_now.given)
                    _now.given.extend([*analytic, *(one.claim for one in theorems)])
                    try:
                        proof = _need(
                            proposition, f"law '{name}' must follow from its named premises"
                        )
                    finally:
                        del _now.given[before:]
        if choices:
            raise ChemError(f"law '{name}' must state its formula and range without taking cases")
    return LawDeclaration(
        formal,
        valid,
        proposition,
        applications,
        theorems,
        ranges,
        proof,
        len(arguments),
        len(caller_range),
        sides,
    )


def _formal(argument: object) -> Unknown:
    if not isinstance(argument, Unknown):
        raise ChemError("over= takes the law's arguments as unknowns")
    name = _alone(argument)
    if (
        not _is_plain(argument)
        or name is None
        or any(bound is not None for bound in (name.above, name.below, name.between))
    ):
        raise ChemError("over= needs plain unknowns without bounds; put bounds in when=")
    return argument


def _parameter_number(argument: Unknown) -> int:
    name = _alone(argument)
    assert name is not None
    return name.number


def _law_range(value: object, law: str, absent: bool) -> tuple[Claim, ...]:
    if absent or value is True:
        return ()
    if isinstance(value, Claim):
        return (value,)
    if isinstance(value, tuple):
        return tuple(_as_claims(value, "when"))
    raise ChemError(f"the range of law '{law}' must give a comparison or tuple of comparisons")


def _sides(value: object, law: str) -> tuple[Unknown, Unknown]:
    if not isinstance(value, tuple) or len(value) != 2:
        raise ChemError(f"agreement law '{law}' must return the two expressions it compares")
    left, right = map(_formula, value)
    if left is None or right is None:
        raise ChemError(f"agreement law '{law}' needs two exact symbolic expressions")
    return left, right


def _comparison(value: object, law: str) -> Claim:
    if not isinstance(value, Claim):
        raise ChemError(f"law '{law}' must state a comparison on its unknowns")
    return value


def _free_names(formula: Unknown) -> set[int]:
    return {name.number for name in _all_names_in(*_parts_of(formula)) if _is_unknown(name)}


def _law_formula(formula: Unknown, names: set[int], law: str, plain: bool = False) -> None:
    if plain and not _is_plain(formula):
        raise ChemError(
            f"agreement law '{law}' must use polynomials in the unknowns declared in over="
        )
    if (
        formula._has_partial
        or _forgotten(formula)
        or not _free_names(formula) <= names
        or any(
            atom.whole
            or atom.integral is not None
            or atom.opened is not None
            or atom.least is not None
            or atom.box_root is not None
            for atom in _all_names_in(*_parts_of(formula))
        )
    ):
        raise ChemError(f"law '{law}' must use exact formulas in the unknowns declared in over=")
    if not _is_defined(formula):
        raise ChemError(f"a formula of law '{law}' may have no value in its range")


def _theorem_applications(theorem: Theorem, names: set[int], law: str) -> list[TheoremApplication]:
    if theorem.evidence.sorry:
        raise ChemError(f"law '{law}' needs a proved theorem; '{theorem.name}' is unfinished")
    _builds_on_none(theorem.name, theorem.shown, "law")

    placed = Placed(theorem)

    def fit(shown: Shown) -> list[Claim]:
        claims = _fitted(placed, shown)
        for claim in (*_number_premises(shown), *claims):
            _law_formula(claim.of, names, law)
        return claims

    claims = _all_that_fit(
        placed,
        (one for one in theorem.shown if isinstance(one, Shown) and one.rule in NUMBER_PREMISES),
        fit,
    )
    if not claims:
        raise ChemError(f"theorem '{theorem.name}' needs a checked comparison for law '{law}'")
    applications = []
    for claim in claims:
        used = claim.shown_by
        assert isinstance(used, Use)
        applications.append(TheoremApplication(theorem, Claim(claim.of, claim.kind), used))
    return applications


def _binding(
    parameters: Sequence[Unknown], case: Sequence[object]
) -> tuple[tuple[Unknown, ...], dict[int, Unknown]]:
    if len(parameters) != len(case):
        raise ChemError(f"the law takes {len(parameters)} arguments, got {len(case)}")
    arguments = []
    for parameter, value in zip(parameters, case, strict=True):
        argument = _formula(value)
        if argument is None:
            raise ChemError(f"an argument of a declared law must be an exact number, not {value!r}")
        if argument.dimension != parameter.dimension and not _is_plain_zero(argument):
            raise ChemError(f"the argument for {parameter} has the wrong unit")
        arguments.append(argument)
    return tuple(arguments), {
        _parameter_number(parameter): argument
        for parameter, argument in zip(parameters, arguments, strict=True)
    }


def _application(
    premise: object, parameters: tuple[Unknown, ...], names: set[int], law: str
) -> LawApplication:
    from totum.language.laws import Law

    case: Sequence[object] = parameters
    if isinstance(premise, tuple) and len(premise) == 2 and isinstance(premise[1], tuple):
        premise, case = premise
    if not isinstance(premise, Law) or premise.declaration is None:
        raise ChemError(
            f"from_= for law '{law}' must name declared laws, pairs of law and arguments, "
            "or checked theorems"
        )
    other = premise.declaration
    arguments, by = _binding(other.parameters, case)
    for argument in arguments:
        _law_formula(argument, names, law)
    return LawApplication(
        premise,
        arguments,
        tuple(_law_put(claim, by) for claim in other.range),
        _law_put(other.claim, by),
    )


def law_placement(formulas: Iterable[Unknown], by: dict[int, Unknown]) -> dict[int, Unknown]:
    """Reconstruct complex Gamma components at their substituted arguments."""
    from totum.prover.complex_gamma import complex_gamma, gamma_axis_norm, gamma_integral

    names = _all_names_in(*(part for formula in formulas for part in _parts_of(formula)))
    placed = by.copy()
    for name in sorted(names, key=lambda atom: atom.number):
        rule = name.complex_rule
        if rule is None:
            continue
        args = tuple(_replaced(arg, placed, True) for arg in rule.inputs)
        if all(arg is before for arg, before in zip(args, rule.inputs, strict=True)):
            continue
        match rule.kind:
            case "gamma_axis_norm":
                value = gamma_axis_norm(*args)
            case "gamma_re" | "gamma_im":
                value = complex_gamma(*args)[int(rule.kind.endswith("_im"))]
            case _:
                value = gamma_integral(*args, abel=rule.abel)[int(rule.kind.endswith("_im"))]
        placed[name.number] = value
    return placed


def _law_put(claim: Claim, by: dict[int, Unknown]) -> Claim:
    return _put_into(claim, law_placement((claim.of,), by))
