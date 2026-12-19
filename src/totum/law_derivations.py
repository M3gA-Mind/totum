"""Declare exact laws as formulas and prove their implications from named premises."""

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from inspect import signature
from typing import TYPE_CHECKING

from totum.errors import ChemError
from totum.evidence import gather
from totum.law_values import agrees_on, condition
from totum.prover import (
    Claim,
    Proof,
    Unknown,
    _all_names_in,
    _alone,
    _as_claims,
    _formula,
    _is_plain,
    _is_plain_zero,
    _need,
    _put_into,
    given,
    set_aside,
)
from totum.units import Quantity, as_quantity

if TYPE_CHECKING:
    from totum.language import Law


@dataclass(frozen=True)
class LawApplication:
    """A dependency with formulas substituted for its arguments."""

    law: Law
    arguments: tuple[Unknown, ...]
    range: tuple[Claim, ...]
    claim: Claim


@dataclass(frozen=True)
class LawDeclaration:
    """A frozen law and, for a derived law, both kinds of implication proof."""

    parameters: tuple[Unknown, ...]
    range: tuple[Claim, ...]
    claim: Claim
    applications: tuple[LawApplication, ...]
    range_proofs: tuple[Proof, ...]
    proof: Proof | None
    argument_count: int
    caller_ranges: int
    agreement: tuple[Unknown, Unknown] | None

    def bind(self, case: Sequence[object]) -> tuple[tuple[Claim, ...], Claim]:
        """Instantiate the exact range and proposition with the same argument formulas."""
        _, by = _binding(self.parameters[: self.argument_count], case)
        valid = tuple(_put_into(claim, by) for claim in self.range[: self.caller_ranges])
        return valid, _put_into(self.claim, by)

    def applies(self, case: Sequence[object]) -> bool:
        """Test the concrete range, including bounds if this is an agreement law."""
        if self.agreement is not None:
            inputs = self._quantities(case)
            return all(condition(claim, inputs) for claim in self.range[: self.caller_ranges])
        return all(bool(claim) for claim in self.bind(case)[0])

    def evaluate(self, case: Sequence[object]) -> bool:
        """Evaluate the frozen comparison on concrete arguments."""
        if self.agreement is not None:
            return agrees_on(self.agreement, self._quantities(case))
        return bool(self.bind(case)[1])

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
        value = test(*arguments)
        sides = _sides(value, name) if agreement else None
        proposition = _comparison(sides[0] == sides[1] if sides is not None else value, name)
        if choices:
            raise ChemError(f"law '{name}' must state its formula and range without taking cases")
        for claim in (*caller_range, proposition):
            _polynomial(claim.of, input_names, name)
        for side in sides or ():
            _polynomial(side, input_names, name)
        for claim in assumptions:
            _polynomial(claim.of, names, name)
            if any(n.number in input_names for n in _all_names_in(claim.of.top)):
                raise ChemError(
                    f"the proof context of law '{name}' cannot constrain its public arguments; "
                    "put those conditions in when="
                )
        valid = (*caller_range, *assumptions)
        applications = tuple(_application(premise, formal, names, name) for premise in premises)
        with given(*valid, example=example):
            ranges = tuple(
                _need(
                    claim,
                    f"the range of law '{name}' must imply the range of '{one.law.name}'",
                )
                for one in applications
                for claim in one.range
            )
            if applications:
                with given(*(one.claim for one in applications), example=example):
                    proof = _need(proposition, f"law '{name}' must follow from its named premises")
            else:
                proof = None
    return LawDeclaration(
        formal,
        valid,
        proposition,
        applications,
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
    if not _is_plain(argument) or name is None or name.above is not None:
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


def _polynomial(formula: Unknown, names: set[int], law: str) -> None:
    if not _is_plain(formula) or not {name.number for name in _all_names_in(formula.top)} <= names:
        raise ChemError(f"law '{law}' must use polynomials in the unknowns declared in over=")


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
    from totum.language import Law

    case: Sequence[object] = parameters
    if isinstance(premise, tuple) and len(premise) == 2 and isinstance(premise[1], tuple):
        premise, case = premise
    if not isinstance(premise, Law) or premise.declaration is None:
        raise ChemError(
            f"from_= for law '{law}' must name declared laws or pairs of law and arguments"
        )
    other = premise.declaration
    arguments, by = _binding(other.parameters, case)
    for argument in arguments:
        _polynomial(argument, names, law)
    return LawApplication(
        premise,
        arguments,
        tuple(_put_into(claim, by) for claim in other.range),
        _put_into(other.claim, by),
    )
