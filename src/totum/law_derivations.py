"""Declare exact laws as formulas and prove their implications from named premises."""

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from inspect import signature
from typing import TYPE_CHECKING

from totum.errors import ChemError
from totum.evidence import gather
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

    def bind(self, case: Sequence[object]) -> tuple[tuple[Claim, ...], Claim]:
        """Instantiate the exact range and proposition with the same argument formulas."""
        _, by = _binding(self.parameters, case)
        return tuple(_put_into(claim, by) for claim in self.range), _put_into(self.claim, by)


def declare(
    test: Callable[..., bool | Claim],
    when: Callable[..., object] | None,
    parameters: Sequence[object],
    premises: Sequence[object],
    example: Sequence[object],
) -> LawDeclaration:
    """Capture the declared formulas once and check the derivation in isolation."""
    name = test.__name__
    formal = tuple(_formal(argument) for argument in parameters)
    names = {_parameter_number(argument) for argument in formal}
    if len(names) != len(formal):
        raise ChemError(f"law '{name}' needs distinct unknowns in over=")
    try:
        signature(test).bind(*formal)
    except TypeError as error:
        raise ChemError(f"the arguments in over= do not match law '{name}': {error}") from error

    with gather(f"law '{name}'", declare.__code__), set_aside() as choices:
        valid = _law_range(None if when is None else when(*formal), name, when is None)
        proposition = _comparison(test(*formal), name)
        if choices:
            raise ChemError(f"law '{name}' must state its formula and range without taking cases")
        for claim in (*valid, proposition):
            _polynomial(claim.of, names, name)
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
    return LawDeclaration(formal, valid, proposition, applications, ranges, proof)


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
