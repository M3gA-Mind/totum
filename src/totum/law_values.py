"""Evaluate frozen polynomial comparisons with exact or bounded quantities."""

from collections.abc import Mapping
from fractions import Fraction

from totum.errors import ChemError
from totum.prover import Claim, Unknown, _is_plain
from totum.units import Quantity, agrees


def evaluate(formula: Unknown, inputs: Mapping[int, Quantity]) -> Quantity:
    """Apply the polynomial to SI values, retaining bounds and measurement evidence."""
    if not _is_plain(formula):
        raise ChemError("a bounded law comparison must be a polynomial in its arguments")
    # Polynomial coefficients are expressed in SI. Strip units while evaluating the normalized
    # polynomial and restore the result's dimension, without discarding bounds or provenance.
    plain = {
        name: (
            Quantity.from_ball(value.ball, measured=value.measured)
            if value.ball is not None
            else Quantity(value.value, measured=value.measured)
        )
        for name, value in inputs.items()
    }
    result = Quantity(Fraction(0))
    for monomial, coefficient in formula.top.items():
        term = Quantity(coefficient)
        for name, power in monomial:
            if name not in plain:
                raise ChemError("a law formula has an argument that was not supplied")
            term = term * plain[name] ** power
        result = result + term
    if result.ball is not None:
        return Quantity.from_ball(result.ball, formula.dimension, result.measured)
    return Quantity(result.value, formula.dimension, measured=result.measured)


def condition(claim: Claim, inputs: Mapping[int, Quantity]) -> bool:
    """Evaluate a range comparison on bounded arguments."""
    value = evaluate(claim.of, inputs)
    zero = Quantity(Fraction(0), claim.of.dimension)
    if claim.kind == ">":
        return value > zero
    if claim.kind == ">=":
        return value >= zero
    if claim.kind == "==":
        return value == zero
    return value != zero


def agrees_on(sides: tuple[Unknown, Unknown], inputs: Mapping[int, Quantity]) -> bool:
    """Compare the bounded sides of a symbolic equality using Totum's agreement rule."""
    left, right = sides
    return agrees(evaluate(left, inputs), evaluate(right, inputs))
