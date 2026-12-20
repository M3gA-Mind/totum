"""Evaluate frozen polynomial comparisons with exact or bounded quantities.

`evaluate`, `condition`, and `agrees_on` apply the formulas that `derivations.py` froze to
SI values, keeping error bounds and the `measured` mark, for the range of a law and its checks.
"""

from collections.abc import Mapping
from fractions import Fraction

from totum.errors import ChemError
from totum.numbers.agreement import agrees
from totum.numbers.dimensions import _NONE, Dimension
from totum.numbers.units import Quantity, _provenance
from totum.prover import Claim, Unknown, _is_plain


def evaluate(formula: Unknown, inputs: Mapping[int, Quantity]) -> Quantity:
    """Apply the polynomial to SI values, retaining bounds and measurement evidence."""
    if not _is_plain(formula):
        raise ChemError("a bounded law comparison must be a polynomial in its arguments")
    # Polynomial coefficients are expressed in SI. Strip units while evaluating the normalized
    # polynomial and restore the result's dimension, without discarding bounds or provenance.
    plain = {name: _in_dimension(value, _NONE) for name, value in inputs.items()}
    result = Quantity(Fraction(0))
    for monomial, coefficient in formula.top.items():
        term = Quantity(coefficient)
        for name, power in monomial:
            if name not in plain:
                raise ChemError("a law formula has an argument that was not supplied")
            term = term * plain[name] ** power
        result = result + term
    return _in_dimension(result, formula.dimension)


def _in_dimension(value: Quantity, dimension: Dimension) -> Quantity:
    """Give an SI magnitude another dimension, retaining its provenance."""
    if value.ball is not None:
        result = Quantity.from_ball(value.ball, dimension)
    else:
        result = Quantity(value._exact, dimension)
    return _provenance(result, value)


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
