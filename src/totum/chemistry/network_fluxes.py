"""Steady-state flux bounds of a reaction network, found and written as linear programs.

`at_most`, `blocked`, and `coupled` turn a medium, per-reaction flux limits, and the
network's balance equations into one linear program. The optimum is found by
`algebra.linear_programs` and written with its dual weights, so `certificates/` can check it
without trusting the search. `network_production` and `network_knockouts` build on these.
"""

from collections.abc import Mapping
from fractions import Fraction
from typing import Any

from totum.algebra.linear_programs import (
    OptimumCertificate,
    _find_optimum,
    _vector,
    _written_constraints,
)
from totum.certificates.network_production import _production_words
from totum.checking.evidence import keep_shown
from totum.chemistry.network_exchanges import (
    _FLUX_DIMENSIONS,
    Medium,
    _flux,
    _flux_coefficient,
)
from totum.chemistry.networks import ReactionNetwork, _internal_matrix
from totum.errors import ChemError
from totum.numbers.unit_parsing import quantity
from totum.numbers.units import Quantity
from totum.prover import Shown


def _steady_state_constraints(
    model: ReactionNetwork,
    matrix: list[list[int]],
    medium: Medium,
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None,
    *,
    target: str | None = None,
) -> tuple[list[tuple[Fraction, ...]], tuple[Fraction, ...], list[str], dict[str, Any]]:
    if not isinstance(medium, Medium):
        raise ChemError("give the boundary limits with medium()")
    reactions = len(matrix[0])
    limits, flux_unit = _reaction_flux_limits(medium, reactions, flux_bounds)

    outside = {item.species: item for item in medium.exchanges}
    if outside.keys() - set(model.species):
        raise ChemError("each medium exchange must name a species in the network")
    names = sorted(outside.keys() if target is None else outside.keys() | {target})
    width = reactions + 2 * len(names)
    rows: list[tuple[Fraction, ...]] = []
    bounds: list[Fraction] = []
    sources: list[list[str | int]] = []

    def add(row: tuple[Fraction, ...], bound: Fraction, side: str, source: int | str) -> None:
        rows.append(row)
        bounds.append(bound)
        sources.append([side, source])

    for name, internal in zip(model.species, matrix, strict=True):
        boundary = [value for item in names for value in (-int(name == item), int(name == item))]
        row = tuple(map(Fraction, [*internal, *boundary]))
        add(row, Fraction(0), "balance+", name)
        add(tuple(-x for x in row), Fraction(0), "balance-", name)
    for i, (lower_text, upper_text) in enumerate(limits):
        if lower_text is not None:
            add(tuple(-x for x in _basis_row(width, i)), -Fraction(lower_text), "lower", i)
        if upper_text is not None:
            add(_basis_row(width, i), Fraction(upper_text), "upper", i)
    for i, name in enumerate(names):
        if name in outside:
            item = outside[name]
            add(_basis_row(width, reactions + 2 * i), item.given_off.value, "secretion", name)
            add(_basis_row(width, reactions + 2 * i + 1), item.taken_up.value, "uptake", name)
        else:
            add(_basis_row(width, reactions + 2 * i + 1), Fraction(0), "uptake", name)

    written = {
        "species": list(model.species),
        "matrix": matrix,
        "medium": medium.name,
        "unit": flux_unit,
        "reaction_bounds": limits,
        "exchanges": [
            [name, str(outside[name].taken_up.value), str(outside[name].given_off.value)]
            for name in sorted(outside)
        ],
        "rows": sources,
    }

    return rows, tuple(bounds), names, written


def _written_optimum(
    rows: list[tuple[Fraction, ...]],
    bounds: tuple[Fraction, ...],
    objective: tuple[Fraction, ...],
    optimum: OptimumCertificate,
) -> dict[str, Any]:
    return {
        "kind": "optimum",
        "constraints": _written_constraints(rows, bounds),
        "objective": list(map(str, objective)),
        "primal": list(map(str, optimum.point)),
        "dual": list(map(str, optimum.dual)),
    }


def at_most(
    model: ReactionNetwork,
    medium: Medium,
    formula: Mapping[int | str, int | Fraction],
    *,
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None = None,
) -> Quantity:
    """Return the exact, attained upper bound on a linear steady-state flux formula."""
    value, proof = _flux_maxima(model, medium, formula, flux_bounds, (1,))[0]
    keep_shown(Shown("network_production", (), production=proof))
    return value * quantity(f"1 {proof['unit']}")


def blocked(
    model: ReactionNetwork,
    reaction: int | str,
    *,
    medium: Medium | None = None,
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None = None,
) -> bool:
    """Certify that an ordinary reaction or signed exchange is zero at every steady state."""
    if type(reaction) not in (int, str):
        raise ChemError("name a zero-based ordinary reaction index or a declared exchange")
    return _zero_flux_formula(model, medium, {reaction: 1}, flux_bounds)


def coupled(
    model: ReactionNetwork,
    left: int | str,
    right: int | str,
    ratio: int | Fraction,
    *,
    medium: Medium | None = None,
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None = None,
) -> bool:
    """Certify left flux = ratio times right flux at every steady state."""
    if type(left) not in (int, str) or type(right) not in (int, str) or left == right:
        raise ChemError("give two distinct flux coordinates to coupled()")
    return _zero_flux_formula(
        model, medium, {left: 1, right: -_flux_coefficient(ratio)}, flux_bounds
    )


class _NoFluxMaximum(ChemError):
    """No attainable finite maximum exists for the stated constraints."""


def _zero_flux_formula(
    model: ReactionNetwork,
    medium: Medium | None,
    formula: Mapping[int | str, int | Fraction],
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None,
) -> bool:
    if not isinstance(model, ReactionNetwork):
        raise ChemError("give a reaction network made with network()")
    if medium is None:
        medium = model.medium or Medium(
            "Network boundary" if model.exchange_columns else "Closed",
            tuple(item for _, item in model.exchange_columns),
        )
    try:
        maxima = _flux_maxima(model, medium, formula, flux_bounds, (1, -1))
    except _NoFluxMaximum:
        return False
    if any(value != 0 for value, _ in maxima):
        return False
    for _, proof in maxima:
        keep_shown(Shown("network_production", (), production=proof))
    return True


def _flux_maxima(
    model: ReactionNetwork,
    medium: Medium,
    formula: Mapping[int | str, int | Fraction],
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None,
    signs: tuple[int, ...],
    *,
    witness: OptimumCertificate | None = None,
) -> list[tuple[Fraction, dict[str, Any]]]:
    if not isinstance(model, ReactionNetwork):
        raise ChemError("give a reaction network made with network()")
    if not isinstance(formula, Mapping):
        raise ChemError("give a flux formula as a map from coordinates to exact coefficients")
    matrix = _internal_matrix(model)
    rows, bounds, boundary, written = _steady_state_constraints(model, matrix, medium, flux_bounds)
    reactions = len(matrix[0])
    costs = [Fraction(0)] * (reactions + 2 * len(boundary))
    terms: list[tuple[int | str, Fraction]] = []
    for coordinate, coefficient in formula.items():
        value = _flux_coefficient(coefficient)
        if type(coordinate) is int and 0 <= coordinate < reactions:
            costs[coordinate] = value
        elif type(coordinate) is str and coordinate in boundary:
            index = reactions + 2 * boundary.index(coordinate)
            costs[index : index + 2] = [value, -value]
        else:
            raise ChemError("name a zero-based ordinary reaction index or a declared exchange")
        terms.append((coordinate, value))

    if witness is not None:
        if not isinstance(witness, OptimumCertificate):
            raise ChemError("give an OptimumCertificate for the flux witness")
        witness = OptimumCertificate(
            _vector(witness.point, len(costs), "primal point"),
            _vector(witness.dual, len(rows), "dual weights"),
        )
    maxima = []
    for sign in signs:
        objective = tuple(sign * cost for cost in costs)
        optimum = witness if witness is not None else _find_optimum(rows, bounds, objective)
        if optimum is None:
            raise _NoFluxMaximum("no finite steady-state flux maximum under the stated bounds")
        proof = {
            **written,
            "kind": "flux_bound",
            "formula": [[coordinate, str(sign * value)] for coordinate, value in terms],
            "program": _written_optimum(rows, bounds, objective, optimum),
        }
        _production_words(proof)
        maximum = sum(
            (cost * flux for cost, flux in zip(objective, optimum.point, strict=True)), Fraction()
        )
        maxima.append((maximum, proof))
    return maxima


def _reaction_flux_limits(
    medium: Medium,
    reactions: int,
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None,
) -> tuple[list[list[str | None]], str]:
    if flux_bounds is not None and not isinstance(flux_bounds, Mapping):
        raise ChemError("give flux_bounds as a map from ordinary reaction indices to bounds")
    declared = {} if flux_bounds is None else flux_bounds
    if any(type(i) is not int or not 0 <= i < reactions for i in declared):
        raise ChemError("flux_bounds uses zero-based indices of ordinary reactions")
    limits: list[list[str | None]] = [[None, None] for _ in range(reactions)]
    dimension = medium.exchanges[0].taken_up.dimension if medium.exchanges else None
    for index, pair in declared.items():
        if not isinstance(pair, tuple) or len(pair) != 2:
            raise ChemError("give each reaction bound as a pair (lower, upper or None)")
        lower, upper = pair
        for limit in (lower,) if upper is None else (lower, upper):
            _flux(limit, what="reaction bound")
            if dimension is not None and limit.dimension != dimension:
                raise ChemError("give all reaction bounds and exchanges in compatible flux units")
            dimension = limit.dimension
        if lower.value < 0 or (upper is not None and upper.value < lower.value):
            raise ChemError("give ordered nonnegative bounds for each ordinary reaction")
        limits[index] = [str(lower.value), None if upper is None else str(upper.value)]

    flux_unit = "mol/kg/s" if dimension == _FLUX_DIMENSIONS[1] else "mol/s"
    return limits, flux_unit


def _basis_row(length: int, index: int) -> tuple[Fraction, ...]:
    return tuple(Fraction(i == index) for i in range(length))
