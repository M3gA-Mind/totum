"""Whether a reaction network can make a species at steady state.

`weakly_producible` decides the matrix-only question with every reaction reversible.
`cannot_make` proves, for a medium and flux limits, that a species cannot be made: by a
conserved quantity, an infeasible steady state, or a production ceiling of zero. Each proof is
written down and kept for `certificates/` to check again.
"""

from collections.abc import Iterable, Mapping, Sequence
from fractions import Fraction
from typing import Any

from totum.algebra.linear_programs import _encode, _find_optimum, _find_ray, _written_constraints
from totum.certificates.network_production import _production_words
from totum.checking.evidence import keep_shown
from totum.chemistry.network_exchanges import Medium
from totum.chemistry.network_fluxes import (
    _basis_row,
    _steady_state_constraints,
    _written_optimum,
)
from totum.chemistry.networks import ReactionNetwork, _internal_matrix
from totum.errors import ChemError
from totum.numbers.units import Quantity
from totum.prover import Shown
from totum.prover.polynomials import solve_nonnegative


def _production_model(model: ReactionNetwork, species: str) -> tuple[dict[str, Any], int]:
    if not isinstance(model, ReactionNetwork):
        raise ChemError("give a reaction network made with network()")
    if type(species) is not str or species not in model.species:
        raise ChemError(f"give a target species in the network, found {species!r}")
    return {
        "species": list(model.species),
        "matrix": _internal_matrix(model),
        "target": species,
    }, model.species.index(species)


def _solve_equations(
    columns: Sequence[Sequence[Fraction]], target: Sequence[Fraction]
) -> list[Fraction] | None:
    return solve_nonnegative(_encode(columns), _encode([target])[0], [False] * len(columns))


def _conservation_witness(
    matrix: list[list[int]], nutrients: list[int], target: int
) -> list[Fraction] | None:
    # Search the cone directly. A single left-kernel basis vector need not lie in it.
    eligible = [i for i in range(len(matrix)) if i not in nutrients]
    if target not in eligible:
        return None
    columns = [[*map(Fraction, matrix[i]), Fraction(i == target)] for i in eligible]
    answer = _solve_equations(columns, _basis_row(len(matrix[0]) + 1, len(matrix[0])))
    if answer is None:
        return None
    by_species = dict(zip(eligible, answer, strict=True))
    return [by_species.get(i, Fraction(0)) for i in range(len(matrix))]


def _keep_production(data: dict[str, Any]) -> None:
    _production_words(data)
    keep_shown(Shown("network_production", (), production=data))


def weakly_producible(model: ReactionNetwork, nutrients: Iterable[str], species: str) -> bool:
    """Decide matrix-only producibility with reversible reactions and the given inputs."""
    data, target = _production_model(model, species)
    if isinstance(nutrients, str) or not isinstance(nutrients, Iterable):
        raise ChemError("give nutrients as a collection of species names")
    names = tuple(nutrients)
    if any(type(name) is not str or name not in model.species for name in names):
        raise ChemError("each nutrient must name a species in the network")
    names = tuple(sorted(set(names)))
    inputs = [model.species.index(name) for name in names]
    data["nutrients"] = list(names)
    matrix: list[list[int]] = data["matrix"]
    weights = _conservation_witness(matrix, inputs, target)
    if weights is not None:
        _keep_production({**data, "kind": "conservation", "witness": list(map(str, weights))})
        return False

    # Find signed reaction flux and nutrient input with net output >= e_target.
    size = len(matrix)
    forward = [tuple(map(Fraction, col)) for col in zip(*matrix, strict=True)]
    reverse = [tuple(-x for x in col) for col in forward]
    uptake = [_basis_row(size, i) for i in inputs]
    slack = [tuple(-x for x in _basis_row(size, i)) for i in range(size)]
    answer = _solve_equations([*forward, *reverse, *uptake, *slack], _basis_row(size, target))
    if answer is None:
        raise AssertionError("weak producibility has neither a flux nor a conservation witness")
    width = len(forward)
    flux = [answer[i] - answer[i + width] for i in range(width)]
    witness = flux + answer[2 * width : 2 * width + len(inputs)]
    _keep_production({**data, "kind": "weak_flux", "witness": list(map(str, witness))})
    return True


def cannot_make(
    model: ReactionNetwork,
    medium: Medium,
    species: str,
    *,
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None = None,
) -> bool:
    """Prove a production ceiling or infeasibility under the stated steady-state constraints."""
    data, target = _production_model(model, species)
    matrix: list[list[int]] = data["matrix"]
    rows, bounds, names, written = _steady_state_constraints(
        model, matrix, medium, flux_bounds, target=species
    )
    written["target"] = species
    reactions = len(matrix[0])
    width = reactions + 2 * len(names)
    inputs = sorted(item.species for item in medium.exchanges if item.taken_up.value > 0)

    # Zero flux settles feasibility whenever every bound contains it.
    if any(bound < 0 for bound in bounds):
        ray = _find_ray(rows, tuple(bounds), width)
        if ray is not None:
            _keep_production(
                {
                    **written,
                    "kind": "infeasible",
                    "program": {
                        "kind": "infeasible",
                        "constraints": _written_constraints(rows, tuple(bounds)),
                        "variables": width,
                        "ray": list(map(str, ray.ray)),
                    },
                }
            )
            return True

    weights = _conservation_witness(matrix, [model.species.index(n) for n in inputs], target)
    if weights is not None:
        _keep_production(
            {
                **data,
                "kind": "conservation",
                "nutrients": inputs,
                "witness": list(map(str, weights)),
            }
        )
        return True

    output = reactions + 2 * names.index(species)
    objective = tuple(Fraction((i == output) - (i == output + 1)) for i in range(width))
    optimum = _find_optimum(rows, tuple(bounds), objective)
    if optimum is None or optimum.point[output] - optimum.point[output + 1] > 0:
        return False
    _keep_production(
        {
            **written,
            "kind": "optimum",
            "program": _written_optimum(rows, bounds, objective, optimum),
        }
    )
    return True
