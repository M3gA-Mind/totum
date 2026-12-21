"""Gene knockouts of a reaction network, and which genes it cannot lose.

`without` deletes the reactions that lose every gene alternative. `essential` proves, at steady
state, that the objective is positive with the gene and zero (or infeasible) without it.
"""

from collections.abc import Mapping
from dataclasses import replace
from fractions import Fraction
from typing import Any

from totum.algebra.linear_programs import OptimumCertificate, _find_ray, _written_constraints
from totum.chemistry.network_exchanges import Medium
from totum.chemistry.network_fluxes import (
    _flux_maxima,
    _NoFluxMaximum,
    _steady_state_constraints,
)
from totum.chemistry.network_production import _keep_production
from totum.chemistry.networks import ReactionNetwork, _internal_columns, _internal_matrix
from totum.errors import ChemError
from totum.numbers.units import Quantity


def _knockout_columns(model: ReactionNetwork, gene: str) -> dict[int, int]:
    if not isinstance(model, ReactionNetwork):
        raise ChemError("give a reaction network made with network()")
    if type(gene) is not str or gene not in model.genes:
        raise ChemError("give a gene present in the network")
    disabled = {index for index, rule in model.gene_rules if all(gene in part for part in rule)}
    kept = [i for i in range(len(_internal_columns(model))) if i not in disabled]
    return {old: new for new, old in enumerate(kept)}


def without(model: ReactionNetwork, gene: str) -> ReactionNetwork:
    """Remove the ordinary columns that lose all gene alternatives."""
    return _without(model, gene, _knockout_columns(model, gene))


def _without(model: ReactionNetwork, gene: str, kept: Mapping[int, int]) -> ReactionNetwork:
    ordinary = _internal_columns(model)
    dropped = {column for i, column in enumerate(ordinary) if i not in kept}
    indices = {
        column: index
        for index, column in enumerate(
            col for col in range(len(model.reactions)) if col not in dropped
        )
    }
    return replace(
        model,
        reactions=tuple(model.reactions[index] for index in indices),
        exchange_columns=tuple((indices[index], item) for index, item in model.exchange_columns),
        gene_rules=tuple(
            (kept[index], tuple(part for part in rule if gene not in part))
            for index, rule in model.gene_rules
            if index in kept
        ),
        objective=tuple(
            (kept[key] if isinstance(key, int) else key, value)
            for key, value in model.objective
            if isinstance(key, str) or key in kept
        ),
        genes=model.genes - {gene},
    )


def essential(
    model: ReactionNetwork,
    medium: Medium,
    gene: str,
    *,
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None = None,
    intact_witness: OptimumCertificate | None = None,
    knockout_witness: OptimumCertificate | None = None,
) -> bool:
    """Certify positive intact objective and zero or infeasible objective after deletion."""
    kept = _knockout_columns(model, gene)
    if not model.objective:
        raise ChemError("state an objective when building the network")
    maximum, intact = _flux_maxima(
        model, medium, dict(model.objective), flux_bounds, (1,), witness=intact_witness
    )[0]
    if maximum <= 0:
        raise ChemError("the intact network needs a positive objective on this medium")
    # A knockout sets each deleted flux to zero. Dropping a column also drops its bounds, so a
    # deleted reaction that must run at a positive minimum would wrongly look harmless. It leaves
    # no steady state, so the gene is essential; say which reaction forces that.
    forced = sorted(
        i for i, (lower, _) in (flux_bounds or {}).items() if i not in kept and lower.value > 0
    )
    if forced:
        value = Fraction(0)
        knockout: dict[str, Any] = {"kind": "flux_forced", "reaction": forced[0]}
    else:
        value, knockout = _knockout_maximum(
            _without(model, gene, kept), medium, kept, flux_bounds, intact["unit"], knockout_witness
        )
    if value < 0:
        raise ChemError("the knockout objective must be nonnegative")
    _keep_production(
        {
            "kind": "essentiality",
            "gene": gene,
            "genes": sorted(model.genes),
            "rules": [
                [index, [list(part) for part in sorted({tuple(sorted(set(p))) for p in rule if p})]]
                for index, rule in sorted(model.gene_rules)
            ],
            "intact": intact,
            "knockout": knockout,
        }
    )
    return value == 0


def _knockout_maximum(
    deleted: ReactionNetwork,
    medium: Medium,
    kept: Mapping[int, int],
    flux_bounds: Mapping[int, tuple[Quantity, Quantity | None]] | None,
    unit: str,
    witness: OptimumCertificate | None,
) -> tuple[Fraction, dict[str, Any]]:
    """Maximise the objective after deletion, or show by a Farkas ray that nothing is left."""
    # Pass validated bounds through in the retained ordinary-column order.
    bounds = {kept[i]: pair for i, pair in (flux_bounds or {}).items() if i in kept}
    try:
        value, knockout = _flux_maxima(
            deleted, medium, dict(deleted.objective), bounds, (1,), witness=witness
        )[0]
        knockout["unit"] = unit
        return value, knockout
    except _NoFluxMaximum:
        rows, limits, names, knockout = _steady_state_constraints(
            deleted, _internal_matrix(deleted), medium, bounds
        )
        width = len(kept) + 2 * len(names)
        ray = _find_ray(rows, limits, width)
        if ray is None:
            raise
        knockout.update(
            kind="flux_infeasible",
            unit=unit,
            program={
                "kind": "infeasible",
                "constraints": _written_constraints(rows, limits),
                "variables": width,
                "ray": list(map(str, ray.ray)),
            },
        )
        return Fraction(0), knockout
