"""Reaction networks with exact stoichiometry, composition, and exchange bounds."""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from fractions import Fraction
from itertools import chain
from typing import Any

from totum.algebra.linear_programs import (
    Constraint,
    OptimumCertificate,
    _certified_optimum,
    _encode,
    _find_optimum,
    _find_ray,
    _vector,
    _written_constraints,
)
from totum.certificates import check_network_certificate
from totum.certificates.network_production import _production_words
from totum.checking.evidence import keep_shown
from totum.chemistry.atoms import C, H, N, O, P
from totum.chemistry.solver import _reduce
from totum.chemistry.species import Mixture, Species, Structure, differences
from totum.errors import ChemError
from totum.numbers.units import Quantity, quantity
from totum.prover import Shown, Unknown, _alone, _formula, _is_ordinary_name
from totum.prover.polynomials import solve_nonnegative

Complex = tuple[int, ...]
GeneRule = tuple[tuple[str, ...], ...]


_FLUX_DIMENSIONS = (
    quantity("1 mol/s").dimension,
    quantity("1 mol/kg/s").dimension,
)


def _flux(value: Quantity, *, what: str = "exchange flux") -> None:
    if (
        not isinstance(value, Quantity)
        or value.dimension not in _FLUX_DIMENSIONS
        or value.error
        or value.measured
    ):
        raise ChemError(f"give an exact {what} in mol/s or mol/kg/s (or compatible units)")


@dataclass(frozen=True)
class Exchange:
    """A boundary column with exact uptake and secretion limits."""

    species: str
    taken_up: Quantity
    given_off: Quantity

    def __post_init__(self) -> None:
        """Check the species name and both directional limits."""
        if type(self.species) is not str or not self.species.strip():
            raise ChemError("give the exchanged species a name")
        for limit in (self.taken_up, self.given_off):
            _flux(limit)
            if limit.value < 0:
                raise ChemError("give non-negative exchange limits")
        if self.taken_up.dimension != self.given_off.dimension:
            raise ChemError("give both exchange limits in compatible units")

    @property
    def bounds(self) -> tuple[Quantity, Quantity]:
        """The inclusive signed flux interval, from negative uptake to positive secretion."""
        return -self.taken_up, self.given_off

    def allows(self, flux: Quantity) -> bool:
        """Whether an exact signed flux lies within these bounds."""
        _flux(flux)
        if flux.dimension != self.taken_up.dimension:
            raise ChemError("give the exchange flux in units compatible with its limits")
        lower, upper = self.bounds
        return lower <= flux <= upper


def exchange(
    species: str, *, taken_up: Quantity | None = None, given_off: Quantity | None = None
) -> Exchange:
    """State the maximum uptake and secretion; an omitted direction has a zero limit."""
    if taken_up is None and given_off is None:
        raise ChemError("give taken_up or given_off with units for the exchange")
    if taken_up is None:
        assert given_off is not None
        _flux(given_off)
        taken_up = 0 * given_off
    if given_off is None:
        _flux(taken_up)
        given_off = 0 * taken_up
    return Exchange(species, taken_up, given_off)


def _check_exchanges(exchanges: Iterable[Exchange]) -> None:
    seen = set()
    dimension = None
    for item in exchanges:
        if not isinstance(item, Exchange):
            raise ChemError("write each boundary column with exchange()")
        if item.species in seen:
            raise ChemError(f"give just one exchange for {item.species!r}")
        seen.add(item.species)
        if dimension is not None and dimension != item.taken_up.dimension:
            raise ChemError("give all exchanges in compatible flux units")
        dimension = item.taken_up.dimension


@dataclass(frozen=True)
class Medium:
    """A named, immutable group of exchange bounds."""

    name: str
    exchanges: tuple[Exchange, ...]

    def __post_init__(self) -> None:
        """Check the name and the exchange declarations."""
        if type(self.name) is not str or not self.name.strip():
            raise ChemError("give the medium a name")
        object.__setattr__(self, "exchanges", tuple(self.exchanges))
        _check_exchanges(self.exchanges)

    def allows(self, species: str, flux: Quantity) -> bool:
        """Check an exact signed flux for a species declared in this medium."""
        for item in self.exchanges:
            if item.species == species:
                return item.allows(flux)
        raise ChemError(f"{self.name!r} has no exchange for {species!r}; declare one in the medium")


def medium(name: str, exchanges: Iterable[Exchange]) -> Medium:
    """Name the exchange limits supplied to a network."""
    return Medium(name, tuple(exchanges))


@dataclass(frozen=True)
class ReactionNetwork:
    """Directed reactions between complexes, written in a common species order."""

    species: tuple[str, ...]
    reactions: tuple[tuple[Complex, Complex], ...]

    exchange_columns: tuple[tuple[int, Exchange], ...] = ()
    medium: Medium | None = None
    composition: tuple[Species, ...] | None = None

    gene_rules: tuple[tuple[int, GeneRule], ...] = ()
    objective: tuple[tuple[int | str, Fraction], ...] = ()
    genes: frozenset[str] = frozenset()

    @property
    def boundary_species(self) -> tuple[str, ...]:
        """Species with an exchange column, in matrix row order."""
        return tuple(sorted(item.species for _, item in self.exchange_columns))

    @property
    def internal_species(self) -> tuple[str, ...]:
        """Species without an exchange column, in matrix row order."""
        boundary = set(self.boundary_species)
        return tuple(name for name in self.species if name not in boundary)

    def __str__(self) -> str:
        if self.composition is None and not self.exchange_columns:
            return "Formal reaction network. Species names carry no atomic composition."
        result = (
            "Internal reactions conserve atoms and charge. "
            "Only exchange columns cross the boundary."
        )
        if self.medium is not None:
            result += f" Medium: {self.medium.name}."
        return result

    @property
    def stoichiometry(self) -> tuple[tuple[int, ...], ...]:
        """The stoichiometric matrix, with one row per species and one column per reaction."""
        return tuple(
            tuple(right[index] - left[index] for left, right in self.reactions)
            for index in range(len(self.species))
        )

    @property
    def certificate(self) -> dict[str, Any]:
        """A replayable, JSON-safe record of the network's structure and exact invariants."""
        active = {
            self.species[i]
            for left, right in self.reactions
            for i in range(len(self.species))
            if left[i] or right[i]
        }
        ambient = [name for name in self.species if name not in active]
        return {
            **({"ambient_species": ambient} if ambient else {}),
            "species": list(self.species),
            "reactions": [[list(left), list(right)] for left, right in self.reactions],
            "stoichiometry": [list(row) for row in self.stoichiometry],
            "conservation": [
                [[weight.numerator, weight.denominator] for weight in form]
                for form in self.conservation
            ],
            "deficiency": self.deficiency,
            "weakly_reversible": self.weakly_reversible,
        }

    @property
    def deficiency(self) -> int:
        """Number of complexes less linkage classes and stoichiometric rank."""
        if not self.reactions:
            return 0
        links: dict[Complex, set[Complex]] = {}
        for left, right in self.reactions:
            links.setdefault(left, set()).add(right)
            links.setdefault(right, set()).add(left)
        classes = 0
        remaining = set(links)
        while remaining:
            remaining.difference_update(_reachable(links, next(iter(remaining))))
            classes += 1
        rows = [[Fraction(entry) for entry in row] for row in self.stoichiometry]
        return len(links) - classes - len(_reduce(rows))

    @property
    def weakly_reversible(self) -> bool:
        """Whether every reaction belongs to a directed cycle."""
        edges: dict[Complex, set[Complex]] = {}
        for left, right in self.reactions:
            edges.setdefault(left, set()).add(right)
        reached = {right: _reachable(edges, right) for right in {r for _, r in self.reactions}}
        return all(left in reached[right] for left, right in self.reactions)

    def deficiency_zero_applies(self, constants: Sequence[object]) -> bool:
        """Check the hypotheses for a positive equilibrium in each positive compatibility class."""
        if self.exchange_columns:
            return False
        rates = self._rate_constants(constants)
        return (
            self.deficiency == 0
            and self.weakly_reversible
            and all(
                not rate.below and not rate.needs and set(rate.top) == {()} and rate.top[()] > 0
                for rate in rates
            )
        )

    @property
    def conservation(self) -> tuple[tuple[Fraction, ...], ...]:
        """An exact left-kernel basis, each row checked against the stoichiometry."""
        columns = tuple(zip(*self.stoichiometry, strict=True))
        rows = [[Fraction(entry) for entry in column] for column in columns]
        pivots = _reduce(rows, columns=len(self.species))
        forms = []
        for free in sorted(set(range(len(self.species))) - set(pivots)):
            weights = [Fraction(0)] * len(self.species)
            weights[free] = Fraction(1)
            for row, pivot in enumerate(pivots):
                weights[pivot] = -rows[row][free]
            if any(sum(a * b for a, b in zip(weights, column, strict=True)) for column in columns):
                raise AssertionError("a computed conservation form changes in a reaction")
            forms.append(tuple(weights))
        return tuple(forms)

    def rates(
        self, states: Mapping[str, Unknown], constants: Sequence[object]
    ) -> list[tuple[Unknown, Unknown | int]]:
        """Build mass-action rates from one concentration per species and constant per reaction."""
        if self.exchange_columns:
            raise ChemError(
                "exchange columns have flux bounds; mass-action rates need ordinary reactions"
            )
        if set(states) != set(self.species):
            raise ChemError("give one state for each species in the network")
        values = [states[name] for name in self.species]
        numbers = set()
        for value in values:
            name = _alone(value) if isinstance(value, Unknown) else None
            if name is None or not _is_ordinary_name(name) or name.number in numbers:
                raise ChemError("each network state must be a distinct unknown")
            numbers.add(name.number)
        fluxes = []
        for (left, _), rate in zip(self.reactions, self._rate_constants(constants), strict=True):
            for value, power in zip(values, left, strict=True):
                if power:
                    rate = rate * value**power
            fluxes.append(rate)
        return [
            (value, sum(change * flux for change, flux in zip(row, fluxes, strict=True) if change))
            for value, row in zip(values, self.stoichiometry, strict=True)
        ]

    def _rate_constants(self, constants: Sequence[object]) -> list[Unknown]:
        if len(constants) != len(self.reactions):
            raise ChemError("give one rate constant for each reaction in the network")
        rates = []
        for constant in constants:
            rate = _formula(constant)
            if rate is None:
                raise ChemError("a rate constant must be exact or a formula")
            rates.append(rate)
        return rates


def _internal_columns(model: ReactionNetwork) -> tuple[int, ...]:
    exchanges = {index for index, _ in model.exchange_columns}
    return tuple(index for index in range(len(model.reactions)) if index not in exchanges)


def _unit_optimum(
    rows: Iterable[tuple[int, ...]], variables: int
) -> tuple[Fraction, tuple[Fraction, ...]]:
    # The last variable is a normalized target. All other variables are nonnegative.
    target = (0,) * (variables - 1) + (1,)
    constraints: list[Constraint] = [(target, 1)]
    for row in rows:
        constraints.extend(((row, 0), (tuple(-entry for entry in row), 0)))
    value, certificate = _certified_optimum(target, constraints)
    return value, tuple(map(Fraction, certificate.point))


def consistent(model: ReactionNetwork) -> tuple[Fraction, ...]:
    """Return strictly positive conserved weights in species order, or refuse the network."""
    internal = _internal_columns(model)
    columns = tuple(zip(*model.stoichiometry, strict=True))
    # Write m = x + t*1, where x >= 0. Homogeneity lets any positive m reach t = 1.
    value, point = _unit_optimum(
        ((*columns[index], sum(columns[index])) for index in internal), len(model.species) + 1
    )
    if value != 1:
        raise ChemError("network has no strictly positive conserved weights")
    return tuple(weight + value for weight in point[:-1])


def _known_species(name: str, composition: Mapping[str, Species | Structure]) -> Species:
    entry = composition.get(name)
    if entry is None:
        raise ChemError(
            f"balance cannot be decided: missing formula for {name!r}; give composition"
        )
    if isinstance(entry, Structure):
        raise ChemError(
            f"balance cannot be decided: missing charge for {name!r}; give a molecule or ion"
        )
    if not isinstance(entry, Species):
        raise ChemError(f"give a molecule or ion in composition for {name!r}")
    return entry


def _balance_reaction(
    index: int,
    left: Mapping[str, int],
    right: Mapping[str, int],
    composition: Mapping[str, Species | Structure],
) -> None:
    formulas = {}
    for name in sorted(left.keys() | right.keys()):
        entry = _known_species(name, composition)
        # Keep names distinct in the matrix but use only composition for this comparison.
        formulas[name] = Species(entry.structure, entry.charge)
    used = Mixture.of((formulas[name], count) for name, count in left.items())
    made = Mixture.of((formulas[name], count) for name, count in right.items())
    if problems := differences(used, made):
        raise ChemError("\n  ".join([f"internal reaction {index + 1} is not balanced", *problems]))


def _composition(
    model: ReactionNetwork, composition: Mapping[str, Species | Structure] | None
) -> Mapping[str, Species | Structure]:
    if model.composition is not None:
        if composition is not None:
            raise ChemError("use the composition already declared in the network")
        return dict(zip(model.species, model.composition, strict=True))
    if composition is None:
        return {}
    if not isinstance(composition, Mapping):
        raise ChemError("give composition as a map of species names to molecules or ions")
    if unused := composition.keys() - set(model.species):
        raise ChemError(f"species {sorted(unused, key=repr)!r} are neither used nor exchanged")
    return composition


def check_balance(
    model: ReactionNetwork, composition: Mapping[str, Species | Structure] | None = None
) -> str:
    """Check internal atom and charge balance, refusing missing data and imbalances."""
    formulas = _composition(model, composition)
    for index in _internal_columns(model):
        left, right = (
            {name: count for name, count in zip(model.species, side, strict=True) if count}
            for side in model.reactions[index]
        )
        _balance_reaction(index, left, right, formulas)
    return "Internal reactions are balanced."


def no_atp_cycle(
    model: ReactionNetwork,
    atp: str,
    adp: str,
    phosphate: str,
    proton: str,
    water: str,
    *,
    composition: Mapping[str, Species | Structure] | None = None,
) -> bool:
    """Certify that a closed network cannot sustain the specified ATP hydrolysis probe."""
    names = (atp, adp, phosphate, proton, water)
    if (
        any(type(name) is not str for name in names)
        or len(set(names)) != 5
        or not set(names) <= set(model.species)
    ):
        raise ChemError(
            "give five distinct network species for ATP, ADP, phosphate, proton, and water"
        )
    formulas = _composition(model, composition)
    roles = {
        atp: Species(C * 10 + H * 12 + N * 5 + O * 13 + P * 3, -4),
        adp: Species(C * 10 + H * 12 + N * 5 + O * 10 + P * 2, -3),
        phosphate: Species(H + O * 4 + P, -2),
        proton: Species(H, 1),
        water: Species(H * 2 + O),
    }
    check_balance(model, composition)
    for name, expected in roles.items():
        entry = _known_species(name, formulas)
        if entry.structure != expected.structure or entry.charge != expected.charge:
            raise ChemError(f"give {name!r} the formula and charge {expected} for ATP hydrolysis")
    internal = _internal_columns(model)
    probe = {atp: -1, water: -1, adp: 1, phosphate: 1, proton: 1}
    # Exchanges have flux zero. The appended probe is irreversible like every internal column.
    value, point = _unit_optimum(
        (
            (*(row[index] for index in internal), probe.get(name, 0))
            for name, row in zip(model.species, model.stoichiometry, strict=True)
        ),
        len(internal) + 1,
    )
    if value:
        fluxes = ", ".join(
            f"reaction {index + 1}: {flux}"
            for index, flux in zip(internal, point[:-1], strict=True)
            if flux
        )
        raise ChemError(
            f"ATP-generating cycle with every exchange closed (hydrolysis flux {value}; {fluxes})"
        )
    return True


def _reachable(edges: Mapping[Complex, set[Complex]], start: Complex) -> set[Complex]:
    reached = {start}
    waiting = [start]
    while waiting:
        new = edges.get(waiting.pop(), set()) - reached
        reached.update(new)
        waiting.extend(new)
    return reached


def network(
    reactions: Iterable[tuple[Mapping[str, int], Mapping[str, int]] | Exchange],
    *,
    medium: Medium | None = None,
    composition: Mapping[str, Species] | None = None,
    gene_rules: Mapping[int, GeneRule] | None = None,
    objective: Mapping[int | str, int | Fraction] | None = None,
) -> ReactionNetwork:
    """Build a formal or composition-checked network with optional exchange bounds."""
    if medium is not None and not isinstance(medium, Medium):
        raise ChemError("write the network medium with medium()")
    pairs: list[tuple[dict[str, int], dict[str, int]]] = []
    names: set[str] = set()
    columns: list[tuple[int, Exchange]] = []
    medium_exchanges = () if medium is None else medium.exchanges
    for pair in chain(reactions, medium_exchanges):
        if isinstance(pair, Exchange):
            columns.append((len(pairs), pair))
            names.add(pair.species)
            pairs.append(({pair.species: 1}, {}))
            continue
        if not isinstance(pair, tuple) or len(pair) != 2:
            raise ChemError("write each reaction as a pair of reactant and product maps")
        for side in pair:
            if not isinstance(side, Mapping):
                raise ChemError("each reaction side is a map of species to coefficients")
            for species, count in side.items():
                if type(species) is not str or not species.strip():
                    raise ChemError("give each formal species a name")
                if type(count) is not int or count <= 0:
                    raise ChemError("a stoichiometric coefficient must be a positive whole number")
                names.add(species)
        if pair[0] == pair[1]:
            raise ChemError("a reaction must change its complex")
        pairs.append((dict(pair[0]), dict(pair[1])))
    if not pairs:
        raise ChemError("a network needs at least one reaction")

    if medium is not None and len(columns) != len(medium_exchanges):
        raise ChemError("put all exchanges in the medium when supplying a named medium")
    _check_exchanges(item for _, item in columns)
    if columns or medium is not None or composition is not None:
        _check_internal_reactions(pairs, columns, names, composition)
    order = tuple(sorted(names))
    model = ReactionNetwork(
        order,
        tuple(
            (
                tuple(left.get(name, 0) for name in order),
                tuple(right.get(name, 0) for name in order),
            )
            for left, right in pairs
        ),
        tuple(columns),
        medium,
        None if composition is None else tuple(composition[name] for name in order),
    )
    check_network_certificate(model.certificate)
    rules = _checked_gene_rules(gene_rules, len(_internal_columns(model)))
    if objective is not None and not isinstance(objective, Mapping):
        raise ChemError("give the objective as a map of flux coordinates to exact coefficients")
    terms = tuple((key, _flux_coefficient(value)) for key, value in (objective or {}).items())
    if objective is not None and not any(value for _, value in terms):
        raise ChemError("give a nonzero objective")
    ordinary = len(_internal_columns(model))
    for key, _ in terms:
        if not ((type(key) is int and 0 <= key < ordinary) or (type(key) is str and key in names)):
            raise ChemError("name a zero-based ordinary reaction index or an exchange species")
    return replace(
        model,
        gene_rules=rules,
        objective=terms,
        genes=frozenset(gene for _, rule in rules for part in rule for gene in part),
    )


def _checked_gene_rules(
    rules: Mapping[int, GeneRule] | None,
    width: int,
) -> tuple[tuple[int, GeneRule], ...]:
    if rules is None:
        return ()
    if not isinstance(rules, Mapping):
        raise ChemError("give gene_rules as a map from ordinary reaction indices to alternatives")
    for index, rule in rules.items():
        if type(index) is not int or not 0 <= index < width:
            raise ChemError("gene_rules uses zero-based indices of ordinary reactions")
        if (
            type(rule) is not tuple
            or not rule
            or any(
                type(part) is not tuple
                or not part
                or any(type(gene) is not str or not gene.strip() for gene in part)
                for part in rule
            )
        ):
            raise ChemError('give alternatives of required genes, such as (("a", "b"), ("c",))')
    return tuple(sorted(rules.items()))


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


def _check_internal_reactions(
    pairs: Sequence[tuple[dict[str, int], dict[str, int]]],
    columns: Sequence[tuple[int, Exchange]],
    names: set[str],
    composition: Mapping[str, Species] | None,
) -> None:
    if composition is not None:
        if not isinstance(composition, Mapping):
            raise ChemError("give composition as a map of species names to molecules or ions")
        if unused := composition.keys() - names:
            raise ChemError(f"species {sorted(unused, key=repr)!r} are neither used nor exchanged")
        for name in sorted(names):
            _known_species(name, composition)
    exchange_indices = {index for index, _ in columns}
    produced: set[str] = set()
    consumed: set[str] = set()
    for index, (left, right) in enumerate(pairs):
        if index in exchange_indices:
            continue
        if not left or not right:
            raise ChemError("only exchange() may give a one-sided reaction in this network")
        _balance_reaction(index, left, right, composition or {})
        produced.update(name for name in right if right[name] > left.get(name, 0))
        consumed.update(name for name in left if left[name] > right.get(name, 0))
    exchanged = {item.species for _, item in columns}
    if orphaned := consumed - produced - exchanged:
        species = ", ".join(sorted(orphaned))
        raise ChemError(
            f"{species} is only consumed; produce it in a reaction or declare an exchange"
        )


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


def _internal_matrix(model: ReactionNetwork) -> list[list[int]]:
    columns = _internal_columns(model)
    return [[row[index] for index in columns] for row in model.stoichiometry]


def _solve_equations(
    columns: Sequence[Sequence[Fraction]], target: Sequence[Fraction]
) -> list[Fraction] | None:
    return solve_nonnegative(_encode(columns), _encode([target])[0], [False] * len(columns))


def _basis_row(length: int, index: int) -> tuple[Fraction, ...]:
    return tuple(Fraction(i == index) for i in range(length))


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


def _flux_coefficient(value: int | Fraction) -> Fraction:
    if type(value) not in (int, Fraction):
        raise ChemError("give exact rational flux coefficients")
    return Fraction(value)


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
