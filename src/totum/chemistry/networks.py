"""Reaction networks with exact stoichiometry, composition, and gene rules.

`network` builds a `ReactionNetwork` from reactions between named species: its stoichiometric
matrix, conserved pools, deficiency, and mass-action rates. With composition, internal
reactions are checked for atom and charge balance (`check_balance`, `no_atp_cycle`), and
`consistent` gives strictly positive conserved weights. Exchange bounds, flux bounds,
production proofs, and knockouts live in `network_exchanges`, `network_fluxes`,
`network_production`, and `network_knockouts`.
"""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from fractions import Fraction
from itertools import chain
from typing import Any

from totum.algebra.linear_programs import Constraint, _certified_optimum
from totum.certificates import check_network_certificate
from totum.chemistry.atoms import C, H, N, O, P
from totum.chemistry.network_exchanges import (
    Exchange,
    Medium,
    _check_exchanges,
    _flux_coefficient,
)
from totum.chemistry.solver import _reduce
from totum.chemistry.species import Mixture, Species, Structure, differences
from totum.errors import ChemError
from totum.prover import Unknown, _alone, _formula, _is_ordinary_name

Complex = tuple[int, ...]
GeneRule = tuple[tuple[str, ...], ...]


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


def _internal_matrix(model: ReactionNetwork) -> list[list[int]]:
    columns = _internal_columns(model)
    return [[row[index] for index in columns] for row in model.stoichiometry]
