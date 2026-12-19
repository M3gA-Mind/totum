"""Formal reaction networks with exact stoichiometry and mass-action rates."""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from totum.certificates import check_network_certificate
from totum.errors import ChemError
from totum.prover import Unknown, _alone, _formula, _is_ordinary_name
from totum.solver import _reduce

Complex = tuple[int, ...]


@dataclass(frozen=True)
class ReactionNetwork:
    """Directed reactions between complexes, written in a common species order."""

    species: tuple[str, ...]
    reactions: tuple[tuple[Complex, Complex], ...]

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
        return {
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
        pivots = _reduce(rows)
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


def _reachable(edges: Mapping[Complex, set[Complex]], start: Complex) -> set[Complex]:
    reached = {start}
    waiting = [start]
    while waiting:
        new = edges.get(waiting.pop(), set()) - reached
        reached.update(new)
        waiting.extend(new)
    return reached


def network(
    reactions: Iterable[tuple[Mapping[str, int], Mapping[str, int]]],
) -> ReactionNetwork:
    """Write reactions as pairs of species-to-coefficient maps, using names as formal species."""
    pairs = []
    names = set()
    for pair in reactions:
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
    )
    check_network_certificate(model.certificate)
    return model
