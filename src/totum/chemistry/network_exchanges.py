"""Boundary columns of a reaction network: exact uptake and secretion limits.

An `Exchange` caps how fast one species may enter or leave a network. A `Medium` names a
group of them. All limits are exact fluxes in mol/s or mol/kg/s, never measured or inexact.
"""

from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction

from totum.errors import ChemError
from totum.numbers.unit_parsing import quantity
from totum.numbers.units import Quantity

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


def _flux_coefficient(value: int | Fraction) -> Fraction:
    if type(value) not in (int, Fraction):
        raise ChemError("give exact rational flux coefficients")
    return Fraction(value)
