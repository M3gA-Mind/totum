"""Readings that are not plain quantities: absolute temperatures and logarithmic levels.

`celsius` makes a `TemperaturePoint`, which cannot be added to another point. `ph` and
`decibels` make a `LogReading` from a bounded logarithm.
"""

from dataclasses import dataclass
from fractions import Fraction
from typing import overload

from totum.errors import ChemError
from totum.numbers.dimensions import _NONE
from totum.numbers.unit_parsing import parse_unit, quantity
from totum.numbers.units import OwnArithmetic, Quantity, as_quantity


@dataclass(frozen=True)
class TemperaturePoint(OwnArithmetic):
    """An absolute temperature point, held as kelvins from absolute zero.

    Use `celsius` to make one. A temperature difference remains an ordinary `Quantity` in K.
    Points may be subtracted or shifted by a temperature difference, but two points cannot be
    added.
    """

    _kelvin: Quantity

    @property
    def kelvin(self) -> Quantity:
        """The absolute temperature, in K, with its bound and provenance."""
        return self._kelvin

    def as_quantity(self) -> Quantity | None:
        """An absolute point is not a quantity that may enter ordinary arithmetic."""
        return None

    def agrees(self, other: object) -> bool | None:
        """Only temperature points can be compared for agreement."""
        return None

    def __add__(self, other: object) -> TemperaturePoint:
        if isinstance(other, TemperaturePoint):
            raise ChemError("cannot add two temperature points; add a temperature difference")
        delta = as_quantity(other)
        if delta is None or delta.dimension != self._kelvin.dimension:
            raise ChemError("a temperature point can only be shifted by a difference in K")
        return TemperaturePoint(self._kelvin + delta)

    __radd__ = __add__

    @overload
    def __sub__(self, other: TemperaturePoint, /) -> Quantity: ...

    @overload
    def __sub__(self, other: Quantity | int | Fraction, /) -> TemperaturePoint: ...

    def __sub__(self, other: object) -> TemperaturePoint | Quantity:
        if isinstance(other, TemperaturePoint):
            return self._kelvin - other._kelvin
        delta = as_quantity(other)
        if delta is None or delta.dimension != self._kelvin.dimension:
            raise ChemError("a temperature point can only subtract a difference in K")
        return TemperaturePoint(self._kelvin - delta)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, TemperaturePoint):
            return False
        return self._kelvin == other._kelvin

    def __lt__(self, other: object) -> bool:
        if not isinstance(other, TemperaturePoint):
            raise ChemError("temperature points can only be ordered against temperature points")
        return self._kelvin < other._kelvin

    def __str__(self) -> str:
        return f"{self._kelvin.show('K')} absolute"


@dataclass(frozen=True)
class LogReading:
    """A bounded logarithmic reading such as pH or a power ratio in dB.

    The reading is not a dimensionless `Quantity`: logarithmic scales have a reference and
    cannot be combined as ordinary linear numbers.
    """

    scale: str
    level: Quantity

    def __post_init__(self) -> None:
        if self.scale not in {"pH", "dB"} or any(self.level.dimension):
            raise ChemError(
                "a logarithmic reading needs the pH or dB scale and a plain-number level"
            )

    def __str__(self) -> str:
        return f"{self.level.show('')} {self.scale}"


def celsius(value: object) -> TemperaturePoint:
    """Make an absolute temperature point from an exact or bounded number of degrees Celsius.

    `value` is the Celsius coordinate as a plain number or a dimensionless `Quantity`. Its
    bound and measured sources are retained when it is shifted to kelvins. A `Quantity` in K is
    a temperature difference, not an absolute point.
    """
    coordinate = as_quantity(value)
    if coordinate is None or coordinate.dimension != _NONE:
        raise ChemError("celsius needs a plain number of degrees, not a quantity with units")
    kelvin = coordinate * parse_unit("K") + quantity("273.15 K")
    return TemperaturePoint(kelvin)


def _log10(value: Quantity) -> Quantity:
    """Take a base-ten log with an enclosure from the bounded natural logarithm."""
    from totum.numbers.functions import log

    return log(value) / log(10)


def ph(concentration: Quantity) -> LogReading:
    """Make pH from a positive hydrogen concentration in mol/L with bounded logarithms."""
    reference = parse_unit("mol/L")
    if not isinstance(concentration, Quantity) or concentration.dimension != reference.dimension:
        raise ChemError("pH needs a concentration in mol/L")
    ratio = concentration / reference
    return LogReading("pH", -_log10(ratio))


def decibels(power_ratio: Quantity) -> LogReading:
    """Make a power-ratio level in dB; dB = 10 log10(ratio), with a bounded logarithm."""
    if not isinstance(power_ratio, Quantity) or power_ratio.dimension != _NONE:
        raise ChemError("dB needs a dimensionless power ratio")
    return LogReading("dB", 10 * _log10(power_ratio))
