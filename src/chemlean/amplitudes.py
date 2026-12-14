"""Complex amplitudes, whose squared size is a chance. Quantum mechanics is built on them."""

from dataclasses import dataclass
from fractions import Fraction

from chemlean.errors import ChemError
from chemlean.functions import cos, sin
from chemlean.units import OwnArithmetic, Quantity, as_quantity


@dataclass(frozen=True, eq=False)
class Amplitude:
    """A complex number `re + i im`. Both parts may carry a unit and an error."""

    re: Quantity
    im: Quantity

    @property
    def conjugate(self) -> "Amplitude":
        """The same amplitude with its phase reversed."""
        return Amplitude(self.re, -self.im)

    @property
    def probability(self) -> Quantity:
        """The squared size: the chance of the outcome this amplitude is for (Born rule)."""
        return self.re**2 + self.im**2

    def __add__(self, other: object) -> "Amplitude":
        if isinstance(other, OwnArithmetic):
            return NotImplemented
        value = _as_amplitude(other)
        if value is None:
            return NotImplemented
        return Amplitude(self.re + value.re, self.im + value.im)

    def __radd__(self, other: object) -> "Amplitude":
        # `sum` starts from a plain 0, which adds nothing to any kind of amplitude.
        return self if isinstance(other, int) and other == 0 else self + other

    def __neg__(self) -> "Amplitude":
        return Amplitude(-self.re, -self.im)

    def __sub__(self, other: object) -> "Amplitude":
        if isinstance(other, OwnArithmetic):
            return NotImplemented
        value = _as_amplitude(other)
        return NotImplemented if value is None else self + -value

    def __rsub__(self, other: object) -> "Amplitude":
        return -self + other

    def __mul__(self, other: object) -> "Amplitude":
        if isinstance(other, OwnArithmetic):
            return NotImplemented
        value = _as_amplitude(other)
        if value is None:
            return NotImplemented
        return Amplitude(
            self.re * value.re - self.im * value.im, self.re * value.im + self.im * value.re
        )

    __rmul__ = __mul__

    def __truediv__(self, other: object) -> "Amplitude":
        if isinstance(other, OwnArithmetic):
            return NotImplemented
        if isinstance(other, Amplitude):
            return self * other.conjugate / other.probability
        size = as_quantity(other)
        return NotImplemented if size is None else Amplitude(self.re / size, self.im / size)

    def __rtruediv__(self, other: object) -> "Amplitude":
        value = _as_amplitude(other)
        return NotImplemented if value is None else value / self

    def __eq__(self, other: object) -> bool:
        if isinstance(other, OwnArithmetic):
            return NotImplemented
        value = _as_amplitude(other)
        if value is None:
            raise ChemError(f"cannot compare: {other!r} is not an exact number or amplitude")
        return self.re == value.re and self.im == value.im

    def __hash__(self) -> int:
        # Without an imaginary part it equals its real part, so it must hash like that.
        if not self.im.value and not self.im.error:
            return hash(self.re)
        return hash((self.re, self.im))

    def __str__(self) -> str:
        return f"({self.re}) + i ({self.im})"


def _as_amplitude(value: object) -> Amplitude | None:
    if isinstance(value, Amplitude):
        return value
    real = as_quantity(value)
    return None if real is None else Amplitude(real, real * 0)


def amplitude(re: int | Fraction | Quantity, im: int | Fraction | Quantity = 0) -> Amplitude:
    """Write a complex amplitude, such as `amplitude(0, 1)` for the imaginary unit."""
    real, imaginary = as_quantity(re), as_quantity(im)
    if real is None or imaginary is None:
        raise ChemError(f"cannot use {(re, im)!r} as an amplitude: write two exact numbers")
    if isinstance(im, int) and im == 0:
        imaginary = real * 0
    if real.dimension != imaginary.dimension:
        raise ChemError(f"the two parts of an amplitude need the same unit: {real}, {imaginary}")
    return Amplitude(real, imaginary)


def phase(angle: object) -> Amplitude:
    """The amplitude of size one at an angle in radians, e^(i angle)."""
    real, imaginary = cos(angle), sin(angle)
    if not isinstance(real, Quantity) or not isinstance(imaginary, Quantity):
        raise ChemError(f"`phase` takes an angle in radians that is a number, and not {angle!r}")
    return Amplitude(real, imaginary)
