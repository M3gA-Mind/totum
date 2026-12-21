"""Bound the outgoing Wronskian of an exact real, finite radial shell potential.

`shell_pole` certifies exactly one simple outgoing pole in a box of dimensionless k, using
the Newton image of `box_roots.py`. `shell_fraction` encloses the elastic partial cross section and
`shell_isolated_window` checks the clearance around a pole.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from totum.algebra.box_roots import Interval, _enclosed_root, _newton_image
from totum.errors import ChemError
from totum.numbers.amplitudes import Amplitude, amplitude, phase
from totum.numbers.dimensions import _NONE
from totum.numbers.functions import exp, sqrt
from totum.numbers.units import Quantity

_Box = tuple[Interval, Interval]
_Layers = tuple[tuple[Fraction, Fraction], ...]
_Scalar = int | Fraction | Amplitude
_ZERO, _ONE, _I = amplitude(0), amplitude(1), amplitude(0, 1)
_TAIL = Fraction(1, 10**32)


def _rational(value: object, what: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise ChemError(f"{what} must be an exact rational number without a unit")
    return Fraction(value)


def _pairs(value: object, what: str) -> list[tuple[object, object]]:
    if not isinstance(value, (list, tuple)) or not value:
        raise ChemError(f"{what} must be a nonempty list or tuple of pairs")
    pairs = []
    for pair in value:
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ChemError(f"each entry in {what} must be a pair")
        pairs.append((pair[0], pair[1]))
    return pairs


def _layers(shells: object, orbital: object) -> tuple[_Layers, int]:
    if type(orbital) is not int or orbital < 0:
        raise ChemError("the orbital must be a nonnegative integer")
    result = tuple(
        (_rational(r, "each shell radius"), _rational(v, "each shell potential"))
        for r, v in _pairs(shells, "the shells")
    )
    previous = Fraction()
    for radius, _ in result:
        if radius <= previous:
            raise ChemError("shell radii must be positive and strictly increasing")
        previous = radius
    return result, orbital


def _norm(z: Amplitude) -> Fraction:
    return sum((max(abs(x.least), abs(x.most)) for x in (z.re, z.im)), Fraction())


def _interval(q: Quantity) -> Interval:
    return q.least, q.most


def _bounded(low: Fraction, high: Fraction) -> Quantity:
    return Quantity.bounded((low + high) / 2, _NONE, (high - low) / 2)


def _pad(z: Amplitude, error: Fraction) -> Amplitude:
    return amplitude(*(_bounded(x.least - error, x.most + error) for x in (z.re, z.im)))


@dataclass(frozen=True)
class _Jet:
    value: Amplitude
    slope: Amplitude = _ZERO

    def __add__(self, other: _Jet) -> _Jet:
        return _Jet(self.value + other.value, self.slope + other.slope)

    def __sub__(self, other: _Jet) -> _Jet:
        return _Jet(self.value - other.value, self.slope - other.slope)

    def __mul__(self, other: _Jet) -> _Jet:
        return _Jet(self.value * other.value, self.slope * other.value + self.value * other.slope)

    def scale(self, scalar: _Scalar) -> _Jet:
        return _Jet(self.value * scalar, self.slope * scalar)

    def norm(self) -> Fraction:
        return _norm(self.value) + _norm(self.slope)

    def pad(self, error: Fraction) -> _Jet:
        return _Jet(_pad(self.value, error), _pad(self.slope, error))


_ON = _Jet(_ONE)
_OFF = _Jet(_ZERO)


def _regular(q: _Jet, radius: Fraction, orbital: int) -> tuple[_Jet, _Jet]:
    # At the first edge use u/radius^(l+1), with the same normalization for u'.
    # The Frobenius coefficients of v = u/r^(l+1) obey
    # a_n = -q a_(n-1) / (2n(2n+2l+1)), when r is in units of this radius.
    term = value = _ON
    slope = _ON.scale(orbital + 1)
    size = q.norm()
    for n in range(1, 513):
        term = (term * q).scale(Fraction(-1, 2 * n * (2 * n + 2 * orbital + 1)))
        value = value + term
        slope = slope + term.scale(orbital + 1 + 2 * n)
        ratio = size / (2 * (n + 1) * (2 * n + 2 * orbital + 3))
        # Bound the omitted value and slope by a geometric series. The
        # derivative weights grow by at most a factor of 2 at each term.
        tail = term.norm() * (orbital + 1 + 2 * n) * 4 * ratio
        if ratio <= Fraction(1, 4) and tail <= _TAIL:
            return value.pad(tail), slope.pad(tail).scale(1 / radius)
    raise ChemError("cannot bound the regular shell series within 512 terms")


def _flat(q: _Jet, h: Fraction, u: _Jet, slope: _Jet) -> tuple[_Jet, _Jet]:
    # cos(sqrt(q)) and sinc(sqrt(q)) are entire in q = h²(k² - V).
    c = s = ct = st = _ON
    size = q.norm()
    for n in range(1, 513):
        ct = (ct * q).scale(Fraction(-1, (2 * n - 1) * 2 * n))
        st = (st * q).scale(Fraction(-1, 2 * n * (2 * n + 1)))
        c, s = c + ct, s + st
        ratio = size / ((2 * n + 1) * (2 * n + 2))
        tail = max(ct.norm(), st.norm()) * 2 * ratio
        if ratio <= Fraction(1, 2) and tail <= _TAIL:
            c, s = c.pad(tail), s.pad(tail)
            return c * u + (s * slope).scale(h), c * slope - (q * s * u).scale(1 / h)
    raise ChemError("cannot bound the flat shell series within 512 terms")


def _curved(
    q: _Jet, d: Fraction, h: Fraction, angular: int, u: _Jet, slope: _Jet
) -> tuple[_Jet, _Jet]:
    # Expand in t = (r-a)/h. The differential equation becomes
    # (1+d t)^2 u_tt = (l(l+1)d² - q(1+d t)^2)u, d=h/a.
    # Keep four coefficients, with zeros for negative indices.
    a, b, c, e = _OFF, _OFF, u, slope.scale(h)
    value, tangent = c + e, e
    size = q.norm()
    for n in range(512):
        denominator = (n + 1) * (n + 2)
        rhs = c.scale(angular * d**2) - q * (c + b.scale(2 * d) + a.scale(d**2))
        term = (
            rhs.scale(Fraction(1, denominator))
            - e.scale(2 * d * Fraction(n, n + 2))
            - c.scale(d**2 * Fraction(n * (n - 1), denominator))
        )
        a, b, c, e = b, c, e, term
        value, tangent = value + term, tangent + term.scale(n + 2)
        # A geometric envelope |a_(m+j)| <= M / 2^j for m=n+2.
        # Apply the absolute recurrence at every later index using the
        # current (smaller) denominator and the four preceding bounds.
        ratio = (
            4 * d
            + 4 * d**2
            + (4 * (angular * d**2 + size) + 16 * d * size + 16 * d**2 * size) / denominator
        )
        if ratio <= 1:
            bound = max(e.norm(), c.norm() / 2, b.norm() / 4, a.norm() / 8)
            if (tail := bound * (n + 4)) <= _TAIL:
                return value.pad(bound), tangent.pad(tail).scale(1 / h)
    raise ChemError("cannot bound the curved shell series within 512 terms")


def _propagate(k: _Jet, shells: _Layers, orbital: int) -> tuple[_Jet, _Jet]:
    k2 = k * k
    radius, height = shells[0]
    u, slope = _regular((k2 - _ON.scale(height)).scale(radius**2), radius, orbital)
    for edge, height in shells[1:]:
        q = k2 - _ON.scale(height)
        if not orbital:
            h = edge - radius
            u, slope = _flat(q.scale(h**2), h, u, slope)
        else:
            # Stay well inside the disc of analyticity about each positive radius.
            for _ in range(1024):
                if radius == edge:
                    break
                h = min(edge - radius, radius / 16)
                u, slope = _curved(q.scale(h**2), h / radius, h, orbital * (orbital + 1), u, slope)
                radius += h
            else:
                raise ChemError("a shell needs more than 1024 Taylor steps")
        radius = edge
    return u, slope


def _wronskian(z: Amplitude, shells: _Layers, orbital: int) -> _Jet:
    k = _Jet(z, _ONE)
    radius = shells[-1][0]
    u, slope = _propagate(k, shells, orbital)
    # Outgoing reduced Hankel wave = exp(ikr) P_l(kr), omitting a constant
    # phase. P_l = sum_m i^m (l+m)! / (m! (l-m)! (2kr)^m).
    # Multiply by (kr)^l to avoid dividing by k. p_r differentiates the
    # original polynomial in 1/r, with that same multiplier.
    x = k.scale(radius)
    p, p_r, power = _OFF, _OFF, _ON
    coefficient = _ONE
    for m in range(orbital, -1, -1):
        # Use the coefficient relative to the m=l term. Restore the phase
        # of that term, i^l, so the free representation has its usual phase.
        term = power.scale(coefficient)
        p = p + term
        p_r = p_r - term.scale(m / radius)
        power = power * x
        if m:
            coefficient = coefficient * (-_I) * Fraction(2 * m, (orbital + m) * (orbital - m + 1))
    # i^(-l) normalizes the S=conj(F)/F convention, and cancels the
    # initial i^l factored out of all the coefficients above.
    return slope * p - u * (p_r + (k * p).scale(_I))


def _point(box: _Box) -> Amplitude:
    return amplitude(*(_bounded(low, high) for low, high in box))


def _newton_data(
    value: Amplitude, derivative: Amplitude, inverse: Amplitude
) -> tuple[
    tuple[Interval, Interval],
    tuple[tuple[Interval, Interval], tuple[Interval, Interval]],
    tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]],
]:
    real, imag = _interval(derivative.re), _interval(derivative.im)
    return (
        (_interval(value.re), _interval(value.im)),
        ((real, (-imag[1], -imag[0])), (imag, real)),
        ((inverse.re.value, -inverse.im.value), (inverse.im.value, inverse.re.value)),
    )


def _midpoint(box: _Box) -> Amplitude:
    return amplitude(*((low + high) / 2 for low, high in box))


def _inverse(z: Amplitude) -> Amplitude:
    return 1 / amplitude(z.re.value, z.im.value)


@dataclass(frozen=True)
class ShellPole:
    """One simple pole with bounded real and imaginary parts in dimensionless k."""

    k: Amplitude
    box: _Box
    shells: _Layers
    orbital: int

    @property
    def center(self) -> Quantity:
        """Real part of k², in units of hbar²/(2 mass length²)."""
        return self.k.re**2 - self.k.im**2

    @property
    def width(self) -> Quantity:
        """Minus twice the imaginary part of k², in the same energy units."""
        return -4 * self.k.re * self.k.im


def shell_pole(shells: object, orbital: object, box: object) -> ShellPole:
    """Certify exactly one simple outgoing pole in a closed box of dimensionless k.

    Shells are pairs of outer radius and signed potential, constant up to that radius.
    Radii increase from zero. The potential is zero beyond the last shell. The box is
    ((Re low, Re high), (Im low, Im high)) with Re k > -Im k > 0.
    Away from k=0, the exterior incoming and outgoing solutions have a nonzero
    Wronskian. The regular solution cannot match both, so the zero is a pole.

    The Krawczyk inclusion is exact interval arithmetic on enclosures of the Wronskian and
    its slope. Those enclosures rest on the bounds for the tails of the shell series, and
    those bounds are the trusted part. `certificates.check` does not replay a pole: the
    certificate checker holds no copy of the shell series, and the two share no Newton kernel.
    """
    layers, orbital_number = _layers(shells, orbital)
    ends = [
        (_rational(a, "each box end"), _rational(b, "each box end"))
        for a, b in _pairs(box, "the wave number box")
    ]
    if len(ends) != 2 or any(low >= high for low, high in ends):
        raise ChemError("the wave number box needs two increasing intervals")
    bounds = ends[0], ends[1]
    if not 0 < -bounds[1][1] < -bounds[1][0] < bounds[0][0]:
        raise ChemError("the entire wave number box must have Re k > -Im k > 0")
    value = _wronskian(_midpoint(bounds), layers, orbital_number)
    enclosure = _wronskian(_point(bounds), layers, orbital_number)
    if any(q.least > 0 or q.most < 0 for q in (enclosure.value.re, enclosure.value.im)):
        raise ChemError("the wave number box contains no pole")
    if value.slope.re.value == value.slope.im.value == 0:
        raise ChemError("cannot certify exactly one simple pole in the wave number box")
    inverse = _inverse(value.slope)
    image = _enclosed_root(bounds, *_newton_data(value.value, enclosure.slope, inverse))

    # The first strict inclusion proves uniqueness in the supplied box. Later
    # images only tighten the enclosure of that same known root.
    for _ in range(8):
        if max(b - a for a, b in image) <= Fraction(1, 10**20):
            break
        mid = _wronskian(_midpoint(image), layers, orbital_number)
        slopes = _wronskian(_point(image), layers, orbital_number).slope
        narrowed = _newton_image(image, *_newton_data(mid.value, slopes, inverse))
        image = (
            (max(image[0][0], narrowed[0][0]), min(image[0][1], narrowed[0][1])),
            (max(image[1][0], narrowed[1][0]), min(image[1][1], narrowed[1][1])),
        )
    return ShellPole(_point(image), bounds, layers, orbital_number)


def _jost(z: Amplitude, shells: _Layers, orbital: int) -> _Jet:
    radius = shells[-1][0]
    angle = z * radius
    wave = phase(angle.re) * exp(-angle.im)
    stripped = _wronskian(z, shells, orbital)
    return stripped * _Jet(wave, wave * _I * radius)


def shell_fraction(shells: object, orbital: object, k: object) -> Quantity:
    """Enclose the elastic partial cross section in units of the unitarity area."""
    layers, orbital_number = _layers(shells, orbital)
    real = _rational(k, "the incident wave number")
    if real <= 0:
        raise ChemError("the incident wave number must be positive")
    value = _jost(amplitude(real), layers, orbital_number).value
    return value.im**2 / value.probability


def _energy_span(center: Quantity, offset: Fraction) -> Interval:
    """Bounds on Re k for energies within `offset` of the center, taking the positive root."""
    low, high = center.least - offset, center.most + offset
    if low < 0:
        raise ChemError("the energy window reaches below zero, so it has no real wave number")
    return sqrt(low).least, sqrt(high).most


def shell_isolated_window(pole: ShellPole) -> bool:
    """Check two widths of clearance and a 1/20 background bound within one width."""
    center, width = pole.center, pole.width.most
    clearance_radius = Fraction(5, 2) * width
    if center.least <= clearance_radius:
        return False

    # In the disk |E-center| <= clearance_radius, Re(k)² = Re(E) + Im(k)²
    # and |Im(k)| = |Im(E)|/(2 Re(k)). Use the branch with positive Re(k).
    low = _energy_span(center, clearance_radius)[0]
    if low <= 0:
        return False
    y = clearance_radius / (2 * low)
    upper = sqrt(center.most + clearance_radius + y**2)
    clearance = _point(
        (
            (min(low, pole.k.re.least), max(upper.most, pole.k.re.most)),
            (min(-y, pole.k.im.least), y),
        )
    )
    slope = _wronskian(clearance, pole.shells, pole.orbital).slope
    # The mean of F' on any segment stays in its rectangular enclosure.
    # If zero is excluded, F is injective throughout the rectangle.
    if not any(q.most < 0 or q.least > 0 for q in (slope.re, slope.im)):
        return False

    low, high = _energy_span(center, width)
    real_band = _bounded(low, high)
    region = _point(
        ((min(low, pole.k.re.least), max(high, pole.k.re.most)), (pole.k.im.least, Fraction()))
    )
    slope = _jost(region, pole.shells, pole.orbital).slope
    # On the real axis let H(k) = F(k)/((k-k_p)(k+k_p)). The segment
    # average of F' is an enclosure of the divided difference F(k)/(k-k_p).
    # Then S/S_BW = conj(H)/H, so the cross section in units of its
    # unitarity area differs by at most |Im(H)|/|H|.
    background = slope / (pole.k + amplitude(real_band))
    real, imag = background.re, background.im
    real_min = max(real.least, -real.most)
    return real_min > 20 * max(abs(imag.least), abs(imag.most))
