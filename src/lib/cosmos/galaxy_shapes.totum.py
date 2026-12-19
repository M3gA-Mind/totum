"""Sérsic surface brightness and the light enclosed by a circular aperture.

A Sérsic profile is an empirical model for the main body of an elliptical galaxy or a bulge.
Its central extrapolation can miss a core or excess light, and the outermost photometry can
be affected by sky subtraction. Here the index is an exact rational from 1 to 20. The light
integrals describe circular isophotes and extrapolate the model to zero and infinity.
The photometry check uses held-out rows from M 87 and NGC 4478.
"""

from math import factorial as _factorial

from totum import *
from totum.units import as_quantity

_HALF = exact("1/2")
_LENGTH = quantity("1 m")
_BRIGHTNESS = quantity("1 W m^-2")
_MAG_FACTOR = exact("5/2")


def _index(n):
    value = as_quantity(n)
    if value is None or any(value.dimension) or value.error or not 1 <= value.value <= 20:
        raise ChemError("the Sérsic index must be an exact dimensionless number from 1 to 20")
    return value


def _scalar(value, name, unit=1):
    number = as_quantity(value)
    if number is None or number.dimension != as_quantity(unit).dimension:
        raise ChemError(f"{name} must be a number in units of {unit}")
    return number


def _positive(value, name, unit=1):
    number = _scalar(value, name, unit)
    if number.least <= 0:
        raise ChemError(f"{name} must be above zero")
    return number


def _power(value, exponent):
    return exp(exponent * log(value))


def half_light_constant(n):
    """Enclose the unique b with lower_gamma(2n, b) equal to half of gamma(2n)."""
    return gamma_median(2 * _index(n))


def profile_magnitude(n, radius, half_radius, edge_magnitude):
    """Surface brightness in mag per square arcsecond at a positive angular radius.

    Both radii are numbers in the same angular unit. The magnitude at the half-light radius
    is edge_magnitude. The factor 2.5 / log(10) converts the natural exponential to magnitudes.
    """
    index = _index(n)
    radius = _positive(radius, "radius")
    half_radius = _positive(half_radius, "half-light radius")
    edge = _scalar(edge_magnitude, "brightness at the half-light radius")
    b = gamma_median(2 * index)
    return edge + _MAG_FACTOR * b / log(10) * (_power(radius / half_radius, 1 / index) - 1)


def profile_light(n, radius, half_radius, edge_light):
    """Brightness of the circular profile, given radii in metres and edge light in W m^-2."""
    index = _index(n)
    radius = _positive(radius, "radius", _LENGTH)
    half_radius = _positive(half_radius, "half-light radius", _LENGTH)
    edge = _positive(edge_light, "light per area at the half-light radius", _BRIGHTNESS)
    b = gamma_median(2 * index)
    return edge * exp(-b * (_power(radius / half_radius, 1 / index) - 1))


def light_inside(n, radius):
    """Share of total light inside a radius given in units of the half-light radius.

    For y = b * radius**(1/n), substitution in the circular area integral gives
    lower_gamma(2n, y) / gamma(2n). The integrand is strictly positive away from zero,
    so y = b, equivalently radius = 1, is the unique half-light radius.
    """
    index = _index(n)
    radius = _positive(radius, "radius")
    b = gamma_median(2 * index)
    return lower_gamma(2 * index, b * _power(radius, 1 / index)) / gamma(2 * index)


def total_light(n, edge_light, half_radius):
    """Enclose the total light in watts, given brightness in W m^-2 and a radius in metres.

    Integrate the circular rings of the profile out to infinity. With y = b*(r/Re)**(1/n),
    the ring integral becomes 2*pi*n*Ie*Re**2*exp(b)*b**(-2n) times the integral of
    y**(2n-1)*exp(-y). Its value from zero to infinity is gamma(2n).
    """
    index = _index(n)
    edge = _positive(edge_light, "light per area at the half-light radius", _BRIGHTNESS)
    half_radius = _positive(half_radius, "half-light radius", _LENGTH)
    b = gamma_median(2 * index)
    return 2 * pi * index * edge * half_radius**2 * exp(b) * gamma(2 * index) / _power(b, 2 * index)


def _profile_range(n, radius, half_radius, edge_magnitude, magnitude):
    """The index is an exact dimensionless number from 1 to 20, both radii are positive numbers in the same angular unit, and both magnitudes are dimensionless numbers."""
    try:
        _index(n)
        _positive(radius, "radius")
        _positive(half_radius, "half-light radius")
        _scalar(edge_magnitude, "edge magnitude")
        _scalar(magnitude, "observed magnitude")
    except ChemError:
        return False
    return True


@law(when=_profile_range)
def sersic_law(n, radius, half_radius, edge_magnitude, magnitude):
    """Test whether a magnitude agrees with a Sérsic profile within the supplied bounds.

    The index is an exact dimensionless number from 1 to 20, both radii are positive numbers
    in the same angular unit, and both magnitudes are dimensionless numbers. This is an
    empirical fit. The physical range depends on the galaxy and the quality of the photometry.
    """
    return agrees(profile_magnitude(n, radius, half_radius, edge_magnitude), magnitude)


@theorem
def circular_rings_give_the_gamma_integrand():
    """Change from radius r = Re exp(ns) to y = b exp(s), for the entire model.

    Positive n and b make the map increasing, with endpoints 0 and infinity as s runs
    over the real line. The equations check the Jacobians and the transformed integrand.
    In dy the density is proportional to y**(2n-1)*exp(-y); here the identity is written
    in ds, absorbing the factor y from dy/ds. Integrating to b gives half the area by
    the defining equation for b, and integrating to infinity gives the complete gamma.
    """
    n, b, s, re, ie = (unknown(name) for name in ("n", "b", "s", "Re", "Ie"))
    with given(n > 0, b > 0, re > 0, ie > 0):
        r = re * exp(n * s)
        y = b * exp(s)
        light = ie * exp(b - y)
        shift = 2 * n * log(b)
        return (
            show(partial(y, s) == y)
            and show(partial(r, s) == n * r)
            and show(exp(n * s)**2 == exp(2 * n * s))
            and show(light == ie * exp(b) * exp(-y))
            and show(exp(2 * n * s) * exp(-y) == exp(2 * n * s - y))
            and show(exp(shift) * exp(2 * n * s - y) == exp(shift + 2 * n * s - y))
        )


@theorem
def the_half_light_endpoint_is_unique():
    """The gamma endpoint equals b at r = Re, and is below or above b on either side."""
    n, b, s, re = (unknown(name) for name in ("n", "b", "s", "Re"))
    with given(n > 0, b > 0, re > 0):
        r, y = re * exp(n * s), b * exp(s)
        with given(s == 0):
            at = show(r == re) and show(y == b)
        with given(s < 0):
            inside = show(r < re) and show(y < b)
        with given(s > 0):
            outside = show(r > re) and show(y > b)
        return at and inside and outside


@theorem
def the_exponential_disc_and_de_vaucouleurs_profiles():
    """In the coordinate x = (r/Re)^(1/n), the n = 1 and n = 4 profiles have their usual forms.

    For the exponential disc r/Re is x; for de Vaucouleurs r/Re is x**4. The same theorem
    checks the finite-area antiderivatives for gamma shapes 2 and 8. The antiderivatives
    vanish at infinity because each is a polynomial times exp(-y).
    """
    s, y, b, edge = (unknown(name) for name in ("s", "y", "b", "Ie"))
    with given(b > 0, edge > 0):
        x = exp(s)
        profile = edge * exp(-b * (x - 1))
        disc = edge * exp(b - b * x)
        return (
            show(profile == disc)
            and show(log(x) == s)
            and show(exp(2 * s) == x**2)
            and show(exp(4 * s) == exp(2 * s)**2)
            and all(
                show(
                    partial(-exp(-y) * sum(y**k / _factorial(k) for k in range(shape)), y)
                    == y ** (shape - 1) * exp(-y) / _factorial(shape - 1)
                )
                for shape in (2, 8)
            )
        )


@theorem
def sersic_magnitudes_have_a_checked_range():
    """At the half-light radius the brightness is Ie for a noninteger index."""
    n = exact("7/3")
    return sersic_law(n, 3, 3, 20, 20) and not sersic_law.applies(n, 0, 3, 20, 20)


_PAPER = source(
    "virgo-photometry",
    "Kormendy et al., ApJS 182, 216, Table 3, V-band major-axis composite surface photometry",
    year=2009,
    doi="10.26093/cds.vizier.21820216",
)
_PHOTOMETRY = read_csv_table("galaxy_shapes.csv", _PAPER)
# Compare the tabulated magnitudes, to an absolute residual threshold taken from section 6.
# The (0) CSV suffix records the citation on the printed central values. The 0.1 mag is
# a test threshold from the paper's outer-profile accuracy estimate, not a per-row error.
_RESIDUAL_LIMIT = exact("0.1")


def _holdout(name, inner, outer):
    """Fit first, upper middle and last in the calibration window; return all other residuals."""
    rows = [
        (row["radius"], row["V magnitude"])
        for row in _PHOTOMETRY.rows()
        if row["galaxy"] == name
    ]
    window = [row for row in rows if inner <= row[0] <= outer]
    chosen = (window[0], window[len(window) // 2], window[-1])
    (r1, m1), (r2, m2), (r3, m3) = [(r.value, m.value) for r, m in chosen]

    def coefficients(n):
        x1, x3 = _power(r1, 1 / n), _power(r3, 1 / n)
        slope = (m3 - m1) / (x3 - x1)
        return m1 - slope * x1, slope

    def mismatch(n):
        offset, slope = coefficients(n)
        return offset + slope * _power(r2, 1 / n) - m2

    # In magnitudes the Sérsic curve is A + C r**(1/n). At each n use the two
    # ends for A and C, then bisect the sign change of the middle point.
    low, high = exact(1), exact(20)
    if not mismatch(low) < 0 < mismatch(high):
        raise ChemError("the calibration magnitudes do not bracket a Sérsic index from 1 to 20")
    for _ in range(36):
        mid = (low + high) / 2
        if mismatch(mid) < 0:
            low = mid
        else:
            high = mid
    offset, slope = coefficients((low + high) / 2)

    @fit(using=tuple(cell for row in chosen for cell in row))
    def prediction(radius):
        """Sérsic magnitude in A + C r**(1/n) form, calibrated on three rows."""
        return offset + slope * _power(radius, 2 / (low + high))

    return [
        (radius.value, prediction(radius) - observed)
        for radius, observed in rows
        if radius.value not in (r1, r2, r3)
    ]


def _misses(residuals):
    """List every radius and the sign of the residual outside the stated limit."""
    return [
        (radius, 1 if gap > _RESIDUAL_LIMIT else -1)
        for radius, gap in residuals
        if not abs(gap) <= _RESIDUAL_LIMIT
    ]
