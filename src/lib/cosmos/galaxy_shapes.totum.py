"""Sérsic surface brightness and the light enclosed by a circular aperture.

A Sérsic profile is an empirical model for the main body of an elliptical galaxy or a bulge.
Its central extrapolation can miss a core or excess light, and the outermost photometry can
be affected by sky subtraction. Here the index is an exact rational from 1 to 20. The light
integrals describe circular isophotes and extrapolate the model to zero and infinity.
The photometry check uses held-out rows from M 87 and NGC 4478.

How many galaxies there are of each brightness follows Schechter's luminosity function: a power
of the luminosity, cut off by an exponential above a characteristic luminosity L*.
"""

from math import factorial as _factorial

from totum import *
from totum.numbers.units import as_quantity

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
    """The index is an exact dimensionless number from 1 to 20, both radii are positive
    numbers in the same angular unit, and both magnitudes are dimensionless numbers.
    """
    try:
        _index(n)
        _positive(radius, "radius")
        _positive(half_radius, "half-light radius")
        _scalar(edge_magnitude, "edge magnitude")
        _scalar(magnitude, "observed magnitude")
    except ChemError:
        return False
    return True


@law(
    when=_profile_range,
    fitted_on=(
        "the Sérsic profile (Graham and Driver 2005, doi:10.1071/AS05001), checked on "
        "held-out photometry rows of M 87 and NGC 4478"
    ),
)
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
        log_b = log(b)
        log_y = log_b + s
        shift = 2 * n * log_b
        # The 2*pi factor is common to both sides. Use the brightness factored
        # into its normalization and radial dependence when checking the ring.
        normalization = n * ie * re**2 * exp(b)
        return (
            show(y > 0)
            and show(partial(y, s) == y)
            and show(partial(r, s) == n * r)
            and show(exp(n * s) ** 2 == exp(2 * n * s))
            and show(light == ie * exp(b) * exp(-y))
            and show(
                r * partial(r, s) * ie * exp(b) * exp(-y)
                == normalization * exp(n * s) ** 2 * exp(-y)
            )
            and show(exp(2 * n * s) * exp(-y) == exp(2 * n * s - y))
            and show(exp(log_b) == b)
            and show(exp(log_y) == exp(log_b) * exp(s))
            and show(exp((2 * n - 1) * log_y) * exp(log_y) == exp(2 * n * log_y))
            and show(exp(2 * n * log_y) * exp(-y) == exp(shift + 2 * n * s - y))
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

    For the exponential disc r/Re is x; for de Vaucouleurs r/Re is x**4. The
    positive fourth root is x, since in the log-radius coordinate x = exp(s).
    """
    s, b, edge = (unknown(name) for name in ("s", "b", "Ie"))
    with given(b > 0, edge > 0):
        x = exp(s)
        profile = edge * exp(-b * (x - 1))
        disc = edge * exp(b - b * x)
        return (
            show(profile == disc)
            and show(log(x) == s)
            and show(exp(2 * s) == x**2)
            and show(exp(4 * s) == exp(2 * s) ** 2)
        )


def _whole_shape_integral(shape):
    y, upper = unknown("y"), unknown("upper")
    polynomial = sum(y**k / _factorial(k) for k in range(shape))
    tail = -exp(-y) * polynomial
    return (
        show(partial(tail, y) == y ** (shape - 1) * exp(-y) / _factorial(shape - 1))
        and show(
            integral(tail, [(y, 1)], y, 0, upper)
            == 1 - exp(-upper) * sum(upper**k / _factorial(k) for k in range(shape))
        )
        and show(integral(tail, [(y, 1)], y, 0, None) == 1)
    )


@theorem
def the_disc_and_de_vaucouleurs_have_closed_light_integrals():
    """Check the normalized finite and infinite integrals at shapes 2 and 8.

    Multiplying the checked integrals by (shape - 1)! recovers the lower
    and complete Gamma used in the circular aperture formula.
    """
    return _whole_shape_integral(2) and _whole_shape_integral(8)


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
    rows = sorted(
        ((row["radius"], row["V magnitude"]) for row in _PHOTOMETRY.rows if row["galaxy"] == name),
        key=lambda row: row[0].value,
    )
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
        gap = mismatch(mid)
        if gap.most < 0:
            low = mid
        elif gap.least > 0:
            high = mid
        else:
            raise ChemError("cannot settle the sign of the middle calibration residual")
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
    misses = []
    for radius, gap in residuals:
        if gap > _RESIDUAL_LIMIT:
            misses.append((radius, 1))
        elif gap < -_RESIDUAL_LIMIT:
            misses.append((radius, -1))
        elif not abs(gap) <= _RESIDUAL_LIMIT:
            raise ChemError(f"cannot classify the residual at radius {radius}")
    return misses


# Every missed radius, grouped by whether the curve predicts brighter or fainter light.
_M87_BRIGHT = """
0.017 0.044 0.088 0.176 0.220 0.264 0.308 0.352 0.396 0.440 0.484 0.548 0.604 0.660 0.727
0.795 0.867 0.950 1.038 1.147 1.254 1.365 1.515 1.669 1.825 1.998 2.196 2.419 2.640 2.835
3.218 3.823 4.546 5.413 6.092 7.118 7.780 8.610 9.441 10.304 11.552 12.322
"""
_M87_FAINT = """
61.094 67.531 72.277 77.179 84.918 93.972 1995.262 2443.700
"""
_NGC4478_BRIGHT = """
24.081 26.455 28.796 31.647 34.594 38.004 42.658 45.583 49.431 54.075 59.156
"""
_NGC4478_FAINT = """
0.011 0.023 0.046 0.068 0.091 0.114 0.137 0.160 0.182 0.205 0.228 0.251 0.274 0.296 0.319
0.342 0.376 0.422 0.456 0.490 0.543 0.639 0.752 0.884 1.040 1.138 1.224 1.431
"""


def _expected(bright, faint):
    return sorted(
        (exact(r), sign) for text, sign in ((bright, -1), (faint, 1)) for r in text.split()
    )


@theorem
def held_out_photometry_exposes_both_central_departures():
    """Test all non-calibration rows from Table 3 at the preselected 0.1 mag limit.

    M 87 meets the limit at 45 of 95 held-out radii and NGC 4478 at 33 of 72.
    Toward the centre the model predicts too much light for M 87 and too little
    for NGC 4478. The signed residuals and all missed radii are in the Sérsic coverage note.
    """
    m87 = _holdout("NGC4486", exact("19.971"), exact("1778.279"))
    ngc4478 = _holdout("NGC4478", exact("2.191"), exact("105.682"))
    return (
        len(m87) == 95
        and len(ngc4478) == 72
        and _misses(m87) == _expected(_M87_BRIGHT, _M87_FAINT)
        and _misses(ngc4478) == _expected(_NGC4478_BRIGHT, _NGC4478_FAINT)
    )


@theorem
def the_gamma_areas_enclose_half_the_light_for_whole_and_fractional_indices():
    """Check the numerical half-light enclosures for n = 1, 4 and 2.07."""
    return all(
        agrees(light_inside(n, 1), _HALF, within=exact("1e-15")) for n in (1, 4, exact("2.07"))
    )


# How many galaxies of each brightness (Schechter 1976). The number per unit volume and per unit
# luminosity is phi(L) = (phi* / L*) (L / L*)^alpha exp(-L / L*) (eq. 1): a power law below the
# characteristic luminosity L*, cut off sharply above it. Fitted to 184 bright nearby galaxies and
# to 13 rich clusters, both gave alpha = -1.24; the working values are alpha = -5/4, M*_B = -20.6
# and phi* = 0.005 per cubic megaparsec, for H0 = 50 km/s/Mpc (eq. 21).
_SCHECHTER = (
    "Schechter, An analytic expression for the luminosity function for galaxies, ApJ 203, 297 "
    "(1976), doi:10.1086/154079"
)
_MEGAPARSEC = 10**6 * use("constants").parsec
_SLOPE = exact("-5/4")
_PER_VOLUME = exact("0.005") / _MEGAPARSEC**3


def _same_kind(luminosity, characteristic):
    """Refuse a luminosity and a characteristic luminosity that are not both above zero and of
    one kind."""
    for x in (luminosity, characteristic):
        if not (isinstance(x, Quantity) and x.dimension == characteristic.dimension) or not (
            x > 0 * x
        ):
            raise ChemError("the luminosities must be quantities of one kind, above zero")


def _faint_end(slope):
    """Refuse a faint-end slope that is not a plain number above -2."""
    if not _scalar(slope, "the faint-end slope") > -2:
        raise ChemError("the faint-end slope must be above -2")


def schechter_density(luminosity, characteristic, normalization, slope=_SLOPE):
    """The number of galaxies per unit volume and per unit luminosity: (phi* / L*) (L / L*)^alpha
    exp(-L / L*) (Schechter 1976, eq. 1)."""
    _same_kind(luminosity, characteristic)
    _faint_end(slope)
    _positive(normalization, "number per volume", normalization)
    x = luminosity / characteristic
    return normalization / characteristic * _power(x, slope) * exp(-x)


def light_per_volume(characteristic, normalization, slope=_SLOPE):
    """All the light of all the galaxies in a volume: phi* L* gamma(alpha + 2), finite while
    alpha is above -2 (Schechter 1976, eq. 22)."""
    _same_kind(characteristic, characteristic)
    _faint_end(slope)
    _positive(normalization, "number per volume", normalization)
    return normalization * characteristic * gamma(slope + 2)


def _fitted_brightness(density, luminosity, characteristic, normalization, slope):
    """The luminosities are of one kind and above zero, the number per volume is above zero, the
    faint-end slope is a plain number above -2, and the luminosity is from a hundredth of L* to
    five L*: the six magnitudes Schechter fitted, short of the cD galaxies he set aside."""
    try:
        _same_kind(luminosity, characteristic)
        _faint_end(slope)
        _positive(normalization, "number per volume", normalization)
    except ChemError:
        return False
    if not (isinstance(density, Quantity) and isinstance(normalization, Quantity)):
        return False
    share = luminosity / characteristic
    return (
        density.dimension == (normalization / characteristic).dimension
        and 100 * share >= 1
        and share <= 5
    )


@law(when=_fitted_brightness, source=_SCHECHTER + ", eq. 1")
def schechter_luminosity_function(density, luminosity, characteristic, normalization, slope):
    """The number of galaxies per unit volume and luminosity is (phi* / L*) (L / L*)^alpha
    exp(-L / L*).

    Empirical: Schechter fitted it, within the counting errors, to bright nearby galaxies and to
    rich clusters over six magnitudes. It may fail at the very bright end, where cD galaxies of
    5 to 10 L* are far more common than it allows.
    """
    return agrees(density, schechter_density(luminosity, characteristic, normalization, slope))


@theorem
def a_cluster_shines_like_1_225_n_star_galaxies_of_l_star():
    """With alpha = -5/4 the light of all the galaxies is n* gamma(3/4) L* = 1.225 n* L*
    (Schechter, eq. 22); of it, galaxies brighter than five L* give under half a percent."""
    star = quantity("1 W")
    whole = light_per_volume(star, _PER_VOLUME)
    dim = lower_gamma(_SLOPE + 2, exact(5)) / gamma(_SLOPE + 2)
    return abs(whole / (_PER_VOLUME * star) - exact("1.225")) < exact("0.001") and 1 - dim < exact(
        "0.005"
    )


@theorem
def a_magnitude_limited_sample_peaks_at_five_quarters_of_l_star():
    """In a sample to a limiting flux the volume grows as L^(3/2), so the count per magnitude goes
    as L^(alpha + 5/2) exp(-L / L*), largest at (alpha + 5/2) L* = 5 L* / 4 (Schechter, Fig. 1)."""
    star = quantity("1 W")

    def counted(x):
        """How many galaxies of x L* such a sample holds per magnitude, up to a constant."""
        luminosity = x * star
        return schechter_density(luminosity, star, _PER_VOLUME) * luminosity * _power(x, _HALF * 3)

    peak = counted(exact("5/4"))
    return all(counted(x) < peak for x in (exact("1"), exact("6/5"), exact("13/10"), exact("3/2")))


@theorem
def andromeda_is_about_two_thirds_of_l_star():
    """M31 at M_B = -20.11 against M* = -20.6 is 10^(-0.4 x 0.49) L*, roughly 2/3 L*
    (Schechter, section III c); there the function holds."""
    star = quantity("1 W")
    share = exp(-exact("0.4") * exact("0.49") * log(10))
    m31 = share * star
    density = schechter_density(m31, star, _PER_VOLUME)
    return (
        exact("0.63") < share < exact("0.64")
        and schechter_luminosity_function.applies(density, m31, star, _PER_VOLUME, _SLOPE)
        and schechter_luminosity_function(density, m31, star, _PER_VOLUME, _SLOPE)
        and not schechter_luminosity_function(2 * density, m31, star, _PER_VOLUME, _SLOPE)
    )


@theorem
def the_function_is_not_for_cd_galaxies_or_a_steep_faint_end():
    """Ten L*, a cD galaxy, is past the fit; so is a slope of -2, whose light would not add up."""
    star = quantity("1 W")
    law = schechter_luminosity_function
    unit = _PER_VOLUME / star
    return (
        law.applies(unit, star, star, _PER_VOLUME, _SLOPE)
        and not law.applies(unit, 10 * star, star, _PER_VOLUME, _SLOPE)
        and not law.applies(unit, star / 1000, star, _PER_VOLUME, _SLOPE)
        and not law.applies(unit, star, star, _PER_VOLUME, -2)
    )
