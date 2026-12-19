"""Drift and diffusion in a closed cell, including Lamm's equation for a spinning sector.

Lamm (1929) describes a dilute solution in a sector-shaped cell with constant sedimentation
coefficient s and diffusivity D. The spin gives radial velocity s omega^2 r. Pressure effects
on s are neglected. A finite-volume grid keeps whole particles and closes both walls to flux.
In the sharp-front limit the meniscus moves with that velocity. At equilibrium its density
has a constant logarithmic slope against r^2, which gives Svedberg's molar mass (1926).
"""

from itertools import pairwise as _pairwise

from totum import *

_constants = use("constants")
_R = _constants.gas_constant
_calculus = use("calculus")
_diffusion = use("diffusion")
_equilibrium = use("equilibrium_diffusion")
_fluids = use("fluids")

_QUANTITY = type(quantity("1 m"))
_FRACTION = type(exact("1/2"))


def _has_unit(value, unit):
    return isinstance(value, _QUANTITY) and value.dimension == quantity(f"1 {unit}").dimension


def _need(value, unit, name, *, positive=False):
    if not _has_unit(value, unit):
        raise ChemError(f"{name} must be a quantity in {unit}")
    if positive and value.value <= value.error:
        raise ChemError(f"{name} must be above zero")


def _number(value):
    return type(value) in (int, _FRACTION)


def _drift(s, omega):
    return s * omega**2


def _cell_after(amount, incoming, outgoing):
    return amount + incoming - outgoing


def drift_diffusion(volumes, areas, spacings, drift, diffusion, dt, amounts, steps):
    """Walk counted particles between adjacent cells, with closed end walls.

    Supply a positive volume per cell and one area, centre spacing and signed velocity per
    interior face. Use exact numbers in consistent units (for example m^3, m^2, m, m/s,
    m^2/s and s). Amounts are nonnegative whole counts. At each face the change is
    dt * area * (drift * mean(c_left, c_right) - D * (c_right - c_left) / spacing).
    This gives two Brownian jump probabilities, one for each direction, each biased by drift.
    The grid must be fine enough to keep both nonnegative, and the time step small enough to
    keep their outgoing sum at most one in each cell. Each direction moves the whole part of
    its expected count, with all moves computed from the counts at the start of the step.
    """
    inputs = (volumes, areas, spacings, drift, amounts)
    if any(not isinstance(values, tuple | list) for values in inputs):
        raise ChemError("give volumes, areas, spacings, drift and amounts as lists or tuples")
    count = len(volumes)
    if not count or len(amounts) != count or any(len(faces) != count - 1 for faces in inputs[1:4]):
        raise ChemError(
            "give one amount per cell and one area, spacing and drift per interior face"
        )
    if type(steps) is not int or steps < 0:
        raise ChemError("steps must be a nonnegative whole number")
    if any(type(amount) is not int or amount < 0 for amount in amounts):
        raise ChemError("each amount must be a nonnegative whole count")
    if any(not _number(x) or x <= 0 for x in (*volumes, *areas, *spacings, diffusion, dt)):
        raise ChemError(
            "volumes, areas, spacings, diffusion and time step must be positive exact numbers"
        )
    if any(not _number(x) for x in drift):
        raise ChemError("each drift velocity must be an exact number")

    # Zero at the two walls. Denominators are kept separately so repeated steps use integers.
    right, left = [0] * count, [0] * count
    for i, (area, space, speed) in enumerate(zip(areas, spacings, drift, strict=True)):
        spread = diffusion / space
        right[i] = dt * area * (spread + speed / 2) / volumes[i]
        left[i + 1] = dt * area * (spread - speed / 2) / volumes[i + 1]
    if any(p < 0 for p in (*right, *left)):
        raise ChemError("refine the grid so drift is at most twice diffusion divided by spacing")
    if any(a + b > 1 for a, b in zip(right, left, strict=True)):
        raise ChemError("shorten the time step so the outgoing probabilities add to at most one")

    rates = [
        (a.numerator, a.denominator, b.numerator, b.denominator)
        for a, b in zip(right, left, strict=True)
    ]
    current = list(amounts)
    for _ in range(steps):
        # Store one signed transfer per face and use it in both adjacent updates.
        transfer = [0] * (count + 1)
        for i in range(count - 1):
            a, b, _, _ = rates[i]
            _, _, c, d = rates[i + 1]
            transfer[i + 1] = a * current[i] // b - c * current[i + 1] // d
        current = [
            _cell_after(amount, transfer[i], transfer[i + 1]) for i, amount in enumerate(current)
        ]
    return tuple(current)


@theorem
def every_closed_grid_step_keeps_the_total_amount():
    """After scanning any number of cells, old total minus new total equals the exit transfer.

    The entry transfer is zero initially. Each successive entry is the preceding exit,
    regardless of the jump probabilities or how the transfers were rounded. The final exit
    is zero at the second wall, so every time step preserves the whole grid's amount.
    """
    old, new, entry = unknown("old"), unknown("new"), unknown("entry")
    amount, exit_ = unknown("amount"), unknown("exit")
    with given(entry == 0, old - new == entry):
        closed_wall = show(old == new)
    return closed_wall and repeats(
        [(old, old + amount), (new, new + _cell_after(amount, entry, exit_)), (entry, exit_)],
        start=[(old, 0), (new, 0), (entry, 0)],
        new=[amount, exit_],
        keeps=[old - new == entry],
    )


def _positive_radius(density, s, D, omega, place, time):
    """The density is a function, radius and diffusivity are positive,
    and time and spin are nonnegative.
    """
    return (
        callable(density)
        and all(
            _has_unit(x, unit)
            for x, unit in zip(
                (s, D, omega, place, time), ("s", "m^2/s", "s^-1", "m", "s"), strict=True
            )
        )
        and place > 0 * place
        and D > 0 * D
        and omega >= 0 * omega
        and time >= 0 * time
    )


def _lamm_rate(r, c, gradient, curvature, sigma, D):
    return D * (curvature + gradient / r) - sigma * (2 * c + r * gradient)


@law(when=_positive_radius)
def lamm_equation(density, s, D, omega, place, time):
    """Test c_t = -(1/r) d(r J)/dr for J = s omega^2 r c - D c_r, in a dilute sector cell.

    Give a density function taking radius and time and supporting the calculus operations.
    The test is local. Closed walls additionally require zero current through each wall.
    """
    metre, second = quantity("1 m"), quantity("1 s")
    r, t = _calculus.variables(place / metre, time / second, order=2)
    # Differentiate along dimensionless axes. The coefficients have the density's
    # units, including zero coefficients omitted by the sparse Taylor series.
    c = 0 * r + density(r * metre, t * second)

    def coefficient(*axes):
        value = _calculus.derivative(c, *axes).value
        return 0 * c.value if _number(value) and value == 0 else value

    gradient = coefficient(0) / metre
    curvature = coefficient(0, 0) / metre**2
    rate = _lamm_rate(place, c.value, gradient, curvature, _drift(s, omega), D)
    return agrees(coefficient(1) / second, rate)


@theorem
def divergence_of_the_sector_current_is_the_lamm_rate():
    """The radial divergence, with face area proportional to r, gives Lamm's local rate.

    A quadratic jet at an arbitrary positive radius has an arbitrary value, gradient and
    curvature there, which are all the data the first radial derivative of the current uses.
    """
    r, at = unknown("r", "m"), unknown("at", "m", above=0)
    c = unknown("concentration", "m^-3")
    slope, curve = unknown("gradient", "m^-4"), unknown("curvature", "m^-5")
    sigma, D = unknown("sigma", "s^-1"), unknown("D", "m^2/s", above=0)
    profile = c + slope * (r - at) + curve * (r - at) ** 2 / 2
    weighted_flux = r * (sigma * r * profile - D * partial(profile, r))
    with given(r == at):
        return show(-partial(weighted_flux, r) == r * _lamm_rate(r, c, slope, curve, sigma, D))


def _front(radius, sigma, time):
    return radius * exp(sigma * time)


@theorem
def the_sharp_front_follows_the_radial_drift():
    """With diffusion neglected, the front starts at the meniscus and obeys r' = s omega^2 r."""
    radius = unknown("meniscus", "m", above=0)
    s, omega = unknown("s", "s", above=0), unknown("omega", "s^-1", above=0)
    time = unknown("time", "s")
    sigma = _drift(s, omega)
    front = _front(radius, sigma, time)
    with given(time == 0):
        starts_here = show(front == radius)
    return starts_here and show(partial(front, time) == sigma * front)


def _mass(s, D, v, rho, T):
    return s * _R * T / (D * (1 - v * rho))


def svedberg_mass(s, D, v, rho, T):
    """Give the molar mass of dilute, non-neutrally buoyant particles from s and D.

    Use coefficients for the same solution and temperature. Positive s is for sinking
    (v rho < 1), negative s is for floating (v rho > 1).
    """
    _need(s, "s", "sedimentation coefficient")
    _need(D, "m^2/s", "diffusivity", positive=True)
    _need(v, "m^3/kg", "specific volume", positive=True)
    _need(rho, "kg/m^3", "solvent density", positive=True)
    _need(T, "K", "temperature", positive=True)
    buoyancy = 1 - v * rho
    if abs(buoyancy.value) <= buoyancy.error:
        raise ChemError("v times the solvent density must be distinguishable from one")
    if abs(s.value) <= s.error or (s.value > 0) != (buoyancy.value > 0):
        raise ChemError(
            "sedimentation coefficient must be positive for sinking or negative for floating"
        )
    return _mass(s, D, v, rho, T)


@theorem
def svedberg_mass_follows_from_a_common_mobility():
    """Drift per centrifugal acceleration is mobility times buoyant mass per particle.

    The same mobility multiplies kT in the Einstein diffusion relation. Multiplying both
    by Avogadro's constant expresses the result in molar units. This includes floaters.
    """
    mobility = unknown("mobility", "m s^-1 N^-1", above=0)
    mass = unknown("mass", "kg/mol", above=0)
    v, rho = unknown("specific volume", "m^3/kg", above=0), unknown("rho", "kg/m^3", above=0)
    T, D = unknown("temperature", "K", above=0), unknown("D", "m^2/s", above=0)
    s = unknown("s", "s")
    with given(
        1 - v * rho != 0,
        mobility * _constants.boltzmann * T == D,
        s == mobility * mass * (1 - v * rho) / _constants.avogadro,
    ):
        return show(_mass(s, D, v, rho, T) == mass)


def _exponent(s, D, omega, inner, outer):
    return _drift(s, omega) * (outer**2 - inner**2) / (2 * D)


@theorem
def zero_flux_fixes_the_equilibrium_logarithmic_slope():
    """With positive c, zero Smoluchowski current gives D c'/c = s omega^2 r.

    Differentiating with respect to r^2 divides the radial derivative by 2 r.
    Integrating the constant slope gives the log density difference between any two radii.
    """
    r, inner = unknown("r", "m", above=0), unknown("inner", "m", above=0)
    s, omega = unknown("s", "s"), unknown("omega", "s^-1")
    D, c = unknown("D", "m^2/s", above=0), unknown("c", "m^-3", above=0)
    gradient = unknown("gradient", "m^-4")
    mobility = unknown("mobility", "m s^-1 N^-1", above=0)
    thermal = unknown("thermal", "J", above=0)
    force = _drift(s, omega) * r / mobility
    exponent = _exponent(s, D, omega, inner, r)
    with given(_equilibrium.smoluchowski_flux(c, gradient, force, mobility, thermal, D, 0)):
        from_flux = show(gradient == c * partial(exponent, r))
    profile = exp(exponent)
    with given(r == inner):
        normalized = show(profile == 1)
    return (
        from_flux and normalized and show(D * partial(profile, r) == _drift(s, omega) * r * profile)
    )


@theorem
def equilibrium_exponent_in_molar_units():
    """The slope against squared radius is M (1 - v rho) omega^2 / (2 R T)."""
    s, omega = unknown("s", "s"), unknown("omega", "s^-1")
    D, T = unknown("D", "m^2/s", above=0), unknown("T", "K", above=0)
    mass = unknown("molar mass", "kg/mol", above=0)
    v, rho = unknown("specific volume", "m^3/kg", above=0), unknown("rho", "kg/m^3", above=0)
    inner, outer = unknown("inner", "m", above=0), unknown("outer", "m", above=0)
    with given(s * _R * T == D * mass * (1 - v * rho)):
        return show(
            _exponent(s, D, omega, inner, outer)
            == mass * (1 - v * rho) * omega**2 * (outer**2 - inner**2) / (2 * _R * T)
        )


# Divide lengths by the cell width and time by width squared over D. The sector's
# common azimuth and axial factors cancel in the area-to-volume ratios.
_FRONT_CELLS, _SLOPE_CELLS = 320, 40
_PARTICLES = 1 << 60


def _sector(first, count, sigma, dt, steps):
    faces = [first + i for i in range(count + 1)]
    volumes = [(b**2 - a**2) / 2 for a, b in _pairwise(faces)]
    total_volume = sum(volumes)
    amounts = [int(_PARTICLES * volume / total_volume) for volume in volumes]
    interior = faces[1:-1]
    after = drift_diffusion(
        volumes, interior, [1] * (count - 1), [sigma * r for r in interior], 1, dt, amounts, steps
    )
    return [amount / volume for amount, volume in zip(after, volumes, strict=True)]


def _distance_by_cells(s, D, omega, meniscus, bottom, time):
    """Walk whole particles by drift and Brownian jumps in 320 closed radial cells."""
    width = (bottom - meniscus) / _FRONT_CELLS
    sigma = (_drift(s, omega) * width**2 / D).value
    duration = (time * D / width**2).value
    steps = -(-4 * duration // 1)
    density = _sector((meniscus / width).value, _FRONT_CELLS, sigma, duration / steps, steps)
    # Read the interior plateau from the bottom, past the pile-up, and interpolate its half-height.
    for i in range(_FRONT_CELLS - 1, 0, -1):
        if density[i - 1] >= density[i] * (1 - exact("1e-6")):
            plateau = density[i]
            break
    else:
        raise ChemError("the cells have no interior plateau")
    for i in range(1, _FRONT_CELLS):
        if density[i - 1] < plateau / 2 <= density[i]:
            share = (plateau / 2 - density[i - 1]) / (density[i] - density[i - 1])
            return width * (i - exact("1/2") + share)
    raise ChemError("the cells have no resolved half-height boundary")


def _exact_quantities(values, units):
    return all(
        _has_unit(x, unit) and not x.error and not x.measured
        for x, unit in zip(values, units, strict=True)
    )


def _front_is_clear(s, D, omega, meniscus, bottom, time):
    """Exact positive inputs, with the meniscus inside the bottom. A slice is narrower than
    D / (s omega^2 bottom). The front travels over 40 D / (s omega^2 meniscus) and leaves
    room for five diffusion spreads and the bottom pile-up.
    """
    if not _exact_quantities(
        (s, D, omega, meniscus, bottom, time), ("s", "m^2/s", "s^-1", "m", "m", "s")
    ):
        return False
    if not (
        s.value > 0
        and D.value > 0
        and omega.value > 0
        and time.value > 0
        and bottom.value > meniscus.value > 0
    ):
        return False
    sigma = _drift(s, omega)
    front = _front(meniscus, sigma, time)
    spread = sqrt(_diffusion.mean_square(D, time))
    room = bottom - 5 * spread - 6 * D / (sigma * bottom) - front
    travel = front - meniscus - 40 * D / (sigma * meniscus)
    return (
        sigma * bottom * (bottom - meniscus) < _FRONT_CELLS * D
        and room.value > room.error
        and travel.value > travel.error
    )


def _case(*values):
    return tuple(quantity(value) for value in values)


_BOUNDARIES = [
    _case("3 ps", "2e-10 m^2/s", "5000 s^-1", "6 cm", "7 cm", "900 s"),
    _case("3 ps", "2e-10 m^2/s", "5000 s^-1", "6 cm", "7 cm", "394.12 s"),
    _case("1 ps", "1.5e-10 m^2/s", "8000 s^-1", "6 cm", "7 cm", "1500 s"),
]


@reduction(of=_distance_by_cells, tried=_BOUNDARIES, within=exact("0.005"), when=_front_is_clear)
def distance_sunk(s, D, omega, meniscus, bottom, time):
    """The sharp boundary moves the meniscus times (exp(s omega^2 t) - 1).

    For dilute particles with constant s and D in a sector cell, this uses the characteristic
    with diffusion neglected. The computed range screens for a resolved, isolated boundary.
    The 0.5% comparisons are against counted Brownian jumps with drift. There is no measured
    boundary in these trials.
    """
    return _front(meniscus, _drift(s, omega), time) - meniscus


def _ratio_by_cells(s, D, omega, inner, outer):
    """Walk whole particles in 40 closed radial cells and compare the final end densities."""
    width = (outer - inner) / (_SLOPE_CELLS - 1)
    sigma = (_drift(s, omega) * width**2 / D).value
    first = (inner / width).value - exact("1/2")
    density = _sector(first, _SLOPE_CELLS, sigma, exact("1/4"), 8 * _SLOPE_CELLS**2)
    return density[-1] / density[0]


def _slope_is_mild(s, D, omega, inner, outer):
    """Exact inputs with positive diffusivity, nonnegative spin, and outward ordered radii.
    All slices lie outside the axis and the density changes by less than a factor of exp(3).
    """
    if not _exact_quantities((s, D, omega, inner, outer), ("s", "m^2/s", "s^-1", "m", "m")):
        return False
    return (
        D.value > 0
        and omega.value >= 0
        and outer > inner > (outer - inner) / (2 * (_SLOPE_CELLS - 1))
        and abs(_exponent(s, D, omega, inner, outer)) < 3
    )


_SLOPES = [
    _case("0.4 ps", "1e-10 m^2/s", "1050 s^-1", "6 cm", "7 cm"),
    _case("-0.4 ps", "1e-10 m^2/s", "1050 s^-1", "6 cm", "7 cm"),
    _case("0.4 ps", "1e-10 m^2/s", "550 s^-1", "0.2 cm", "7 cm"),
]


@reduction(of=_ratio_by_cells, tried=_SLOPES, within=exact("0.01"), when=_slope_is_mild)
def slope_at_rest(s, D, omega, inner, outer):
    """The steady outer-to-inner density ratio is exp(s omega^2 (outer^2 - inner^2) / (2 D)).

    The exponent follows from zero flux in a dilute sector cell with constant transport
    coefficients. The comparison uses the end-cell centres and a finite Brownian walk.
    """
    return exp(_exponent(s, D, omega, inner, outer))


@theorem
def closed_walls_limit_the_front_and_slope_comparisons():
    """A steep pile-up and a front reaching the bottom are outside the computed ranges."""
    return not distance_sunk.applies(
        *_case("3 ps", "2e-10 m^2/s", "5000 s^-1", "6 cm", "7 cm", "2000 s")
    ) and not slope_at_rest.applies(*_case("0.4 ps", "1e-10 m^2/s", "1200 s^-1", "6 cm", "7 cm"))


@theorem
def lamm_accepts_the_equilibrium_profile_away_from_the_axis():
    """The zero-current profile also solves the full local equation."""
    s, D, omega, radius, time = _case("4.4e-13 s", "6.78e-11 m^2/s", "314 s^-1", "6 cm", "0 s")

    def density(r, t):
        return _calculus.exponential(_drift(s, omega) * r**2 / (2 * D))

    return lamm_equation(density, s, D, omega, radius, time) and not lamm_equation.applies(
        density, s, D, omega, quantity("0 cm"), time
    )


_ARAGON = source(
    "aragon-hahn-2006-protein-transport",
    "Aragon and Hahn, Precise Boundary Element Computation of Protein Transport Properties",
    edition="Biophysical Journal 91, 1591, Tables 2 and 3",
    year=2006,
    doi="10.1529/biophysj.105.078188",
)
_ERICKSON = source(
    "erickson-2009-hemoglobin-sedimentation",
    "Erickson, Size and Shape of Protein Molecules at the Nanometer Level",
    edition="Biological Procedures Online 11, 32, Table 4",
    year=2009,
    doi="10.1007/s12575-009-9008-x",
)
_COLVIN_SD = source(
    "colvin-1952-lysozyme-transport-quoted",
    "Colvin's lysozyme transport coefficients as reproduced in Physical Chemistry of Food Process",
    edition="Vol. 2, Table 7-3",
    url="https://dokumen.pub/physical-chemistry-of-food-process-vol-2-first-edition.html",
)
_COLVIN_V = source(
    "colvin-1952-lysozyme-volume-quoted",
    "Colvin's lysozyme specific volume as quoted by Sophianopoulos et al.",
    edition="Journal of Biological Chemistry 237, 1109",
    year=1962,
    doi="10.1016/S0021-9258(18)60292-3",
)
_WATER_20 = _fluids.water_density
_T20 = quantity("293.15 K")


@theorem
def haemoglobin_mass_from_transport_is_about_three_percent_low():
    """The reported s and D give about 62.7 kg/mol, 3.0% below 64.6 from the 1HHO structure.

    Erickson tabulates 4.4 S. The UBC CHEM 305 sedimentation notes give 4.31 S, a difference
    of 0.09 S used here
    as a bound on s, without a reported experimental uncertainty. Aragon and Hahn cite
    Sanders et al. (light scattering) for D and Svedberg and Pedersen for v. Their inputs
    come from different sources. The comparison assumes the same tetramer in water at 20 C.
    UBC notes: https://groups.chem.ubc.ca/straus/C305_Sedimentation.pdf.
    The D bound uses the scale of the oxy/deoxy difference (6.78 versus 6.68 in Table 3),
    and the specific volume bound assumes two last-place digits as standard uncertainty.
    """
    s = measured("4.40(3)e-13 s", _ERICKSON, temperature=_T20)
    D = measured("6.78(4)e-11 m^2/s", _ARAGON, temperature=_T20, sample="oxyhaemoglobin A")
    v = measured("0.749(2) cm^3/g", _ARAGON, sample="oxyhaemoglobin A")
    reference = quantity("64.6 kg/mol")  # Aragon and Hahn, Table 2, tetramer from 1HHO.
    prediction = svedberg_mass(s, D, v, _WATER_20, _T20)
    miss = 1 - prediction.value / reference.value
    return agrees(prediction, reference) and exact("0.029") < miss < exact("0.031")


@theorem
def lysozyme_mass_from_transport_is_about_two_percent_low():
    """Colvin's reported coefficients give about 14.0 kg/mol, 2.2% below the 2CDS value of 14.3.

    Colvin (1952, doi:10.1139/v52-100) measured s and D in the same study, corrected to
    water at 20 C. His original
    tables were inaccessible. The central s and D are reproduced in Physical Chemistry of
    Foods, and his v in Sophianopoulos et al. The brackets here cover rounding of those
    reproduced numbers only. The draft's experimental bounds of roughly 15% in mass could
    not be checked, so the checked discrepancy concerns the central estimate. Colvin's
    abstract reports 14.1 +/- 0.5 kg/mol from his own analysis of the same measurements.
    The independent reference is the structural mass in Aragon and Hahn's Table 2.
    """
    s = measured("1.870(2)e-13 s", _COLVIN_SD, temperature=_T20)
    D = measured("10.40(2)e-11 m^2/s", _COLVIN_SD, temperature=_T20)
    v = measured("0.6880(2) cm^3/g", _COLVIN_V, temperature=quantity("298.15 K"))
    reference = quantity("14.3 kg/mol")  # Aragon and Hahn, Table 2, lysozyme from 2CDS.
    prediction = svedberg_mass(s, D, v, _WATER_20, _T20)
    miss = 1 - prediction.value / reference.value
    return prediction.measured and exact("0.02") < miss < exact("0.025")
