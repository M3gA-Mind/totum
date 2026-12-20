"""The ground state of cold, dilute repulsive bosons in a three-dimensional harmonic trap.

Thomas-Fermi theory drops the wave's kinetic energy. In that model the density is
max(0, (mu - V) / g), with g = 4 pi hbar^2 a / m. The radii mark the ellipsoid
V = mu. The Gross-Pitaevskii wave rounds that surface and has a tail.
See Dalfovo et al., Rev. Mod. Phys. 71, 463 (1999), doi:10.1103/RevModPhys.71.463.
"""

from itertools import pairwise as _pairwise
from math import isqrt as _isqrt

_HBAR = use("constants").reduced_planck
_KG, _METRE, _RATE = (quantity("1 " + unit) for unit in ("kg", "m", "s^-1"))
_STRONG = 50
_DILUTE = exact("1/1000")

# Radial integrals on the unit ball after the angular factor 4 pi is removed.
_NORM = exact("1/3") - exact("1/5")
_TRAP = exact("1/5") - exact("1/7")
_CONTACT = (exact("1/3") - 2 * exact("1/5") + exact("1/7")) / 2


def _positive(value, unit):
    return isinstance(value, Quantity) and value.dimension == unit.dimension and value.least > 0


def _zero_temperature(temperature):
    return (type(temperature) is int and temperature == 0) or (
        isinstance(temperature, Quantity)
        and temperature.dimension == quantity("1 K").dimension
        and temperature.least == temperature.most == 0
    )


def _input_error(number, mass, length, frequencies, temperature, interaction):
    if type(number) is not int or number <= 0:
        return "give a positive whole number of atoms"
    if not _positive(mass, _KG):
        return "give a positive mass in kg"
    if not _positive(length, _METRE):
        return (
            "give a scattering length in m that is positive. "
            "Attractive and ideal gases are outside the model"
        )
    if not (
        isinstance(frequencies, (tuple, list))
        and len(frequencies) == 3
        and all(_positive(rate, _RATE) for rate in frequencies)
    ):
        return "give three positive angular trap frequencies in s^-1"
    if not _zero_temperature(temperature):
        return "the ground state requires zero temperature"
    if type(interaction) is not str or interaction != "contact":
        return (
            "use repulsive contact interactions. "
            "Dipolar and Lee-Huang-Yang terms are outside the model"
        )
    return None


def _fifth_root(value):
    return exp(log(value) / 5)


def _coupling(mass, length, hbar, circle):
    return 4 * circle * hbar**2 * length / mass


_SPEED = quantity("1 m/s")


def _edge_speed_fifth(number, mass, length, frequencies, hbar):
    wx, wy, wz = frequencies
    return 15 * number * length * wx * wy * wz * hbar**2 / mass**2


def _edge_speed(number, mass, length, frequencies, hbar):
    # The classical turning speed sqrt(2 mu / m) gives each radius as speed / omega.
    fifth = _edge_speed_fifth(number, mass, length, frequencies, hbar)
    return _SPEED * _fifth_root(fifth / _SPEED**5)


def _energy(number, mu):
    return 5 * number * mu / 7


def _range_error(number, mass, length, frequencies):
    wx, wy, wz = frequencies
    # (N a / a_ho)^6, using the geometric mean angular frequency.
    strength = (number * length) ** 6 * (mass / _HBAR) ** 3 * wx * wy * wz
    if strength.least < _STRONG**6:
        return (
            "Thomas-Fermi requires N a / a_ho at least 50; use ladder_states in the ideal-gas limit"
        )
    speed = _edge_speed(number, mass, length, frequencies, _HBAR)
    mu = mass * speed**2 / 2
    if any((mu - 3 * _HBAR * rate).least < 0 for rate in frequencies):
        return "the chemical potential must be at least three level spacings along every axis"
    if (mu / _coupling(mass, length, _HBAR, pi) * length**3).most >= _DILUTE:
        return (
            "the peak gas parameter n a^3 must be below 1/1000. "
            "Lee-Huang-Yang terms are outside the model"
        )
    return None


def _ground_state_range(number, mass, length, frequencies, temperature=0, interaction="contact"):
    """Positive whole atom count, mass, scattering length and three angular frequencies;
    zero temperature and repulsive contact interactions; N a / a_ho at least 50, chemical
    potential at least three level spacings along every axis, and peak n a^3 below 1/1000."""
    return (
        _input_error(number, mass, length, frequencies, temperature, interaction) is None
        and _range_error(number, mass, length, frequencies) is None
    )


def _ground_state(number, mass, length, frequencies, hbar=_HBAR, circle=pi):
    speed = _edge_speed(number, mass, length, frequencies, hbar)
    return _ellipsoid(number, mass, length, frequencies, hbar, circle, speed)


def _ellipsoid(number, mass, length, frequencies, hbar, circle, speed):
    mu = mass * speed**2 / 2
    return (
        mu,
        tuple(speed / rate for rate in frequencies),
        mu / _coupling(mass, length, hbar, circle),
        _energy(number, mu),
    )


def thomas_fermi_ground_state(
    number, mass, length, frequencies, temperature=0, interaction="contact"
):
    """Return (chemical potential, three radii, peak number density, total energy).

    Give the three angular frequencies in s^-1, repeating the frequency for equal axes.
    The range is that of `thomas_fermi_condensate`. The cutoffs select a dilute 3D cloud
    whose mean-field energy is larger than the oscillator spacing even on the tightest axis.
    They give no uniform bound on the Gross-Pitaevskii error. In the ideal-gas limit the
    ground state is the product of the three oscillator ground states in `ladder_states`.
    """
    problem = _input_error(number, mass, length, frequencies, temperature, interaction)
    if problem is None:
        problem = _range_error(number, mass, length, frequencies)
    if problem is not None:
        raise ChemError(problem)
    return _ground_state(number, mass, length, frequencies)


@law(
    when=_ground_state_range,
    source=(
        "Dalfovo, Giorgini, Pitaevskii and Stringari, Rev. Mod. Phys. 71, 463 (1999), "
        "arXiv:cond-mat/9806038, section III.D, eqs (50)-(52): n = (mu - V)/g, mu = "
        "(hbar w_ho / 2) (15 N a / a_ho)^(2/5), E/N = 5 mu / 7"
    ),
)
def thomas_fermi_condensate(
    number, mass, length, frequencies, temperature=0, interaction="contact"
):
    """The Thomas-Fermi ellipsoid holds N atoms and has total energy 5 N mu / 7.

    Positive whole atom count, mass, scattering length and three angular frequencies;
    zero temperature and repulsive contact interactions; N a / a_ho at least 50, chemical
    potential at least three level spacings along every axis, and peak n a^3 below 1/1000.
    Here a_ho uses the geometric mean angular frequency. This law is exact in the
    kinetic-energy-free model.
    """
    mu, radii, peak, energy = _ground_state(number, mass, length, frequencies)
    rx, ry, rz = radii
    scale = 4 * pi * peak * rx * ry * rz
    return agrees(scale * _NORM, number) and agrees(energy, mu * scale * (_TRAP + _CONTACT))


def centre_healing_length(number, mass, length, frequencies, temperature=0, interaction="contact"):
    """Return 1 / sqrt(8 pi n_peak a), the local healing length at the centre of the cloud."""
    _, _, peak, _ = thomas_fermi_ground_state(
        number, mass, length, frequencies, temperature, interaction
    )
    return 1 / sqrt(8 * pi * peak * length)


def centre_sound_speed(number, mass, length, frequencies, temperature=0, interaction="contact"):
    """Return sqrt(mu / m), the local Bogoliubov sound speed at the centre of the cloud."""
    mu, _, _, _ = thomas_fermi_ground_state(
        number, mass, length, frequencies, temperature, interaction
    )
    return sqrt(mu / mass)


@theorem
def thomas_fermi_normalization_and_energy():
    """Certify the three turning radii, the peak density, and the total energy.

    In ellipsoidal coordinates the volume element after angle integration is
    4 pi Rx Ry Rz s^2 ds, with 0 <= s <= 1. The profile is n_peak (1 - s^2).
    Integrating s^2 (1 - s^2), s^4 (1 - s^2), and s^2 (1 - s^2)^2 / 2 gives
    the normalization, trap energy and interaction energy. Completing the square
    gives the pointwise increase of E - mu N inside the cloud. Outside, n(V - mu)
    and g n^2 / 2 are both nonnegative. So the normalized profile minimizes E.
    """
    number = unknown("N", above=0)
    mass, length = unknown("m", "kg", above=0), unknown("a", "m", above=0)
    rates = tuple(unknown(name, "s^-1", above=0) for name in ("wx", "wy", "wz"))
    hbar = unknown("hbar", "J s", above=0)
    circle = unknown("circle", above=0)
    speed = unknown("edge speed", "m/s", above=0)
    mu, radii, peak, energy = _ellipsoid(number, mass, length, rates, hbar, circle, speed)
    coupling = _coupling(mass, length, hbar, circle)
    rx, ry, rz = radii
    scale = 4 * circle * rx * ry * rz * peak
    density = unknown("trial density", "m^-3")
    potential = unknown("V", "J")
    return (
        all(
            show(mass * (radius * rate) ** 2 / 2 == mu)
            for rate, radius in zip(rates, radii, strict=True)
        )
        and show(coupling * peak == mu)
        and show(
            scale * _NORM * _edge_speed_fifth(number, mass, length, rates, hbar)
            == number * speed**5
        )
        and show(mu * (_TRAP + _CONTACT) == 5 * mu * _NORM / 7)
        and show(energy == 5 * number * mu / 7)
        and show(
            (potential - mu) * density
            + coupling * density**2 / 2
            + (mu - potential) ** 2 / (2 * coupling)
            == coupling * (density - (mu - potential) / coupling) ** 2 / 2
        )
    )


@theorem
def the_positive_fifth_root_solves_the_normalization():
    """The closed formula gives the positive root used by the ellipsoid normalization.

    Set the logarithmic scale t to log(fifth)/5. The three multiplication identities
    give exp(t)^5 = exp(5 t), and the inverse identity gives exp(log(fifth)) = fifth.
    The fifth power increases strictly on positive inputs.
    """
    fifth = unknown("scaled fifth power", above=0)
    turn = unknown("logarithmic scale")
    root = exp(turn)
    twice, four, five = exp(2 * turn), exp(4 * turn), exp(5 * turn)
    return (
        show(root > 0)
        and show(root * root == twice)
        and show(twice * twice == four)
        and show(four * root == five)
        and show(exp(log(fifth)) == fifth)
    )


def _radial_grid_energy(strength, divisions):
    """Enclose the minimum of the finite-difference radial energy per atom in hbar omega.

    Write u = sqrt(4 pi) r psi, with r in oscillator lengths and the integral of u^2
    equal to one. The radial equation is -u''/2 + r^2 u/2 + strength u^3/r^2 = mu u.
    Store samples of sqrt(dr) u, so the grid norm is a sum of squares. Both endpoints
    vanish on [0, 10]. Normalized imaginary-time steps start with a tent. Integer
    rounding affects only the trial vector. The check below uses its exact energy.
    """
    scale = 10**18
    wall = 10 * divisions
    indices = range(1, wall)
    kinetic = exact(divisions**2) / 2
    diagonal = [2 * kinetic + exact(j**2) / (2 * divisions**2) for j in indices]
    nonlinear = [strength * divisions**3 / j**2 for j in indices]
    wave = [min(j, wall - j) for j in indices]
    step = scale // (4 * divisions**2 + 100)
    hop = int(scale * kinetic)
    linear_grid = [int(scale * value) for value in diagonal]
    nonlinear_grid = [int(scale * value) for value in nonlinear]
    for _ in range(6 * (4 * divisions**2 + 100)):
        norm = _isqrt(sum(value**2 for value in wave))
        wave = [value * scale // norm for value in wave]
        padded = [0, *wave, 0]
        wave = [
            value
            + step
            * (
                hop * (padded[j - 1] + padded[j + 1])
                - (linear + push * value**2 // scale**2) * value
            )
            // scale**2
            for j, (value, linear, push) in enumerate(
                zip(wave, linear_grid, nonlinear_grid, strict=True), 1
            )
        ]

    norm_squared = sum(value**2 for value in wave)
    weights = [exact(value**2) / norm_squared for value in wave]
    field = [push * weight for push, weight in zip(nonlinear, weights, strict=True)]
    push_energy = sum(push * weight for push, weight in zip(field, weights, strict=True)) / 2
    effective = [v + push for v, push in zip(diagonal, field, strict=True)]
    upper = sum(v * weight for v, weight in zip(diagonal, weights, strict=True)) + push_energy
    upper -= 2 * kinetic * exact(sum(a * b for a, b in _pairwise(wave))) / norm_squared

    # The tangent to the convex quartic term bounds the energy below by the lowest
    # eigenvalue of the effective tridiagonal matrix minus push_energy. Check that
    # matrix above the proposed lower energy by LDL pivots. Round pivots down: a
    # smaller positive divisor makes the next pivot smaller as well.
    width = exact("1/1000")
    shift = upper - width + push_energy
    pivot = (effective[0] - shift) * scale // 1
    for value in effective[1:]:
        if pivot <= 0:
            raise ChemError("the radial trial has not enclosed the grid ground energy")
        pivot = ((value - shift) * scale - (kinetic * scale) ** 2 / pivot) // 1
    if pivot <= 0:
        raise ChemError("the radial trial has not enclosed the grid ground energy")
    return Quantity.bounded(upper - width / 2, pi.dimension, width / 2)


def _raw_radial_energy(strength):
    """Minimize the radial Gross-Pitaevskii energy on an oscillator-length grid."""
    return _radial_grid_energy(strength, 8)


def _isotropic_shortcut_range(strength):
    """An isotropic trap with N a / a_ho from 50 to 100."""
    return (type(strength) is int or type(strength) is type(exact(1))) and 50 <= strength <= 100


@reduction(
    of=_raw_radial_energy,
    when=_isotropic_shortcut_range,
    tried=[(50,), (75,), (100,)],
    within=exact("0.07"),
)
def isotropic_thomas_fermi_energy(strength):
    """Return the Thomas-Fermi energy per atom in hbar omega for an isotropic trap.

    Use only for a cold, dilute, repulsive contact gas. The trials compare
    (5/14)(15 N a / a_ho)^(2/5) with the minimum of the raw radial grid
    functional. At strengths 50, 75 and 100 the gaps are about 5.0%, 3.8% and
    3.2%. The grid minimum is enclosed to 0.001 hbar omega. The 7% trial
    bound does not cover the error of spatial stepping or the wall at 10 a_ho.
    """
    return _energy(1, _fifth_root((15 * strength) ** 2) / 2)


@theorem
def repulsion_must_dominate_the_trap_spacing():
    """The raw weakly repulsive cloud approaches the oscillator's 3/2 hbar omega per atom."""
    weak = exact("1/100")
    mass, length, rate = quantity("1.44e-25 kg"), quantity("5 nm"), quantity("220 s^-1")
    rates = (rate,) * 3
    raw = _raw_radial_energy(weak)
    return (
        thomas_fermi_condensate(240_000, mass, length, rates)
        and not thomas_fermi_condensate.applies(1, mass, length, rates)
        and isotropic_thomas_fermi_energy.applies(50)
        and not isotropic_thomas_fermi_energy.applies(weak)
        and isotropic_thomas_fermi_energy.gap(weak) > exact("1/2")
        and abs(raw - exact("3/2")) < exact("1/100")
    )


def sodium_image_size():
    """Return (observed, predicted) radii at a column density of 250 atoms per square micrometre.

    Hau et al., Phys. Rev. A 58, R54 (1998), Fig. 3(b). Read the crossing from the
    red in-trap optical data on the column-density axis, avoiding the theoretical
    curve and the 36.3 micrometre Thomas-Fermi arrow. The parenthesized digit gives
    the graphical reading precision, with no claim about calibration uncertainty.
    The paper reports 1.6 million atoms (10% release-count uncertainty) separately
    from the image. The prediction conditions on the nominal count and on the
    trap calibration of 87 rad/s, using the 2.75 nm spectroscopic length cited in
    the paper (nominal). The observed radius uses the optical magnification and
    the optical-density-to-column-density calibration. The other counts in Fig. 2
    were fitted from images and would not give an independent size comparison.

    Integration along the sight line gives column density C(r) =
    (4/3) n_peak R (1 - r^2 / R^2)^(3/2) for the spherical model.
    """
    citation = use("sources").hau_1998_sodium_images
    observed = measured("28(1) um", citation)
    mass = use("isotopes").isotope(Na, 23).mass
    length = quantity("2.75 nm")
    rate = quantity("87 s^-1")
    _, (radius, _, _), peak, _ = thomas_fermi_ground_state(1_600_000, mass, length, (rate,) * 3)
    centre_column = 4 * peak * radius / 3
    fraction = quantity("250 um^-2") / centre_column
    predicted = radius * sqrt(1 - exp(log(fraction) * 2 / 3))
    return observed, predicted


@theorem
def the_sodium_image_crosses_the_predicted_column_near_its_surface():
    """The nominal prediction is within the graphical reading interval for the in-trap image."""
    observed, predicted = sodium_image_size()
    return observed.least < predicted.least <= predicted.most < observed.most
