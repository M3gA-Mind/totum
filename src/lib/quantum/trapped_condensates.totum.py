"""The ground state of cold, dilute repulsive bosons in a three-dimensional harmonic trap.

Thomas–Fermi theory drops the wave's kinetic energy. In that model the density is
max(0, (mu - V) / g), with g = 4 pi hbar^2 a / m. The radii mark the ellipsoid
V = mu. The Gross–Pitaevskii wave rounds that surface and has a tail.
See Dalfovo et al., Rev. Mod. Phys. 71, 463 (1999), doi:10.1103/RevModPhys.71.463.
"""

from math import isqrt as _isqrt

_HBAR = use("constants").reduced_planck
_KG, _METRE, _RATE, _JOULE = (quantity("1 " + unit) for unit in ("kg", "m", "s^-1", "J"))
_STRONG = 50
_DILUTE = exact("1/1000")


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
        return "give a scattering length in m that is positive; attractive and ideal gases are outside the model"
    if not (
        isinstance(frequencies, (tuple, list))
        and len(frequencies) == 3
        and all(_positive(rate, _RATE) for rate in frequencies)
    ):
        return "give three positive angular trap frequencies in s^-1"
    if not _zero_temperature(temperature):
        return "the ground state requires zero temperature"
    if type(interaction) is not str or interaction != "contact":
        return "use repulsive contact interactions; dipolar and Lee-Huang-Yang terms are outside the model"
    return None


def _fifth_root(value):
    return exp(log(value) / 5)


def _coupling(mass, length, hbar, circle):
    return 4 * circle * hbar**2 * length / mass


def _chemical_potential(number, mass, length, wx, wy, wz, hbar=_HBAR):
    # Eliminate the three radii from N = (8 pi / 15) (mu/g) Rx Ry Rz.
    fifth = (15 * number * length * wx * wy * wz)**2 * mass * hbar**4
    return _JOULE * _fifth_root(fifth / _JOULE**5) / 2


def _radius(mu, mass, rate):
    return sqrt(2 * mu / mass) / rate


def _energy(number, mu):
    return 3 * number * mu / 7


def _range_error(number, mass, length, frequencies):
    wx, wy, wz = frequencies
    # (N a / a_ho)^6, using the geometric mean angular frequency.
    strength = (number * length)**6 * (mass / _HBAR)**3 * wx * wy * wz
    if strength.least < _STRONG**6:
        return "Thomas–Fermi requires N a / a_ho at least 50; use ladder_states in the ideal-gas limit"
    mu = _chemical_potential(number, mass, length, wx, wy, wz)
    if any((mu - 3 * _HBAR * rate).least < 0 for rate in frequencies):
        return "the chemical potential must be at least three level spacings along every axis"
    if (mu / _coupling(mass, length, _HBAR, pi) * length**3).most >= _DILUTE:
        return "the peak gas parameter n a^3 must be below 1/1000; Lee-Huang-Yang terms are outside the model"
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
    mu = _chemical_potential(number, mass, length, *frequencies, hbar)
    return (
        mu,
        tuple(_radius(mu, mass, rate) for rate in frequencies),
        mu / _coupling(mass, length, hbar, circle),
        _energy(number, mu),
    )


def thomas_fermi_ground_state(number, mass, length, frequencies, temperature=0, interaction="contact"):
    """Return (chemical potential, three radii, peak number density, total energy).

    Give the three angular frequencies in s^-1, repeating the frequency for equal axes.
    The range is that of `thomas_fermi_condensate`. The cutoffs select a dilute 3D cloud
    whose mean-field energy is larger than the oscillator spacing even on the tightest axis.
    They give no uniform bound on the Gross–Pitaevskii error. In the ideal-gas limit the
    ground state is the product of the three oscillator ground states in `ladder_states`.
    """
    problem = _input_error(number, mass, length, frequencies, temperature, interaction)
    if problem is None:
        problem = _range_error(number, mass, length, frequencies)
    if problem is not None:
        raise ChemError(problem)
    return _ground_state(number, mass, length, frequencies)


@law(when=_ground_state_range)
def thomas_fermi_condensate(number, mass, length, frequencies, temperature=0, interaction="contact"):
    """The Thomas–Fermi ellipsoid holds N atoms and has total energy 3 N mu / 7.

    Positive whole atom count, mass, scattering length and three angular frequencies;
    zero temperature and repulsive contact interactions; N a / a_ho at least 50, chemical
    potential at least three level spacings along every axis, and peak n a^3 below 1/1000.
    Here a_ho uses the geometric mean angular frequency. This law is exact in the
    kinetic-energy-free model.
    """
    mu, radii, peak, energy = _ground_state(number, mass, length, frequencies)
    rx, ry, rz = radii
    return agrees(8 * pi * peak * rx * ry * rz / 15, number) and agrees(
        energy, 3 * number * mu / 7
    )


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
    circle = unknown("pi", above=0)
    mu, radii, peak, energy = _ground_state(number, mass, length, rates, hbar, circle)
    coupling = _coupling(mass, length, hbar, circle)
    rx, ry, rz = radii
    normalization = exact("1/3") - exact("1/5")
    trap = exact("1/5") - exact("1/7")
    interaction = (exact("1/3") - 2 * exact("1/5") + exact("1/7")) / 2
    scale = 4 * circle * rx * ry * rz * peak
    density = unknown("trial density", "m^-3", at_least=0)
    potential = unknown("V", "J", at_least=0)
    return (
        all(show(mass * (radius * rate)**2 / 2 == mu)
            for rate, radius in zip(rates, radii, strict=True))
        and show(coupling * peak == mu)
        and show(scale * normalization == number)
        and show(mu * scale * (trap + interaction) == energy)
        and show(
            (potential - mu) * density + coupling * density**2 / 2
            + (mu - potential)**2 / (2 * coupling)
            == coupling * (density - (mu - potential) / coupling)**2 / 2
        )
    )
