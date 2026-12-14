"""How the energy of beta decay is shared, and how fast it happens (Fermi).

A neutron, or a nucleus, decays into three bodies, so the electron can carry any energy up to
a limit. The invisible rest goes to the neutrino, which is how Pauli guessed that it exists.

Energies and momenta here are in units of the electron: `total` is its energy with its mass,
divided by m c^2, and `momentum` is p / (m c).
"""

from totum import *

_calculus = use("calculus")
_constants = use("constants")
_decay = use("decay")
_hbar, _c = _constants.reduced_planck, _constants.speed_of_light
_interactions = use("interactions")
_isotopes = use("isotopes")
_particles = use("particles")
_rest = _particles.electron.mass * _c**2

_CODATA = "CODATA 2022"
_PDG = "Particle Data Group 2025"

# The strength of the weak force at low energy, G / (hbar c)^3.
fermi_constant = measured("1.1663787(6)e-5 GeV^-2", _CODATA)
# How strongly an up quark turns into a down quark, and the pull on spin next to that on charge.
up_down_mixing = measured("0.97367(32)", _PDG)
axial_ratio = measured("1.2754(13)", _PDG)
neutron_mean_life = measured("878.4(5) s", _PDG)
# Photons that come and go during the decay speed it up by this factor (Czarnecki et al. 2018).
_PHOTON_CORRECTION = exact("1.0390")


def limit(energy):
    """The highest total energy of the electron, when the decay releases this much energy."""
    return 1 + energy / _rest


def pull(total, momentum, protons):
    """How much the charge of the nucleus helps a slow electron out (Fermi's function).

    This is the form for slow electrons. Give a negative number of protons for positrons.
    """
    wave = 2 * pi * _constants.fine_structure * protons * total / momentum
    return wave / (1 - _calculus.exponential(-wave))


def shape(momentum, most):
    """The relative number of electrons at each momentum, leaving out the pull of the nucleus.

    It counts the ways to share the energy: p^2 for the electron times q^2 for the neutrino.
    """
    total = _calculus.root(1 + momentum * momentum)
    return momentum**2 * (most - total) ** 2


def phase_space(most, protons=0):
    """The number of ways to share the energy, summed over every momentum of the electron.

    For a light nucleus the pull is y / (1 - e^-y), which lies between 1 + y / 2 and
    1 + y / 2 + y^2 / 12 for either sign of charge. Both ends are summed, and the answer covers
    everything in between.
    """
    highest = sqrt(most**2 - 1)
    small = 2 * pi * _constants.fine_structure * protons

    def total(p):
        return _calculus.root(1 + p * p)

    def added(f):
        return _calculus.integral(f, exact(0), highest, pieces=8, order=8)

    plain = added(lambda p: shape(p, most))
    if not protons:
        return plain
    lower = plain + small / 2 * added(lambda p: p * total(p) * (most - total(p)) ** 2)
    extra = small**2 / 12 * added(lambda p: (total(p) * (most - total(p))) ** 2)
    return lower + extra / 2 * (1 + Quantity.bounded(exact(0), (0,) * 7, exact(1)))


def _light(mean_life, most, protons, strength):
    """The nucleus has at most 10 protons, so that its pull on the electron is gentle."""
    return abs(protons) <= 10


def decay_time(most, protons, strength):
    """The mean life from Fermi's golden rule.

    `strength` is the squared size of the change inside the nucleus: 1 + 3 (axial ratio)^2 for
    a free neutron, 2 for a decay between two matching states of spin 0.
    """
    rate = (fermi_constant * up_down_mixing) ** 2 * _rest**5 / (2 * pi**3 * _hbar)
    return 1 / (rate * strength * phase_space(most, protons) * _PHOTON_CORRECTION)


@law(when=_light)
def fermi_rule(mean_life, most, protons, strength):
    """How fast beta decay happens follows from the energy and one universal strength.

    Approximate: to 1% for the neutron, and to 5% up to 10 protons, because the form of the pull
    used here is the one for slow electrons.
    """
    expected = decay_time(most, protons, strength)
    return abs(mean_life - expected) < expected / 20


neutron_limit = limit(
    _interactions.energy_released(
        [_particles.neutron],
        [
            _particles.proton,
            _particles.electron,
        ],
    )
)


@theorem
def a_free_neutron_lives_as_long_as_fermi_says():
    """Nothing here is fitted to the neutron's life, yet it comes out within 1% of 878 seconds."""
    strength = 1 + 3 * axial_ratio**2
    found = decay_time(neutron_limit, 1, strength)
    return fermi_rule(neutron_mean_life, neutron_limit, 1, strength) and abs(
        found / neutron_mean_life - 1
    ) < exact("0.01")


@theorem
def the_phase_space_of_the_neutron_is_about_1_69():
    """It would be 1.636 if the proton did not pull on the electron."""
    plain, pulled = phase_space(neutron_limit), phase_space(neutron_limit, 1)
    return abs(plain - exact("1.636")) < exact("0.001") and abs(pulled - exact("1.69")) < exact(
        "0.005"
    )


@theorem
def the_bound_on_the_pull_holds():
    """Compare both ends with Fermi's function itself, at a few energies."""

    def within(momentum):
        total = sqrt(1 + momentum**2)
        y = 2 * pi * _constants.fine_structure * total / momentum
        return 1 + y / 2 < pull(total, momentum, 1) < 1 + y / 2 + y**2 / 12

    return all(within(exact(p)) for p in ("0.05", "0.5", "1", "2"))


@theorem
def tritium_gives_its_electron_at_most_18_6_kiloelectronvolts():
    """The very end of this spectrum is where KATRIN looks for the mass of the neutrino."""
    energy = _decay.beta_energy(_isotopes.isotope(H, 3))
    return abs(energy - quantity("18.592 keV")) < quantity("0.001 keV")


@theorem
def no_electron_comes_out_at_either_end():
    most = neutron_limit
    highest = sqrt(most**2 - 1)
    return agrees(shape(highest, most), 0) and shape(exact(0), most) == 0


@theorem
def oxygen_14_decays_by_the_same_strength():
    """It goes to a matching state of nitrogen-14, 2312.8 keV up, and gives a positron.

    Both states have spin 0, so only the pull on charge counts, and its square is 2. The same
    constant that fits the neutron fits a nucleus that lives for 71 seconds.
    """
    oxygen = _isotopes.isotope(O, 14)
    energy = _decay.positron_energy(oxygen) - quantity("2312.8 keV")
    return fermi_rule(oxygen.half_life / log(2), limit(energy), -7, 2)


@theorem
def a_heavy_nucleus_is_not_covered():
    return not fermi_rule.applies(quantity("1 s"), exact(2), 55, exact(1))
