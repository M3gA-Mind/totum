"""One electron around a nucleus: hydrogen, and ions with a single electron.

A state has three whole quantum numbers: n for the energy, l for the angular momentum, and m
for its direction. Fine structure, which shifts levels by up to about (Z / 137)^2, is ignored.
"""

from totum import *

_constants = use("constants")
_h, _hbar = _constants.planck, _constants.reduced_planck
_c, _alpha = _constants.speed_of_light, _constants.fine_structure
_isotopes = use("isotopes")
_matter_waves = use("matter_waves")
_particles = use("particles")
_electron = _particles.electron.mass


def _reduced_mass(isotope_):
    """The electron and the nucleus circle each other, which acts like a lighter electron."""
    nucleus = isotope_.mass - isotope_.protons * _electron
    return _electron * nucleus / (_electron + nucleus)


rydberg_energy = _electron * (_c * _alpha) ** 2 / 2
bohr_radius = _hbar / (_electron * _c * _alpha)


def state_exists(n, angular, m):
    """Whether these quantum numbers describe a state: n > l >= |m|."""
    return 0 <= abs(m) <= angular < n


def states(n):
    """Every state of one energy level, with both directions of spin."""
    return [(n, k, m, s) for k in range(n) for m in range(-k, k + 1) for s in ("up", "down")]


def energy(n, isotope_):
    """The energy of a level. It is negative, because zero means the electron is free."""
    if isotope_.protons > 13:
        raise ChemError("this nucleus is too heavy to ignore fine structure")
    lighter = _reduced_mass(isotope_) / _electron
    return -rydberg_energy * lighter * isotope_.protons**2 / n**2


def wavelength(upper, lower, isotope_):
    """The wavelength of the light given off between two levels, in a vacuum."""
    return _h * _c / (energy(upper, isotope_) - energy(lower, isotope_))


@law
def rydberg_formula(wavelength_, upper, lower, isotope_):
    """The spectrum follows the difference of two inverse squares.

    Approximate: fine structure shifts and splits lines by about one part in 100 000.
    """
    expected = wavelength(upper, lower, isotope_)
    return abs(wavelength_ - expected) < expected / 50_000


@law
def allowed_transition(before, after):
    """One photon changes l by exactly one, and m by at most one. States are (n, l, m)."""
    return (
        state_exists(*before)
        and state_exists(*after)
        and abs(before[1] - after[1]) == 1
        and abs(before[2] - after[2]) <= 1
    )


_hydrogen = _isotopes.isotope(H, 1)


@theorem
def the_rydberg_constant_follows():
    """CODATA 2022 lists it as a measured constant of its own."""
    found = rydberg_energy / (_h * _c)
    return agrees(found, measured("10973731.568157(12) m^-1", "CODATA 2022"))


@theorem
def the_bohr_radius_follows():
    return agrees(bohr_radius, measured("5.29177210544(82)e-11 m", "CODATA 2022"))


@theorem
def orbits_hold_whole_waves():
    """In Bohr's picture, level n holds n waves of `matter_waves` around a circle."""

    def fits(n):
        around, speed = 2 * pi * n**2 * bohr_radius, _c * _alpha / n
        return agrees(around, n * _matter_waves.wavelength(_electron * speed))

    return all(fits(n) for n in (1, 2, 3))


@theorem
def taking_the_electron_away_costs_13_6_electronvolts():
    return abs(-energy(1, _hydrogen) - quantity("13.598 eV")) < quantity("0.001 eV")


@theorem
def hydrogen_glows_red_at_656_nanometres():
    """The line H-alpha, at 656.46 nm in a vacuum."""
    return rydberg_formula(quantity("656.46 nm"), 3, 2, _hydrogen)


@theorem
def deuterium_glows_at_a_slightly_shorter_wavelength():
    gap = wavelength(3, 2, _hydrogen) - wavelength(3, 2, _isotopes.isotope(H, 2))
    return abs(gap - quantity("0.179 nm")) < quantity("0.001 nm")


@theorem
def a_level_holds_twice_n_squared_electrons():
    return all(len(states(n)) == 2 * n**2 for n in range(1, 8))


@theorem
def the_second_s_state_cannot_fall_by_one_photon():
    return allowed_transition((2, 1, 0), (1, 0, 0)) and not allowed_transition((2, 0, 0), (1, 0, 0))


@theorem
def a_helium_ion_holds_its_electron_four_times_as_tightly():
    """Two protons count squared. Measured: 54.418 eV."""
    helium = _isotopes.isotope(He, 4)
    return abs(-energy(1, helium) - quantity("54.418 eV")) < quantity("0.003 eV") and agrees(
        energy(2, helium) * 4, energy(1, helium)
    )


@theorem
def a_line_that_is_slightly_off_is_not_hydrogen():
    """Nor may a photon change l by more than one, or leave it as it was."""
    steep = ((3, 2, 2), (1, 0, 0)), ((3, 2, 2), (2, 1, 0))
    return not rydberg_formula(quantity("656.3 nm"), 3, 2, _hydrogen) and not any(
        allowed_transition(*case) for case in steep
    )
