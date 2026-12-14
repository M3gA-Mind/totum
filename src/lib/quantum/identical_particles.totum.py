"""Particles that cannot be told apart.

Swapping two fermions (spin 1/2, 3/2, ...) flips the sign of their state. Swapping two bosons
(spin 0, 1, ...) changes nothing. The sign decides how matter is built.
"""

from math import comb as _comb

from totum import *

_constants = use("constants")
_k = _constants.boltzmann
_particles = use("particles")
_superposition = use("superposition")


def is_fermion(particle):
    """Whether its spin is half of an odd number."""
    return (2 * particle.spin) % 2 == 1


def both_found(first_in_a, first_in_b, second_in_a, second_in_b, fermions):
    """The chance to find two identical particles at two places.

    Each argument is the amplitude for a one-particle state at a place: `first_in_a` is the
    first state at place a. Which particle came from which state is not recorded, so the two
    ways add, with a minus sign for fermions.
    """
    swapped = second_in_a * first_in_b
    ways = [first_in_a * second_in_b, -swapped if fermions else swapped]
    return _superposition.chance(ways) / 2


@law
def exclusion(occupation):
    """No two identical fermions share a state (Pauli). The case lists how many fill each."""
    return all(number in (0, 1) for number in occupation)


def arrangements(particles, states, fermions):
    """How many ways there are to share identical particles among states of equal energy."""
    return _comb(states, particles) if fermions else _comb(states + particles - 1, particles)


def mean_occupation(energy, filling_level, temperature, fermions):
    """How many particles a state holds on average, in equilibrium.

    `filling_level` is the chemical potential. Fermi-Dirac for fermions, and Bose-Einstein for
    bosons, whose states must all lie above the filling level.
    """
    factor = exp((energy - filling_level) / (_k * temperature))
    if fermions:
        return 1 / (factor + 1)
    if not factor > 1:
        raise ChemError("the energy of a boson state must be above the filling level")
    return 1 / (factor - 1)


def fermi_energy(density, mass_):
    """The highest filled energy of cold spin-1/2 fermions, from how many there are per volume."""
    number = 3 * pi**2 * density * quantity("1 m^3")
    wave_number = exp(log(number) / 3) * quantity("1 m^-1")
    return (_constants.reduced_planck * wave_number) ** 2 / (2 * mass_)


@theorem
def electrons_are_fermions_and_photons_are_bosons():
    return is_fermion(_particles.electron) and not is_fermion(_particles.photon)


@theorem
def fermions_are_never_found_in_one_state():
    """Two particles in the same state have the same amplitudes, so the two ways cancel."""
    a, b = amplitude(exact("0.6")), amplitude(0, exact("0.8"))
    return both_found(a, b, a, b, fermions=True) == 0


@theorem
def bosons_like_company():
    a, b = amplitude(exact("0.6")), amplitude(0, exact("0.8"))
    apart = a.probability * b.probability
    return both_found(a, b, a, b, fermions=False) == 2 * apart


@theorem
def two_electrons_cannot_share_a_state():
    return exclusion([1, 1, 0]) and not exclusion([2, 0, 0])


@theorem
def two_particles_in_three_states():
    return arrangements(2, 3, fermions=True) == 3 and arrangements(2, 3, fermions=False) == 6


@theorem
def a_fermion_state_at_the_filling_level_is_half_full():
    level, room = quantity("5 eV"), quantity("300 K")
    return mean_occupation(level, level, room, fermions=True) == exact("1/2")


@theorem
def far_above_the_filling_level_the_difference_vanishes():
    """Both then follow the same exponential, which `statistical_mechanics` uses."""
    case = (quantity("1 eV"), quantity("0 eV"), quantity("300 K"))
    fermion, boson = (mean_occupation(*case, fermions=kind) for kind in (True, False))
    return abs(fermion / boson - 1) < exact("1e-16")


@theorem
def electrons_in_copper_reach_about_7_electronvolts():
    """Copper has 8.96 g/cm^3 and gives one electron per atom to the whole metal."""
    per_volume = quantity("8.96 g cm^-3") / (mass(Cu) * quantity("1 g/mol"))
    highest = fermi_energy(per_volume * _constants.avogadro, _particles.electron.mass)
    return abs(highest - quantity("7.04 eV")) < quantity("0.02 eV")
