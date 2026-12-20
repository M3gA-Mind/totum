"""Particles that cannot be told apart.

Swapping two fermions (spin 1/2, 3/2, ...) flips the sign of their state. Swapping two bosons
(spin 0, 1, ...) changes nothing. The sign decides how matter is built.
"""

from math import comb as _comb

_constants = use("constants")
_counting = use("counting")

# Boltzmann's constant k, which turns a temperature into an energy.
_k = _constants.boltzmann
_particles = use("particles")
_superposition = use("superposition")


def is_fermion(particle):
    """Whether its spin is half of an odd number."""
    return (2 * particle.spin) % 2 == 1


def is_spin(spin: object):
    """Whether `spin` is 0, 1/2, 1, 3/2, ... as a number. It never raises, so a range can use it."""
    if isinstance(spin, bool):
        return False
    try:
        return spin >= 0 and (2 * spin).denominator == 1
    except TypeError, AttributeError:
        return False


def checked_spin(spin):
    """The spin as an exact fraction, or a refusal if no particle has it."""
    _counting.no_truth_values(spin=spin)
    spin = exact(spin) if isinstance(spin, int) and not isinstance(spin, bool) else spin
    if not is_spin(spin):
        raise ChemError(
            f"the spin must be 0, 1/2, 1, 3/2, and so on, as a fraction: it is {spin!r}"
        )
    return spin


def symmetric_share(spin):
    """The share of the spin states of two particles that a swap leaves alone.

    Whole spin (bosons): (s + 1) / (2 s + 1) of the states are symmetric. Half-whole spin
    (fermions): s / (2 s + 1) are. The rest change sign. For spin 1/2 that is 1/4 and 3/4.
    """
    spin = checked_spin(spin)
    states = 2 * spin + 1
    return (spin + 1) / states if spin.denominator == 1 else spin / states


def exchange_area(here, partner, spin):
    """The chance of an event of two identical particles that are not polarised, from two waves.

    `here` is the wave that takes particle 1 to the detector, and `partner` the wave that takes
    particle 2 there. They are the same event. Each is a number or an amplitude, such as a
    scattered wave with a phase. The symmetric spin states add the waves, and the others subtract
    them, so the area is share |here + partner|^2 + (1 - share) |here - partner|^2. For waves
    without phase this is here^2 + partner^2 + (-1)^(2 s) 2 here partner / (2 s + 1). Use it for any
    two identical particles that are sent at each other, or that are found at two places.
    """
    share = symmetric_share(spin)

    def size(wave):
        """The squared size of a wave: a chance for an amplitude, and a square for a number."""
        return wave.probability if hasattr(wave, "probability") else wave**2

    return share * size(here + partner) + (1 - share) * size(here - partner)


def both_found(first_in_a, first_in_b, second_in_a, second_in_b, fermions: bool):
    """The chance to find two identical particles at two places.

    Each argument is the amplitude for a one-particle state at a place: `first_in_a` is the
    first state at place a. Which particle came from which state is not recorded, so the two
    ways add, with a minus sign for fermions.
    """
    # The second way: each particle ends up at the place of the other.
    swapped = second_in_a * first_in_b
    ways = [first_in_a * second_in_b, -swapped if fermions else swapped]
    return _superposition.chance(ways) / 2


def _occupation_numbers(occupation):
    """Each occupation is a whole number, not below zero."""
    return all(isinstance(number, int) and number >= 0 for number in occupation)


@law(
    when=_occupation_numbers,
    source="W. Pauli, Exclusion principle and quantum mechanics, Nobel Lecture (1946)",
)
def exclusion(occupation):
    """No two identical fermions share a state (Pauli). The case lists how many fill each."""
    return all(number in (0, 1) for number in occupation)


def arrangements(particles, states, fermions: bool):
    """How many ways there are to share identical particles among states of equal energy."""
    _counting.no_truth_values(particles=particles, states=states)
    # Fermions take a set of states, one each; bosons may pile any number into
    # one state.
    return _comb(states, particles) if fermions else _comb(states + particles - 1, particles)


def mean_occupation(energy, filling_level, temperature, fermions: bool):
    """How many particles a state holds on average, in equilibrium.

    `filling_level` is the chemical potential. Fermi-Dirac for fermions, and Bose-Einstein for
    bosons, whose states must all lie above the filling level.
    """
    # How far the state lies above the filling level, in units of k T, as an
    # exponential.
    factor = exp((energy - filling_level) / (_k * temperature))
    if fermions:
        return 1 / (factor + 1)
    if not factor > 1:
        raise ChemError("the energy of a boson state must be above the filling level")
    return 1 / (factor - 1)


def fermi_energy(density, mass_):
    """The highest filled energy of cold spin-1/2 fermions, from how many there are per volume."""
    # Two spins and a sphere of states in momentum: the radius k_F has k_F^3 = 3
    # pi^2 n.
    number = 3 * pi**2 * density * quantity("1 m^3")
    wave_number = exp(log(number) / 3) * quantity("1 m^-1")
    return (_constants.reduced_planck * wave_number) ** 2 / (2 * mass_)


@theorem
def electrons_are_fermions_and_photons_are_bosons():
    """The electron has spin 1/2, so it is a fermion; the photon has spin 1, so
    it is a boson."""
    return is_fermion(_particles.electron) and not is_fermion(_particles.photon)


@theorem
def fermions_are_never_found_in_one_state():
    """Two particles in the same state have the same amplitudes, so the two ways cancel."""
    # Two amplitudes whose chances, 0.36 and 0.64, add up to 1.
    a, b = amplitude(exact("0.6")), amplitude(0, exact("0.8"))
    return both_found(a, b, a, b, fermions=True) == 0


@theorem
def bosons_like_company():
    """Two bosons are found together twice as often as two particles that are
    told apart.

    Their two ways add, where those of fermions cancel.
    """
    a, b = amplitude(exact("0.6")), amplitude(0, exact("0.8"))
    apart = a.probability * b.probability
    return both_found(a, b, a, b, fermions=False) == 2 * apart


@theorem
def two_electrons_cannot_share_a_state():
    """One electron in each of two states is allowed; two in one state are
    not."""
    return exclusion([1, 1, 0]) and not exclusion([2, 0, 0])


@theorem
def two_particles_in_three_states():
    """Two fermions fit 3 ways into three states, and two bosons 6, as they may
    share one."""
    return arrangements(2, 3, fermions=True) == 3 and arrangements(2, 3, fermions=False) == 6


@theorem
def a_fermion_state_at_the_filling_level_is_half_full():
    """At the filling level, the chance that a fermion state is taken is exactly
    one half."""
    level, room = quantity("5 eV"), quantity("300 K")
    return mean_occupation(level, level, room, fermions=True) == exact("1/2")


@theorem
def far_above_the_filling_level_the_difference_vanishes():
    """Both then follow the same exponential, which `statistical_mechanics` uses."""
    # One electronvolt above the filling level at room temperature, about 39 k
    # T.
    case = (quantity("1 eV"), quantity("0 eV"), quantity("300 K"))
    fermion, boson = (mean_occupation(*case, fermions=kind) for kind in (True, False))
    return abs(fermion / boson - 1) < exact("1e-16")


@theorem
def electrons_in_copper_reach_about_7_electronvolts():
    """Copper has 8.96 g/cm^3 and gives one electron per atom to the whole metal."""
    # Copper's density over the mass of one mole of it gives moles per volume;
    # times Avogadro's number, 6.022e23 a mole, it gives atoms, and so free
    # electrons, per volume.
    per_volume = quantity("8.96 g cm^-3") / (mass(Cu) * quantity("1 g/mol"))
    highest = fermi_energy(per_volume * _constants.avogadro, _particles.electron.mass)
    return abs(highest - quantity("7.04 eV")) < quantity("0.02 eV")


@theorem
def a_swap_of_two_waves_follows_the_spin_count_for_every_spin_and_every_pair_of_waves():
    """For all waves a and b and spins s, the swap adds 2 a b / (2 s + 1), with a sign for the kind.

    A fraction (s + 1) / (2 s + 1) of the spin states of two bosons is symmetric, and they scatter
    as (a + b)^2, while the rest scatter as (a - b)^2. For two fermions the fraction s / (2 s + 1)
    is symmetric. Added up, bosons give a^2 + b^2 + 2 a b / (2 s + 1), and fermions give
    a^2 + b^2 - 2 a b / (2 s + 1), which is Mott's third term. The last line shows the shares of
    all spin states come to 1.
    """
    a, b = unknown("a"), unknown("b")
    s = unknown("s", above=exact("-1/2"))
    states = 2 * s + 1
    bosons = ((s + 1) * (a + b) ** 2 + s * (a - b) ** 2) / states
    fermions = (s * (a + b) ** 2 + (s + 1) * (a - b) ** 2) / states
    return (
        show(bosons == a**2 + b**2 + 2 * a * b / states)
        and show(fermions == a**2 + b**2 - 2 * a * b / states)
        and show((s + 1) / states + s / states == 1)
    )


@theorem
def the_exchange_area_of_two_real_waves_follows_the_spin_count_and_refuses_no_spin():
    """For spin 0, 1/2 and 1: the area is a^2 + b^2, plus or minus 2 a b / (2 s + 1).

    The sign is plus for bosons and minus for fermions. Spin 1/3 and -1/2 are refused.
    """
    a, b = quantity("3 m"), quantity("2 m")
    half = exact("1/2")
    refused = []
    for spin in (exact("1/3"), -half):
        try:
            exchange_area(a, b, spin)
        except ChemError:
            refused.append(spin)
    square = quantity("1 m^2")
    return (
        exchange_area(a, b, 0) == 25 * square
        and exchange_area(a, b, half) == 7 * square
        and exchange_area(a, b, 1) == 17 * square
        and len(refused) == 2
    )


@theorem
def an_occupation_is_a_whole_number_not_below_zero():
    """A negative count, and half a particle, are refused, and not found to break the rule."""
    return exclusion.applies([1, 0, 1]) and not any(
        exclusion.applies(filling) for filling in ([-1, 0], [exact("1/2"), 0])
    )
