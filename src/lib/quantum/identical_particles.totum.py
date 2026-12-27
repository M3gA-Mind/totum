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


# Femtoscopy: how close two identical particles left a collision, read from their momenta.

_FEMTOSCOPY = (
    "Lisa, Pratt, Soltz and Wiedemann, Femtoscopy in relativistic heavy ion collisions: two "
    "decades of progress, Annu. Rev. Nucl. Part. Sci. 55 (2005) 357, "
    "doi:10.1146/annurev.nucl.55.090704.151533, arXiv:nucl-ex/0505014, equations (3), (19) "
    "and (22)"
)
_hbar = _constants.reduced_planck
_FRACTION = type(exact(1))


def _swap_weight(spin):
    """(-1)^(2 s) / (2 s + 1): how much of a pair's spin states a swap adds, less what it takes."""
    spin = checked_spin(spin)
    return (1 if spin.denominator == 1 else -1) / (2 * spin + 1)


def _a_chaoticity(value):
    """An exact fraction of pairs from the source, above 0 and at most 1."""
    return isinstance(value, int | _FRACTION) and not isinstance(value, bool) and 0 < value <= 1


def pair_correlation(spin, chaoticity, radius, momentum):
    """C(Q) = 1 + lambda (-1)^(2 s) / (2 s + 1) exp(-(R Q / hbar)^2), for a Gaussian source.

    Two identical, unpolarised particles of spin s with relative momentum Q = p_a - p_b leave a
    source whose pair separations are Gaussian with radius R. The fraction lambda of pairs that
    come from it is the chaoticity; the rest come from far away and are not correlated.
    """
    if not _a_chaoticity(chaoticity):
        raise ChemError("the chaoticity must be an exact fraction above 0 and at most 1")
    if not radius > 0 * quantity("1 m"):
        raise ChemError(f"the radius must be above zero: it is {radius}")
    width = radius * momentum / _hbar
    return 1 + chaoticity * _swap_weight(spin) * exp(-width * width)


def _a_femtoscopic_pair(spin, chaoticity, radius, momentum):
    """The spin is 0, 1/2, 1, ..., the chaoticity is an exact fraction above 0 and at most 1, the
    radius is above zero and the momentum is a momentum."""
    return (
        is_spin(spin)
        and _a_chaoticity(chaoticity)
        and isinstance(radius, Quantity)
        and isinstance(momentum, Quantity)
        and radius.dimension == quantity("1 m").dimension
        and momentum.dimension == (_hbar / quantity("1 m")).dimension
        and radius > 0 * radius
    )


@law(when=_a_femtoscopic_pair, source=_FEMTOSCOPY)
def femtoscopy(spin, chaoticity, radius, momentum):
    """Identical bosons are found with nearly equal momenta more often, and fermions less often.

    The spin is 0, 1/2, 1, ..., the chaoticity is an exact fraction above 0 and at most 1, the
    radius is above zero and the momentum is a momentum. Equation (3) gives C - 1 as the source
    S(r) averaged against |phi|^2 - 1. For free, identical particles phi is the swapped pair of
    plane waves, and the spin states a swap keeps add the two waves while the others subtract
    them, as in `exchange_area`. Averaged over a Gaussian source that is equation (19),
    C = 1 + exp(-(R Q)^2) for spinless bosons, here with the spin weight (-1)^(2 s) / (2 s + 1).
    Equation (22) mutes it by lambda. The check takes the pair at Q = 0 from `exchange_area` with
    equal waves, and finds C(Q) between 1 and that value. No Coulomb or strong force between
    the two is included.
    """
    peak = (1 - chaoticity) + chaoticity * exchange_area(1, 1, spin) / 2
    found = pair_correlation(spin, chaoticity, radius, momentum)
    at_rest = pair_correlation(spin, chaoticity, radius, 0 * momentum)
    return agrees(at_rest, peak) and min(peak, 1) <= found <= max(peak, 1)


@theorem
def identical_pions_from_one_fermi_double_up_and_protons_halve():
    """Two pions with the same momentum are found twice as often as unrelated ones.

    Spin-1/2 pairs are found half as often, and only one pair in four of spin 3/2 is lost. At
    R Q / hbar = 1 the pion excess has fallen to e^-1, a little over a third. When half the
    pions come from far away, the peak is 3/2.
    """
    fermi = quantity("1 fm")
    one = _hbar / fermi
    return (
        femtoscopy(0, 1, fermi, 0 * one)
        and pair_correlation(0, 1, fermi, 0 * one) == 2
        and pair_correlation(exact("1/2"), 1, fermi, 0 * one) == exact("1/2")
        and pair_correlation(exact("3/2"), 1, fermi, 0 * one) == exact("3/4")
        and pair_correlation(0, exact("1/2"), fermi, 0 * one) == exact("3/2")
        and femtoscopy(0, 1, fermi, one)
        and exact("1.36") < pair_correlation(0, 1, fermi, one) < exact("1.37")
        and femtoscopy(exact("1/2"), exact("1/2"), fermi, 2 * one)
        and not femtoscopy.applies(0, 0, fermi, one)
    )
