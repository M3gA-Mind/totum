"""How an excited nucleus sheds energy as light.

A photon carries away a whole number L, of at least 1, of units of angular momentum. Radiation
is electric or magnetic, and the change of parity decides which. The more angular momentum, the
slower the decay, by a factor of about a million for each unit. That is why some excited
states last for hours.
"""

# Neighbours in a list, two at a time: (a, b), (b, c), and so on.
from itertools import pairwise as _pairwise

use("sources")

# The fine-structure constant, the speed of light, and Planck's h / 2 pi.
_constants = use("constants")
_counting = use("counting")
_alpha, _c = _constants.fine_structure, _constants.speed_of_light
_hbar = _constants.reduced_planck

# Other programs of the library that this one builds on.
_isotopes = use("isotopes")
_light = use("light")
_particles = use("particles")
_tunnelling = use("alpha_tunnelling")
_half = exact("1/2")

# The two kinds of radiation.
ELECTRIC, MAGNETIC = "electric", "magnetic"

# States as (spin, parity) and energy above the lowest. Energies and half-lives of the long-lived
# ones are from NUBASE2020; the levels of nickel-60 are from the ENSDF database at
# https://www.nndc.bnl.gov/ensdf.
# Technetium-99m first steps down by 2 keV to a state of spin 7/2, and then by 140.5 keV.
technetium_99m = thing(
    "Tc-99m",
    states=((_half, -1), (exact("7/2"), 1)),
    energy=measured("142.6836(11) keV", "nubase-2020"),
    half_life=measured("6.0066(2) h", "nubase-2020"),
)

# Barium-137m steps down by 661.7 keV in one go, from spin 11/2 to 3/2.
barium_137m = thing(
    "Ba-137m",
    states=((exact("11/2"), -1), (exact("3/2"), 1)),
    energy=measured("661.659(3) keV", "nubase-2020"),
    half_life=measured("2.552(1) min", "nubase-2020"),
)

# Three levels of nickel-60, from the top: two steps down give two photons.
nickel_60_levels = (quantity("2505.75 keV"), quantity("1332.51 keV"), quantity("0 keV"))


def carries(order, kind):
    """The parity of a photon with `order` units of angular momentum."""
    _counting.no_truth_values(order=order)
    # Electric radiation of order L has parity (-1)^L, and magnetic the other.
    return (-1) ** (order if kind == ELECTRIC else order + 1)


def _a_photon_between_two_states(before, after, order, kind):
    """The order is a whole number from 1, the kind is electric or magnetic, and each state has a
    spin of 0 or more and a parity of 1 or -1.
    """
    return (
        isinstance(order, int)
        and order >= 1
        and kind in (ELECTRIC, MAGNETIC)
        and all(spin >= 0 and parity in (1, -1) for spin, parity in (before, after))
    )


@law(
    when=_a_photon_between_two_states,
    source=(
        "Weisskopf, Radiative Transition Probabilities in Nuclei (1951), "
        "doi:10.1103/PhysRev.83.1073"
    ),
)
def photon_allowed(before, after, order, kind):
    """Angular momentum and parity are conserved. States are written as (spin, parity)."""
    _counting.no_truth_values(order=order)
    (spin_a, parity_a), (spin_b, parity_b) = before, after

    # The photon's angular momentum must join the two spins, as vectors can: at
    # least their difference and at most their sum. Parity multiplies.
    fits = abs(spin_a - spin_b) <= order <= spin_a + spin_b and order >= 1
    return fits and parity_a == parity_b * carries(order, kind)


def easiest(before, after):
    """The lowest order of radiation that is allowed, which is nearly always the fastest."""
    # Try each order from the least the spins allow, electric before magnetic.
    least = max(1, int(abs(before[0] - after[0])))
    for order in range(least, int(before[0] + after[0]) + 1):
        for kind in (ELECTRIC, MAGNETIC):
            if photon_allowed(before, after, order, kind):
                return order, kind
    raise ChemError("no single photon can do this; two states of spin 0 need another way")


def _odd_product(n):
    """The product of the odd numbers up to an odd n: 1 x 3 x ... x n."""
    result = 1
    for k in range(1, n + 1, 2):
        result *= k
    return result


def single_particle_rate(order, kind, energy, mass_number):
    """How often one proton would emit such a photon (Weisskopf's estimate)."""
    _counting.no_truth_values(order=order, mass_number=mass_number)
    # The radius of the nucleus, and the photon's wavenumber, 2 pi over its
    # wavelength. The nucleus is far smaller than the wavelength, so each unit
    # of order costs (wave * size)^2.
    size = _tunnelling.radius(mass_number)
    wave = energy / (_hbar * _c)
    common = (
        8
        * pi
        * (order + 1)
        / (order * exact(_odd_product(2 * order + 1)) ** 2)
        * _alpha
        * _c
        * wave
        * (wave * size) ** (2 * order)
        * exact(9)
        / ((order + 3) ** 2 * 4 * pi)
    )
    if kind == ELECTRIC:
        return common

    # Magnetic radiation comes from currents and spins, and is weaker.
    slower = _hbar / (_particles.proton.mass * _c * size)
    return common * 10 * slower**2


def recoil(energy, mass_):
    """The energy that the nucleus keeps, because it is pushed back by the photon."""
    return energy**2 / (2 * mass_ * _c**2)


def _single(half_life, order, kind, energy, mass_number):
    """The photon has over 10 keV; below that, electrons of the atom take the energy."""
    return energy > quantity("10 keV")


@law(
    when=_single,
    source=(
        "Weisskopf, Radiative Transition Probabilities in Nuclei (1951), "
        "doi:10.1103/PhysRev.83.1073"
    ),
)
def weisskopf_estimate(half_life, order, kind, energy, mass_number):
    """One proton changing its level gives about the right rate.

    Very approximate: within a factor of 30 for the fourth order. Real states are mixtures of
    many, and the electrons of the atom can take the energy instead of a photon.
    """
    # The half-life that the rate gives, which must be right to within a factor
    # of 30.
    expected = log(2) / single_particle_rate(order, kind, energy, mass_number)
    return expected / 30 < half_life < 30 * expected


@theorem
def nickel_60_gives_the_two_gamma_rays_of_cobalt_60():
    """These 1173 and 1333 keV photons sterilize equipment and treat cancer."""
    top, middle, bottom = nickel_60_levels

    # Each photon carries the gap between two levels.
    return abs(top - middle - quantity("1173.2 keV")) < quantity("0.1 keV") and abs(
        middle - bottom - quantity("1332.5 keV")
    ) < quantity("0.1 keV")


@theorem
def barium_137_needs_the_fourth_order():
    """Its photon must carry four units, so it takes minutes where others take 10^-15 seconds."""
    case = barium_137m

    # From spin 11/2 to 3/2 the photon must carry at least 4 units, with a
    # change of parity.
    order, kind = easiest(*case.states)
    return (order, kind) == (4, MAGNETIC) and weisskopf_estimate(
        case.half_life, order, kind, case.energy, 137
    )


@theorem
def the_thorium_clock_is_outside_the_rule():
    """Its photon has only 8.4 eV, less than its own electrons need to leave."""
    return not weisskopf_estimate.applies(quantity("1 h"), 1, MAGNETIC, quantity("8.4 eV"), 229)


@theorem
def technetium_99_has_no_quick_way_down():
    """This is why hospitals can use it: it lasts six hours."""
    return easiest(*technetium_99m.states) == (3, ELECTRIC)


@theorem
def the_first_order_takes_about_a_ten_thousandth_of_a_picosecond():
    """Blatt and Weisskopf give 1.0e14 A^(2/3) E^3 each second, with E in MeV."""
    rate = single_particle_rate(1, ELECTRIC, quantity("1 MeV"), 1)
    return abs(rate - quantity("1.02e14 s^-1")) < quantity("0.02e14 s^-1")


@theorem
def each_order_is_far_slower_than_the_last():
    """Each added unit of angular momentum slows the photon over 10 000 times.

    Here for photons of 1 MeV, from a nucleus of mass number 125.
    """
    rates = [single_particle_rate(k, ELECTRIC, quantity("1 MeV"), 125) for k in (1, 2, 3, 4)]
    return all(a > 10_000 * b for a, b in _pairwise(rates))


@theorem
def a_photon_has_a_whole_order_and_a_kind():
    """Order 0, or a kind that is neither electric nor magnetic, is refused and not found wrong."""
    two, zero = (exact(2), 1), (exact(0), 1)
    return photon_allowed.applies(two, zero, 2, ELECTRIC) and not any(
        photon_allowed.applies(two, zero, order, kind)
        for order, kind in ((0, ELECTRIC), (2, "gravitational"), (exact("1/2"), MAGNETIC))
    )


@theorem
def two_states_of_spin_zero_cannot_be_joined_by_one_photon():
    """A photon carries at least one unit of spin; two spins of 0 cannot.

    Such a state must lose its energy another way, such as to an electron of the
    atom.
    """
    zero = (exact(0), 1)
    return not any(
        photon_allowed(zero, zero, order, kind)
        for order in (1, 2, 3)
        for kind in (ELECTRIC, MAGNETIC)
    )


@theorem
def the_nucleus_keeps_almost_nothing():
    """Iron-57 keeps 2 meV of 14.4 keV. That is still 400 000 times the width of the line.

    So free iron nuclei cannot absorb each other's light. In a crystal the whole crystal takes
    the push, and they can (Moessbauer).
    """
    # The photon of iron-57 has 14.4 keV. A meV is a thousandth of an
    # electronvolt.
    kept = recoil(quantity("14.4129 keV"), _isotopes.isotope(Fe, 57).mass)

    # A state that lasts a time t is only sharp to about hbar / t in energy.
    # 98.3 ns is the half-life of the excited state of iron-57.
    width = _hbar * log(2) / quantity("98.3 ns")
    return quantity("1.9 meV") < kept < quantity("2.0 meV") and 400_000 < kept / width < 430_000


@theorem
def recoil_is_the_photon_s_own_momentum():
    """The same energy follows from the momentum of the photon in `light` and Newton's laws."""
    energy, mass_ = quantity("14.4129 keV"), _isotopes.isotope(Fe, 57).mass

    # The photon's wavelength is h c / E, and its momentum gives the nucleus a
    # kick of p^2 / 2m.
    wavelength = _constants.planck * _c / energy
    push = _light.photon_momentum(wavelength)
    return agrees(push**2 / (2 * mass_), recoil(energy, mass_))
