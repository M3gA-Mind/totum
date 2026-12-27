"""How an excited nucleus sheds energy as light.

A photon carries away a whole number L, of at least 1, of units of angular momentum. Radiation
is electric or magnetic, and the change of parity decides which. The more angular momentum, the
slower the decay, by a factor of about a million for each unit. That is why some excited
states last for hours.

A deformed nucleus gives out quadrupole light far faster than one proton would: samarium-152 a
hundred and forty times faster. The measured strength B(E2) gives its deformation and its
intrinsic quadrupole moment.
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


def electric_rate(order, energy, strength):
    """How often a nucleus gives out electric radiation of this order, from its strength.

    The `strength` is the reduced transition probability B(EL) of the step down, over e^2, so an
    area to the power `order`. The rate is 8 pi (L + 1) / (L ((2L + 1)!!)^2) alpha c k^(2L + 1)
    B(EL) / e^2, with k the photon's wavenumber. The nucleus must be far smaller than the
    wavelength.
    """
    _counting.no_truth_values(order=order)
    # The photon's wavenumber, 2 pi over its wavelength.
    wave = energy / (_hbar * _c)
    return (
        8
        * pi
        * (order + 1)
        / (order * exact(_odd_product(2 * order + 1)) ** 2)
        * _alpha
        * _c
        * wave ** (2 * order + 1)
        * strength
    )


def single_particle_rate(order, kind, energy, mass_number):
    """How often one proton would emit such a photon (Weisskopf's estimate)."""
    _counting.no_truth_values(order=order, mass_number=mass_number)
    # The radius of the nucleus. One proton moving within it has the strength
    # (3 / (L + 3))^2 R^(2L) / (4 pi). The nucleus is far smaller than the
    # wavelength, so each unit of order costs (wave * size)^2.
    size = _tunnelling.radius(mass_number)
    common = electric_rate(
        order, energy, exact(9) * size ** (2 * order) / ((order + 3) ** 2 * 4 * pi)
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


# Raman, Nestor and Tikkanen, Atomic Data and Nuclear Data Tables 78, 1 (2001): the radius of the
# charge is R0 = 1.2 A^(1/3) fm, as in their Table I.
_RAMAN = (
    "Raman, Nestor and Tikkanen, Transition probability from the ground to the first-excited 2+"
    " state of even-even nuclides, At. Data Nucl. Data Tables 78, 1 (2001),"
    " doi:10.1006/adnd.2001.0858"
)


def _even_even(protons, mass_number):
    """Whether the nucleus has a positive, even number of protons and of neutrons."""
    whole = all(isinstance(n, int) and not isinstance(n, bool) for n in (protons, mass_number))
    return whole and protons > 0 and mass_number > protons and protons % 2 == 0 == mass_number % 2


def _charge_radius_squared(mass_number):
    """R0^2 for R0 = 1.2 A^(1/3) fm, kept exact as 1.44 A^(2/3) fm^2."""
    return quantity("1.44 fm^2") * exp(2 * log(exact(mass_number)) / 3)


def first_2_strength_up(strength_down):
    """B(E2) up from a 0+ ground state to a 2+ state: five states of 2+ to one of 0+, so five
    times B(E2) down.
    """
    return 5 * strength_down


def deformation(strength_up, protons, mass_number):
    """The quadrupole deformation beta = 4 pi / (3 Z R0^2) sqrt(B(E2) up / e^2).

    The `strength_up` is B(E2; 0+ to 2+) over e^2, an area squared.
    """
    if not _even_even(protons, mass_number):
        raise ChemError(
            f"the nucleus needs an even, positive number of protons and of neutrons:"
            f" {protons} protons in {mass_number} nucleons"
        )
    _counting.no_truth_values(strength_up=strength_up)
    if not strength_up > 0 * quantity("1 fm^4"):
        raise ChemError(f"the strength must be above zero: it is {strength_up}")
    return 4 * pi * sqrt(strength_up) / (3 * protons * _charge_radius_squared(mass_number))


def _even_even_with_strength(beta, strength_up, protons, mass_number):
    """The nucleus has an even, positive number of protons and of neutrons, and the strength is
    above zero.
    """
    return _even_even(protons, mass_number) and strength_up > 0 * strength_up


@law(when=_even_even_with_strength, source=_RAMAN + ", eq. 2")
def quadrupole_deformation(beta, strength_up, protons, mass_number):
    """The charge of the nucleus, spread evenly out to R(theta, phi) and none beyond, has
    beta = 4 pi / (3 Z R0^2) sqrt(B(E2) up / e^2), with R0 = 1.2 A^(1/3) fm.

    It depends on that model, and it is a guide to, not the same as, the deformation beta_2 of
    the nuclear potential.
    """
    return agrees(beta, deformation(strength_up, protons, mass_number))


def _positive_strength(moment, strength_up):
    """The strength is above zero."""
    return strength_up > 0 * strength_up


@law(when=_positive_strength, source=_RAMAN + ", eq. 14 and Table I")
def intrinsic_quadrupole(moment, strength_up):
    """A rotating deformed nucleus has B(E2) up = (5 / (16 pi)) e^2 Q0^2."""
    return agrees(moment, sqrt(16 * pi * strength_up / 5))


def first_2_gamma_lifetime(energy, strength_up):
    """The mean life of the first 2+ state of an even-even nucleus, if it only gave out light.

    The E2 rate down uses B(E2) down, which is a fifth of B(E2) up. Electrons of the atom can
    take the energy instead, so the mean life is this over 1 + alpha, the conversion coefficient.
    """
    _counting.no_truth_values(strength_up=strength_up)
    if not (energy > 0 * energy and strength_up > 0 * strength_up):
        raise ChemError(f"the energy and strength must be above zero: {energy}, {strength_up}")
    return 1 / electric_rate(2, energy, strength_up / 5)


def _positive_energy_and_strength(time, energy, strength_up):
    """The energy and the strength are above zero."""
    return energy > 0 * energy and strength_up > 0 * strength_up


@law(when=_positive_energy_and_strength, source=_RAMAN + ", eq. 1")
def first_2_lifetime(time, energy, strength_up):
    """tau (1 + alpha) = 40.81e13 E^-5 [B(E2) up / e^2 b^2]^-1 ps, with E in keV.

    `time` is the mean life tau times 1 + alpha. The number comes from the rate of electric
    quadrupole light, for a nucleus far smaller than the wavelength.
    """
    return agrees(time, first_2_gamma_lifetime(energy, strength_up))


# Samarium-152 and uranium-238 in Table I of Raman, Nestor and Tikkanen: the energy of the first
# 2+ state, B(E2) up in e^2 b^2 (1 b = 100 fm^2), its mean life, beta and Q0. The conversion
# coefficient of samarium, 1.141, is calculated (code ICCDF), and the table takes it as exact.
# Uranium's mean life, 303(8) ps, is too uncertain for `agrees`, and its conversion coefficient
# of 609 leaves light a share of 1 in 610, so only its beta and Q0 are used.
_SAMARIUM = {
    "energy": measured("121.7817(2) keV", "raman-2001-be2"),
    "strength": measured("3.46(6)", "raman-2001-be2") * quantity("1e4 fm^4"),
    "life": measured("2060(25) ps", "raman-2001-be2"),
    "beta": measured("0.3064(27)", "raman-2001-be2"),
    "moment": measured("5.90(5)", "raman-2001-be2") * quantity("100 fm^2"),
    "conversion": exact("1.141"),
}
_URANIUM = {
    "strength": measured("12.09(20)", "raman-2001-be2") * quantity("1e4 fm^4"),
    "beta": measured("0.2863(24)", "raman-2001-be2"),
    "moment": measured("11.02(9)", "raman-2001-be2") * quantity("100 fm^2"),
}


@theorem
def samarium_152_and_uranium_238_match_their_table():
    """Raman, Nestor and Tikkanen list beta, Q0 and the mean life with B(E2) up.

    They worked out beta and Q0 from B(E2) with these formulas, and B(E2) partly from the mean
    lives, so this checks the formulas and the rate of quadrupole light, and not a model of the
    nucleus.
    """
    checks = []
    for case, protons, mass_number in ((_SAMARIUM, 62, 152), (_URANIUM, 92, 238)):
        strength = case["strength"]
        beta = deformation(strength, protons, mass_number)
        moment = sqrt(16 * pi * strength / 5)
        checks += [
            quadrupole_deformation(case["beta"], strength, protons, mass_number),
            agrees(beta, case["beta"]),
            intrinsic_quadrupole(case["moment"], strength),
            agrees(moment, case["moment"]),
        ]
    samarium = _SAMARIUM["strength"]
    light = first_2_gamma_lifetime(_SAMARIUM["energy"], samarium)
    share = 1 + _SAMARIUM["conversion"]
    return (
        all(checks)
        and first_2_lifetime(_SAMARIUM["life"] * share, _SAMARIUM["energy"], samarium)
        and agrees(light / share, _SAMARIUM["life"])
    )


@theorem
def the_quadrupole_rate_gives_the_tables_40_81e13():
    """Eq. 1 of Raman, Nestor and Tikkanen: 40.81e13 ps at 1 keV and 1 e^2 b^2, to four digits.

    Their single-particle B(E2) up, 2.97e-5 A^(4/3) e^2 b^2 (eq. 3), is five times Weisskopf's
    strength down with R = 1.2 A^(1/3) fm, so samarium-152 is about 144 times one proton.
    """
    unit = quantity("1e4 fm^4")
    life = first_2_gamma_lifetime(quantity("1 keV"), unit)
    one = first_2_strength_up(exact(9) * _tunnelling.radius(152) ** 4 / (25 * 4 * pi))
    table = exact("2.97e-5") * unit * exp(4 * log(exact(152)) / 3)
    collective = _SAMARIUM["strength"] / one
    return (
        abs(life / quantity("40.81e13 ps") - 1) < exact("1/4000")
        and abs(one / table - 1) < exact("1/500")
        and 130 < collective < 160
        and agrees(
            electric_rate(2, quantity("1 MeV"), one / 5),
            single_particle_rate(2, ELECTRIC, quantity("1 MeV"), 152),
        )
    )


@theorem
def only_an_even_even_nucleus_with_a_strength_has_a_deformation():
    """Odd protons or neutrons, a strength of zero, and a missing energy are outside the ranges."""
    strength = _SAMARIUM["strength"]
    zero = 0 * strength
    return (
        quadrupole_deformation.applies(exact("0.3"), strength, 62, 152)
        and not quadrupole_deformation.applies(exact("0.3"), strength, 63, 152)
        and not quadrupole_deformation.applies(exact("0.3"), strength, 62, 153)
        and not quadrupole_deformation.applies(exact("0.3"), zero, 62, 152)
        and not quadrupole_deformation.applies(exact("0.3"), strength, 62, 62)
        and not quadrupole_deformation.applies(exact("0.3"), strength, True, 152)
        and intrinsic_quadrupole.applies(_SAMARIUM["moment"], strength)
        and not intrinsic_quadrupole.applies(_SAMARIUM["moment"], zero)
        and first_2_lifetime.applies(_SAMARIUM["life"], _SAMARIUM["energy"], strength)
        and not first_2_lifetime.applies(_SAMARIUM["life"], 0 * _SAMARIUM["energy"], strength)
        and not first_2_lifetime.applies(_SAMARIUM["life"], _SAMARIUM["energy"], zero)
    )


# How often a nucleus in a crystal gives out its photon with no recoil at all (Moessbauer).

_LAMB_MOESSBAUER = (
    "Moessbauer, Z. Phys. 151 (1958) 124, doi:10.1007/BF01344210, with the Debye form of the "
    "Lamb-Moessbauer factor as stated in Li, Vagizov, Goruganti, Ross, Xu, Cao and Dong, "
    "Coupled atomic motion and spin-glass transition in FeAl2, arXiv:cond-mat/0308471, "
    "doi:10.48550/arXiv.cond-mat/0308471, equation (1)"
)
_kB = _constants.boltzmann


def _cold_crystal(energy, mass_, debye_temperature, temperature):
    """The photon's energy, the mass and the Debye temperature are above zero, and the
    temperature is from zero up to a tenth of the Debye temperature."""
    try:
        return (
            energy > 0 * quantity("1 eV")
            and mass_ > 0 * quantity("1 kg")
            and debye_temperature > 0 * quantity("1 K")
            and 0 * temperature <= temperature <= debye_temperature / 10
        )
    except ChemError, TypeError:
        return False


def mean_square_displacement(mass_, debye_temperature, temperature):
    """<x^2> = (3 hbar^2 / (m k theta)) (1/4 + (pi^2 / 6) (T / theta)^2) along one line.

    That is a Debye crystal far below its Debye temperature theta: the 1/4 is the swing that
    stays at absolute zero, and the rest is heat.
    """
    if not _cold_crystal(quantity("1 eV"), mass_, debye_temperature, temperature):
        raise ChemError("give a mass and a Debye temperature above zero, and T up to theta / 10")
    ratio = temperature / debye_temperature
    return 3 * _hbar**2 / (mass_ * _kB * debye_temperature) * (exact("1/4") + pi**2 / 6 * ratio**2)


def recoilless_fraction(energy, mass_, debye_temperature, temperature):
    """f = exp(-k^2 <x^2>): the share of photons that leave with the whole crystal as the recoil."""
    wavenumber = energy / (_hbar * _c)
    return exp(-(wavenumber**2) * mean_square_displacement(mass_, debye_temperature, temperature))


@law(when=_cold_crystal, source=_LAMB_MOESSBAUER)
def lamb_moessbauer(energy, mass_, debye_temperature, temperature):
    """f = exp(-2W) with 2W = (6 E_R / (k theta)) (1/4 + (pi^2 / 6) (T / theta)^2).

    The photon's energy, the mass and the Debye temperature are above zero, and the
    temperature is from zero up to a tenth of the Debye temperature. A nucleus bound in a
    crystal gives its photon's push to the whole crystal a share f of the time, and then the
    line keeps its full energy. For harmonic motion f = exp(-k^2 <x^2>), and in a Debye crystal
    2W = (6 E_R / (k theta)) (1/4 + (T / theta)^2 times the integral of x / (e^x - 1) from 0
    to theta / T). Far below theta the integral is pi^2 / 6, short by under 5e-4 at a tenth of
    theta. The check works out 2W from the free recoil E_R = E^2 / (2 m c^2) and from
    k^2 <x^2>, with k = E / (hbar c), and finds f from 0 to 1. Refused: a crystal warmer than a
    tenth of its Debye temperature.
    """
    ratio = temperature / debye_temperature
    exponent = 6 * recoil(energy, mass_) / (_kB * debye_temperature)
    exponent *= exact("1/4") + pi**2 / 6 * ratio**2
    fraction = recoilless_fraction(energy, mass_, debye_temperature, temperature)
    return agrees(fraction, exp(-exponent)) and 0 < fraction <= 1


@theorem
def iron_57_in_a_crystal_with_a_400_kelvin_debye_temperature_skips_recoil_eleven_times_in_twelve():
    """At absolute zero 2W = 3 E_R / (2 k theta): about 0.085, so f is about 0.918.

    Iron-57's 14.4 keV photon would give a free nucleus 2 meV. In a crystal whose Debye
    temperature is 400 K (a value picked for the example), f falls a little by 40 K, and a
    crystal at 50 K is outside the range.
    """
    energy, mass_ = quantity("14.4129 keV"), _isotopes.isotope(Fe, 57).mass
    theta, cold, warm = quantity("400 K"), quantity("0 K"), quantity("40 K")
    zero = recoilless_fraction(energy, mass_, theta, cold)
    return (
        lamb_moessbauer(energy, mass_, theta, cold)
        and lamb_moessbauer(energy, mass_, theta, warm)
        and exact("0.91") < zero < exact("0.92")
        and recoilless_fraction(energy, mass_, theta, warm) < zero
        and not lamb_moessbauer.applies(energy, mass_, theta, quantity("50 K"))
    )
