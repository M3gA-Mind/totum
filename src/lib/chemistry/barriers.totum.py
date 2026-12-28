"""Rates from the top of a barrier: how fast reactions cross it, and what slows them.

Eyring counts the molecules at the top of a barrier and how fast they roll over it. A heavy
isotope has less zero-point energy to lose on the way up, so it reacts more slowly. Reactions in
steps run at the pace of the slowest, and the fastest are limited only by how fast molecules find
each other (Smoluchowski). `kinetics` has the Arrhenius equation that these refine, and
`statistical_mechanics` the counting that they use.
"""

use("sources")

# The gas constant R, Boltzmann's k, Planck's h, the speed
# of light, and Avogadro's number (the 6.022e23 things in
# a mole), as the `constants` program gives them.
_constants = use("constants")
_counting = use("counting")
_R, _k, _h = _constants.gas_constant, _constants.boltzmann, _constants.planck
_c, _avogadro = _constants.speed_of_light, _constants.avogadro

# Arrhenius and first-order decay, Boltzmann's ratio,
# Stokes drag and spreading, the masses of isotopes, and
# `middle`, which takes the middle of a bounded number.
_kinetics = use("kinetics")
_statistical = use("statistical_mechanics")
_diffusion = use("diffusion")
_isotopes = use("isotopes")
_simulation = use("simulation")

# The standard concentration, one mole per
# litre, that Eyring's rate constants refer to.
_STANDARD = quantity("1 mol/L")


def _above_zero(**values):
    """Refuse a temperature, a rate constant, a time, a radius, or a mass that is zero or less."""
    for name, value in values.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _not_below_zero(**values):
    """Refuse a rate or a wavenumber that is less than none."""
    for name, value in values.items():
        if value < 0 * value:
            raise ChemError(f"the {name} cannot be below zero: it is {value}")


def barrier_energy(enthalpy, entropy, temperature):
    """The free energy of the barrier per mole, from its enthalpy and entropy."""
    return enthalpy - temperature * entropy


def eyring_constant(barrier, temperature, molecularity=1):
    """The rate constant for crossing a barrier of this free energy (Eyring).

    Molecules at the top roll over at kT/h each second. `molecularity` is how many molecules
    meet to climb it, and sets the unit: per second for one, litre per mole per second for two.
    The temperature must be above zero.
    """
    _counting.no_truth_values(molecularity=molecularity)
    _above_zero(temperature=temperature)

    # kT/h is how often the top is crossed; the power
    # of the standard concentration fixes the unit.
    scale = _k * temperature / _h * _STANDARD ** (1 - molecularity)

    # The share of molecules at the top falls as
    # exp(-G/RT) with the free energy G of the barrier.
    return scale * exp(-barrier / (_R * temperature))


def eyring_fit(cold, cold_constant, hot, hot_constant, molecularity=1):
    """The enthalpy and entropy of a barrier, from rate constants at two temperatures.

    The cold temperature must be below the hot one, and both, with both constants, above zero.
    """
    _above_zero(cold=cold, hot=hot, cold_constant=cold_constant, hot_constant=hot_constant)
    if not hot > cold:
        raise ChemError(
            f"the hot temperature must be above the cold one: they are {hot} and {cold}"
        )

    # ln(k/T) falls along 1/T with a slope of enthalpy
    # over R, so two points give the enthalpy.
    slope = log(hot_constant * cold / (cold_constant * hot)) / (1 / cold - 1 / hot)

    # Eyring's formula, turned around, gives the
    # free energy of the barrier at the cold end.
    scaled = cold_constant * _STANDARD ** (molecularity - 1)
    barrier = -_R * cold * log(scaled * _h / (_k * cold))

    # The entropy is what the enthalpy and the free energy leave: G = H - T S.
    return _R * slope, (_R * slope - barrier) / cold


def _rare(rate, enthalpy, entropy, temperature, molecularity):
    """The barrier is over ten times the thermal energy, so few molecules are at the top."""
    if not temperature > 0 * temperature:
        return False
    return barrier_energy(enthalpy, entropy, temperature) > 10 * _R * temperature


@law(
    when=_rare,
    source=("Eyring, J. Chem. Phys. 3:107 (1935), doi:10.1063/1.1749604, the activated complex"),
)
def eyring(rate, enthalpy, entropy, temperature, molecularity):
    """Molecules at the top of a barrier are in balance with those below, and cross at kT/h.

    Approximate: to a third, for reactions that cross once and do not tunnel. The standard
    concentration is 1 mol/L, so `entropy` is the entropy of activation at that standard state.
    Between the ends that fix its enthalpy and entropy, the hydrogen iodide data lie 10 to 24%
    below this form (see the theorem below). A third is wider than that, and it is a limit on
    how far a transmission coefficient of one can be wrong, not a fit: a factor of two fails.
    """
    barrier = barrier_energy(enthalpy, entropy, temperature)
    expected = eyring_constant(barrier, temperature, molecularity)
    return abs(rate - expected) < expected / 3


@law(
    always=(
        "It is an identity of the algebra: the temperature in front of the exponential of Eyring's "
        "rate adds one RT to the enthalpy, at any temperature and for any molecularity."
    ),
    source=(
        "Eyring, J. Chem. Phys. 3:107 (1935), doi:10.1063/1.1749604, the activated "
        "complex; Wikipedia, Eyring equation, "
        "https://en.wikipedia.org/wiki/Eyring_equation, read on 2026-12-20"
    ),
)
def arrhenius_from_eyring(arrhenius_energy, enthalpy, temperature):
    """The Arrhenius energy is the enthalpy of the barrier plus RT, in concentration units.

    This is an identity of the algebra, not a finding about nature: put k = (kT/h) exp(-dG/RT)
    into Ea = RT^2 d ln k / dT, and the T in front of the exponential adds one RT to dH. It
    holds for any molecularity when dH is taken with a concentration standard state (with
    a pressure standard state a gas reaction gains one RT for each molecule that meets).
    Between two temperatures, `temperature` is the one where the slopes of ln k and ln(k/T)
    meet: T1 T2 ln(T2/T1) / (T2 - T1).
    """
    return agrees(arrhenius_energy, enthalpy + _R * temperature)


# Hydrogen iodide coming apart, 2 HI -> H2 + I2: OpenStax, Chemistry 2e, example 12.13,
# https://openstax.org/books/chemistry-2e/pages/12-5-collision-theory (opened; the table gives
# three digits and no error, so one unit in the last digit is assumed). The temperatures are
# those set in the experiment and are taken as exact.
_iodide = {
    quantity("555 K"): measured("3.52(1)e-7 L/mol/s", "openstax-chemistry-2e"),
    quantity("575 K"): measured("1.22(1)e-6 L/mol/s", "openstax-chemistry-2e"),
    quantity("645 K"): measured("8.59(1)e-5 L/mol/s", "openstax-chemistry-2e"),
    quantity("700 K"): measured("1.16(1)e-3 L/mol/s", "openstax-chemistry-2e"),
    quantity("781 K"): measured("3.95(1)e-2 L/mol/s", "openstax-chemistry-2e"),
}

# The coldest and hottest runs fix the enthalpy
# and entropy of the barrier; two molecules meet.
_cold, _hot = min(_iodide), max(_iodide)
_enthalpy, _entropy = eyring_fit(_cold, _iodide[_cold], _hot, _iodide[_hot], 2)


@theorem
def the_middle_rates_of_hydrogen_iodide_are_10_to_24_percent_under_the_eyring_form():
    """The ends give the barrier; the formula is 16, 10 and 24% above the three rates between.

    Only the size of each gap is compared, taken from the middle of each bound: the bounds
    themselves do not decide it (see below), so this is not a proof that the form holds.

    The ends fix both numbers, so only the middle tests the form. Its gaps are real: a
    straight line of ln(k/T) against 1/T through the ends passes above the middle points. The
    data may curve (the enthalpy of the barrier changes with temperature) or scatter; one
    table cannot say which. The enthalpy found, 180 kJ/mol, is a fit and not an independent value.

    The bounds on the middle rates and on the fitted barrier are not independent (the barrier
    comes from the ends), and interval arithmetic cannot know that: it gives the first gap as 16%
    plus or minus 19, and the law cannot be asked at 700 K at all, since its bounds overlap
    with the formula's. So the gaps are taken from the middle of each bound, as a size.
    """
    enthalpy, entropy = _simulation.middle(_enthalpy), _simulation.middle(_entropy)

    def gap(t):
        """How far above the measured rate at `t`
        Eyring's formula is, as a share of it.
        """
        barrier = barrier_energy(enthalpy, entropy, t)
        return eyring_constant(barrier, t, 2) / _simulation.middle(_iodide[t]) - 1

    # Each of the three middle runs is within the law, and 5 to
    # 25% under the formula; the fitted enthalpy is 180 kJ/mol.
    return all(
        eyring(_simulation.middle(_iodide[t]), enthalpy, entropy, t, 2)
        and exact("0.05") < gap(t) < exact("0.25")
        for t in _iodide
        if _cold < t < _hot
    ) and abs(_enthalpy - quantity("180 kJ/mol")) < quantity("1 kJ/mol")


@theorem
def a_rate_ten_times_too_fast_is_refused_and_a_low_barrier_is_outside_the_range():
    """A barrier of 2 kJ/mol is under one thermal energy: nothing waits at the top."""
    t, low = quantity("645 K"), quantity("2 kJ/mol")
    nothing = quantity("0 J/mol/K")

    # Ten and two times the measured rate are refused; the
    # low barrier is out of range, the measured rate in it.
    return (
        not eyring(10 * _iodide[t], _enthalpy, _entropy, t, 2)
        and not eyring(2 * _iodide[t], _enthalpy, _entropy, t, 2)
        and not eyring.applies(quantity("1e12 s^-1"), low, nothing, quantity("300 K"), 1)
        and eyring.applies(_iodide[t], _enthalpy, _entropy, t, 2)
    )


@theorem
def the_two_slopes_of_hydrogen_iodide_differ_by_rt():
    """Arrhenius uses ln k and Eyring ln(k/T), both against 1/T, between the ends.

    The two differ by R T1 T2 ln(T2/T1) / (T2 - T1), which is R times 655 K here.
    """
    energy = _kinetics.activation_energy(_cold, _iodide[_cold], _hot, _iodide[_hot])

    # The temperature at which the two slopes differ by exactly one RT.
    meeting = _cold * _hot * log(_hot / _cold) / (_hot - _cold)

    # One RT holds; two RT, or RT at three times that temperature, does not.
    return (
        arrhenius_from_eyring(energy, _enthalpy, meeting)
        and quantity("650 K") < meeting < quantity("660 K")
        and not arrhenius_from_eyring(energy, _enthalpy + 2 * _R * meeting, meeting)
        and not arrhenius_from_eyring(energy, _enthalpy, 3 * meeting)
    )


# Swings of a bond with a light and a heavy hydrogen: omega_e in cm^-1, from NIST CCCBDB,
# "Experimental Diatomic Data", https://cccbdb.nist.gov/expdiatomicsx.asp (H2 4401.213, D2 3115.5,
# HCl 2990.925, DCl 2145.133, CH 2860.751). CD, 2101.05, is from Zachwieja et al. 2012, in
# Table 2 of https://arxiv.org/abs/1501.01141. The tables give no error: one unit in the last
# digit is assumed. (The NIST page is that of CCCBDB, which lists them as experimental data.)
# Zachwieja et al. 2012, Table 2, https://arxiv.org/abs/1501.01141


def joined_mass(first, second):
    """The mass that a bond swings with, when one end moves against the other."""
    _above_zero(first=first, second=second)
    return first * second / (first + second)


def zero_point_energy(wavenumber):
    """The energy per mole that a bond keeps at absolute zero: half a quantum of its swing."""
    _not_below_zero(wavenumber=wavenumber)

    # A quantum of a swing is h c times its wavenumber;
    # a mole of bonds keeps half of one each.
    return _avogadro * _h * _c * wavenumber / 2


def isotope_ceiling(light, heavy, temperature):
    """How much faster the light isotope reacts, if the whole bond is loose at the top.

    The light bond comes first, and its wavenumber is not below that of the heavy one.
    """
    _not_below_zero(light=light, heavy=heavy)
    _above_zero(temperature=temperature)
    if _simulation.middle(light) < _simulation.middle(heavy):
        raise ChemError(
            f"give the light bond first: it swings faster than the heavy one, but they are "
            f"{light} and {heavy}"
        )

    # The light bond starts higher by this much per
    # molecule, and has that much less to climb.
    gap = (zero_point_energy(light) - zero_point_energy(heavy)) / _avogadro

    # So it is exp(gap / kT) times as likely to reach the top.
    return 1 / _statistical.boltzmann_ratio(gap, temperature)


def _two_swings_and_their_masses(light, heavy, light_mass, heavy_mass):
    """The wavenumbers and the masses are above zero."""
    return all(x > 0 * x for x in (light, heavy, light_mass, heavy_mass))


@law(
    when=_two_swings_and_their_masses,
    source=(
        "OpenStax University Physics Volume 1, §15.1, Simple Harmonic Motion, Eq. 15.9 "
        "(omega = sqrt(k/m)); OpenStax University Physics Volume 3, §9.2, Molecular "
        "Spectra, Eqs. 9.11 and 9.12 (the spring model of a bond). The text does not "
        "work out the reduced mass for the vibration; this law takes it to replace the "
        "mass"
    ),
)
def heavier_swings_slower(light, heavy, light_mass, heavy_mass):
    """The same bond swings at a wavenumber that goes as one over the root of its mass.

    The electrons, and so the spring, are alike. Approximate: to 0.1%. The split between
    electrons and nuclei is not exact, and the electrons follow a nucleus a little: the
    error is of the order of the electron mass over the proton mass, 0.054%. The measured
    gaps are 0.07% (H2 and D2), 0.03% (CH and CD) and 0.002% (HCl and DCl). Using the mass
    instead of its root is off by tens of percent.
    """
    return abs(heavy - light * sqrt(light_mass / heavy_mass)) < light / 1000


def _a_light_bond_and_a_heavy_one(observed, light, heavy, temperature):
    """The wavenumbers are not below zero, the light bond swings at least as fast as the heavy one,
    and the temperature is above zero.
    """
    return (
        not light < 0 * light
        and not heavy < 0 * heavy
        and temperature > 0 * temperature
        and _simulation.middle(light) >= _simulation.middle(heavy)
    )


@law(
    when=_a_light_bond_and_a_heavy_one,
    source=(
        "OpenStax Organic Chemistry, §11.8, The E2 Reaction and the Deuterium Isotope "
        "Effect (a C-H bond is about 5 kJ/mol weaker than C-D and breaks faster; 7.11 "
        "observed for one elimination); OpenStax Chemistry 2e, §12.5, Collision Theory, "
        "Arrhenius equation k = A exp(-Ea/RT). Neither gives the ceiling exp(gap/RT) "
        "itself: it is the Arrhenius ratio for equal A and the gap in zero-point energy "
        "that this law adds"
    ),
)
def kinetic_isotope_ceiling(observed, light, heavy, temperature):
    """The light isotope reacts faster than the heavy one by at most exp(gap / RT).

    The gap is the zero-point energy of the bond that breaks, half a quantum of its swing, light
    less heavy, per mole (the anharmonic term, 1% of it, is left out). The ratio is that when the
    bond is wholly loose at the top. Tunnelling, which this does not count, can exceed it. Give
    the wavenumbers of the bond in the molecule: the diatomic CH, at 2861 cm^-1, swings lower than
    any alkyl C-H stretch, and its ceiling at 298 K, 6.25, is 6% under that of a methyl group.
    """
    return observed < isotope_ceiling(light, heavy, temperature)


# The masses of light hydrogen, deuterium,
# carbon-12, and chlorine-35, from `isotopes`.
_h1, _d = _isotopes.isotope(H, 1).mass, _isotopes.isotope(H, 2).mass
_c12, _cl = _isotopes.isotope(C, 12).mass, _isotopes.isotope(Cl, 35).mass

# The swings of the diatomic CH and CD, from the sources above.
_ch, _cd = (
    measured("2860.751(1) cm^-1", "nist-cccbdb-22"),
    measured("2101.05(1) cm^-1", "zachwieja-1501-01141"),
)

# An alkyl C-H stretch, for a bond in a bigger molecule: 2960 cm^-1, the highest of the peaks of a
# methyl group, 2870 and 2960, from the table "Infrared spectroscopy correlation table" at
# https://en.wikipedia.org/wiki/Infrared_spectroscopy_correlation_table (opened). The table
# lists peaks and no error: 10 cm^-1 is assumed. Using the highest peak gives the highest ceiling.
# The C-D stretch is the one that the mass law below gives, which holds for the diatomics to 0.1%
# and is not tested for a methyl group, where it may be a few percent off, and that is 15% in the
# ceiling. The two numbers are not independent, and interval arithmetic would take them as
# independent and bound the ceiling to 15% for the 10 cm^-1 alone, where it is 2%. So the middle
# of each is used, which still says that it rests on a measurement, and the ceiling is a size.
# Wikipedia, Infrared spectroscopy correlation table
_methyl = _simulation.middle(measured("2960(10) cm^-1", "wikipedia-infrared-correlation"))

# The C-D partner: the C-H swing times the
# root of the ratio of the masses that swing.
_methyl_d = _methyl * _simulation.middle(sqrt(joined_mass(_c12, _h1) / joined_mass(_c12, _d)))


@theorem
def heavy_isotopes_swing_as_the_root_of_the_mass():
    """H2 and D2, HCl and DCl, and CH and CD, all measured."""
    # Each pair: the light and the heavy wavenumber
    # from NIST, and the masses that swing.
    swings = [
        ("4401.213", "3115.5", joined_mass(_h1, _h1), joined_mass(_d, _d)),
        ("2990.925", "2145.133", joined_mass(_h1, _cl), joined_mass(_d, _cl)),
    ]
    return (
        all(
            heavier_swings_slower(
                measured(a + "(1) cm^-1", "nist-cccbdb-22"),
                measured(b + "(1) cm^-1", "nist-cccbdb-22"),
                x,
                y,
            )
            for a, b, x, y in swings
        )
        and heavier_swings_slower(_ch, _cd, joined_mass(_c12, _h1), joined_mass(_c12, _d))
        # The plain product of the masses, in
        # place of the joined mass, is refused.
        and not heavier_swings_slower(_ch, _cd, _c12 * _h1, _c12 * _d)
    )


# Room temperature (25 C), 40 C, and the melting point of ice (0 C), in kelvin.
_room, _warm, _ice = quantity("298.15 K"), quantity("313.15 K"), quantity("273.15 K")


# Hydrogen against deuterium, as kH/kD, from https://en.wikipedia.org/wiki/Kinetic_isotope_effect
# (opened). The page gives two digits for the first, three for the others, and no error: one unit
# in the last digit is assumed.
# - 4.86: "PhCH3 brominates 4.86x faster than PhCD3", with N-bromosuccinimide. No temperature.
# - 5.56: bromine and sodium hydroxide on a ketone. No temperature.
# - 3.2: "a hydrogen KIE of 3.2 at the leaving hydrogen" of 2-phenylethyltrimethylammonium with
#   ethoxide in ethanol, at 40 C.
# - 25: deprotonation of nitropropane by a hindered pyridine base, "a reported KIE of 25 at 25 C".
_toluene, _ketone = (
    measured("4.86(1)", "wikipedia-kinetic-isotope-effect"),
    measured("5.56(1)", "wikipedia-kinetic-isotope-effect"),
)
_elimination, _nitropropane = (
    measured("3.2(1)", "wikipedia-kinetic-isotope-effect"),
    measured("25(1)", "wikipedia-kinetic-isotope-effect"),
)


@theorem
def an_elimination_at_forty_degrees_is_under_the_ceiling_of_its_temperature():
    """The 2-phenylethylammonium elimination at 40 C gives 3.2, under a ceiling of 6.1.

    The ceiling uses the methyl C-H stretch and its C-D partner, and a wrong gap (no isotope
    effect) refuses it. The diatomic CH, which swings lower, gives 5.7 at 40 C.
    """
    return (
        kinetic_isotope_ceiling(_elimination, _methyl, _methyl_d, _warm)
        and quantity("6.0") < isotope_ceiling(_methyl, _methyl_d, _warm) < quantity("6.2")
        and not kinetic_isotope_ceiling(_elimination, _methyl, _methyl, _warm)
        and isotope_ceiling(_ch, _cd, _warm) < isotope_ceiling(_methyl, _methyl_d, _warm)
    )


@theorem
def two_isotope_effects_without_a_temperature_set_only_a_limit_on_it():
    """For 4.86 and 5.56 the source gives no temperature, so there is nothing to test.

    The ceiling falls as it gets warmer. 5.56 is under it at 25 C, and over it at 75 C, so the
    value is consistent with the ceiling only for a run colder than about 57 C. That is all this
    says: it does not show that the ceiling holds. With the diatomic CH, which swings lower, the
    limit would have been about 45 C, and so a run at 50 C would have been refused wrongly.
    """
    # 75 C, where the ceiling has fallen below 5.56.
    hot = quantity("348.15 K")

    # The last line is the diatomic CH at 50 C,
    # which wrongly refuses the ketone.
    return (
        kinetic_isotope_ceiling(_ketone, _methyl, _methyl_d, _room)
        and kinetic_isotope_ceiling(_toluene, _methyl, _methyl_d, _room)
        and not kinetic_isotope_ceiling(_ketone, _methyl, _methyl_d, hot)
        and kinetic_isotope_ceiling(_toluene, _methyl, _methyl_d, hot)
        and not kinetic_isotope_ceiling(_ketone, _ch, _cd, quantity("323.15 K"))
    )


@theorem
def a_proton_that_tunnels_goes_past_the_ceiling():
    """Nitropropane at 25 C gives 25, nearly four times the ceiling of 6.7: the proton tunnels.

    Wikipedia, in the same place, says that this is a case of proton tunnelling.
    """
    return not kinetic_isotope_ceiling(_nitropropane, _methyl, _methyl_d, _room) and (
        _nitropropane > 3 * isotope_ceiling(_methyl, _methyl_d, _room)
    )


def meeting_rate(rate_a, rate_b, radius_a, radius_b):
    """How often, per mole and litre, molecules that spread at these rates come within reach.

    `rate_a` and `rate_b` are their diffusion coefficients, and the radii add up to how close
    they must come (Smoluchowski). The radii must be above zero, and a rate cannot be below it.
    """
    _not_below_zero(rate_a=rate_a, rate_b=rate_b)
    _above_zero(radius_a=radius_a, radius_b=radius_b)

    # The flow into a sphere of the summed radius,
    # for the summed spreading of the two.
    return 4 * pi * (rate_a + rate_b) * (radius_a + radius_b) * _avogadro


def _unattracted(rate, rate_a, rate_b, radius_a, radius_b, charge_a, charge_b):
    """At least one of the two is uncharged, so nothing pulls them together or pushes them apart."""
    return charge_a * charge_b == 0


@law(
    when=_unattracted,
    source=(
        "von Smoluchowski, Z. Phys. Chem. 92:129 (1918), doi:10.1515/zpch-1918-9209; "
        "Wikipedia, Diffusion-controlled reaction, "
        "https://en.wikipedia.org/wiki/Diffusion-controlled_reaction, read on 2026-12-20"
    ),
)
def diffusion_limit(rate, rate_a, rate_b, radius_a, radius_b, charge_a, charge_b):
    """Molecules that react at every meeting go as fast as they can find each other.

    Approximate: to a factor of three, for molecules in a liquid that are much bigger than its own.

    The factor of three is read off the two measured cases below, 0.72 and 1.06 of the limit,
    and the same data are what it is tested on: it is a fit and not a bound that anything
    independent of them shows. Between two charges, or where a pair is much unlike these two,
    nothing is claimed.

    The width is what the inputs allow: a factor of two cannot be told apart from the measured
    hydroxyl pair with their bounds, and three can. The sum of the radii and the diffusion
    coefficients are known to the digits that Buxton gives (the electron radius is a range, 2.5
    to 3.0, and the hydroxyl coefficient is 2.0 to 2.3 in other studies), and with those bounds
    the meeting rate is itself uncertain by up to 30%. A tighter claim cannot be tested. The two
    measured cases below are 0.72 (two hydroxyls) and 1.06 (an electron and a hydroxyl) of the
    limit. The hydroxyl pair is 28% short, which is as large as the bounds, and its cause is not
    settled here: the usual reading is that not every meeting reacts. A rate ten times higher
    or lower is refused.
    """
    _counting.no_truth_values(charge_a=charge_a, charge_b=charge_b)
    expected = meeting_rate(rate_a, rate_b, radius_a, radius_b)
    return expected / 3 < rate < expected * 3


# Buxton et al., J. Phys. Chem. Ref. Data 17, 513 (1988), https://srd.nist.gov/jpcrdreprint/1.555805.pdf.
# Table 1: radius of OH 2.2e-8 cm, of the hydrated electron 2.98e-8 cm; diffusion coefficient of OH
# 2.3e-5 cm^2/s, of the hydrated electron 4.90e-5 cm^2/s. Table 2, in water: OH + OH -> H2O2 at
# 2k = 1.1e10 L/mol/s, and e_aq + OH -> OH- at 3.0e10 L/mol/s.
# Each is the first value of its row in Table 1. The paper gives them to the digits shown and no
# error, so one unit in the last digit is assumed. Table 2 gives the rate constants to two digits.
_d_oh, _d_e = (
    measured("2.3(1)e-5 cm^2/s", "buxton-1988"),
    measured("4.90(1)e-5 cm^2/s", "buxton-1988"),
)
_r_oh, _r_e = measured("2.2(1)e-8 cm", "buxton-1988"), measured("2.98(1)e-8 cm", "buxton-1988")
_k_oh_oh = measured("1.1(1)e10 L/mol/s", "buxton-1988")  # 2k, for the loss of OH
_k_e_oh = measured("3.0(1)e10 L/mol/s", "buxton-1988")


@theorem
def hydroxyl_radicals_react_at_the_diffusion_limit_and_ten_times_that_is_refused():
    """For two hydroxyls, the rate of loss, 2k, is 1.1e10 and the rate of meeting 1.5e10.

    That is 28% short of the limit. Only that size is compared, from the middles of the bounds,
    which are wide: the bounds cannot tell the rate from the limit itself.
    """
    both = (_d_oh, _d_oh, _r_oh, _r_oh)
    limit = meeting_rate(*both)

    # Both are neutral. The measured rate is in
    # the law, ten times more or less is not.
    return (
        diffusion_limit(_k_oh_oh, *both, 0, 0)
        and not diffusion_limit(10 * _k_oh_oh, *both, 0, 0)
        and not diffusion_limit(_k_oh_oh / 10, *both, 0, 0)
        and quantity("1.5e10 L/mol/s") < _simulation.middle(limit) < quantity("1.56e10 L/mol/s")
    )


@theorem
def a_hydrated_electron_finds_a_hydroxyl_as_fast_as_diffusion_allows():
    """The electron and the hydroxyl give 3.0e10 against a meeting rate of 2.8e10: 6% above.

    A rate above the limit is not a contradiction here: the electron is not a ball of radius
    2.98e-8 cm, and it can react from further away (Buxton gives its radius as 2.5 to 3.0
    and no reaction radius). The 6% is the size from the middles of the bounds, which are wide
    (the bounds of the two rates overlap); only the size is compared. Pairs that pull on each
    other leave the range, which is for pairs where one is neutral.
    """
    args = (_d_e, _d_oh, _r_e, _r_oh)

    # The electron has a charge of -1 and the hydroxyl none. Four times more
    # or less is refused, and against a charge of +1 the law does not apply.
    return (
        diffusion_limit(_k_e_oh, *args, -1, 0)
        and quantity("2.8e10 L/mol/s")
        < _simulation.middle(meeting_rate(*args))
        < quantity("2.85e10 L/mol/s")
        and not diffusion_limit(4 * _k_e_oh, *args, -1, 0)
        and not diffusion_limit(_k_e_oh / 4, *args, -1, 0)
        and not diffusion_limit.applies(_k_e_oh, *args, -1, 1)
    )


# Water at 25 C is "about 0.89 mPa s", https://en.wikipedia.org/wiki/Viscosity, to two digits.
_water = measured("0.89(1) mPa s", "wikipedia-viscosity")


def stokes_einstein(radius, temperature, viscosity):
    """How fast a ball spreads in a liquid, from the drag on it (see `diffusion`)."""
    _above_zero(radius=radius, temperature=temperature, viscosity=viscosity)
    return _diffusion.spread_rate(temperature, _diffusion.friction(viscosity, radius))


@theorem
def balls_meet_at_two_rt_over_three_viscosity_times_a_plus_b_squared_over_ab():
    """For balls of one size this is 8RT/3 viscosity, whatever the size."""
    # Balls of two sizes, ten times apart, in water at 25 C.
    small, big = quantity("0.2 nm"), quantity("2 nm")
    spreads = {r: stokes_einstein(r, _room, _water) for r in (small, big)}

    def meet(a, b):
        """How often balls of radius `a` and `b` meet, per mole and litre."""
        return meeting_rate(spreads[a], spreads[b], a, b)

    # A bigger ball spreads more slowly but
    # is easier to hit, and the two cancel.
    unit = 2 * _R * _room / (3 * _water)
    return (
        agrees(meet(small, big), unit * (small + big) ** 2 / (small * big))
        and agrees(meet(small, small), 4 * unit)
        and agrees(meet(big, big), 4 * unit)
        and quantity("7e9 L/mol/s") < 4 * unit < quantity("7.8e9 L/mol/s")
    )


@theorem
def stokes_and_einstein_are_too_slow_for_a_small_radical():
    """For hydroxyl, drag on a ball gives about half of the measured spread.

    The size is 48%, from the middles of the bounds, and only the size is compared: the bounds
    decide that the spread is less, and not by how much.
    With it the meeting rate is 7.4e9, against the measured loss of hydroxyl, 1.1e10; the bounds
    do not separate the two, so that is not claimed.
    """
    # A ball the size of a hydroxyl, in water at
    # 25 C, against Buxton's measured spread.
    spread = stokes_einstein(_r_oh, _room, _water)
    return spread < _d_oh and exact("0.4") < _simulation.middle(spread / _d_oh) < exact("0.55")


def _near(x):
    """A number rounded to 1e-20, which keeps the fractions of a long run short."""
    return exact(round(x * 10**20)) / 10**20


def _step(state, flows, size):
    """One step of Runge and Kutta, for amounts that move as `flows` says."""

    def slope(at):
        """How fast each amount changes at `at`:
        each row lists (source, rate) pairs.
        """
        return [sum(rate * at[i] for i, rate in row) for row in flows]

    def shift(by, k):
        """The state moved on by `by` along the slopes `k`."""
        return [a + b * by for a, b in zip(state, k, strict=True)]

    # Four slopes, at the start, twice in the
    # middle, and at the end, averaged 1, 2, 2, 1.
    k1 = slope(state)
    k2 = slope(shift(size / 2, k1))
    k3 = slope(shift(size / 2, k2))
    k4 = slope(shift(size, k3))
    return [
        _near(a + size * (b + 2 * c + 2 * d + e) / 6)
        for a, b, c, d, e in zip(state, k1, k2, k3, k4, strict=True)
    ]


def _let_the_intermediate_come_and_go(first, back, second, time):
    """Follow a reactant, an intermediate that it makes and unmakes, and the product.

    Nothing is said of the intermediate staying small. Each step is a quarter of the time that
    the intermediate lives for, and the answer is the share that has become product.
    """
    # The rates times the time, without units: the run goes from 0 to 1.
    a, b, c = (first * time).value, (back * time).value, (second * time).value
    steps = int(4 * max(a, b + c)) + 1

    # The reactant goes to the intermediate at a and comes
    # back at b; the intermediate goes on to the product at c.
    flows = [[(0, -a), (1, b)], [(0, a), (1, -b - c)], [(1, c)]]

    # All reactant at the start, and no intermediate or product.
    state = [exact(1), exact(0), exact(0)]
    for _ in range(steps):
        state = _step(state, flows, exact(1) / steps)
    return state[2]


def _steady(first, back, second, time):
    """The intermediate goes 50 times as fast as it comes, and the time is 200 times its life."""
    _not_below_zero(first=first, back=back, second=second)
    _above_zero(time=time)

    # back + second is how fast the intermediate
    # goes, and one over it is how long it lives.
    return 50 * first <= back + second and time * (back + second) >= 200


@reduction(
    of=_let_the_intermediate_come_and_go,
    # Three cases inside the range: the formula
    # must match the raw run on each within 3%.
    tried=[
        (quantity("0.5 s^-1"), quantity("20 s^-1"), quantity("30 s^-1"), quantity("5 s")),
        (quantity("0.1 s^-1"), quantity("3 s^-1"), quantity("2 s^-1"), quantity("60 s")),
        (quantity("1 s^-1"), quantity("60 s^-1"), quantity("20 s^-1"), quantity("3 s")),
    ],
    within=exact("0.03"),
    when=_steady,
)
def steady_state_product(first, back, second, time):
    """The share that has become product after a time, if the intermediate is at steady state.

    Bodenstein: the intermediate is made as fast as it goes, so it is a fixed share of what is
    left, and the reactant fades at `first * second / (back + second)` each second.

    At the edge of the range the formula is 2.5% off (it is the share of the first rate over the
    sum of the other two that the steady state leaves out), so `within` is that and a little more.
    The steps are of a quarter of the intermediate's life, and the answer stays the same to 1e-12
    when they are halved or quartered; the bounds of the quantities do not cover them.
    """
    return 1 - exp(-first * second / (back + second) * time)


def _let_two_steps_follow_each_other(first, second, time):
    """Follow a reactant through one intermediate to the product, each step going one way."""
    return _let_the_intermediate_come_and_go(first, 0 * first, second, time)


def _one_is_far_slower(first, second, time):
    """One step is 50 times slower than the other, and the time is 100 times what that takes."""
    _not_below_zero(first=first, second=second)
    _above_zero(time=time)
    return 50 * min(first, second) <= max(first, second) and time * max(first, second) >= 100


@reduction(
    of=_let_two_steps_follow_each_other,
    # Three cases inside the range, slow first
    # or slow second, matched within 1%.
    tried=[
        (quantity("1 s^-1"), quantity("50 s^-1"), quantity("3 s")),
        (quantity("60 s^-1"), quantity("1 s^-1"), quantity("2 s")),
        (quantity("0.2 s^-1"), quantity("20 s^-1"), quantity("10 s")),
    ],
    within=exact("0.01"),
    when=_one_is_far_slower,
)
def slowest_step_product(first, second, time):
    """The share that has become product after a time, if one step is far the slowest.

    The intermediate is passed on, or made, so fast that the slow step alone sets the pace: the
    reactant becomes product as a first-order reaction with that step's rate constant.

    At the edge of the range the formula is 0.3% off, whichever step is the slow one.
    """
    return 1 - exp(-min(first, second) * time)


@theorem
def an_intermediate_that_piles_up_or_has_not_yet_formed_is_outside_the_steady_state():
    """Made ten times faster than it goes, or looked at too soon, the formula is far off."""
    # Each case is (first, back, second, time). The first is
    # made five times faster than it goes; the second is looked
    # at after two of the intermediate's lives, not 200.
    piles = (quantity("10 s^-1"), quantity("1 s^-1"), quantity("1 s^-1"), quantity("0.3 s"))
    early = (quantity("0.5 s^-1"), quantity("4 s^-1"), quantity("6 s^-1"), quantity("0.2 s"))

    # Both are out of range, and the formula is
    # more than 0.3 off the raw run for both.
    return all(
        not steady_state_product.applies(*case) and steady_state_product.gap(*case) > exact("0.3")
        for case in (piles, early)
    )


@theorem
def equal_steps_are_outside_the_slowest_step_rule_and_a_slow_one_sets_the_pace():
    """With no step slower than the other, the raw product lags far behind the formula.

    With one far slower, the formula is a first-order reaction of `kinetics` at its rate.
    """
    # Each case is (first, second, time).
    equal = (quantity("1 s^-1"), quantity("1 s^-1"), quantity("1 s"))
    slow = (quantity("1 s^-1"), quantity("60 s^-1"), quantity("3 s"))

    # Out of range and far off for equal steps;
    # first-order decay at the slow rate otherwise.
    return (
        not slowest_step_product.applies(*equal)
        and slowest_step_product.gap(*equal) > exact("0.3")
        and agrees(
            slowest_step_product(*slow),
            1 - _kinetics.left_first_order(exact(1), slow[0], slow[2]),
        )
    )


@theorem
def both_formulas_hold_within_their_limits_at_the_edge_of_their_ranges():
    """Just inside each range, with the slow step as slow as allowed, the raw product is within.

    The error is largest when the second step is very slow, so one case of that is included.
    """
    # Steady state at the edge, 50 times faster out than in: once
    # with a slow second step, and once with the two ways out equal.
    steady = (quantity("1 s^-1"), quantity("49.99 s^-1"), quantity("0.01 s^-1"), quantity("4 s"))
    middle_steady = (quantity("1 s^-1"), quantity("25 s^-1"), quantity("25 s^-1"), quantity("4 s"))

    # One step exactly 50 times slower than the other, first or second.
    slow = (quantity("1 s^-1"), quantity("50 s^-1"), quantity("2 s"))
    slow_first = (quantity("50 s^-1"), quantity("1 s^-1"), quantity("2 s"))

    # All four are in range, and each formula
    # is within its `within` of the raw run.
    return (
        all(steady_state_product.applies(*c) for c in (steady, middle_steady))
        and all(slowest_step_product.applies(*c) for c in (slow, slow_first))
        and all(steady_state_product.gap(*c) < exact("0.03") for c in (steady, middle_steady))
        and all(slowest_step_product.gap(*c) < exact("0.01") for c in (slow, slow_first))
    )


@theorem
def the_isotope_laws_refuse_a_swing_or_a_mass_that_is_not_there():
    """A mass or wavenumber of none, a heavy bond that swings faster, and 0 K are refused."""
    light, heavy = joined_mass(_c12, _h1), joined_mass(_c12, _d)
    return (
        heavier_swings_slower.applies(_ch, _cd, light, heavy)
        and not heavier_swings_slower.applies(_ch, _cd, 0 * light, heavy)
        and not heavier_swings_slower.applies(_ch, 0 * _cd, light, heavy)
        and kinetic_isotope_ceiling.applies(exact(2), _methyl, _methyl_d, _room)
        and not kinetic_isotope_ceiling.applies(exact(2), _methyl_d, _methyl, _room)
        and not kinetic_isotope_ceiling.applies(exact(2), _methyl, _methyl_d, 0 * _room)
        and not kinetic_isotope_ceiling.applies(exact(2), -_methyl, _methyl_d, _room)
    )


# RRKM: a hot molecule falls apart at the rate its open doorways allow.
_RRKM = (
    "Bertsch and Hagino, Transition-state dynamics in complex quantum systems, J. Phys. Soc. Jpn."
    " 90, 114005 (2021), doi:10.7566/JPSJ.90.114005, arXiv:2105.12073, eq. 1"
)


def rrkm_rate(open_channels, density):
    """k(E) = N / (h rho): the open channels at the barrier over Planck's constant times the
    molecule's density of levels, per joule (eq. 1, with each channel open, T = 1)."""
    _counting.no_truth_values(open_channels=open_channels)
    if open_channels < 0:
        raise ChemError("the number of open channels must not be below zero")
    if density.dimension != quantity("1 J^-1").dimension or not density.value > 0:
        raise ChemError("the density of levels must be a quantity in 1/J above zero")
    return open_channels / (_constants.planck * density)


def oscillator_levels(modes, quanta):
    """The ways s equal oscillators share exactly n quanta: C(n + s - 1, s - 1)."""
    _counting.no_truth_values(modes=modes, quanta=quanta)
    if not (isinstance(modes, int) and modes >= 1 and isinstance(quanta, int) and quanta >= 0):
        raise ChemError("the modes must be a whole number from 1, and the quanta from 0")
    ways = 1
    for k in range(1, modes):
        ways = ways * (quanta + k) / k
    return ways


def kassel_rate(frequency, modes, quanta, barrier):
    """RRKM for s equal oscillators of frequency nu, n quanta in all and the barrier at n0.

    The molecule's levels are C(n + s - 1, s - 1) per h nu, and the barrier has s - 1 of the
    modes with n - n0 quanta to share, so k = nu C(n - n0 + s - 2, s - 2) / C(n + s - 1, s - 1).
    """
    if quanta < barrier:
        return 0 * frequency
    open_channels = sum(oscillator_levels(modes - 1, m) for m in range(quanta - barrier + 1))
    density = oscillator_levels(modes, quanta) / (_constants.planck * frequency)
    return rrkm_rate(open_channels, density)


def _hot_and_mixed(rate, open_channels, density):
    """The open channels are not below zero and the density of levels is above zero, per joule.

    The theory also needs the energy to spread over the whole molecule faster than it reacts,
    which no number here can show.
    """
    try:
        rrkm_rate(open_channels, density)
    except ChemError, AttributeError:
        return False
    return True


@law(when=_hot_and_mixed, source=_RRKM)
def rrkm(rate, open_channels, density):
    """A molecule with energy E reacts at k(E) = N(E - E0) / (h rho(E)).

    N counts the states of the transition state with energy above the barrier E0 to spare,
    and rho is the density of the molecule's own levels at E. It holds when the energy spreads
    through the molecule faster than the molecule reacts, so that every level at E is equally
    likely; it then needs no detail of the motion outside the barrier.
    """
    return agrees(rate, rrkm_rate(open_channels, density))


@theorem
def counting_by_hand_gives_the_oscillator_levels():
    """Listing every way 3 and 4 oscillators share up to 12 quanta matches C(n + s - 1, s - 1).

    That count is what the RRKM rate needs for equal oscillators: the levels at n, and the
    sum of the levels up to n - n0 at the barrier."""
    from itertools import product as _product

    for modes in (3, 4):
        counts = [0] * 13
        for share in _product(range(13), repeat=modes):
            if sum(share) <= 12:
                counts[sum(share)] += 1
        if any(counts[n] != oscillator_levels(modes, n) for n in range(13)):
            return False
    return True


@theorem
def kassels_rate_climbs_from_zero_at_the_barrier_toward_nu():
    """Four modes of 1e13 per second, a barrier at 10 quanta: nothing reacts below 10 quanta;
    at 10 the rate is nu / 286, and at 20 it is 286 nu / 1771. Far above the barrier, at 1000
    quanta over a barrier of 500, it is within 1% of the classical nu (1 - E0 / E)^(s - 1) = nu / 8.
    The law holds for these rates and is refused for no density of levels."""
    nu = quantity("1e13 s^-1")
    at_ten = kassel_rate(nu, 4, 10, 10)
    at_twenty = kassel_rate(nu, 4, 20, 10)
    high = kassel_rate(nu, 4, 1000, 500)
    levels = oscillator_levels(4, 20) / (_constants.planck * nu)
    open_channels = sum(oscillator_levels(3, m) for m in range(11))
    return (
        kassel_rate(nu, 4, 9, 10) == 0 * nu
        and agrees(at_ten, nu / 286)
        and agrees(at_twenty, nu * 286 / 1771)
        and exact("0.99") < high / (nu / 8) < exact("1.01")
        and rrkm(at_twenty, open_channels, levels)
        and not rrkm(at_ten, open_channels, levels)
        and not rrkm.applies(at_ten, open_channels, 0 * levels)
    )
