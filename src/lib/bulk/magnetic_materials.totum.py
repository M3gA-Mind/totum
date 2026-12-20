"""How matter answers a magnetic field: it adds a magnetisation M, so that B = mu0 (H + M).

Atoms with unpaired electrons are small magnets that heat turns about, and they add up to Curie's
law, with the Brillouin function when the field is strong. Exchange between neighbours moves
the law to Curie-Weiss, which fails at the Curie point. Atoms with no moment still give a weak
push the other way: the diamagnetism that Langevin found. Susceptibilities are per mole, in SI
(m^3/mol). A table in cgs, as CRC gives, is multiplied by 4 pi.
"""

from math import comb as _comb

use("sources")

# Boltzmann's k and Avogadro's number, 6.022e23 to a mole; then the permeability
# of empty space and the charge of an electron.
_constants = use("constants")
_counting = use("counting")
_k, _avogadro = _constants.boltzmann, _constants.avogadro
_mu0, _e = _constants.vacuum_permeability, _constants.elementary_charge

# The Bohr magneton, the natural unit of an electron's magnetic moment.
_moments = use("magnetic_moments")
_mu_b = _moments.bohr_magneton
_momentum = use("angular_momentum")
_statistical = use("statistical_mechanics")
_hydrogen = use("hydrogen")
_electron_mass = use("particles").electron.mass

# A spin of 1/2, the smallest there is.
_half = exact("1/2")
_CRC = "crc-magnetic-susceptibility"
# Wikipedia attributes the gas entries in its examples table to R. E. Glick (1961).
_WIKI = "wikipedia-magnetic-susceptibility"
_CGS = 4 * pi  # a cgs molar susceptibility, times this, is the SI one

# What a law leaves out, as a bound of 1% on its answer: the filled shells under the spins add a
# diamagnetic part of about 1% (Pascal's constants: 0.7% for MnSO4 4H2O, 0.5% for Gd2(SO4)3 8H2O),
# and g differs from 2 by under 1%.
_MODEL = Quantity.bounded(exact(1), pi.dimension, exact("0.01"))


def _spin_and_heat(spin, temperature=None):
    """Refuse a spin that is not 1/2, 1, 3/2, ... and a temperature that is not above zero."""
    if not (spin >= _half and 2 * spin == int(2 * spin)):
        raise ChemError(f"the spin must be 1/2, 1, 3/2, ... : it is {spin}")
    if temperature is not None and not temperature > 0 * temperature:
        raise ChemError(f"the temperature must be above zero: it is {temperature}")


def curie_constant(density, g, spin):
    """What each spin adds to the Curie law: mu0 n g^2 mu_B^2 S (S + 1) / (3 k).

    `density` is spins per volume, or per mole to give a molar susceptibility.
    """
    _spin_and_heat(spin)
    return _mu0 * density * g**2 * _mu_b**2 * spin * (spin + 1) / (3 * _k)


# The series coth(y) = 1/y + y/3 - y^3/45 + 2 y^5/945 - y^7/4725 + ..., after
# its 1/y.
_COTH = [exact("1/3"), exact("-1/45"), exact("2/945"), exact("-1/4725")]


def coth(y):
    """The hyperbolic cotangent, for y above zero."""
    return (exp(2 * y) + 1) / (exp(2 * y) - 1)


def brillouin(spin, x):
    """The share of the largest moment that a spin keeps along the field, at x = g mu_B S B / kT.

    For spin 1/2 it is tanh(x). For a large x it is 1. For a small x it is x (S + 1) / (3 S).

    With a x below 1/2, where a = (2S + 1) / 2S, the two cotangents would cancel their 1/x parts and
    lose all their digits, so the series of coth is used up to x^7, with its remainder in the bound
    (the next terms fall by a factor of 40 or more each, so twice the first is a bound).
    """
    _spin_and_heat(spin)

    # The function is a coth(a x) - b coth(b x), with a = (2S + 1) / 2S and b =
    # 1 / 2S.
    two = 2 * spin
    big, small = (two + 1) / two, 1 / two

    # In a weak field, add up the series instead, in which the 1/x parts cancel
    # exactly.
    if abs(x) * big < _half:
        value = sum(
            c * (big ** (2 * n) - small ** (2 * n)) * x ** (2 * n - 1)
            for n, c in enumerate(_COTH, 1)
        )

        # The next term of coth is 2 y^9 / 93555. Twice it bounds all the rest.
        left = 2 * exact("2/93555") * big**10 * abs(x) ** 9

        # A bound must be a plain number, so take the largest that x may be.
        if isinstance(left, Quantity):
            left = left.most
        return value + Quantity.bounded(exact(0), pi.dimension, left)
    return big * coth(big * x) - small * coth(small * x)


def moment(spin, g, field, temperature):
    """The mean moment of one spin along the field: g mu_B S times the Brillouin function."""
    _spin_and_heat(spin, temperature)
    x = g * _mu_b * spin * field / (_k * temperature)
    return g * _mu_b * spin * brillouin(spin, x)


def _levels_average(spin, g, field, temperature):
    """Weigh each of the 2S + 1 levels of one spin by its Boltzmann chance and average m.

    The level with part m along the field has the energy -g mu_B m B.
    """
    # One level for each m from -S to S, in steps of 1, each counted once.
    levels = {}
    for step in range(int(2 * spin) + 1):
        m = step - spin
        levels[step] = (-g * _mu_b * m * field, 1)

    # How likely each level is when warm, and the moment along the field that
    # each has.
    chances = _statistical.populations(levels, temperature)
    return sum(g * _mu_b * (step - spin) * chance for step, chance in chances.items())


def _field_on(spin, g, field, temperature):
    """The magnetic energy g mu_B S B is at least 1e-5 of k T, so the level sum keeps its digits."""
    return (
        spin >= _half
        and 2 * spin == int(2 * spin)
        and temperature > 0 * temperature
        and abs(g * _mu_b * spin * field) * 100000 >= _k * temperature
    )


@reduction(
    of=_levels_average,
    when=_field_on,
    tried=[
        (_half, 2, quantity("0.5 T"), quantity("3 K")),
        (exact(1), 2, quantity("5 T"), quantity("2 K")),
        (exact("5/2"), 2, quantity("1 T"), quantity("300 K")),
        (exact("7/2"), 2, quantity("5 T"), quantity("1.5 K")),
        (exact("7/2"), 2, quantity("0.1 T"), quantity("4 K")),
        # the weakest field the range allows, with the spin that has the largest gap, and with
        # the series of the Brillouin function in use (x = 0.15), and at the strongest
        (exact("7/2"), 2, quantity("0.00065 T"), quantity("300 K")),
        (_half, 2, quantity("0.0045 T"), quantity("300 K")),
        (_half, 2, quantity("100 T"), quantity("300 K")),
        (exact("5/2"), 2, quantity("30 T"), quantity("0.1 K")),
        (exact(1), 2, quantity("-1 T"), quantity("3 K")),
    ],
    within=exact("0.001"),
)
def spin_moment(spin, g, field, temperature):
    """A spin in a field keeps the Brillouin share of its largest moment (Brillouin, 1927).

    The level sum agrees to 0.02% from g mu_B S B = 1e-5 k T up. Below that the sum loses its
    digits and the formula, which uses a series, does not: the range stops where they were compared.
    """
    return moment(spin, g, field, temperature)


def _enumerate_coupled(density, moment_, temperature, curie_temperature):
    """1600 spins of 1/2, each pulling on all others, counted state by state.

    With total spin sum s (steps of 2), the energy is -k Tc s^2 / 3200 and the number of states is
    the binomial 1600 over k. With no field, the susceptibility is mu0 n m^2 <s^2> / (k T 1600).
    """
    spins = 1600
    ratio = curie_temperature / temperature

    # Sort the states by how many spins point down. Each sort has its count of
    # states, times its Boltzmann weight, and adds to the mean of s^2.
    weight = total = 0
    for down in range(spins + 1):
        s2 = (spins - 2 * down) ** 2
        w = _comb(spins, down) * exp(ratio * exact(s2) / (2 * spins))
        weight += w
        total += w * s2
    return _mu0 * density * moment_**2 * total / weight / (_k * temperature * spins)


def _warm_enough(density, moment_, temperature, curie_temperature):
    """The temperature is at least 3/2 of the Curie temperature, and all are above zero."""
    return (
        curie_temperature > 0 * curie_temperature
        and temperature * 2 >= curie_temperature * 3
        and density > 0 * density
        and moment_ > 0 * moment_
    )


@reduction(
    of=_enumerate_coupled,
    when=_warm_enough,
    tried=[
        (quantity("1e28 m^-3"), _mu_b, quantity("600 K"), quantity("300 K")),
        (quantity("1e28 m^-3"), _mu_b, quantity("450 K"), quantity("300 K")),
        (quantity("5e27 m^-3"), _mu_b, quantity("1000 K"), quantity("200 K")),
    ],
    within=exact("0.01"),
)
def curie_weiss_susceptibility(density, moment_, temperature, curie_temperature):
    """Spins that pull on each other at a mean strength give mu0 n m^2 / (k (T - Tc)) (Weiss).

    Approximate: 1600 counted spins are within 0.4% of it from 3/2 of the Curie point upward. The
    counted sum is short by about 6/N of it at 3/2 (2.8% for 200 spins, 0.37% for 1600), so
    the formula is the limit of more spins, and the bounds do not cover the count.
    """
    return _mu0 * density * moment_**2 / (_k * (temperature - curie_temperature))


def _weak(chi, density, g, spin, field, temperature):
    """The magnetic energy g mu_B S B is below a tenth of k T."""
    if not (spin >= _half and temperature > 0 * temperature):
        return False
    return abs(g * _mu_b * spin * field) * 10 < _k * temperature


@law(
    when=_weak,
    source="Wikipedia, Curie's law, https://en.wikipedia.org/wiki/Curie%27s_law",
)
def curie_law(chi, density, g, spin, field, temperature):
    """The susceptibility of independent spins is C / T (Curie): it halves when T doubles.

    Approximate: to 1%, since the filled shells under the spins add a diamagnetic part of that
    size. It is spin only: an ion with orbital moment (cobalt(II)) is not in its reach.
    """
    return agrees(chi, curie_constant(density, g, spin) / temperature * _MODEL)


def _above(chi, density, g, spin, temperature, weiss):
    """The Weiss temperature is above zero, and the sample is at 3/2 of it or warmer."""
    return weiss > 0 * weiss and 2 * temperature >= 3 * weiss


@law(
    when=_above,
    source=(
        "Weiss, J. Phys. Theor. Appl. 6, 661 (1907), doi:10.1051/jphystap:019070060066100; "
        "Arovas, Thermodynamics and Statistical Mechanics, §7.3, Mean Field Theory"
    ),
)
def curie_weiss(chi, density, g, spin, temperature, weiss):
    """Spins that pull on each other give C / (T - theta) (Weiss), with theta the Weiss point.

    Approximate: to 1%, as for Curie's law, where `curie_weiss_susceptibility` was compared with
    counted spins. It is for a weak field, as Curie's law is: the counting has no field at all.
    Nearer to theta the spins order in patches, which this leaves out. A theta of zero is Curie's
    law. A theta below zero, for neighbours that point in opposite ways, was not compared with
    anything, so the range leaves it out. Theta must be
    the Weiss point, found from warm samples. Mean field puts it at the Curie point, and real
    magnets do not: in gadolinium it is 14 K above, which is 25% at 350 K (see the theorems).
    """
    return agrees(chi, curie_constant(density, g, spin) / (temperature - weiss) * _MODEL)


def _closed_shell(chi, size_sum, angular_momentum):
    """The atom has no net angular momentum, so only the diamagnetic part is left."""
    return angular_momentum == 0


@law(
    when=_closed_shell,
    source=(
        "Wikipedia, Diamagnetism, https://en.wikipedia.org/wiki/Diamagnetism, Langevin diamagnetism"
    ),
)
def langevin_diamagnetism(chi, size_sum, angular_momentum):
    """Electrons circling in a field weaken it: chi = -mu0 N_A e^2 sum(r^2) / (6 m) (Langevin).

    Approximate: to 1%. For a closed shell the sum is all there is, and the corrections of
    relativity are parts in 10,000; the 1% is the allowance for the size given.
    """
    _counting.no_truth_values(angular_momentum=angular_momentum)
    predicted = -_mu0 * _avogadro * _e**2 * size_sum / (6 * _electron_mass)
    return agrees(chi, predicted * _MODEL)


# The table says "nominal room temperature (285 to 300 K)": 292.5 K, with that range as the bound.
_room = quantity("292.5 K") * Quantity.bounded(exact(1), pi.dimension, exact("1/39"))
_one_tesla = quantity("1 T")

# The square of the Bohr radius, the size of a hydrogen atom: the unit of r^2
# below.
_bohr2 = _hydrogen.bohr_radius**2


def _table(text, source_key):
    """A measured molar susceptibility from a table in cgs, in SI."""
    return measured(text + " cm^3/mol", source_key) * _CGS


@theorem
def oxygen_gas_is_two_unpaired_spins():
    """Oxygen has two unpaired electrons (S = 1) and follows Curie's law. Other spins fail.

    The table gives 3.42e-3, so the uncertainty is one unit in its last digit.
    """
    # A mole of molecules, each with one spin.
    chi = _table("3.42(1)e-3", _WIKI)
    n = _avogadro
    return (
        # A spin of 1 fits, and a spin of 1/2 or 2 does not.
        curie_law(chi, n, 2, exact(1), _one_tesla, quantity("293.15 K"))
        and not curie_law(chi, n, 2, _half, _one_tesla, quantity("293.15 K"))
        and not curie_law(chi, n, 2, exact(2), _one_tesla, quantity("293.15 K"))
    )


@theorem
def manganese_and_gadolinium_salts_count_their_spins():
    """Mn2+ has five unpaired electrons (S = 5/2), and Gd3+ has seven (S = 7/2).

    The table gives only 'room temperature' (285 to 300 K), which is 2.6% each way: that range is
    the bound on the temperature, so it is not hidden in a tolerance. The table prints 14600 and
    53280, so the uncertainty is one unit of the last digit that it prints: hundreds and tens.
    """
    mn = _table("14600(100)e-6", _CRC)  # MnSO4 4 H2O
    gd = _table("53280(10)e-6", _CRC) / 2  # Gd2(SO4)3 8 H2O: two ions
    return (
        # The right spins fit, and a spin of one less does not.
        curie_law(mn, _avogadro, 2, exact("5/2"), _one_tesla, _room)
        and curie_law(gd, _avogadro, 2, exact("7/2"), _one_tesla, _room)
        and not curie_law(mn, _avogadro, 2, exact("3/2"), _one_tesla, _room)
        and not curie_law(gd, _avogadro, 2, exact("5/2"), _one_tesla, _room)
    )


@theorem
def a_strong_field_leaves_curies_law_behind():
    """At 5 T and 2 K the spins of Gd3+ are nearly lined up, and the Curie law is far too large."""
    spin, g = exact("7/2"), 2
    cold = quantity("2 K")

    # The molar susceptibility is the moment over the field: here at 5 T and 2
    # K, then at 1 T and 100 K.
    chi_mole = _mu0 * _avogadro * moment(spin, g, quantity("5 T"), cold) / quantity("5 T")
    cool_chi = (
        _mu0 * _avogadro * moment(spin, g, quantity("1 T"), quantity("100 K")) / quantity("1 T")
    )
    return (
        # Strong and cold is out of Curie's range. Weak and warm is in it, and
        # agrees.
        not curie_law.applies(chi_mole, _avogadro, g, spin, quantity("5 T"), cold)
        and curie_law.applies(cool_chi, _avogadro, g, spin, quantity("1 T"), quantity("100 K"))
        and curie_law(cool_chi, _avogadro, g, spin, quantity("1 T"), quantity("100 K"))
        and chi_mole * 3 < curie_constant(_avogadro, g, spin) / cold
    )


@theorem
def a_strong_field_lines_every_spin_up():
    """The Brillouin function goes to 1, so the moment goes to g mu_B S. For spin 1/2 it is tanh."""
    # x = 30 is a field strong against the heat. At x = 0.7 spin 1/2 is held
    # against tanh.
    top = brillouin(exact("7/2"), exact(30))
    x = exact("0.7")
    tanh = (exp(x) - exp(-x)) / (exp(x) + exp(-x))
    weak = exact("1e-9")  # the two cotangents cancel here, and the series is used
    return (
        # In a weak field the share is x (S + 1) / (3 S): x - x^3 / 3 for spin
        # 1/2, 3x / 7 for 7/2.
        abs(brillouin(_half, weak) / weak - (1 - weak**2 / 3)) < weak**4
        and abs(brillouin(exact("7/2"), weak) / weak - exact("3/7")) < weak
        # A spin of 0, a temperature below zero, and a field too weak to count
        # are refused.
        and not spin_moment.applies(0, 2, quantity("5 T"), quantity("3 K"))
        and not spin_moment.applies(_half, 2, quantity("5 T"), quantity("-3 K"))
        and not spin_moment.applies(_half, 2, quantity("1e-9 T"), quantity("300 K"))
        # A strong field leaves the share just under 1. Spin 1/2 gives tanh, and
        # spin 1 does not.
        and 1 - top < exact("0.001")
        and top < 1
        and agrees(brillouin(_half, x), tanh)
        and not spin_moment.applies(_half, 2, quantity("0 T"), quantity("3 K"))
        and tanh - brillouin(exact(1), x) > exact("0.1")
    )


@theorem
def counting_the_levels_gives_s_times_s_plus_one():
    """The mean of (g mu_B m)^2 over the 2S + 1 levels is g^2 mu_B^2 S (S + 1) / 3.

    That is where the Curie constant comes from. `angular_momentum` proves that the square of the
    whole is S (S + 1), for the sizes used here.
    """

    def mean_square(s):
        """The mean of m^2 over the levels m = -s, -s + 1, ..., s."""
        return sum((step - s) ** 2 for step in range(int(2 * s) + 1)) / (2 * s + 1)

    # It holds for spins 1/2, 1, and 5/2, and the guess S^2 / 3 fails.
    return (
        all(
            mean_square(s) == s * (s + 1) / 3 and _momentum.whole_is_j_times_j_plus_one(s)
            for s in (_half, exact(1), exact("5/2"))
        )
        and mean_square(exact("7/2")) != exact("7/2") ** 2 / 3
    )


@theorem
def gadolinium_above_its_curie_point_is_stronger_than_mean_field_says():
    """Gd turns ferromagnetic at 20 C. At 350 K the table gives 0.185 cm^3/mol (SI times 4 pi).

    Mean field takes the Weiss temperature to be the Curie point. It gives 0.139, 25% too small.
    The measured value needs a Weiss temperature of 307 K, 14 K above the Curie point.
    This is what the formula does not know about: the order does not vanish all at once.
    """
    chi = _table("185000(1000)e-6", _CRC)
    curie_point, spin, g = quantity("293.15 K"), exact("7/2"), 2
    warm = quantity("350 K")

    # What mean field gives at 350 K, and the Weiss temperature that the
    # measured value needs.
    predicted = curie_constant(_avogadro, g, spin) / (warm - curie_point)
    needed = warm - curie_constant(_avogadro, g, spin) / chi
    return (
        exact("0.70") < predicted / chi < exact("0.78")
        and quantity("10 K") < needed - curie_point < quantity("18 K")
        # 350 K is too near the Curie point for Curie-Weiss, and 440 K is just
        # far enough.
        and not curie_weiss.applies(chi, _avogadro, g, spin, warm, curie_point)
        and curie_weiss.applies(chi, _avogadro, g, spin, quantity("440 K"), curie_point)
        and not curie_law(chi, _avogadro, g, spin, _one_tesla, warm)
    )


@theorem
def helium_is_diamagnetic_as_langevin_says():
    """Two electrons with the exact (r1^2 + r2^2) = 2.38697 a0^2 give -2.38e-11 m^3/mol.

    The gas measures -2.38e-11 (Glick, 1961). The sum is from Puchalski et al., 2023.
    """
    # r1^2 + r2^2 for the two electrons, in Bohr radii squared, and the measured
    # susceptibility.
    # Puchalski et al., arXiv 2308.04907, Table 1
    sizes = measured("2.3869659900379(1)", "puchalski-2308-04907") * _bohr2
    chi = measured("-2.38(1)e-11 m^3/mol", _WIKI)  # printed as -2.38e-11
    return (
        # The true size fits, and twice or a third of it does not. An atom with
        # angular momentum is out of range.
        langevin_diamagnetism(chi, sizes, 0)
        and not langevin_diamagnetism(chi, sizes * 2, 0)
        and not langevin_diamagnetism(chi, sizes / 3, 0)
        and not langevin_diamagnetism.applies(chi, sizes, 1)
    )


@theorem
def a_guess_with_screened_hydrogen_is_an_eighth_too_small():
    """One electron in exp(-Z r) has r^2 = 3 / Z^2. The best Z for helium is 27/16 (the variation).

    That leaves each electron too close in, and the diamagnetism 12% too small.
    """
    # The screened charge that each electron sees: 2, less 5/16 for the other
    # electron.
    z = exact("27/16")

    def energy(zz):
        """The energy of helium with both electrons in exp(-zz r)."""
        return zz**2 - 4 * zz + exact("5/8") * zz  # in hartree, for the trial function

    # The guess for r1^2 + r2^2, against the exact sum.
    rough = 2 * 3 / z**2 * _bohr2
    exact_sum = measured("2.3869659900379(1)", "puchalski-2308-04907") * _bohr2
    return (
        # 27/16 is the lowest energy nearby, and the guess is 10% to 13% short.
        energy(z) < energy(z + exact("1/10"))
        and energy(z) < energy(z - exact("1/10"))
        and exact("0.87") < rough / exact_sum < exact("0.90")
    )


@theorem
def water_pushes_a_field_out_and_oxygen_pulls_it_in():
    """In a field H, B = mu0 (H + M), with M = chi H. Water has chi = -9.035e-6, as a volume.

    The value for oxygen, 3.73e-7, is for the gas at its pressure in air, 0.209 atm: pure oxygen
    at 1 atm is about five times as much.
    """
    water = measured("-9.035(1)e-6", _WIKI)
    oxygen = measured("3.73(1)e-7", _WIKI)

    # A field H of 1e5 A/m, and the B it makes in water, in oxygen, and in empty
    # space.
    h = quantity("1e5 A/m")
    b_water, b_oxygen, b_empty = (_mu0 * (h + chi * h) for chi in (water, oxygen, 0))
    return (
        b_water < b_empty < b_oxygen
        # Water weakens B by between 8 and 10 parts in a million.
        and abs(b_empty - b_water) / b_empty > exact("8e-6")
        and abs(b_water - b_empty) / b_empty < exact("1e-5")
    )


@theorem
def counted_spins_that_pull_on_each_other_follow_curie_weiss():
    """At T = 3 Tc, Curie-Weiss gives 3/2 of Curie's law, and 1600 counted spins give it to 1%.

    The counting is the raw physics of the reduction and does not use the formula. Near the Curie
    point it is 5.9% off at 11/10 of it, and 1.8% at 6/5: that is why the reduction has its range.
    """
    # 1e28 spins of 1/2 per cubic metre, at three times a Curie point of 300 K.
    n, t, tc = quantity("1e28 m^-3"), quantity("900 K"), quantity("300 K")
    counted = curie_weiss_susceptibility.raw(n, _mu_b, t, tc)
    return (
        curie_weiss(counted, n, 2, _half, t, tc)
        # The wrong Curie point fails, and so does Curie's law, which leaves out
        # the pull.
        and not curie_weiss(counted, n, 2, _half, t, quantity("200 K"))
        and not curie_law(counted, n, 2, _half, quantity("0.1 T"), t)
        # Near the Curie point the count and the formula part, so the range
        # stops short of it.
        and curie_weiss_susceptibility.gap(n, _mu_b, tc * exact("11/10"), tc) > exact("0.05")
        and not curie_weiss_susceptibility.applies(n, _mu_b, quantity("320 K"), tc)
    )
