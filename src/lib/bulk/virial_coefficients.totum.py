"""The molar second virial coefficient of a classical gas with a Lennard-Jones pair potential.

For molar density c, the expansion starts P/(c R T) = 1 + B c + O(c²). In the grand
partition sum, the two-particle weight differs from the ideal pair weight by the Mayer
factor exp(-u/(k T)) - 1. The logarithm removes disconnected pairs. Inverting the
density series to eliminate fugacity changes the sign of the connected pair term.
Integrating over relative separation, and counting each pair once, gives
B = 2 pi N_A integral of [1 - exp(-u/(k T))] r² dr from zero to infinity.

This is the low-density classical coefficient. Higher virial terms and quantum
corrections are outside the model.
Source: Daniel Arovas, Thermodynamics and Statistical Mechanics, §6.2.
https://phys.libretexts.org/Bookshelves/Thermodynamics_and_Statistical_Mechanics/Book%3A_Thermodynamics_and_Statistical_Mechanics_(Arovas)/06%3A_Classical_Interacting_Systems/6.02%3A_Nonideal_Classical_Gases
"""

use("sources")
_constants = use("constants")
_k = _constants.boltzmann
_zero_temperature = quantity("0 K")
_zero_length = quantity("0 m")
_zero_energy = quantity("0 J")
# The largest exponent occurs at the bottom of the well.
_maximum_strength = 60_000
_unit_bound = Quantity.bounded(exact(0), pi.dimension, exact(1))


def _positive_pair(temperature, minimum, depth):
    return (
        isinstance(temperature, Quantity)
        and temperature.dimension == _zero_temperature.dimension
        and temperature.least > 0
        and isinstance(minimum, Quantity)
        and minimum.dimension == _zero_length.dimension
        and minimum.least > 0
        and isinstance(depth, Quantity)
        and depth.dimension == _zero_energy.dimension
        and depth.least > 0
    )


def _mayer_complement(distance, strength):
    """Evaluate 1 - exp(-u/(k T)) at a separation in units of the well minimum."""
    inverse_sixth = distance**-6
    return 1 - exp(strength * inverse_sixth * (2 - inverse_sixth))


def _shell_integral(start, stop, parts, strength):
    """Bracket the radial integral by the two endpoint values on each shell."""
    low, high = 0, 0
    left = exact(start)
    # At the repulsive singularity the Boltzmann weight tends to zero.
    left_value = 1 if start == 0 else _mayer_complement(left, strength)
    step = exact(stop - start) / parts
    for index in range(1, parts + 1):
        right = start + step * index
        right_value = _mayer_complement(right, strength)
        volume = (right**3 - left**3) / 3
        # 1 - exp(-u/kT) decreases up to the minimum and then increases.
        below, above = (right_value, left_value) if start == 0 else (left_value, right_value)
        low += below * volume
        high += above * volume
        left, left_value = right, right_value
    return low, high


def lennard_jones_second_virial(temperature, minimum, depth):
    """Enclose B in volume per mole for u(r) = depth [(minimum/r)^12 - 2(minimum/r)^6].

    Give a positive absolute temperature, minimum separation, and well depth. The
    well depth must be at most 60000 k T, the limit of the bounded exponential. The
    quantity's uncertainty encloses the numerical integral for the supplied model,
    including the tail and any uncertainty of the inputs.
    """
    if not _positive_pair(temperature, minimum, depth):
        raise ChemError("give positive absolute temperature, minimum separation, and well depth")
    strength = depth / (_k * temperature)
    if strength.most > _maximum_strength:
        raise ChemError("give a well depth at most 60000 k T for the bounded exponential")
    cutoff = 8
    lower, upper = 0, 0
    for start, stop, parts in ((0, 1, 256), (1, 2, 256), (2, 4, 128), (4, cutoff, 128)):
        below, above = _shell_integral(start, stop, parts, strength)
        lower += below
        upper += above

    # Beyond the cutoff, z = -u/(kT) satisfies 0 <= z <= 2*strength/x^6.
    # exp(z) - 1 <= z*exp(z), so integrate the x^-4 envelope to infinity.
    tail = 2 * strength * exp(2 * strength / cutoff**6) / (3 * cutoff**3)
    lower -= tail
    enclosed = (upper + lower) / 2 + (upper - lower) / 2 * _unit_bound
    return 2 * pi * _constants.avogadro * minimum**3 * enclosed


def _classical_pair(temperature, minimum, depth, lower, upper):
    """Absolute temperature, minimum separation, and well depth are positive.
    The well depth is at most 60000 k T for the bounded exponential.
    """
    return (
        _positive_pair(temperature, minimum, depth)
        and (depth / (_k * temperature)).most <= _maximum_strength
    )


@law(
    when=_classical_pair,
    source="Arovas, Thermodynamics and Statistical Mechanics, §6.2, Nonideal Classical Gases",
)
def lennard_jones_virial_bounds(temperature, minimum, depth, lower, upper):
    """The supplied bounds contain the molar integral of the Mayer pair factor with sign reversed.

    For a classical 12-6 Lennard-Jones potential, the second virial coefficient
    is 2 pi N_A times the radial integral of [1 - exp(-u/(k T))] r².
    The certificate is open under #378. It needs nested cluster sums and a fugacity
    expansion beyond the finite folds of #286, plus improper-integral comparisons
    beyond the antiderivative and exponential-tail rules of #285. The concrete check encloses
    the integral with monotone shell bounds and a bound on its attractive tail.
    """
    coefficient = lennard_jones_second_virial(temperature, minimum, depth)
    if any(
        not isinstance(bound, Quantity) or bound.dimension != coefficient.dimension
        for bound in (lower, upper)
    ):
        raise ChemError("give virial bounds in volume per mole")
    return lower.most <= coefficient.least and coefficient.most <= upper.least


@theorem
def argon_pair_well_overestimates_the_attraction():
    """At 296 K the predicted B is about -27.1 cm³/mol, versus -16.1 cm³/mol measured.

    The numerical enclosure has radius under 1.1 cm³/mol. The model undershoots the
    measured coefficient by 9.5 to 12.5 cm³/mol, allowing three standard uncertainties.
    The well is set by an ab initio dimer calculation. The measurement comes from
    gas expansion and a fit of compressibility against inverse molar volume.
    """
    # Patkowski and Szalewicz (2010), J. Chem. Phys. 133, 094304.
    # https://pubmed.ncbi.nlm.nih.gov/20831315/
    minimum = quantity("3.762e-10 m")
    depth = quantity("9935.1 m^-1") * _constants.planck * _constants.speed_of_light
    temperature = quantity("296 K")
    # Avdiaj and Delija (2022), Acta IMEKO 11, Table 2.
    # https://doi.org/10.21014/acta_imeko.v11i2.1153
    observed = measured(
        "-16.100(124) cm^3/mol",
        "avdiaj-delija-2022",
        temperature=temperature,
    )
    return lennard_jones_virial_bounds(
        temperature,
        minimum,
        depth,
        observed - quantity("12.5 cm^3/mol"),
        observed - quantity("9.5 cm^3/mol"),
    )


@theorem
def pair_coefficient_refuses_absolute_zero():
    """At zero temperature the classical Boltzmann ratio cannot be evaluated."""
    return not lennard_jones_virial_bounds.applies(
        _zero_temperature,
        quantity("3e-10 m"),
        quantity("1e-21 J"),
        quantity("-1 cm^3/mol"),
        quantity("1 cm^3/mol"),
    )


# Hard spheres: balls of diameter sigma that cannot overlap and do not otherwise touch. The
# Mayer integrand above is then 1 inside sigma and 0 outside, so B = 2 pi N_A sigma^3 / 3: four
# times the volume of the spheres. Every term of the series is known only as a number times a
# power of the packing fraction eta, the share of space the spheres fill. Carnahan and Starling
# (1969) noticed that the first coefficients of P / (n k T) in powers of eta lie near the whole
# numbers n^2 + n - 2, and summed that series in closed form.


def hard_sphere_second_virial(diameter):
    """The molar second virial coefficient of hard spheres of `diameter`: 2 pi N_A sigma^3 / 3,
    the pair integral above with 1 - exp(-u / k T) = 1 inside sigma and 0 outside."""
    return 2 * pi * _constants.avogadro * diameter**3 / 3


def packing(number_density, diameter):
    """The share of space that spheres of `diameter` fill at `number_density`: pi n sigma^3 / 6."""
    return pi * number_density * diameter**3 / 6


def carnahan_starling(packing_):
    """P / (n k T) of a fluid of hard spheres filling `packing_` of space:
    (1 + eta + eta^2 - eta^3) / (1 - eta)^3."""
    eta = packing_
    return (1 + eta + eta**2 - eta**3) / (1 - eta) ** 3


# Where hard spheres freeze (Fernandez et al. 2012, table I, the infinite system): the fluid and
# the face-centred crystal coexist at a pressure of 11.5727(10) k T / sigma^3, the fluid with
# 1.06448(10) sigma^3 for each sphere and the crystal with 0.96405(3).
_coexistence_pressure = exact("11.5727")
_fluid_volume = exact("1.06448")
_crystal_volume = exact("0.96405")
_freezing = pi / (6 * _fluid_volume)


def _a_hard_sphere_fluid(compressibility, packing_):
    """The packing is at least 0 and below that of the fluid where it freezes, pi / 6 over
    1.06448."""
    return 0 <= packing_ < _freezing


@law(
    when=_a_hard_sphere_fluid,
    source=(
        "Carnahan and Starling, Equation of state for nonattracting rigid spheres, J. Chem. "
        "Phys. 51, 635 (1969), doi:10.1063/1.1672048; freezing from Fernandez, Martin-Mayor, "
        "Seoane, and Verrocchio, Phys. Rev. Lett. 108, 165701 (2012), arXiv:1103.2599"
    ),
)
def hard_spheres_press_as_carnahan_and_starling_say(compressibility, packing_):
    """P / (n k T) of a fluid of hard spheres agrees with `carnahan_starling`.

    Approximate: it sums whole numbers near the true coefficients, not the coefficients
    themselves; at freezing its pressure is 0.08% below the simulated one. Above freezing the
    fluid is not the stable phase.
    """
    return agrees(compressibility, carnahan_starling(packing_))


@theorem
def the_second_coefficient_is_four_times_the_volume_of_the_spheres():
    """B / N_A for hard spheres is 4 times the volume of one sphere, so the series starts
    1 + 4 eta; Carnahan and Starling's form starts the same way."""
    sigma = quantity("0.34 nm")
    sphere = pi * sigma**3 / 6
    eta = exact("1/1000000")
    return (
        agrees(hard_sphere_second_virial(sigma), 4 * _constants.avogadro * sphere)
        and abs(carnahan_starling(eta) - (1 + 4 * eta + 10 * eta**2)) < 19 * eta**3
    )


@theorem
def carnahan_and_starling_sum_n2_plus_n_minus_2():
    """Times (1 - eta)^3, the series 1 plus n^2 + n - 2 times eta^(n - 1), from n = 2 to 40, is
    exactly 1 + eta + eta^2 - eta^3 up to the powers it leaves out."""
    top = 40
    series = [1] + [n * n + n - 2 for n in range(2, top + 1)]
    cube = [1, -3, 3, -1]
    product = [
        sum(cube[j] * series[i - j] for j in range(4) if 0 <= i - j < len(series))
        for i in range(len(series))
    ]
    return product[:4] == [1, 1, 1, -1] and all(c == 0 for c in product[4:])


# The virial coefficients of hard spheres in three dimensions, B_k / B_2^(k - 1), from k = 4 to 8
# (Clisby and McCoy 2006, table 1). Times 4^(k - 1) they are the coefficients of eta^(k - 1).
_EXACT_RATIOS = {
    4: measured("0.2869495(1)", "clisby-mccoy-2006"),
    5: measured("0.110252(1)", "clisby-mccoy-2006"),
    6: measured("0.03888198(91)", "clisby-mccoy-2006"),
    7: measured("0.01302354(91)", "clisby-mccoy-2006"),
    8: measured("0.0041832(11)", "clisby-mccoy-2006"),
}


@theorem
def carnahan_and_starling_guess_low_then_high():
    """The true coefficients of eta^3 to eta^7 are 18.36, 28.22, 39.82, 53.34, and 68.54;
    Carnahan and Starling's whole numbers are 18, 28, 40, 54, and 70: low for the first two
    and high for the rest."""
    true = {k: 4 ** (k - 1) * ratio for k, ratio in _EXACT_RATIOS.items()}
    guess = {k: k * k + k - 2 for k in _EXACT_RATIOS}
    return (
        all(guess[k] < true[k] for k in (4, 5))
        and all(guess[k] > true[k] for k in (6, 7, 8))
        and exact("18.36") < true[4] < exact("18.37")
    )


@theorem
def at_freezing_carnahan_and_starling_give_the_simulated_pressure():
    """At the packing where the fluid freezes, 0.4919, Carnahan and Starling give a pressure of
    11.56 to 11.57 k T / sigma^3, against 11.5727 from simulation; the crystal it freezes into
    packs 0.5431."""
    eta = _freezing
    pressure = carnahan_starling(eta) * eta * 6 / pi
    return (
        exact("0.4918") < eta < exact("0.4919")
        and exact("11.56") < pressure < exact("11.57") < _coexistence_pressure
        and exact("0.5431") < pi / (6 * _crystal_volume) < exact("0.5432")
    )


@theorem
def a_hard_sphere_fluid_denser_than_freezing_is_refused():
    """The law holds for the fluid up to where it freezes, and not beyond."""
    law = hard_spheres_press_as_carnahan_and_starling_say
    return law.applies(carnahan_starling(exact("0.49")), exact("0.49")) and not law.applies(
        carnahan_starling(exact("0.5")), exact("0.5")
    )
