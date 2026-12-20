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
