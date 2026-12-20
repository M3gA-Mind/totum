"""Ions that pair, soaps that gather in micelles, and how strong one hydrogen bond is.

Four things that `titrations`, `surfaces`, and `weak_attractions` leave out, each held against a
number that was measured and read in its source.

Ions of charge two meet and stay together long enough to count as one neutral pair. Bjerrum's
distance and his integral say how many do, for magnesium sulfate, and with the pairs taken out the
activity law of Davies reaches the measured coefficients that it misses by a factor of 3.6 without
them (`titrations`). A chain of carbon atoms on a sulfate lets a molecule hide its tail from
water in a micelle, and the concentration at which they form falls by a fixed factor for each
carbon (the rule of Klevens), with the tension of the surface halved above it. And the water
dimer, the smallest hydrogen bond, is bound by 13.2 kJ/mol, which two point dipoles from the library
reach only to a fifth under.

Every comparison says which number is a measurement and which is a fit. The one distance that
Bjerrum's theory leaves free, how near the ions come, is fitted here to the measured constant and
not compared with a measured distance, since none was read.
"""

use("sources")

_constants = use("constants")
_calculus = use("calculus")
_counting = use("counting")
_solutions = use("solutions")
_titrations = use("titrations")
_surfaces = use("surfaces")
_fluids = use("fluids")
_weak = use("weak_attractions")

_MOLAL = quantity("1 mol/kg")


def _above_zero(**values):
    """Refuse a size that is zero or less, and say which one."""
    for name, value in values.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _most(x):
    """The highest that a number, exact or with a bound, can be."""
    return x.most if isinstance(x, Quantity) else x


def _least(x):
    """The lowest that a number, exact or with a bound, can be."""
    return x.least if isinstance(x, Quantity) else x


def _overlap(a, b):
    """Whether the bounds of two numbers overlap, however wide, as `agrees` asks of narrow ones.

    `agrees` refuses numbers whose bounds are over a tenth of the larger, so that a wide bound does
    not make anything agree. Here the bounds are wide, and the docstrings say so, so it is asked
    for the one thing that it can say: that the bounds meet.
    """
    if not isinstance(a, Quantity):
        a, b = b, a
    if not isinstance(a, Quantity):
        return a == b
    errors = a.error + (b.error if isinstance(b, Quantity) else 0)
    return agrees(a, b, within=Quantity.bounded(errors, a.dimension, exact(0)))


# Bjerrum's pairs.


def bjerrum_distance(z_plus, z_minus):
    """Bjerrum's distance q = |z+ z-| e^2 / (8 pi eps kT), in water at 25 C.

    Two ions of opposite charge closer than q are held by their attraction against the heat, as
    their attraction there exceeds 2 kT. It is half of `bjerrum_length` times the charge product,
    so it is 0.36 nm for sodium chloride and 1.43 nm for magnesium sulfate.
    """
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    if z_plus * z_minus >= 0:
        raise ChemError(
            f"a pair needs ions of opposite charge: the charges are {z_plus}, {z_minus}"
        )
    return abs(z_plus * z_minus) * _solutions.bjerrum_length() / 2


def pair_integral(top):
    """Bjerrum's integral, the area under e^y / y^4 from y = 2 to `top`, with a bound on its error.

    This is the number of ions of one kind that lie between the distance q and the contact
    distance a of another, weighted by the Boltzmann factor, as y = 2 q / r and `top` = 2 q / a.
    """
    if not top > 2:
        raise ChemError(f"the integral starts at 2, so its top must be above 2: it is {top}")
    return _calculus.integral(
        lambda y: _calculus.exponential(y) / y**4, exact(2), top, pieces=24, order=12
    )


def association_constant(z_plus, z_minus, contact):
    """Bjerrum's association constant K_A = 4 pi N_A (2q)^3 times the integral, in L/mol.

    Counting as a pair every ion of the other sign between the contact distance and q. The
    contact distance is the one number that the theory does not give: where it is smaller, the
    constant is larger (at 0.30, 0.43, and 0.50 nm, 660, 224, and 169 L/mol for magnesium sulfate).
    Approximate: it takes the solvent as a smooth medium of permittivity 78.4, which fails within
    a water molecule of the ions, and it counts a pair at the distance q even if the ions swap
    their water only at a closer one. The constant is the thermodynamic one, at zero strength.
    """
    q = bjerrum_distance(z_plus, z_minus)
    _above_zero(contact=contact)
    if not contact < q:
        raise ChemError(
            f"the ions must touch closer than the Bjerrum distance {q.show('nm')}: "
            f"the contact distance {contact.show('nm')} is not, and there is no pair to count"
        )
    reach = 2 * q
    area = pair_integral(reach / contact)
    return 4 * pi * _constants.avogadro * reach**3 * area


def contact_between(constant, z_plus, z_minus):
    """The contact distance for which the Bjerrum constant is a measured constant, with its bound.

    The constant falls as the distance grows, so each end of the measured constant gives one end
    of the distance, found by halving, and only where the bounds settle which side it is on. This
    is a fit, as it takes the measurement to find the one number that the theory leaves free.
    """
    _counting.no_truth_values(z_plus=z_plus, z_minus=z_minus)
    q = bjerrum_distance(z_plus, z_minus)
    highest, lowest = _most(constant), _least(constant)
    # The distance is searched from q / 8, where the constant is about a hundred times the ones
    # of salts, up to q, where the integral is nothing.
    # The stretch is kept as exact multiples of a nanometre, from the middle of q, so that the
    # halving does not meet the bound of q itself; the constant carries that bound.
    nanometre = quantity("1 nm")
    near, far = (q.value / nanometre.value) / 8, q.value / nanometre.value
    bottom, top = near, far
    while top - bottom > _RELATIVE * bottom:
        middle = (bottom + top) / 2
        if _least(association_constant(z_plus, z_minus, middle * nanometre)) > highest:
            bottom = middle
        else:
            top = middle
    smallest = bottom
    bottom, top = near, far
    while top - bottom > _RELATIVE * bottom:
        middle = (bottom + top) / 2
        if _most(association_constant(z_plus, z_minus, middle * nanometre)) < lowest:
            top = middle
        else:
            bottom = middle
    largest = top
    return Quantity((smallest + largest) / 2, error=(largest - smallest) / 2) * nanometre


# How narrow the stretch of distances is made, against the distance in it: 1/200.
_RELATIVE = exact("1/200")

# The association constant of magnesium sulfate at 25 C and zero ionic strength, in L/mol:
# log10 of it is 2.38 +- 0.03 in the abstract of Kratsis, Hefter, and May, J. Solution Chem. 30, 19
# (2001), from a magnesium electrode in CsCl up to 6 mol/L, extrapolated to nothing. The paper says
# that the extrapolation depends on the function used. 10^2.38 is 240 and the 0.03 is read as a
# standard uncertainty, 7%, which is 17, as the paper does not say what its plus and minus is.
# Kratsis, Hefter, and May 2001, abstract
magnesium_sulfate_constant = measured("240(17) L/mol", "kratsis-hefter-may-2001")


# Pairs and the activity law of Davies.

# The part of log(gamma) by which Davies' law may be wrong, as that is what grows with the charges.
# For sodium chloride at 0.5 mol/kg the law is 8% high, which is 0.033 of 0.135 in log10 (see the
# laws of `titrations`), so a quarter. For ions of charge two at the strengths that remain after
# pairing, 0.4 and 0.5 mol/kg, there are no ions of one charge to compare with, so this is a guess
# at the size, which the bounds of the answer carry, and not a measured error.
_DAVIES_SHARE = exact("1/4")


def _free_gamma(molality, charge):
    """The activity coefficient by Davies of an ion that is free, as its least and its highest."""
    gamma = _titrations.davies_coefficient(charge * charge * molality * _MOLAL, charge, charge)
    low = exp(log(_least(gamma)) * (1 + _DAVIES_SHARE))
    high = exp(log(_most(gamma)) * (1 - _DAVIES_SHARE))
    return low, high


def _per_mole(constant):
    """A constant in L/mol as one in kg/mol, as a number: the density of water is the factor."""
    return constant * _fluids.water_density / quantity("1 kg/mol")


def free_between(total, constant, charge):
    """The least and the highest molality of ions of a salt that are not paired, as numbers.

    The salt has `total` mol/kg of each ion, and the pairs have the constant K_A of Bjerrum:
    K_A = pairs / (free^2 gamma^2), where gamma is the mean coefficient of the free ions, by Davies
    at the strength of the free ions alone, 4 free for ions of charge two. The error of this
    balance, K free^2 gamma^2 - (total - free), rises with `free`, so there is one root, below the
    total, and each end of it is found by halving with the other end of each bound.
    """
    _counting.no_truth_values(charge=charge)
    _above_zero(molality=total)
    m = (total / _MOLAL).value
    k = _per_mole(constant)

    def error(free, k_end, gamma_end):
        return k_end * gamma_end**2 * free * free - (m - free)

    def lower(free):
        """The most that the error can be at `free`: the constant and the coefficient high."""
        return error(free, _most(k), _free_gamma(free, charge)[1])

    def upper(free):
        """The least that the error can be at `free`."""
        return error(free, _least(k), _free_gamma(free, charge)[0])

    bottom, top = exact(0), m
    while top - bottom > _RELATIVE / 20 * m:
        middle = (bottom + top) / 2
        if _most(lower(middle)) < 0:
            bottom = middle
        else:
            top = middle
    smallest = bottom
    bottom, top = exact(0), m
    while top - bottom > _RELATIVE / 20 * m:
        middle = (bottom + top) / 2
        if _least(upper(middle)) > 0:
            top = middle
        else:
            bottom = middle
    return smallest, top


def paired_share(total, constant, charge):
    """The share of the ions that are paired, with its bound, as a number between 0 and 1."""
    _counting.no_truth_values(charge=charge)
    smallest, highest = free_between(total, constant, charge)
    m = (total / _MOLAL).value
    low, high = 1 - highest / m, 1 - smallest / m
    return Quantity((low + high) / 2, error=(high - low) / 2)


def stoichiometric_coefficient(total, constant, charge):
    """The activity coefficient that is measured, of the salt counted whole, once the pairs go.

    A measurement counts every ion, free or paired. The free ions have a coefficient gamma_f and
    the pairs have none, so the whole has gamma = gamma_f times the free share. With the balance
    K_A = pairs / (free^2 gamma_f^2) that is gamma^2 = pairs share / (K_A total), which needs only
    the share of ions that are paired, and its error follows from the bounds of K_A and of the
    share.
    """
    _counting.no_truth_values(charge=charge)
    smallest, highest = free_between(total, constant, charge)
    m = (total / _MOLAL).value
    k = _per_mole(constant)
    low = _least(sqrt((1 - highest / m) / (_most(k) * m)))
    high = _most(sqrt((1 - smallest / m) / (_least(k) * m)))
    return Quantity((low + high) / 2, error=(high - low) / 2)


def _two_charges_in_the_span_measured(gamma, total, constant, charge):
    """Ions of charge two, and a salt of 0.25 to 0.5 mol/kg, the span of the two measurements."""
    return charge == 2 and quantity("0.25 mol/kg") <= total <= quantity("0.5 mol/kg")


@law(
    when=_two_charges_in_the_span_measured,
    source=(
        "Wikipedia, Ion association, https://en.wikipedia.org/wiki/Ion_association, read "
        "on 2026-12-20"
    ),
    source=(
        "Wikipedia, Ion association, https://en.wikipedia.org/wiki/Ion_association, read "
        "on 2026-12-20"
    ),
)
def ion_pairing(gamma, total, constant, charge):
    """Magnesium sulfate's coefficient is that of the free ions, times their share, as the pairs go.

    Approximate: held to the bounds of the answer, which carry the 7% of the measured constant
    and a quarter of the logarithm of Davies' coefficient. The bounds are 21% at 0.25 mol/kg and
    16% at 0.5, and the prediction is 2% under the measurement at 0.25 and 5% over it at 0.5.
    Only magnesium
    sulfate, at 25 C and these two strengths, was measured, so nothing is claimed for another
    salt, or between 0.25 and 0.5 mol/kg beyond these two points, or past them.
    """
    expected = stoichiometric_coefficient(total, constant, charge)
    # The bound of the answer is wide, as the docstring says, so the usual refusal to compare
    # numbers that are too uncertain is lifted to exactly the bounds of the two.
    return _overlap(gamma, expected)


@theorem
def the_bjerrum_distance_is_four_times_as_far_for_ions_of_two_charges():
    """The distance q is 0.357 nm for sodium chloride and 1.430 nm for magnesium sulfate.

    The first is about the size of an ion pair in contact, so single charges have almost no
    space in which to be held, and there the activity laws of `titrations` need no pairs. The
    second is five times the size of the two ions, so many ions are held, and those laws fail.
    The distance follows from the permittivity of water, 78.41(3), as `solutions` has it.
    """
    one, two = bjerrum_distance(1, -1), bjerrum_distance(2, -2)
    nanometre = quantity("1 nm")
    return (
        agrees(one / nanometre, exact("0.3574"))
        and agrees(two / nanometre, exact("1.4296"))
        and agrees(two, 4 * one)
        and abs(two / nanometre - exact("1.4296")) < exact("0.002")
    )


@theorem
def bjerrums_integral_is_the_same_by_a_second_route():
    """The area under e^y / y^4 from 2 to 6 is 1.0408, and the same by parts and e^y / y.

    Integrating by parts three times gives -e^y (1/(3 y^3) + 1/(6 y^2) + 1/(6 y)) at the two ends,
    and a sixth of the area under e^y / y. That second area is found by the same code, but of a
    different curve, which has a series of its own: a fault in the one would not be a fault in the
    other.
    """
    top = exact(6)

    def parts(y):
        return -exp(y) * (1 / (3 * y**3) + 1 / (6 * y**2) + 1 / (6 * y))

    rest = _calculus.integral(lambda y: _calculus.exponential(y) / y, exact(2), top, pieces=24)
    by_parts = parts(top) - parts(exact(2)) + rest / 6
    area = pair_integral(top)
    return agrees(area, by_parts) and abs(area - by_parts) < exact("1e-6") and area > 1


@theorem
def the_measured_constant_of_magnesium_sulfate_fixes_the_distance_of_contact():
    """A contact distance of 0.43(5) nm gives the measured 240 L/mol, and 0.30 nm gives 660.

    Where 0.30 nm is the size that two ions of the radii in a crystal would touch at. It is not
    the answer, and the constant falls to 169 L/mol at 0.50 nm: Bjerrum's integral reaches the
    right size of constant, a few hundred, but not to better than a factor of 3 without a
    measured distance. This theorem fits the distance to the measured constant, so it does not test
    the theory. What it does test is that the distance that results is a possible one: it is
    between the radius of the two ions touching, 0.3 nm, and the distance of two ions with a water
    molecule between them, about 0.5 nm.
    """
    contact = contact_between(magnesium_sulfate_constant, 2, -2)
    nanometre = quantity("1 nm")

    def at(nm):
        return association_constant(2, -2, quantity(f"{nm} nm"))

    return (
        agrees(
            association_constant(2, -2, contact.value * quantity("1 m")),
            magnesium_sulfate_constant,
            within=quantity("55 L/mol"),
        )
        and exact("0.3") < contact / nanometre < exact("0.5")
        and at("0.30") > 2 * magnesium_sulfate_constant
        and at("0.50") < magnesium_sulfate_constant
    )


@theorem
def a_contact_beyond_the_bjerrum_distance_has_no_pair_and_is_refused():
    """Ions that touch only past the distance q have nothing to count, and the call says so.

    The same for ions of one sign, or a distance of zero, which would have an endless constant.
    """
    refusals = (
        lambda: association_constant(2, -2, quantity("1.5 nm")),
        lambda: association_constant(2, 2, quantity("0.4 nm")),
        lambda: association_constant(2, -2, quantity("0 nm")),
        lambda: pair_integral(exact(2)),
    )
    refused = 0
    for ask in refusals:
        try:
            ask()
        except ChemError as error:
            refused += any(
                words in str(error)
                for words in ("Bjerrum distance", "opposite charge", "above zero", "above 2")
            )
    return refused == len(refusals)


@theorem
def the_pairs_of_magnesium_sulfate_bring_davies_to_the_measured_coefficients():
    """Davies' formula without pairs is 3.6 times too high at 0.25 mol/kg of MgSO4, and with
    them 2% under.

    The two coefficients are the ones of `titrations`, 0.1073 at 0.25 mol/kg of salt (ionic
    strength 1) and 0.0758 at 0.5 (ionic strength 2), from Miladinovic and others (2007). The
    constant is the measured 240 L/mol of Kratsis and others, which comes from a magnesium electrode
    and not from these coefficients, so the test is of the pairing and not of a fit. With it, 63%
    of the ions are paired at 0.25 mol/kg and 73% at 0.5 (bounds 13% and 8%), and Davies' law,
    applied to the rest, gives 0.105 and 0.080, which are 2% under and 5% over the measured
    coefficients. The bounds
    carry the bound of the constant and a quarter of the logarithm of the coefficient of the free
    ions, which is as wrong as the law was for sodium chloride at 0.5 mol/kg.

    Davies' law has only been held to 0.2 mol/kg, and the free ions are at 0.36 to 0.54 mol/kg. A
    wrong guess of that coefficient moves the answer, and the bound says by how much; no measured
    pair of the coefficients of one salt was found to test the quarter itself.
    """
    rows = _titrations.magnesium_sulfate_coefficients
    totals = [quantity("0.25 mol/kg"), quantity("0.5 mol/kg")]
    gammas = [g for _, g in rows]
    paired = [paired_share(m, magnesium_sulfate_constant, 2) for m in totals]
    predicted = [stoichiometric_coefficient(m, magnesium_sulfate_constant, 2) for m in totals]
    without = [_titrations.davies_coefficient(i, 2, 2) for i, _ in rows]
    return (
        all(
            ion_pairing.applies(g, m, magnesium_sulfate_constant, 2)
            for g, m in zip(gammas, totals, strict=True)
        )
        and all(
            ion_pairing(g, m, magnesium_sulfate_constant, 2)
            for g, m in zip(gammas, totals, strict=True)
        )
        and without[0] / gammas[0] > 3
        and all(
            abs(p.value / g.value - 1) < abs(w.value / g.value - 1) / 10
            for p, g, w in zip(predicted, gammas, without, strict=True)
        )
        and paired[0].value > exact("0.55")
        and paired[1].value > paired[0].value
    )


@theorem
def ion_pairing_is_refused_where_it_was_not_measured():
    """The law is silent for single charges, and for a strength that is past the two measured ones.

    A constant a third of the measured one, or three times it, does not agree with the measured
    coefficient, so the check has teeth: the pairs are not only a means to reach any number.
    """
    row = _titrations.magnesium_sulfate_coefficients[0][1]
    quarter = quantity("0.25 mol/kg")
    constant = magnesium_sulfate_constant
    return (
        not ion_pairing.applies(row, quarter, constant, 1)
        and not ion_pairing.applies(row, quantity("1 mol/kg"), constant, 2)
        and not ion_pairing.applies(row, quantity("0.1 mol/kg"), constant, 2)
        and not agrees(row, stoichiometric_coefficient(quarter, constant / 3, 2))
        and not agrees(row, stoichiometric_coefficient(quarter, constant * 3, 2))
    )


# Soaps.

# Critical micelle concentrations of the sodium alkyl sulfates in water at 25 C, as the entries at
# 25 C of the table of Mukerjee and Mysels, "Critical Micelle Concentrations of Aqueous Surfactant
# Systems", NSRDS-NBS 36 (1971), Table of Recommended and Selected CMC Values, read in the
# document. For the octyl, 130.3 mmol/kg (Goddard and Benson 1957, conductance), for the decyl,
# five entries from 32.6 to 33.5 mmol/L (mean 33.0), for the dodecyl, 14 entries at 25 C from 8.06
# to 8.40 mmol/L (middle 8.23), and for the tetradecyl, 2.05 mmol/L (Flockhart 1961). The
# hexadecyl has no entry at 25 C, only at 40 C and above, since its Krafft point is higher. The
# spread of the dodecyl entries, 2.1%, is the only repeat of many entries and each is given it as
# a standard uncertainty, though a single value (octyl, tetradecyl) may be worse; some entries are
# per kg and some per L, which differ by 0.3%.
cmc_of_sodium_alkyl_sulfates = {
    8: measured("0.1303(27) mol/L", "mukerjee-mysels-1971"),
    10: measured("3.30(7)e-2 mol/L", "mukerjee-mysels-1971"),
    12: measured("8.23(17)e-3 mol/L", "mukerjee-mysels-1971"),
    14: measured("2.05(4)e-3 mol/L", "mukerjee-mysels-1971"),
}
_MOLAR = quantity("1 mol/L")


def log_cmc(cmc):
    """The logarithm to base 10 of a critical micelle concentration in mol/L."""
    return log(cmc / _MOLAR) / log(10)


def _line_through_the_ends():
    """The straight line log10(CMC) = A - B n through the shortest chain and the longest."""
    chains = sorted(cmc_of_sodium_alkyl_sulfates)
    first, last = chains[0], chains[-1]
    b = (
        log_cmc(cmc_of_sodium_alkyl_sulfates[first]) - log_cmc(cmc_of_sodium_alkyl_sulfates[last])
    ) / (last - first)
    a = log_cmc(cmc_of_sodium_alkyl_sulfates[first]) + b * first
    return a, b


klevens_a, klevens_b = _line_through_the_ends()


def klevens_cmc(carbons):
    """The critical micelle concentration of a sodium alkyl sulfate by Klevens' rule, in mol/L.

    log10(CMC) = A - B n, where n is the number of carbon atoms of the chain. B is 0.30, which is
    a factor of 2 for each CH2 group, and the line is the one through the octyl and tetradecyl
    sulfates (the other two were left out, to be compared). It is written as the geometric mean of
    those two, weighted by how near n is to each, which is the same line, and keeps the bound of
    the answer to that of the two ends instead of adding the bounds of A and of B, which would
    count the same error twice.
    """
    _counting.no_truth_values(carbons=carbons)
    chains = sorted(cmc_of_sodium_alkyl_sulfates)
    first, last = chains[0], chains[-1]
    near = log_cmc(cmc_of_sodium_alkyl_sulfates[first]) * (last - carbons)
    far = log_cmc(cmc_of_sodium_alkyl_sulfates[last]) * (carbons - first)
    return exp((near + far) / (last - first) * log(10)) * _MOLAR


def _a_chain_of_the_series(cmc, carbons):
    """An even chain of 8 to 14 carbon atoms, the lengths between the octyl and tetradecyl."""
    return isinstance(carbons, int) and 8 <= carbons <= 14 and carbons % 2 == 0


@law(
    when=_a_chain_of_the_series,
    source=(
        "Klevens, J. Am. Oil Chem. Soc. 30:74 (1953), doi:10.1007/bf02635002; Mukerjee "
        "and Mysels, NSRDS-NBS 36 (1971), doi:10.6028/nbs.nsrds.36, critical micelle "
        "concentrations"
    ),
    source=(
        "Klevens, J. Am. Oil Chem. Soc. 30:74 (1953), doi:10.1007/bf02635002; Mukerjee "
        "and Mysels, NSRDS-NBS 36 (1971), doi:10.6028/nbs.nsrds.36, critical micelle "
        "concentrations"
    ),
)
def klevens(cmc, carbons):
    """Each carbon in the chain of a sodium alkyl sulfate halves the concentration of micelles.

    Approximate: to 2.1% for the sodium alkyl sulfates in water at 25 C with 10 or 12 carbon atoms,
    which is the scatter of the dodecyl entries of Mukerjee and Mysels, and the least it can be
    held to. Octyl and tetradecyl were used for the line and so are right by construction. It
    says nothing of odd chains, of chains shorter than 8 or longer than 14 (where the hexadecyl is
    not liquid-like at 25 C), of other heads or counter-ions, or of salt in the water, which lowers
    the CMC.
    """
    expected = klevens_cmc(carbons)
    return _overlap(cmc, expected) and abs(cmc.value / expected.value - 1) < exact("0.021")


@theorem
def each_carbon_halves_the_cmc_of_a_sodium_alkyl_sulfate():
    """The CMC falls by a factor 10^0.60 = 3.98 for each two carbons, so B is 0.30 for each one.

    The four values go from 130 mmol/L for the octyl sulfate to 2.05 for the tetradecyl. The
    steps between them are 0.596, 0.602, and 0.605 of a power of ten, so one line, 0.30 per carbon,
    holds the four. The two inside were not used for the line, and are 1.1% and 0.6% from it,
    less than
    the 2.1% by which the repeated values of the dodecyl differ.
    """
    data = cmc_of_sodium_alkyl_sulfates
    steps = [log_cmc(data[n]) - log_cmc(data[n + 2]) for n in (8, 10, 12)]
    return (
        _overlap(klevens_b, exact("0.3"))
        and all(_overlap(step, 2 * klevens_b) for step in steps)
        and klevens(data[10], 10)
        and klevens(data[12], 12)
        and not klevens.applies(data[10], 9)
        and not klevens.applies(data[10], 16)
        and not klevens(data[10], 12)
    )


# The surface tension of a solution of sodium dodecyl sulfate above its CMC, 35.2 +- 0.3 mN/m,
# which Lee and Kim (arXiv 2610.00532, 2026, a preprint) give as the value that the tension settles
# at, for concentrations over 16.9 mmol/L, from 26 to 83 C, with the Wilhelmy plate. Their powder
# was 97% pure, and they read the dip near the CMC as dodecanol, so the plateau is the value
# without it. The CMC they take, 8.2 mmol/L at 25 C, is the middle of the entries of the table
# above. One preprint was read for this number; no second one of a pure salt was.
# Lee and Kim, arXiv 2610.00532, abstract
plateau_tension = measured("35.2(3) mN/m", "lee-kim-2610-00532")


@theorem
def a_soap_above_its_cmc_halves_the_tension_and_the_climb_of_water_in_a_tube():
    """The tension falls from 72.7 to 35.2 mN/m, and water that climbs 74 mm in a tube climbs 36.

    The tension of pure water at 20 C is the number of `surfaces`, 72.74(36) mN/m, a few degrees
    colder than the soap's 25 C; the water falls by about 0.9 mN/m in 5 degrees, so the drop of 37.5
    is at most 1 mN/m from what it is at 25 C. A film of that tension holds half the energy in each
    square metre, 35 mJ and not 73 mJ, and a thin tube lifts the liquid half as far (Jurin, for a
    liquid that wets the glass). The liquid is taken to have the density of water and to wet as
    water does: for a micelle solution at 8 mmol/L both are within a percent.
    """
    water = _surfaces.water_tension_20
    soap = plateau_tension
    # A tube of 0.2 mm radius, under two ninths of the capillary length of the soap, 1.9 mm.
    radius = quantity("0.2 mm")
    density = _fluids.water_density
    rise = _surfaces.jurin_height(water, density, radius, 0 * pi)
    soap_rise = _surfaces.jurin_height(soap, density, radius, 0 * pi)
    energy = _surfaces.surface_energy(soap, quantity("1 m^2"))
    return (
        agrees(soap_rise / rise, soap / water)
        and _overlap(soap / water, exact("1/2"))
        and exact("0.47") < soap.value / water.value < exact("0.5")
        and agrees(energy, quantity("35.2 mJ"))
        and exact("0.07") < rise.value < exact("0.08")
    )


# The water dimer.

# The measured binding of the dimer, with its zero-point energy taken out: D0 = 1105 +- 10 cm^-1,
# or 13.2 +- 0.12 kJ/mol, Rocher-Casterline, Ch'ng, Mollner, and Reisler, J. Chem. Phys. 134,
# 211101 (2011), abstract (read in the paper). It agrees with a calculation of D0 = 1103 +- 4 cm^-1
# (Shank and others, J. Chem. Phys. 130, 144314, 2009, as quoted there). The paper does not say
# what its plus and minus is; it is read as a standard uncertainty.
# Rocher-Casterline and others 2011, abstract
water_dimer_binding = measured("13.20(12) kJ/mol", "rocher-casterline-2011")

# The structure of the dimer from microwave and radio-frequency spectra, Dyke, Mack, and Muenter,
# J. Chem. Phys. 66, 498 (1977), abstract: the oxygens are 2.98(1) angstrom apart, the axis of
# the water that gives a proton is -51(6) degrees from the line of the oxygens, and that of the
# water
# that takes it +58(6) degrees. They say these limits depend wholly on the model and are meant to
# cover the structure of the zero-point vibration up to the structure at rest; they are taken as
# bounds, so the numbers in brackets are a third of them. Each axis is that of the dipole of the
# water, which points from its oxygen to the side of its two hydrogens.
# Dyke, Mack, and Muenter 1977, abstract
oxygen_distance = measured("0.29800(34) nm", "dyke-mack-muenter-1977")
donor_angle = measured("51(2)", "dyke-mack-muenter-1977") * pi / 180
acceptor_angle = measured("58(2)", "dyke-mack-muenter-1977") * pi / 180


def dimer_dipole_energy(charge_gap=None):
    """The energy of the two dipoles of the dimer, per mole: p^2 k (u1.u2 - 3 u1z u2z) / r^3.

    The dipole of each water is the 1.857 D of `weak_attractions`, pointing at the angle above
    from the line of the oxygens, the two on opposite sides ("trans"). The result is negative, an
    attraction. With `charge_gap` the dipoles are given as two charges that far apart and the
    energy is the sum of the four forces across, with no point formula. Without it, they are points.
    """
    p = _weak.water_dipole
    gap = charge_gap if charge_gap is not None else quantity("0.01 nm")
    q = p / gap
    donor = (sin(donor_angle), 0, cos(donor_angle))
    acceptor = (-sin(acceptor_angle), 0, cos(acceptor_angle))
    if charge_gap is None:
        energy = _weak.point_dipoles(q, gap, donor, acceptor, oxygen_distance)
    else:
        energy = _weak.dipole_dipole.raw(q, gap, donor, acceptor, oxygen_distance)
    return energy * _constants.avogadro


@theorem
def two_water_dipoles_bind_the_dimer_to_a_fifth_under_its_measured_energy():
    """The dipoles of the library, 1.857 D each at the angles of the dimer, bind it by 10.4 kJ/mol.

    The measured D0 is 13.2 kJ/mol, so the estimate is 21% under it. Its bound, from the limits that
    Dyke and others give for the angles and the distance, is wide, 4.6 to 16.2 kJ/mol, and holds D0:
    the angles are not known well enough to say more. This is not a model that is right. It counts
    only the electrostatics of two dipoles. It omits the repulsion of the electron clouds (which
    grows steeply at 0.298 nm), the dipole that each water induces in the other, the dispersion,
    and the charge that moves from one to the other, which are the other terms of a hydrogen
    bond; and D0 is what is left of the binding at rest after the zero-point energy of the dimer is
    taken from it, a part that is not computed here. So the closeness of the two is partly luck:
    errors of different signs that fall near each other.

    The size of the dipoles is not the reason for the miss. Each dipole as two charges 0.02, 0.06,
    and 0.1 nm apart, with the four forces across added up, gives 10.40, 10.38, and 10.35 kJ/mol,
    within 0.6% of the point formula, though the dipoles are only 3 to 15 of their lengths apart,
    far inside the 20 that `weak_attractions` asks of the formula. (The leading term here is -1.33
    and not nearly zero, which is why the point formula still holds.)
    """
    point = dimer_dipole_energy()
    gap = abs(1 + point.value / water_dimer_binding.value)
    sizes = [dimer_dipole_energy(quantity(f"{nm} nm")) for nm in ("0.02", "0.06", "0.1")]
    return (
        point.most < 0
        and exact("0.2") < gap < exact("0.22")
        and _overlap(-point, water_dimer_binding)
        and all(abs(e.value / point.value - 1) < exact("0.01") for e in sizes)
        and not _weak.dipole_dipole.applies(
            _constants.elementary_charge,
            quantity("0.06 nm"),
            (0, 0, 1),
            (0, 0, 1),
            oxygen_distance,
        )
    )
