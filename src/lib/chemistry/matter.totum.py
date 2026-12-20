"""Matter: moles, mass, and the number of particles."""

constants = use("constants")
_isotopes = use("isotopes")


def molar_mass(x):
    """The mass of one mole, with its unit."""
    return mass(x) * quantity("1 g/mol")


def moles(of, sample_mass):
    """How many moles a mass of a substance is."""
    return sample_mass / molar_mass(of)


def particles(n):
    """How many particles are in an amount of substance."""
    return n * constants.avogadro


def _a_sample_of_a_compound(element, x, element_mass, total_mass):
    """The compound has the element, and the two masses are above zero."""
    return count(element, x) > 0 and element_mass > 0 * element_mass and total_mass > 0 * total_mass


@law(
    when=_a_sample_of_a_compound,
    source=(
        "OpenStax Chemistry 2e, §2.1, Early Ideas in Atomic Theory (law of definite proportions)"
    ),
    source=(
        "OpenStax Chemistry 2e, §2.1, Early Ideas in Atomic Theory (law of definite proportions)"
    ),
)
def definite_proportions(element, x, element_mass, total_mass):
    """A pure compound always holds each element in the same proportion by mass."""
    return element_mass * mass(x) == total_mass * count(element, x) * mass(element)


# Use the same mass of A as the reference in both samples. If one molecule
# contains a atoms of A and b of B, the B mass is b/a times a common scale.
# The scale is the reference mass times the atomic weight ratio B/A.
_a1, _b1, _a2, _b2 = (unknown(name) for name in ("a1", "b1", "a2", "b2"))
_scale, _first, _second = (unknown(name, "g") for name in ("scale", "first", "second"))


def _positive_composition(a, b, scale, other):
    """The two atom counts and the reference mass scale are positive."""
    return a > 0, b > 0, scale > 0


@law(
    when=_positive_composition,
    over=(_a1, _b1, _scale, _first),
    source="OpenStax Chemistry 2e, section 3.2, determining empirical and molecular formulas",
)
def formula_mass_ratio(a, b, scale, other):
    """The mass of B per fixed mass of A follows from the formula and atomic weights."""
    return a * other == b * scale


def _both_formulas(a, b, c, d, scale, first, second):
    """Both elements occur in both formulas and the reference mass scale is positive."""
    return a > 0, b > 0, c > 0, d > 0, scale > 0


@law(
    when=_both_formulas,
    over=(_a1, _b1, _a2, _b2, _scale, _first, _second),
    from_=[
        (formula_mass_ratio, (_a1, _b1, _scale, _first)),
        (formula_mass_ratio, (_a2, _b2, _scale, _second)),
    ],
    example=[
        _a1 == 1,
        _b1 == 1,
        _a2 == 1,
        _b2 == 2,
        _scale == quantity("16 g"),
        _first == quantity("16 g"),
        _second == quantity("32 g"),
    ],
)
def multiple_proportions(a, b, c, d, scale, first, second):
    """In A_a B_b and A_c B_d, equal masses of A carry B in the ratio bc to ad.

    The cancellation holds for positive real coefficients too. When the coefficients
    come from molecular formulas, both products are whole numbers.
    """
    return first * a * d == second * b * c


def mass_ratio_at_fixed_element(fixed, other, first, second):
    """The ratio of the other masses in two compounds with equal masses of the fixed element."""
    a, b = count(fixed, first), count(other, first)
    c, d = count(fixed, second), count(other, second)
    if fixed == other or min(a, b, c, d) < 1:
        raise ChemError("give two different elements present in both formulas")
    return b * c / (a * d)


@theorem
def equal_carbon_masses_carry_twice_the_oxygen_in_the_dioxide():
    """The formula counts give one part oxygen in CO to two in CO2 for the same carbon."""
    co, dioxide = carbon_monoxide, carbon_dioxide
    a, b, c, d = count(C, co), count(O, co), count(C, dioxide), count(O, dioxide)
    scale = molar_mass(O) * quantity("1 mol")
    first = molar_mass(co) * quantity("1 mol") - molar_mass(C) * quantity("1 mol")
    second = molar_mass(dioxide) * quantity("1 mol") - molar_mass(C) * quantity("1 mol")
    return (
        formula_mass_ratio(a, b, scale, first)
        and formula_mass_ratio(c, d, scale, second)
        and multiple_proportions(a, b, c, d, scale, first, second)
        and first / second == mass_ratio_at_fixed_element(C, O, co, dioxide) == 1 / 2
        and not formula_mass_ratio.applies(0, b, scale, first)
        and not multiple_proportions.applies(a, b, c, 0, scale, first, second)
    )


# Water, H2O: two hydrogen atoms and one oxygen atom, the example for every
# theorem below.
_water = molecule(H * 2 + O)


@theorem
def a_mole_of_water():
    """18.015 g of water is one mole of it, a mole being 6.022e23 molecules.

    This is the step every calculation in a laboratory starts from: weigh a
    sample, then count it.
    """
    # 18.015 g is the molar mass of water: the weight of one mole of its
    # molecules.
    return moles(_water, quantity("18.015 g")) == quantity("1 mol")


@theorem
def water_holds_oxygen():
    """Of 18.015 g of water, 15.999 g is oxygen, in fixed proportion."""
    # 15.999 g is a mole of oxygen atoms, the one oxygen in each molecule of a
    # mole of water.
    return definite_proportions(O, _water, quantity("15.999 g"), quantity("18.015 g"))


@theorem
def isotopes_give_the_mass_of_water():
    """Average the isotopes of each element, as `isotopes` does."""
    average = 2 * _isotopes.average_weight(H) + _isotopes.average_weight(O)

    # The two ways of weighing water must agree to a thousandth of a gram per
    # mole.
    return abs(average * quantity("1 g/mol") - molar_mass(_water)) < quantity("0.001 g/mol")


@theorem
def water_holds_twice_as_many_hydrogen_atoms_as_molecules():
    """A mole of water holds 2.016 g of hydrogen, in 6.022e23 molecules."""
    # 2.016 g is two moles of hydrogen atoms; the count uses the exact SI
    # Avogadro constant from `foundations.constants`.
    return definite_proportions(H, _water, quantity("2.016 g"), quantity("18.015 g")) and (
        particles(moles(_water, quantity("18.015 g"))) == constants.avogadro * quantity("1 mol")
    )


@theorem
def proportions_are_asked_of_an_element_that_the_compound_has():
    """Oxygen in water is in range; carbon in water, and a sample of none, are refused."""
    sample, total = quantity("15.999 g"), quantity("18.015 g")
    return (
        definite_proportions.applies(O, _water, sample, total)
        and not definite_proportions.applies(C, _water, sample, total)
        and not definite_proportions.applies(O, _water, 0 * sample, total)
    )
