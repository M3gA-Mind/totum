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


@law
def definite_proportions(element, x, element_mass, total_mass):
    """A pure compound always holds each element in the same proportion by mass."""
    return element_mass * mass(x) == total_mass * count(element, x) * mass(element)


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
