"""Building on the library: how much methane does it take to heat a bath?"""

# Three programs of the library, for the laws this one calls on.
conservation = use("conservation")
matter = use("matter")
thermodynamics = use("thermodynamics")

# Common molecules such as `methane` and `water` are ready to use.
burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)

# The enthalpy of formation of each species: the heat taken in when one mole of
# it is made from its elements. These are rounded standard values at 298.15 K,
# with the water liquid, as in the library's `thermodynamics`. An element as it
# is found, such as oxygen gas, has zero.
formation = {
    methane: quantity("-74.8 kJ/mol"),
    oxygen: quantity("0 kJ/mol"),
    carbon_dioxide: quantity("-393.5 kJ/mol"),
    water: quantity("-285.8 kJ/mol"),
}

# 150 kg of water, heated by 25 K. Water takes 4.184 J to heat 1 g by 1 K.
heat_needed = quantity("150 kg") * quantity("4.184 J/g/K") * quantity("25 K")

# By Hess's law, burning one mole of methane gives off its heat of reaction, so
# the moles needed are the heat needed over the heat each mole gives. A mole is
# 6.022e23 molecules.
methane_moles = heat_needed / -thermodynamics.reaction_enthalpy(burn, formation)

# A mole of methane, CH4, weighs about 16 g.
methane_mass = methane_moles * matter.molar_mass(methane)


@theorem
def burning_obeys_the_conservation_laws():
    """Burning methane keeps every atom, and weighs the same before as after."""
    return conservation.atoms_are_conserved(burn) and conservation.mass_is_conserved(burn)


@theorem
def a_bath_takes_about_283_grams():
    """Heating the bath takes 283 g of methane, to within a gram, if no heat is
    lost.
    """
    return abs(methane_mass - quantity("283 g")) < quantity("1 g")


# Prints:
#
#     methane needed, with no heat lost: 283 g
#
@main
def heat_a_bath():
    """Prints how much methane the bath takes, in grams."""
    print(f"methane needed, with no heat lost: {float(methane_mass.to('g')):.0f} g")
