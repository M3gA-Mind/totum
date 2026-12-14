"""Building on the library: how much methane does it take to heat a bath?"""

from totum import *

conservation = use("conservation")
matter = use("matter")
thermodynamics = use("thermodynamics")

# Common molecules such as `methane` and `water` are ready to use.
burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)
formation = {
    methane: quantity("-74.8 kJ/mol"),
    oxygen: quantity("0 kJ/mol"),
    carbon_dioxide: quantity("-393.5 kJ/mol"),
    water: quantity("-285.8 kJ/mol"),
}

# 150 kg of water, heated by 25 K. Water takes 4.184 J to heat 1 g by 1 K.
heat_needed = quantity("150 kg") * quantity("4.184 J/g/K") * quantity("25 K")
methane_moles = heat_needed / -thermodynamics.reaction_enthalpy(burn, formation)
methane_mass = methane_moles * matter.molar_mass(methane)


@theorem
def burning_obeys_the_conservation_laws():
    return conservation.atoms_are_conserved(burn) and conservation.mass_is_conserved(burn)


@theorem
def a_bath_takes_about_283_grams():
    return abs(methane_mass - quantity("283 g")) < quantity("1 g")


# Prints:
#
#     methane needed, with no heat lost: 283 g
#
@main
def heat_a_bath():
    print(f"methane needed, with no heat lost: {float(methane_mass.to('g')):.0f} g")
