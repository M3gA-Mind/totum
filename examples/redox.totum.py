"""Ions, half-reactions, and isomers."""

from totum import *

permanganate = ion(Mn + O * 4, -1)
manganese = ion(Mn, +2)
iron_2, iron_3 = ion(Fe, +2), ion(Fe, +3)
proton = ion(H, +1)

oxidation = reaction(iron_2 >> iron_3 + electron)
reduction = reaction(permanganate + 8 * proton + 5 * electron >> manganese + 4 * water)
overall = balance(permanganate + iron_2 + proton >> manganese + iron_3 + water)


@theorem
def one_permanganate_oxidizes_five_iron():
    return amount(iron_2, overall.reactants) == 5


# Ethanol, which is ready to use, and dimethyl ether have the same atoms, joined differently.
methyl = C(H * 3)
ether = molecule(methyl - O - methyl)

assert conserved(ethanol, ether)
assert ethanol != ether


# Prints:
#
#     MnO4^- + 5 Fe^2+ + 8 H^+ -> Mn^2+ + 5 Fe^3+ + 4 H2O
#
@main
def oxidize_iron():
    print(overall)
