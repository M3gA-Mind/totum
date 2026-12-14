"""Ions, half-reactions, and isomers."""

# Ions: atoms or molecules that lost or gained electrons. Permanganate is MnO4
# with one extra.
permanganate = ion(Mn + O * 4, -1)
manganese = ion(Mn, +2)
iron_2, iron_3 = ion(Fe, +2), ion(Fe, +3)
proton = ion(H, +1)

# Half-reactions. Iron(II) gives up an electron (oxidation), and permanganate in
# acid takes five (reduction). `balance` finds the whole reaction from its atoms
# and charge alone.
oxidation = reaction(iron_2 >> iron_3 + electron)
reduction = reaction(permanganate + 8 * proton + 5 * electron >> manganese + 4 * water)
overall = balance(permanganate + iron_2 + proton >> manganese + iron_3 + water)


@theorem
def one_permanganate_oxidizes_five_iron():
    """Permanganate takes five electrons and each iron gives one."""
    return amount(iron_2, overall.reactants) == 5


# Ethanol, which is ready to use, and dimethyl ether have the same atoms, joined differently.
methyl = C(H * 3)
ether = molecule(methyl - O - methyl)

# Same atoms and charge, but a different molecule.
assert conserved(ethanol, ether)
assert ethanol != ether


# Prints:
#
#     MnO4^- + 5 Fe^2+ + 8 H^+ -> Mn^2+ + 5 Fe^3+ + 4 H2O
#
@main
def oxidize_iron():
    """Print the balanced reaction of permanganate with iron(II) in acid."""
    print(overall)
