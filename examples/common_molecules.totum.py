"""Unit tests for common molecules, one claim per line.

Run them with `uv run totum examples/common_molecules.totum.py`. Every false line is reported.
"""

# Library programs: the shapes of molecules, and whether a substance is solid,
# liquid, or gas.
molecules = use("molecules")
phases = use("phases")

# Each name means the atoms you would expect.
assert formula(water) == H * 2 + O
assert formula(oxygen) == O * 2
assert formula(carbon_dioxide) == C + O * 2
assert formula(ammonia) == N + H * 3
assert formula(methane) == C + H * 4
assert formula(glucose) == C * 6 + H * 12 + O * 6

# They are joined by bonds, and any way to draw the same molecule will do.
assert water == H - O - H == O(H, H)
assert oxygen == O - double - O
assert ethanol == H - O - C(H * 2) - C(H * 3)
assert acetic_acid == read_smiles("CC(=O)O")

# Benzene has two drawings, with the double bonds in either half of its places.
assert benzene == ring(C(H) - C(H) - double - C(H) - C(H) - double - C(H) - C(H), double)

# A molecule of oxygen is not an atom of oxygen.
assert oxygen != O
assert count(O, oxygen) == 2

# What they are in a room, at 298.15 K.
assert phases.state(water) == phases.liquid
assert phases.state(ethanol) == phases.liquid
assert phases.state(benzene) == phases.liquid
assert phases.state(bromine) == phases.liquid
assert phases.state(methane) == phases.gas
assert phases.state(oxygen) == phases.gas
assert phases.state(nitrogen) == phases.gas

# And somewhere colder or hotter.
assert phases.state(water, quantity("250 K")) == phases.solid
assert phases.state(water, quantity("400 K")) == phases.gas

# What a mole of them weighs, in grams.
assert mass(water) == exact("18.015")
assert mass(carbon_dioxide) == exact("44.009")
assert mass(glucose) == exact("180.156")

# What they look like.
# Electrons around the middle atom keep as far apart as they can, and that
# decides the shape. `(O, 2)` is an oxygen held by a double bond.
assert molecules.shape(molecules.compound(O, H, H)) == "bent"
assert molecules.shape(molecules.compound(C, (O, 2), (O, 2))) == "linear"
assert molecules.shape(molecules.compound(C, H, H, H, H)) == "tetrahedral"
assert molecules.shape(molecules.around(ethanol, O)[0]) == "bent"

# How they react.
assert balanced(2 * hydrogen + oxygen >> 2 * water)
assert balanced(nitrogen + 3 * hydrogen >> 2 * ammonia)
assert balanced(glucose + 6 * oxygen >> 6 * carbon_dioxide + 6 * water)
assert not balanced(methane + oxygen >> carbon_dioxide + water)

# The same atoms, joined differently.
assert butane != isobutane
assert formula(butane) == formula(isobutane)

# The same bonds, the other way round: the two hands of an amino acid, and only one is in proteins.
alanine = molecule(N(H * 2) - C(H, C(H * 3), turn=clockwise) - C(double - O) - O - H)
mirror = molecule(N(H * 2) - C(H, C(H * 3), turn=anticlockwise) - C(double - O) - O - H)
assert alanine != mirror
assert same_bonds(alanine, mirror)


# Prints:
#
#     H2O
#       atoms: H: 2, O: 1
#       charge: 0
#       mass: 18.015 g/mol
#     CO2
#       atoms: C: 1, O: 2
#       charge: 0
#       mass: 44.009 g/mol
#     C6H12O6
#       atoms: C: 6, H: 12, O: 6
#       charge: 0
#       mass: 180.156 g/mol
#
@main
def describe_some_molecules():
    """Print the atoms, charge, and molar mass of three molecules."""
    for substance in (water, carbon_dioxide, glucose):
        print(describe(substance))
