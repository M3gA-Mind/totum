"""Burning methane. Check this with `uv run totum examples/combustion.totum.py`."""

# Adding atoms builds one molecule.
methane = molecule(C + H * 4)
oxygen = molecule(O * 2)
carbon_dioxide = molecule(C + O * 2)
water = molecule(H * 2 + O)

# Adding molecules makes a mixture, and `>>` turns one mixture into another. A reaction is
# rejected unless it conserves every element and the charge.
burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)

assert mass(water) == exact("18.015")
assert mass(burn.reactants) == mass(burn.products)
assert not balanced(methane + oxygen >> carbon_dioxide + water)

# Simulate up to 100 firings. The oxygen runs out after three.
vessel = 5 * methane + 6 * oxygen
after = simulate([burn], vessel, steps=100)


@theorem
def two_methane_left():
    """Of five methane, six oxygen burn three: two are left, and no oxygen."""
    return amount(methane, after) == 2 and amount(oxygen, after) == 0


@theorem
def nothing_lost():
    """The vessel holds the same atoms and charge after burning as before."""
    return conserved(vessel, after)


# Prints:
#
#     H2O
#       atoms: H: 2, O: 1
#       charge: 0
#       mass: 18.015 g/mol
#     C3H8 + 5 O2 -> 3 CO2 + 4 H2O
#
@main
def burn_methane():
    """Describe water, and balance the burning of propane."""
    # Propane has three carbon atoms. `balance` finds the coefficients itself.
    propane = molecule(C * 3 + H * 8)

    print(describe(water))
    print(balance(propane + oxygen >> carbon_dioxide + water))
