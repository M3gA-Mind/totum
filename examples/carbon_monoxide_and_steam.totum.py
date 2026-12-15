"""A reaction that average bond energies get wrong, worked out from electrons instead.

Carbon monoxide and steam make hydrogen, which is how most of it is produced:

    CO + H2O -> CO2 + H2

In `strange_mixtures`, bond energies say that this costs energy, so that nothing would happen. But
carbon dioxide holds its oxygen more tightly than average. Solving the electrons of each molecule
needs no average, and finds that heat is given off. It takes several minutes.

A caution: the answer is off by 4 kJ/mol here, but `reaction_heats` is off by up to 14 elsewhere.
That leaves the direction of this heat of 40 in no doubt, but not that of a much smaller one. It
also says nothing about speed: without a catalyst, the gases hardly react.

`mix` of `strange_mixtures` can use these electrons too. It compares every mixture of the molecules
on its shelf that has the same atoms. Here those are only the two sides of this reaction, and all
four molecules are listed in `reaction_heats`. Most other mixtures have a molecule that is not.
"""

bonds = use("molecules")
heats = use("reaction_heats")
mixtures = use("strange_mixtures")

# The reaction, balanced, and zero heat: below zero, heat is given off.
shift = balance(carbon_monoxide + water >> carbon_dioxide + hydrogen)
none = quantity("0 kJ/mol")

# The same heat four ways: from average bond energies, from electrons that feel
# each other only on average, from electrons that dodge each other, and from
# heats of formation measured at absolute zero (NIST CCCBDB, as listed in
# `reaction_heats`).
from_bonds = bonds.energy_from_bonds(*bonds.bonds_changed(shift))
on_average = heats.heat(shift, dodging=False)
from_electrons = heats.heat(shift)
seen = heats.measured_heat(shift)


@theorem
def bonds_get_the_direction_wrong():
    """Bond energies are for room temperature, where the heat is -41 instead of -40."""
    return from_bonds > none > seen


@theorem
def electrons_get_it_right():
    """Within 6 kJ/mol, a limit set after this was seen. The bonds are off by 130."""
    return from_electrons < none and abs(from_electrons - seen) < quantity("6 kJ/mol")


@theorem
def a_guess_from_electrons_gets_it_right_too():
    """Nobody tells `mix` what could come out. From bonds it says that nothing happens.

    Each answer rests on one kind of heat: from bonds at room temperature, or from electrons at
    absolute zero.
    """
    start = carbon_monoxide + water
    guessed, plain = mixtures.mix(start, electrons=heats), mixtures.mix(start)
    return (
        guessed.end == carbon_dioxide + hydrogen
        and agrees(guessed.heat, from_electrons)
        and guessed.rests_on == mixtures.by_electrons
        and plain.end == start
        and plain.rests_on == mixtures.by_bonds
    )


@theorem
def a_guess_goes_back_to_bonds_if_a_molecule_is_not_listed():
    """Hydrazine could come out of nitrogen and hydrogen, and `reaction_heats` does not have it.

    So the whole answer is from bonds, and it names hydrazine.
    """
    found = mixtures.mix(nitrogen + 3 * hydrogen, electrons=heats)
    return (
        found.end == 2 * ammonia
        and found.rests_on == mixtures.by_bonds
        and found.unlisted == [mixtures.hydrazine]
    )


# Prints:
#
#     CO + H2O -> CO2 + H2
#        90 kJ/mol  average bonds
#       -17 kJ/mol  electrons that feel each other on average
#       -45 kJ/mol  electrons that dodge each other
#       -40 kJ/mol  measured
#
@main
def compare():
    """Print the reaction, then its heat found each way, in whole kJ/mol."""
    print(shift)
    for name, found in (
        ("average bonds", from_bonds),
        ("electrons that feel each other on average", on_average),
        ("electrons that dodge each other", from_electrons),
        ("measured", seen),
    ):
        print(f"{round((found / quantity('1 kJ/mol')).value):>5} kJ/mol  {name}")
