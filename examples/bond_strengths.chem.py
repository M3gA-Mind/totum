"""How much energy holds four small molecules together, found in four ways.

First with an orbital for each electron and nothing else, and then with three rules for how
electrons dodge each other that need only their density (density functional theory). Nothing
about a molecule goes in but its nuclei, where they are, and how many electrons are unpaired.

The measured energies are without the trembling of the nuclei, as that is not computed either.
They are from table I of Perdew, Burke, and Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996). It states
no errors. It rounds to 1 kcal/mol, so half of that is taken as the bound.
"""

from itertools import pairwise

from totum import *

correlation, orbitals = use("electron_correlation"), use("molecular_orbitals")
functionals = use("density_functionals")

SOURCE = "Perdew, Burke, and Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)"


def known(text):
    """A measured energy from a number of kcal/mol, in kJ/mol."""
    return measured(f"{text} kcal/mol", SOURCE) / quantity("1 kJ/mol")


hydrogen = orbitals.in_pairs(H, H, exact("1.401"), rich=True)
molecules = [
    ("H2", hydrogen, (H, H), known("109.00(17)")),
    ("H2O", correlation.rich_water, (O, H, H), known("232.00(17)")),
    ("N2", correlation.rich_nitrogen, (N, N), known("229.00(17)")),
    ("O2", functionals.rich_oxygen, (O, O), known("121.00(17)")),
]
rules = [functionals.local, functionals.sloped, functionals.mixed]


def bonds(molecule_, parts):
    """The energy to take a molecule apart in kJ/mol: from orbitals alone, and by each rule."""
    alone = sum(functionals.rich_atoms[atom].energy for atom in parts) - molecule_.energy
    found = [
        sum(functionals.alone(atom, rule) for atom in parts)
        - functionals.Density(molecule_, rule).energy
        for rule in rules
    ]
    return [(energy * functionals.kilojoules).value / 1000 for energy in (alone, *found)]


table = {name: (bonds(molecule_, parts), right) for name, molecule_, parts, right in molecules}


def typical_error(column):
    """The average size of the error, over all molecules."""
    return sum(abs(found[column] - right) for found, right in table.values()) / len(table)


@theorem
def each_step_comes_closer():
    """The gas alone overshoots, slopes put most of that right, and some exchange helps more."""
    errors = [typical_error(column) for column in range(4)]
    falling = all(worse > better for worse, better in pairwise(errors))
    return falling and errors[0] > 5 * errors[3]


# Prints:
#
#     kJ/mol  orbitals  as a gas  + slopes  + exchange  measured
#     H2           342       474       439         435       456
#     H2O          604      1060       927         899       971
#     N2           451      1092       994         916       958
#     O2           123       740       610         521       506
#     error        343       118        50          37
#
@main
def compare_four_ways():
    """Print the energy to take each molecule apart, next to what is measured."""
    print("kJ/mol  orbitals  as a gas  + slopes  + exchange  measured")
    for name, (found, right) in table.items():
        alone, *others = map(round, found)
        print(f"{name:7}{alone:9}{others[0]:10}{others[1]:10}{others[2]:12}{round(right.value):10}")
    errors = [round(typical_error(column).value) for column in range(4)]
    print(f"error  {errors[0]:9}{errors[1]:10}{errors[2]:10}{errors[3]:12}")
