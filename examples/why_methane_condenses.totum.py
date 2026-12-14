"""Methane becomes a liquid at 112 K, so its molecules must hold on to each other. With what?

Nothing that the usual suspects offer: methane has no charge, no dipole, and no hydrogen bond. This
program puts two molecules side by side, 0.37 nm apart, and solves their electrons from the density
alone, with the functional PBE (`sloped`). It finds that they do not hold together at all. Then it
adds that electrons of both sway together.

It also finds that pull for two hydrogen atoms from the equation of Schrodinger, between two
fractions, and how three atoms differ from their three pairs. Takes about four minutes, as it
checks the programs that it builds on first.

The pull comes out too strong here: the pair holds 1.8 times as well as in the best calculations.
More orbitals hardly help, as it is still 1.7 times with far more of them (found with PySCF 2.15).
The method itself is only this good for such a small energy, and this pair is one of the 22 that it
was fitted to.
"""

# The laws it builds on: the pull of electrons that sway together, functionals
# of the density, two far atoms, molecular orbitals, and weak attractions
# between atoms.
attraction = use("cloud_attraction")
functionals = use("density_functionals")
far = use("far_atoms")
orbitals = use("molecular_orbitals")
weak = use("weak_attractions")

# The methane pair of the S22 set, in angstroms: Jurecka, Sponer, Cerny, and Hobza, Phys. Chem.
# Chem. Phys. 8, 1985 (2006). The other molecule is the same with all signs changed.
_one = [
    (C, "0", "-0.000140", "1.859161"),
    (H, "-0.888551", "0.513060", "1.494685"),
    (H, "0.888551", "0.513060", "1.494685"),
    (H, "0", "-1.026339", "1.494868"),
    (H, "0", "0.000089", "2.948284"),
]

# Their energy for this pair, a calculation and not a measurement: -0.53 kcal/mol.
best = exact("-0.53") * quantity("4.184 kJ/mol")


def placed(side):
    """One molecule of the pair, on the side 1 or -1."""
    return [
        # Each place, from angstroms to Bohr radii, with all signs changed on
        # the other side.
        (atom, tuple(side * orbitals.steps(exact(x) * orbitals.angstrom) for x in place))
        for atom, *place in _one
    ]


# Both molecules, with the larger set of orbitals for each atom (`rich`).
pair = orbitals.Molecule(placed(1) + placed(-1), rich=True)

# The energy of being together, per mole of pairs: from the density alone, and
# from the electrons that sway together. The first 5 atoms are one molecule, and
# `radii=20` puts fewer points around each atom than the usual 30.
without, pull = (
    energy * attraction.kilojoules
    for energy in attraction.hold(pair, 5, functionals.sloped, radii=20)
)


@theorem
def without_the_pull_methane_does_not_hold_together():
    """The functional alone does not bind the pair. With the pull it does, if too strongly."""
    return without > quantity("0 kJ/mol") > best > without + pull > 2 * best


def _triangle(angle_cos, angle_sin):
    """Three atoms that sway like argon, with two sides of 1 nm and an angle between them."""
    side, zero = quantity("1 nm"), quantity("0 nm")

    # How easily argon leans (its polarizability volume, the value that
    # `weak_attractions` takes from NIST), and how fast it sways.
    volume, speed = quantity("1.664e-30 m^3"), quantity("2.4e16 s^-1")

    # Two atoms lie along a side, and the third at the angle from the first.
    places = (zero, zero, zero), (side, zero, zero), (angle_cos * side, angle_sin * side, zero)
    return [(volume, speed, place) for place in places]


def in_kilojoules(energy):
    """An energy for each mole of pairs, for printing."""
    return f"{float((energy / quantity('1 kJ/mol')).value):+.2f} kJ/mol"


def in_tiny_joules(energy):
    """An energy for three atoms, for printing."""
    return f"{float((energy / quantity('1e-27 J')).value):+.1f}e-27 J"


# Prints:
#     Two molecules of methane, 0.37 nm apart:
#       clouds alone      +0.11 kJ/mol
#       swaying together  -4.18 kJ/mol
#       both              -4.07 kJ/mol
#       best calculation  -2.22 kJ/mol
#     Two hydrogen atoms pull with C / R^6, and C is between
#       6.499025 and 6.499039 atomic units
#     Three atoms have an energy that no two of them have:
#       in a triangle     +9.0e-27 J
#       in a line         -1.6e-27 J
@main
def what_holds_methane_together():
    """Print the energy of the pair with and without the pull."""
    # The least and the most that C can be for two hydrogen atoms, with 5 powers
    # of each distance.
    low, high = far.london_constant(5)

    # The pair without the pull, the pull alone, and both, beside the best
    # calculation.
    print("Two molecules of methane, 0.37 nm apart:")
    print(f"  clouds alone      {in_kilojoules(without)}")
    print(f"  swaying together  {in_kilojoules(pull)}")
    print(f"  both              {in_kilojoules(without + pull)}")
    print(f"  best calculation  {in_kilojoules(best)}")
    print("Two hydrogen atoms pull with C / R^6, and C is between")
    print(f"  {float(low):.6f} and {float(high):.6f} atomic units")

    # Three atoms like argon, 1 nm apart: in a triangle of equal sides, where
    # the cosine of each angle is 1/2, and in a line with the first in the
    # middle.
    corner = weak.axilrod_teller(_triangle(exact("1/2"), exact("0.8660254")))
    line = weak.axilrod_teller(_triangle(-1, 0))
    print("Three atoms have an energy that no two of them have:")
    print(f"  in a triangle     {in_tiny_joules(corner)}")
    print(f"  in a line         {in_tiny_joules(line)}")
