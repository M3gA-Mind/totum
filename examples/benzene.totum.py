"""How much stronger benzene is than its bonds, from nothing but its nuclei and electrons.

On paper, benzene is a ring of three single and three double bonds. Take it apart into molecules
that have those bonds one at a time, and fill the gaps with methane:

    C6H6 + 6 CH4 -> 3 C2H6 + 3 C2H4

Both sides have the same number of bonds of each kind, so if bonds were all that counts, it would
cost nothing. It costs a lot, because six electrons of benzene belong to the whole ring.
`conjugation` explains that with one number, and here it is computed. Benzene has 42 electrons,
and its outer ones can be arranged in 24 million billion ways, so this takes coupled clusters.

Each atom brings only the orbitals that it fills. The shapes are measured ones, rounded (NIST
CCCBDB), and the measured energies are from the Active Thermochemical Tables, version 1.122
(Argonne National Laboratory), at absolute zero. Those include the zero-point motion of the
nuclei, which is not computed here.
"""

# The laws this builds on: coupled clusters solve the electrons, molecular
# orbitals place the nuclei, and identical particles count the ways to arrange
# electrons.
source("atct-1-122", "Active Thermochemical Tables", edition="1.122", url="https://atct.anl.gov/")

clusters, orbitals = use("coupled_clusters"), use("molecular_orbitals")
correlation, identical = use("electron_correlation"), use("identical_particles")


def at(*lengths):
    """A place given in angstroms, in Bohr radii."""
    return tuple(orbitals.steps(x * orbitals.angstrom) for x in lengths)


def around(radius, degrees, height=0):
    """A place on a circle around the z axis."""
    angle = exact(degrees) * pi / 180
    return at(radius * cos(angle), radius * sin(angle), height)


def benzene():
    """A flat ring: C-C 1.397 and C-H 1.084 angstroms."""
    ring = exact("1.397")
    # Six carbons 60 degrees apart, and a hydrogen further out along the same
    # line from each.
    return [
        (atom, around(ring + more, 60 * k))
        for atom, more in ((C, 0), (H, exact("1.084")))
        for k in range(6)
    ]


def methane():
    """A tetrahedron: C-H 1.087 angstroms."""
    # Alternate corners of a cube make a tetrahedron. A corner (1, 1, 1) is
    # sqrt(3) from the centre, so scaling by 1.087 / sqrt(3) puts each hydrogen
    # 1.087 angstroms from the carbon.
    side = exact("1.087") / sqrt(3)
    corners = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    return [(C, at(0, 0, 0))] + [(H, at(*(side * x for x in corner))) for corner in corners]


def ethane():
    """Two tripods: C-C 1.535 and C-H 1.094 angstroms, at 111.2 degrees."""
    half, length = exact("1.535") / 2, exact("1.094")

    # Each C-H leans 180 - 111.2 = 68.8 degrees away from the C-C axis.
    tilt = exact("68.8") * pi / 180
    out, up = length * sin(tilt), half + length * cos(tilt)

    # Three hydrogens on each carbon, those of the lower one turned to sit
    # between the upper ones.
    hydrogens = [(H, around(out, 120 * k, up)) for k in range(3)]
    hydrogens += [(H, around(out, 120 * k + 180, -up)) for k in range(3)]
    return [(C, at(0, 0, half)), (C, at(0, 0, -half)), *hydrogens]


def ethylene():
    """Flat: C=C 1.339 and C-H 1.086 angstroms, at 121.2 degrees."""
    half, length = exact("1.339") / 2, exact("1.086")

    # Each C-H leans 180 - 121.2 = 58.8 degrees away from the C=C axis, all in
    # one plane.
    tilt = exact("58.8") * pi / 180
    out, up = length * sin(tilt), half + length * cos(tilt)
    hydrogens = [(H, at(x * out, 0, z * up)) for x in (1, -1) for z in (1, -1)]
    return [(C, at(0, 0, half)), (C, at(0, 0, -half)), *hydrogens]


# Solve the electrons of each molecule, until no equation is off by more than
# 1e-5 hartrees (the unit of energy of atoms). Then add the guess for three
# electrons that dodge each other at once.
solved = {
    shape.__name__: clusters.Clusters(orbitals.Molecule(shape()), close=exact("1e-5"))
    for shape in (benzene, methane, ethane, ethylene)
}
at_once = {name: found.triples() for name, found in solved.items()}
energies = {name: found.energy + at_once[name] for name, found in solved.items()}

# The energy to make each from graphite and hydrogen. The source gives errors for 95% of cases, so
# half of that is the standard uncertainty.
measured_ = {
    "benzene": measured("100.62(13) kJ/mol", "atct-1-122"),
    "methane": measured("-66.550(29) kJ/mol", "atct-1-122"),
    "ethane": measured("-68.29(7) kJ/mol", "atct-1-122"),
    "ethylene": measured("60.96(7) kJ/mol", "atct-1-122"),
}


def cost(table):
    """What C6H6 + 6 CH4 -> 3 C2H6 + 3 C2H4 takes."""
    return 3 * table["ethane"] + 3 * table["ethylene"] - table["benzene"] - 6 * table["methane"]


# The cost of the reaction in hartrees for one of each molecule, turned into kJ
# for a mole of them.
extra = cost(energies) * correlation.kilojoules


@theorem
def benzene_is_stronger_than_its_bonds():
    """About 245 kJ/mol are computed, and 277 measured."""
    return abs(extra / cost(measured_) - 1) < exact("0.15")


@theorem
def listing_every_arrangement_is_hopeless():
    """With 15 of 30 orbitals full for each spin."""
    # 15 electrons of each spin to share among 30 orbitals; the two spins are
    # arranged apart.
    found = solved["benzene"]
    places = found.full + found.empty
    return identical.arrangements(found.full, places, fermions=True) ** 2 > 2 * 10**16


def in_kilojoules(energy):
    """For printing. The bounds cover only rounding, so more digits would mean nothing."""
    return f"{float((energy / quantity('1 kJ/mol')).value):.1f} kJ/mol"


# Prints:
#
#     benzene: -228.32149 hartrees, with -21.8 kJ/mol from three at once
#     methane: -39.80517 hartrees, with -0.3 kJ/mol from three at once
#     ethane: -78.45229 hartrees, with -1.3 kJ/mol from three at once
#     ethylene: -77.23404 hartrees, with -1.7 kJ/mol from three at once
#     C6H6 + 6 CH4 -> 3 C2H6 + 3 C2H4 takes 245.4 kJ/mol
#     measured: 276.7 kJ/mol
#
@main
def take_benzene_apart():
    """Print each energy, then the cost of the reaction, found and measured."""
    for name, energy in energies.items():
        three = in_kilojoules(at_once[name] * correlation.kilojoules)
        print(f"{name}: {float(energy.value):.5f} hartrees, with {three} from three at once")
    print(f"C6H6 + 6 CH4 -> 3 C2H6 + 3 C2H4 takes {in_kilojoules(extra)}")
    print(f"measured: {in_kilojoules(cost(measured_))}")
