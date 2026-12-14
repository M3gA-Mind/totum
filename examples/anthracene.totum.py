"""Anthracene from nuclei and electrons: 66 outer electrons, past what the pushes could reach.

Anthracene is three benzene rings in a row, C14H10. Every two pairs of its 80 orbitals push each
other, and that is over ten million numbers. Most are of pairs of orbitals far from each other,
which hardly push at all, and with a bound it is certain which. The pushes of any two pairs of
clouds are at most the root of what each pushes itself with (Schwarz), so a block of pushes whose
bound is under 1e-8 hartrees is left out. What is left out is counted block by block, and the
bound on the energy grows with it, from 5e-8 to 4e-6 hartrees. Without that the same energy takes
about half as long again here (118 seconds, against 80), and more in larger molecules.

The shape is idealised and not measured: three regular hexagons, with C-C bonds of 1.40 and C-H
bonds of 1.08 angstroms. The energy is for orbitals alone, as in `molecular_orbitals`, and is
compared with another program, PySCF 2.15.1, given the same nuclei and the same orbitals (STO-3G).
That checks the integrals and the bounds, and says nothing about nature.
"""

orbitals = use("molecular_orbitals")


def at(*lengths):
    """A place given in angstroms, in Bohr radii."""
    return tuple(orbitals.steps(x * orbitals.angstrom) for x in lengths)


def anthracene():
    """Three hexagons side by side along x, in the plane z = 0."""
    bond, hydrogen = exact("1.40"), exact("1.08")
    half = sqrt(exact(3)) / 2

    # Corners of hexagons with two sides along y lie in columns half a bond times sqrt(3) apart.
    # A column is a height in half bonds for each of its carbons: those of the two middle
    # columns of a ring side are 1 up and down, the shared sides are 1/2 up and down.
    columns = {-3: 1, -2: 2, -1: 1, 0: 2, 1: 1, 2: 2, 3: 1}
    atoms, hydrogens = [], []
    for column, height in columns.items():
        for up in (1, -1):
            x, y = column * half * bond, up * exact(height) * bond / 2
            atoms.append((C, at(x, y, 0)))

            # Every corner except the four that two rings share has one hydrogen, pointing away
            # from the ring: along y, or at the ends along the 30 degrees of the hexagon.
            if abs(column) != 1:
                ends = abs(column) == 3
                dx = (half if column > 0 else -half) if ends else 0
                dy = up * (exact("1/2") if ends else 1)
                hydrogens.append((H, at(x + hydrogen * dx, y + hydrogen * dy, 0)))
    return atoms + hydrogens


# Orbitals alone, with every block of pushes under 1e-8 hartrees left out.
shape = anthracene()
found = orbitals.Molecule(shape, screen=exact("1e-8"))
table = found.integrals

# The energy of the same nuclei and orbitals in PySCF 2.15.1 (RHF, STO-3G, converged to 1e-11).
other = exact("-529.4481781906")


@theorem
def the_energy_is_that_of_another_program():
    """It agrees with PySCF, within the bound, which is under 5e-6 hartrees."""
    return abs(found.energy.value - other) <= found.energy.error and found.energy.error < exact(
        "5e-6"
    )


@theorem
def most_pushes_are_never_worked_out():
    """Over half of the blocks of pushes are left out, of 66 outer electrons around 24 nuclei."""
    outer_electrons = sum(z - 2 * (z > 2) for z in found.protons)
    return 2 * len(table.dropped) > table.blocks and outer_electrons == 14 * 4 + 10


# Prints:
#
#     anthracene: 24 nuclei, 80 orbitals
#     energy: -529.44818 hartrees
#     pushes left out: 158509 of 274911 blocks
#
@main
def find_anthracene():
    """Print the energy, and how much work the bounds saved."""
    print(f"anthracene: {len(shape)} nuclei, {table.count} orbitals")
    print(f"energy: {float(found.energy.value):.5f} hartrees")
    print(f"pushes left out: {len(table.dropped)} of {table.blocks} blocks")
