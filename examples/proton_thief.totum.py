"""Which molecule steals a proton from which, predicted from their electrons alone.

`strange_mixtures` rests on a table of bond energies. This asks the same kind of question with no
table of energies at all: build each molecule from nuclei and electrons, with and without one more
proton, and see how much energy the proton gives off when it lands. Whoever offers more gets it.

Only two things about the molecules go in: which atom is joined to which, and the usual sizes of
atoms, which set the lengths of the bonds. No angle, length, or energy of these molecules does.

The energies are for nuclei that stand still in empty space. Real ones swing even when cold, which
takes back some of the energy. Electrons also feel each other only on average here. So trust the
order more than the numbers, and neither for molecules in water.
"""

from functools import cache
from itertools import combinations

# Molecules solved from nuclei and electrons, and a hartree (the unit of energy
# of atoms) for each molecule, turned into energy for a mole of them: 6.022e23
# molecules.
source("hunter-lias-1998", "Hunter and Lias 1998", year=1998)

orbitals = use("molecular_orbitals")
per_mole = use("constants").avogadro * orbitals.hartree


# The usual lengths of bonds in picometres: sums of the sizes of atoms, from Pyykko and Atsumi,
# Chem. Eur. J. 15, 186 (2009), and Pyykko, Riedel, and Patzschke, ibid. 11, 3511 (2005).
_LENGTHS = {(C, H): 75 + 32, (N, H): 71 + 32, (O, H): 63 + 32, (C, N): 60 + 54}


def length(first, second):
    """The usual length of a bond, in Bohr radii. Between C and N it is a triple one."""
    return orbitals.steps(_LENGTHS[first, second] * quantity("1 pm"))


def with_hydrogens(centre, n):
    """An atom with hydrogens at corners of a tetrahedron, as lone pairs take up the others."""
    # Alternate corners of a cube make a tetrahedron. A corner (1, 1, 1) is
    # sqrt(3) from the centre, so this scale puts each hydrogen one bond length
    # from the centre.
    side = orbitals.steps(_LENGTHS[centre, H] * quantity("1 pm") / sqrt(3))
    corners = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    return [(centre, (0, 0, 0)), *((H, tuple(side * x for x in c)) for c in corners[:n])]


# Hydrogen cyanide is a straight line, and the proton lands on its nitrogen.
_nitrogen = length(C, N)
_cyanide = [(C, (0, 0, 0)), (N, (0, 0, _nitrogen)), (H, (0, 0, -length(C, H)))]

# Each with the atoms before the proton lands, and after.
takers = {
    "NH3": (with_hydrogens(N, 3), with_hydrogens(N, 4)),
    "HCN": (_cyanide, [*_cyanide, (H, (0, 0, _nitrogen + length(N, H)))]),
    "H2O": (with_hydrogens(O, 2), with_hydrogens(O, 3)),
}

# Hunter and Lias (1998), in the NIST Chemistry WebBook, https://webbook.nist.gov. It states no
# error, so 5 kJ/mol is assumed. That is not from the source.
measured_pull = {
    "NH3": measured("853.6(50) kJ/mol", "hunter-lias-1998"),
    "HCN": measured("712.9(50) kJ/mol", "hunter-lias-1998"),
    "H2O": measured("691(5) kJ/mol", "hunter-lias-1998"),
}


@cache
def pull(name, rich=True):
    """The energy given off when a proton lands on a molecule. The bare proton has none."""
    before, after = takers[name]

    # Solve the electrons without the proton, and with it, one charge up. The
    # energy lost is what the landing gives off. With `rich`, each atom brings
    # more orbitals than it fills.
    without = orbitals.Molecule(before, rich=rich).energy
    return (without - orbitals.Molecule(after, charge=1, rich=rich).energy) * per_mole


def ranking(pulls):
    """The molecules in order, from the strongest pull on a proton to the weakest."""
    return sorted(pulls, key=lambda name: pulls[name].value, reverse=True)


@theorem
def the_order_is_as_measured():
    """Taking the measurements at face value.

    Hydrogen cyanide and water are 22 kJ/mol apart, which errors of 11 in each could undo.
    """
    return ranking({name: pull(name) for name in takers}) == ranking(measured_pull)


@theorem
def the_numbers_are_within_10_percent():
    """Every pull comes out too strong: at face value by 27 to 61 kJ/mol, or 4 to 7%."""
    return all(1 < pull(name) / measured_pull[name] < exact("1.10") for name in takers)


@theorem
def fewer_orbitals_get_it_wrong():
    """With the smallest set of orbitals, water would keep its proton from hydrogen cyanide.

    Nothing in that answer warns of it. The richer set is right by a margin of 13 kJ/mol, which is
    less than its own error, so there the order of these two was not certain in advance either.
    """
    return pull("H2O", rich=False) > pull("HCN", rich=False) and pull("HCN") > pull("H2O")


# Prints:
#
#            predicted  measured (kJ/mol)
#     NH3         914       854
#     HCN         740       713
#     H2O         727       691
#     NH3 takes a proton from HCN
#     NH3 takes a proton from H2O
#     HCN takes a proton from H2O
#
@main
def steal_protons():
    """Print each pull, computed and measured, then who takes from whom."""
    # A table of each molecule's pull on a proton, in whole kJ/mol.
    print("       predicted  measured (kJ/mol)")
    for name in ranking({name: pull(name) for name in takers}):
        numbers = (
            round((x / quantity("1 kJ/mol")).value) for x in (pull(name), measured_pull[name])
        )
        print("{}  {:>10}{:>10}".format(name, *numbers))

    # A molecule with a stronger pull takes a proton from each one with a weaker
    # pull.
    for strong, weak in combinations(ranking({name: pull(name) for name in takers}), 2):
        print(f"{strong} takes a proton from {weak}")
