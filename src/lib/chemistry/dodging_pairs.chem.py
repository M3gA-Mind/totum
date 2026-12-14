"""What electrons gain by dodging each other, worked out for one pair at a time.

`coupled_clusters` finds this gain well, but its cost grows so fast that a few more orbitals put it
out of reach. This is the first step of the same calculation (Moller and Plesset, Phys. Rev. 46,
618 (1934)). Two electrons in orbitals i and j push each other into empty orbitals a and b, and

    gain = sum of (ia|jb) (2 (ia|jb) - (ib|ja)) / (e_i + e_j - e_a - e_b),

where (ia|jb) is the push between the clouds i a and j b, and e are the energies of the orbitals.

On its own it is a rough answer, as each pair is blind to the others. But what more orbitals change
is mostly found already here. So `with_more_orbitals` takes the careful energy in a few orbitals,
and adds what this rough one gains from many (Curtiss, Raghavachari, and Pople, J. Chem. Phys. 98,
1293 (1993)). None of this is a bound. Energies are in hartrees.
"""

from totum import *

_clusters = use("coupled_clusters")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_variation = use("variation")
_sums, _Table, _ONE = _tensors.sums, _tensors.Table, _tensors.ONE
_COARSE = _variation.BITS - _tensors.BITS

# The least gap between full and empty orbitals, in steps: 2^-10, or a thousandth of a hartree. The
# energies of orbitals are only guesses, good to about 2^-17, so a smaller gap might be none at all.
_GAP = _variation.ONE >> 10


def _pushes(table, full, empty):
    """(ia|jb) for full orbitals i and j, and empty a and b, as a table over "jbia"."""
    n, many, o = table.count, len(table.pushes), len(full)
    size = range(n)
    some = _Table((o, n), [x >> _COARSE for shape in full for x in shape])
    others = _Table((len(empty), n), [x >> _COARSE for shape in empty for x in shape])
    # The full orbitals go first: there are few, so every table after that is small.
    half = [[] for _ in range(o)]
    for k in size:
        rows = [x >> _COARSE for m in size for x in table.pushes[table.pair[m][k]]]
        part = _sums("im, mx -> ix", some, _Table((n, many), rows)).entries
        for i in range(o):
            half[i].append(part[i * many : (i + 1) * many])
    turned = list(zip(*(row for rows in half for row in rows), strict=True))
    whole = [[] for _ in range(o)]
    for k in size:
        rows = [x for m in size for x in turned[table.pair[m][k]]]
        part = _sums("jm, mx -> jx", some, _Table((n, o * n), rows)).entries
        for j in range(o):
            whole[j] += part[j * o * n : (j + 1) * o * n]
    found = _Table((o, n, o, n), [x for rows in whole for x in rows])
    return _sums("bm, jmia -> jbia", others, _sums("am, jkim -> jkia", others, found))


def gain(molecule_, inner=None):
    """What the electrons of a molecule gain, pair by pair. It is below zero, and not a bound.

    The number carries no error of its own, as nobody knows how far off the estimate is. It is an
    error if the full and the empty orbitals have nearly the same energy.

    The lowest `inner` orbitals stay as they are: by default, one for each atom beyond helium.
    """
    if molecule_.filled[0] != molecule_.filled[1]:
        raise ChemError("this needs electrons that are all in pairs")
    if inner is None:
        inner = sum(1 for z in molecule_.protons if z > 2)
    table, filled = molecule_.integrals, molecule_.filled[0]
    if not 0 <= inner < filled < table.count:
        raise ChemError("there must be active electrons, and empty orbitals for them")
    states = _variation.states(molecule_.fields[0], table.overlaps)
    full, empty = states[inner:filled], states[filled:]
    if empty[0][0] - full[-1][0] < _GAP:
        raise ChemError(
            "there is no clear gap in energy between the full orbitals and the empty ones, so this "
            "estimate would mean nothing; use `electron_correlation` for such a molecule"
        )
    push = _pushes(table, [x for _, x in full], [x for _, x in empty])
    swapped = _sums("jbia -> jaib", push)
    o, v = len(full), len(empty)
    total = exact(0)
    entries = zip(push.entries, swapped.entries, strict=True)
    for j in range(o):
        for b in range(v):
            for i in range(o):
                level = full[i][0] + full[j][0] - empty[b][0]
                for a in range(v):
                    x, y = next(entries)
                    total += (x * (2 * x - y) << _COARSE) // (level - empty[a][0])
    return exact(total) / _ONE


def quick(molecule_, inner=None):
    """The energy of a molecule with this gain."""
    return molecule_.energy + gain(molecule_, inner)


def with_more_orbitals(clusters, few, many):
    """The energy by `clusters` in the orbitals of `few`, and what `many` would add to it.

    `few` and `many` are the same molecule with different orbitals.
    """
    if few.atoms != many.atoms or few.filled != many.filled:
        raise ChemError("both must be the same molecule, with its atoms in the same places")
    return _clusters.estimate(clusters) + quick(many) - quick(few)


_hydrogen = _orbitals.in_pairs(H, H, exact("1.4"), rich=True, leaning=True)
_water = _orbitals.water("104.5", exact("1.81"))


@theorem
def most_of_the_gain_is_found():
    """For the two electrons of H2, `coupled_clusters` leaves nothing out. This finds 3/4 to 4/5."""
    all_of_it = _clusters.Clusters(_hydrogen).energy - _hydrogen.energy
    return exact("0.75") < (gain(_hydrogen) / all_of_it).value < exact("0.8")


@theorem
def far_molecules_do_not_notice_each_other():
    """Two molecules of water, 100 Bohr radii apart, gain twice as much as one."""
    moved = [(atom, (x, y, z + 100)) for atom, (x, y, z) in _water.atoms]
    both = _orbitals.Molecule([*_water.atoms, *moved])
    return abs(gain(both) - 2 * gain(_water)) < exact("1e-6")


@theorem
def many_orbitals_that_are_the_same_add_nothing():
    """The wide set has nothing new for hydrogen, so the careful energy stays as it was."""
    careful = _clusters.Clusters(_hydrogen)
    same = _orbitals.in_pairs(H, H, exact("1.4"), wide=True)
    return agrees(with_more_orbitals(careful, _hydrogen, same), _clusters.estimate(careful))
