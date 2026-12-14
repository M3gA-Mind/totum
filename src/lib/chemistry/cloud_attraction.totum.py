"""The weak attraction between molecules, from the density of their electrons.

The functionals of `density_functionals` look at the density point by point. Two clouds that do not
touch cannot dodge each other there. With `sloped`, two molecules of methane 0.37 nm apart do not
hold together at all, though methane is a liquid when cold. `weak_attractions` says what is missing:
electrons sway together, and the energy falls by C / R^6. This program finds C for the atoms of a
molecule, and adds the energy to that of the functional (Tkatchenko and Scheffler, Phys. Rev. Lett.
102, 073005 (2009)).

A larger atom leans more easily, and pulls harder. So each atom starts from what is known of it
when free, and is corrected for its size in the molecule:

- The density at each point is shared between the atoms in proportion to what each would have
  there if it were free (Hirshfeld, Theor. Chim. Acta 44, 129 (1977)).
- The volume of an atom is the sum of r^3 over its share. Divided by that of the free atom, it
  says how easily it leans, and the square of that says how hard it pulls.

Near a bond the functional already counts how electrons dodge each other. So the pull is switched
off there, at 0.94 or 0.96 times the sum of the radii of two atoms, depending on the functional.
That number is the only one that was fitted, to 22 pairs of molecules.

The result is an estimate, and not a bound. It is at its worst for small energies: two methanes hold
together 1.8 times too well, though theirs is one of the 22 pairs of the fit, so even that is no
independent test. Nor is it for lack of orbitals. The constant of methane falls from 175 to 137 with
many more of them, where 130 is measured, but the energy of the pair stays (both found with PySCF
2.15).

Each atom sways by itself here, with no others in between, and that fails for large molecules whose
electrons move freely. Lengths are in Bohr radii and energies in hartrees.
"""

from itertools import permutations as _permutations
from itertools import product as _product
from math import isqrt as _isqrt

from totum import *

_columns = use("columns")
_constants = use("constants")
_functionals = use("density_functionals")
_gaussians = use("gaussian_orbitals")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_variation = use("variation")
_weak = use("weak_attractions")
_BITS, _GRID = _columns.BITS, _gaussians.GRID

hartree = _orbitals.hartree
kilojoules = hartree * _constants.avogadro

# --- Free atoms -------------------------------------------------------------------------------

# How easily each leans (its polarizability), how hard two of them pull (C), and a radius, all in
# atomic units: Tkatchenko and Scheffler (2009), where the first two come from calculations of Chu
# and Dalgarno, J. Chem. Phys. 121, 4083 (2004). Read in the table `vdw-params.csv` of libMBD.
_FREE = {
    H: (exact("4.5"), exact("6.5"), exact("3.10")),
    C: (exact(12), exact("46.6"), exact("3.59")),
    N: (exact("7.4"), exact("24.2"), exact("3.34")),
    O: (exact("5.4"), exact("15.6"), exact("3.19")),
}
_UNPAIRED = {H: 1, C: 2, N: 3, O: 2}

# Where the pull is switched off, as a part of the sum of two radii, and how steeply.
_SWITCH = {_functionals.sloped: exact("0.94"), _functionals.mixed: exact("0.96")}
_STEEPNESS = 20

_known = {}


def _rounded(cloud, kinds):
    """The cloud of an atom, averaged over the 48 ways to turn a cube onto itself.

    A free atom is round, but its state here may have a full orbital along one axis. For s and p
    functions, this average is the same as that over all directions. `kinds` lists the powers of x,
    y, and z in each function.
    """
    # Functions that differ only in their direction come in the same order, so number each kind.
    names = [(kind, kinds[:i].count(kind)) for i, kind in enumerate(kinds)]
    turns = [
        [names.index((tuple(kind[k] for k in order), shell)) for kind, shell in names]
        for order in _permutations(range(3))
    ]

    def entry(i, j):
        # If one is odd along an axis and the other is not, the two sides cancel.
        if any((a - b) % 2 for a, b in zip(kinds[i], kinds[j], strict=True)):
            return 0
        return sum(cloud[turn[i]][turn[j]] for turn in turns) // len(turns)

    return [[entry(i, j) for j in range(len(kinds))] for i in range(len(kinds))]


def _at_points(grid, cloud, start):
    """The density at each point of functions from number `start` on, in steps of 2^-160."""
    n, width = len(cloud), grid.values.sizes[1]
    shift = _variation.BITS - _tensors.BITS
    values = grid.values.part(slice(start, start + n), slice(None))
    table = _tensors.Table((n, n), [x >> shift for row in cloud for x in row])
    near = _tensors.sums("ij, jp -> ip", table, values).entries
    both = list(map(int.__mul__, near, values.entries, strict=True))
    rows = (both[k : k + width] for k in range(0, n * width, width))
    return [max(x, 0) << _BITS - 2 * _tensors.BITS for x in map(sum, zip(*rows, strict=True))]


def _cubes(grid, place):
    """The cube of the distance of each point from a place."""
    middle = [_columns.steps(x) for x in place]
    squares = [sum((x - y) ** 2 for x, y in zip(p, middle, strict=True)) for p in grid.points]
    return [_isqrt(x) * (x >> _BITS) >> _BITS for x in squares]


def _free(atom, functional, count):
    """The round cloud of a free atom with so many functions, and the sum of r^3 over it."""
    case = atom, functional, count
    if case not in _known:
        place = (0, 0, 0)
        alone = _orbitals.Molecule([(atom, place)], unpaired=_UNPAIRED[atom], rich=True)
        if alone.integrals.count != count:
            alone = _orbitals.Molecule([(atom, place)], 0, _UNPAIRED[atom], True, leaning=True)
        density = _functionals.Density(alone, functional)
        kinds = [kind for shell in alone.integrals.shells for kind in shell.kinds]
        cloud = _rounded(density.cloud(), kinds)
        grid, _ = density.density()
        _known[case] = cloud, _volume(grid, _at_points(grid, cloud, 0), place)
    return _known[case]


def _volume(grid, density, place):
    """The sum of r^3 over a density, with r from a place."""
    amounts = [x * y >> _BITS for x, y in zip(density, _cubes(grid, place), strict=True)]
    return grid.total(amounts)


# --- Atoms in molecules -----------------------------------------------------------------------


def _turned(places, flips):
    """Where places go if left and right are swapped along some axes, around the middle of all."""
    ends = [min(xs) + max(xs) for xs in zip(*places, strict=True)]
    return [
        tuple(e - x if flip else x for x, e, flip in zip(place, ends, flips, strict=True))
        for place in places
    ]


def _images(grid, places):
    """For each way to turn a molecule that its grid leaves out: where each atom goes."""
    ways = _product(*((0, 1) if k in grid.flipped else (0,) for k in range(3)))
    return [[places.index(place) for place in _turned(places, flips)] for flips in ways]


class Swaying:
    """How hard the atoms of a molecule pull on others, from the density of its electrons.

    `shares` has the volume of each atom as a part of that of the free atom. `energy` is that of
    all its atoms pulling on each other, in hartrees.
    """

    def __init__(self, density):
        """Start from a `Density` with `rich` orbitals, and the rule `sloped` or `mixed`.

        Places with orbitals and no nucleus, which `Molecule.part` leaves, have no pull.
        """
        if not isinstance(density, _functionals.Density):
            raise ChemError(f"start from a Density of `density_functionals`, not {density!r}")
        if density.functional not in _SWITCH:
            raise ChemError("the pull is fitted to the functionals `sloped` and `mixed` only")
        if not density.rich or not {atom for atom, _ in density.atoms} <= set(_FREE):
            raise ChemError("the pull needs a molecule of H, C, N, and O with `rich` orbitals")
        self.switch = _SWITCH[density.functional]
        grid, cloud = density.density()
        places = [place for _, place in density.integrals.nuclei]
        real = [i for i, z in enumerate(density.protons) if z]
        free, volumes = {}, {}
        for i in real:
            count = density.owner.count(i)
            rounded, volumes[i] = _free(density.atoms[i][0], density.functional, count)
            free[i] = _at_points(grid, rounded, density.owner.index(i))
        total = [sum(some) or 1 for some in zip(*free.values(), strict=True)]
        sizes = {}
        for i in real:
            mine = [x * y // z for x, y, z in zip(cloud, free[i], total, strict=True)]
            at = [exact(x) / _GRID for x in places[i]]
            sizes[i] = _volume(grid, mine, at) / volumes[i]
        # A point that stands for both sides of a mirror counts for the atoms of both.
        images = _images(grid, places)
        self.shares = [sum(sizes[image[i]] for image in images) / len(images) for i in real]
        self.atoms = []
        for i, share in zip(real, self.shares, strict=True):
            leaning, constant, radius = _FREE[density.atoms[i][0]]
            size = radius * exp(log(share) / 3)
            at = [exact(x) / _GRID for x in places[i]]
            self.atoms.append((at, leaning * share, constant * share**2, size))

    @property
    def energy(self):
        """All pulls between its atoms, each counted once."""
        return sum(self._pull(a, b) for i, a in enumerate(self.atoms) for b in self.atoms[:i])

    def _pull(self, one, other):
        """The energy of two atoms, switched off where they touch."""
        apart = sqrt(sum((x - y) ** 2 for x, y in zip(one[0], other[0], strict=True)))
        ratio = apart / (self.switch * (one[3] + other[3]))
        return -_constant(one, other) / apart**6 / (1 + exp(_STEEPNESS * (1 - ratio)))


def _constant(one, other):
    """C for two unlike atoms, from how each leans and how hard two alike pull: London's formula."""
    (_, a, c, _), (_, b, d, _) = one, other
    return 2 * c * d / (b / a * c + a / b * d)


def constant(one, other):
    """C for two molecules far apart, on average over all directions, in atomic units."""
    if not (isinstance(one, Swaying) and isinstance(other, Swaying)):
        raise ChemError("give two Swaying, one for each molecule")
    return sum(_constant(a, b) for a in one.atoms for b in other.atoms)


def _alike(molecule_, kept):
    """Whether a turn of the whole molecule takes the atoms that are kept to all the others."""
    places = [place for _, place in molecule_.integrals.nuclei]
    charges = molecule_.protons
    rest = {(places[i], z) for i, z in enumerate(charges) if i not in kept}
    for flips, _, _ in molecule_.integrals.mirrors():
        moved = _turned(places, flips)
        if {(moved[i], charges[i]) for i in kept} == rest:
            return True
    return False


def hold(molecule_, count, functional, **points):
    """How two molecules change their energy by being together: from the functional, and the pull.

    `molecule_` has both, and the first `count` atoms are those of the one. Both must have all
    their spins in pairs, and no charge. Below zero means that they hold together. Each is also
    solved alone with the orbitals of both, so that neither gains from borrowing (`Molecule.part`).
    """
    if not isinstance(molecule_, _orbitals.Molecule):
        raise ChemError(f"start from a Molecule of `molecular_orbitals`, not {molecule_!r}")
    total = len(molecule_.atoms)
    if not isinstance(count, int) or isinstance(count, bool) or not 0 < count < total:
        raise ChemError(f"the first molecule has from 1 to {total - 1} of the atoms, not {count!r}")
    if len(set(molecule_.filled)) > 1 or sum(molecule_.filled) != sum(molecule_.protons):
        raise ChemError("each molecule must have all its spins in pairs, and no charge")
    kept = range(count)
    sides = [kept] if _alike(molecule_, kept) else [kept, range(count, total)]
    whole = _functionals.Density(molecule_, functional, **points)
    parts = [_functionals.Density(molecule_.part(side), functional, **points) for side in sides]
    times = 2 // len(sides)
    return (
        whole.energy - times * sum(part.energy for part in parts),
        Swaying(whole).energy - times * sum(Swaying(part).energy for part in parts),
    )


# --- Against measurements ---------------------------------------------------------------------


def _settled(found, measured_, density):
    """The molecule has H, C, N, and O, and its empty orbitals are over 5 eV above the full ones."""
    known = density.rich and {atom for atom, _ in density.atoms} <= set(_FREE)
    return known and density.gap() * hartree > quantity("5 eV")


@law(when=_settled)
def pulls_as_measured(found, measured_, density):
    """Approximate: C between two alike molecules is within 2/5 of what their light says.

    With many more orbitals than here, it is 5.5% off on average for 1225 pairs (Tkatchenko and
    Scheffler). With the `rich` ones it is too high: by up to 20% for small molecules, and by 35%
    for methane and benzene. Most of that is for lack of orbitals: with many more, methane is 6%
    too high (PySCF 2.15). Where empty orbitals are close to the full ones, electrons move from
    atom to atom, and the atoms no longer sway one by one. The worst cases known are sheets and
    tubes of carbon, which are not tried here.
    """
    return exact("3/5") < found / measured_ < exact("7/5")


def methane_at(z, way):
    """Methane with its carbon at a height z, in angstroms. The planes of x and y are mirrors.

    Bonds are 1.087 angstroms. Two hydrogens are above the carbon, or below it if `way` is -1.
    """
    out, up = (_orbitals.steps(sqrt(exact(x)) * _bond) for x in ("2/3", "1/3"))
    z = _orbitals.steps(exact(z) * _orbitals.angstrom)
    upper, lower = z + way * up, z - way * up
    return [
        (C, (0, 0, z)),
        (H, (out, 0, upper)),
        (H, (-out, 0, upper)),
        (H, (0, out, lower)),
        (H, (0, -out, lower)),
    ]


_bond = exact("1.087") * _orbitals.angstrom
_half = _orbitals.steps(exact("0.3705") * _orbitals.angstrom)
_hydrogen = [(H, (_half, 0, 0)), (H, (-_half, 0, 0))]


def _solved(atoms):
    molecule_ = _orbitals.Molecule(atoms, rich=True)
    return _functionals.Density(molecule_, _functionals.sloped)


methane_ = _solved(methane_at(0, 1))
hydrogen_ = _solved(_hydrogen)

# From how each gas takes up and bends light, by Meath and others: as listed by Vydrov and Van
# Voorhis, Phys. Rev. A 81, 062708 (2010), tables 2 and 3. They give no errors, so 1% is taken as
# the standard uncertainty, and the bound is three times that.
_SOURCE = "Meath and others, in Vydrov and Van Voorhis, Phys. Rev. A 81, 062708 (2010)"
_MEASURED = [
    (hydrogen_, measured("12.09(12)", _SOURCE)),
    (_functionals.nitrogen, measured("73.43(73)", _SOURCE)),
    (_functionals.oxygen, measured("61.57(62)", _SOURCE)),
    (_functionals.water_, measured("45.29(45)", _SOURCE)),
    (methane_, measured("129.6(13)", _SOURCE)),
]


@theorem
def a_free_atom_has_its_own_size():
    """Oxygen by itself keeps all of its density, though its state here is not round."""
    alone = _functionals.Density(_functionals.rich_atoms[O], _functionals.sloped)
    return abs(Swaying(alone).shares[0] - 1) < exact("1e-9")


@theorem
def molecules_pull_as_hard_as_their_light_says():
    """Hydrogen 13.2 of 12.1, nitrogen 86.5 of 73.4, oxygen 60.0 of 61.6, water 50.3 of 45.3.

    Methane has 174.6 of 129.6, which is the worst. Two separate programs give the same: these
    numbers agree with those of PySCF 2.15, with the same orbitals, to within 0.1%.
    """
    return all(
        pulls_as_measured(constant(sways, sways), known, density)
        for density, known in _MEASURED
        for sways in [Swaying(density)]
    )


@theorem
def atoms_shrink_when_they_bond():
    """Free atoms would pull 2.2 times as hard as methane does, and 1.8 times as hard as water.

    Hydrogen loses most, down to 0.64 of its volume next to oxygen, which takes its electron.
    """
    for (density, known), least in zip(_MEASURED[3:], ("1.7", "2.1"), strict=True):
        free = [(None, *_FREE[atom]) for atom, _ in density.atoms]
        if not sum(_constant(a, b) for a in free for b in free) > exact(least) * known:
            return False
    shares = Swaying(_functionals.water_).shares
    return exact("0.6") < shares[1] < exact("0.7") and shares[0] > exact("0.95")


@theorem
def unlike_atoms_follow_the_formula_of_london():
    """With one sway for each atom, chosen so that two alike atoms pull as hard as they should.

    This compares two ways to write one formula, here and in `weak_attractions`. It is no test of
    the formula itself.
    """
    one, other = (None, *_FREE[C]), (None, *_FREE[H])
    volume, energies = _orbitals.bohr**3, []
    for _, leaning, strength, _ in (one, other):
        energies.append(exact("4/3") * strength / leaning**2 * hartree)
    found = _weak.london_c6(*energies, one[1] * volume, other[1] * volume)
    return agrees(found / (hartree * volume**2), _constant(one, other))


@theorem
def far_away_it_is_the_law_of_london_and_in_a_bond_it_is_off():
    """At 20 Bohr radii the pull is C / R^6. Across the bond of nitrogen, under 1e-5 of it."""
    sways = Swaying(_functionals.nitrogen)
    one = sways.atoms[0]
    far = ((0, 0, 20), *one[1:])
    near = (0, 0, 0), *one[1:]
    full = _constant(*sways.atoms) / (exact("2.074353") ** 6)
    return (
        abs(sways._pull(near, far) * 20**6 / -_constant(one, one) - 1) < exact("1e-6")
        and 0 < -sways.energy < full / 10**5
    )


_pair = _orbitals.Molecule(_hydrogen + methane_at("3.4", 1), rich=True)


@theorem
def some_molecules_hold_together_only_by_it():
    """Hydrogen and methane, 3.4 angstroms apart: 0.5 kJ/mol apart without it, and 1.3 with it.

    The functional alone pushes them away from each other, and with the pull they hold together.
    The numbers are what this program gives, with no measurement to compare with. So only the signs
    are claimed.
    """
    plain, pull = (x * kilojoules for x in hold(_pair, 2, _functionals.sloped))
    return plain > quantity("0 kJ/mol") > plain + pull


@theorem
def borrowed_orbitals_would_look_like_a_pull():
    """Hydrogen gains from the orbitals of methane next to it, with no methane there.

    So each molecule must be solved with the orbitals of both, or they seem to hold together.
    """
    alone = _orbitals.Molecule(_hydrogen, rich=True).energy
    beside = _pair.part(range(2))
    return beside.energy < alone and sum(beside.protons) == 2


@theorem
def what_it_was_not_made_for_is_refused():
    """The rule without slopes has no such fit, few orbitals make atoms too large, and a molecule
    pulled apart is outside the range of the law."""
    cases = [
        lambda: Swaying(_functionals.Density(_pair.part(range(2)), _functionals.local)),
        lambda: Swaying(_functionals.Density(_orbitals.Molecule(_hydrogen), _functionals.sloped)),
        lambda: _pair.part([]),
        lambda: _pair.part([7]),
        lambda: hold(_pair, 7, _functionals.sloped),
        lambda: hold(_orbitals.in_pairs(H, H, exact(6), unpaired=2), 1, _functionals.sloped),
    ]
    refused = 0
    for case in cases:
        try:
            case()
        except ChemError:
            refused += 1
    torn = _solved([(H, (0, 0, 0)), (H, (0, 0, 6))])
    sways = Swaying(torn)
    return refused == len(cases) and not pulls_as_measured.applies(
        constant(sways, sways), exact("12.09"), torn
    )
