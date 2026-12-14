"""Molecules from the density of their electrons alone, with how electrons dodge each other.

A state of many electrons is a function of all their places at once. Hohenberg and Kohn (Phys.
Rev. 136, B864 (1964)) proved that the density is enough: how many electrons are at each point
decides which nuclei there are, and with them everything else. So the lowest energy is a rule
that takes a density and gives a number, a functional. Nobody knows the rule, and the proof does
not say it.

Kohn and Sham (Phys. Rev. 140, A1133 (1965)) made it useful. Keep one orbital for each electron,
as in `molecular_orbitals`, which gives most of the motion and all of the push of the clouds on
each other. What is left is small, and is found from the density at each point in space:

- `local`: as in an `electron_gas` of that density.
- `sloped`: also from how fast the density changes there (Perdew, Burke, and Ernzerhof, Phys.
  Rev. Lett. 77, 3865 (1996), known as PBE). All its numbers follow from exact limits.
- `mixed`: the same, with a quarter of its exchange replaced by that of the orbitals (Perdew,
  Ernzerhof, and Burke, J. Chem. Phys. 105, 9982 (1996), known as PBE0).

This costs as little as orbitals alone, and finds most of what they miss. But the rules are
guesses. The energy is not a bound and can be too low, and no next step is sure to be better.
Two errors are known well. An electron pushes itself a little, so clouds spread too far, most of
all when a bond is pulled apart. And electrons in clouds that do not touch cannot dodge each
other, so the weak attraction between all molecules (London) is missing. `cloud_attraction` adds it.

What depends on the density at each point is added up over the points of `molecular_grids`. That
is off by about 0.0001 hartrees, or 0.3 kJ/mol, and by 0.0007 in naphthalene. No bound on it is
known. The bound that an energy carries covers the rest. Lengths are in Bohr radii and energies in
hartrees.
"""

from totum import *

_calculus = use("calculus")
_columns = use("columns")
_constants = use("constants")
_correlation = use("electron_correlation")
_gas = use("electron_gas")
_grids = use("molecular_grids")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_variation = use("variation")
_Column, _ONE = _columns.Column, _columns.ONE
_log, _exp, _cube_root = _columns.logarithm, _columns.exponential, _columns.cube_root

hartree = _orbitals.hartree

# --- Rules for the energy of a density --------------------------------------------------------

_HIGHEST = exp(log(9 * pi / 4) / 3)
_SPACING = exp(log(3 / (4 * pi)) / 3)

# Perdew, Burke, and Ernzerhof (1996). The gas gives back `_SLOW` when its density varies slowly,
# and `_DENSE` when it is dense. Exchange then follows, so that the two cancel for slow changes
# as they do in the gas. `_MOST` keeps the energy above a bound of Lieb and Oxford.
_DENSE = (1 - log(2)) / pi**2
_SLOW = exact("0.06672455060314922")
_FOR_EXCHANGE = _SLOW * pi**2 / 3
_MOST = exact("0.804")


def enhancement(steep, spacing):
    """How many times more exchange there is than in the gas, where the density changes.

    `steep` is the square of the slope of the density, divided by the square of the density.
    """
    square = steep * spacing**2 * (1 / (4 * _HIGHEST**2))
    return 1 + _MOST - _MOST / (1 + square * (_FOR_EXCHANGE / _MOST))


def less_dodging(steep, spacing, gas, spins=1):
    """What slopes take off the correlation per electron, which is `gas` without them.

    `spins` is the average of the parts of both spins to the power 2/3: 1 if they are in pairs.
    """
    square = steep * spacing * (pi / (16 * _HIGHEST)) / spins**2
    scale = _DENSE * spins**3
    share = (_SLOW / _DENSE) / (_exp(-gas / scale) - 1) * square
    return scale * _log(1 + (_SLOW / _DENSE) * square * (1 + share) / (1 + share + share**2))


class Functional:
    """A rule that gives an energy for each small piece of a cloud of electrons."""

    def __init__(self, sloped, exchange=0):
        """`sloped` says whether slopes count, and `exchange` how much is left to the orbitals."""
        if not isinstance(sloped, bool):
            raise ChemError(f"`sloped` is True or False, not {sloped!r}")
        if not 0 <= exact(exchange) <= 1:
            raise ChemError(f"a share of the exchange is from 0 to 1, not {exchange}")
        self.sloped, self.exchange = sloped, exact(exchange)

    def _apart(self, density, steep):
        """Exchange per volume, with all spins in pairs."""
        spacing = _SPACING / _cube_root(density)
        found = density * _gas.exchange(spacing) * (1 - self.exchange)
        return found * enhancement(steep, spacing) if self.sloped else found

    def paired(self, density, steep=None):
        """The energy per volume, with all spins in pairs."""
        spacing = _SPACING / _cube_root(density)
        dodging = _gas.correlation(spacing)
        if self.sloped:
            dodging = dodging + less_dodging(steep, spacing, dodging)
        return self._apart(density, steep) + density * dodging

    def unpaired(self, up, down, steep_up=None, steep_down=None, steep=None):
        """The energy per volume for a density of each spin, and how steep each and both are.

        Only equal spins keep apart, so each has half of the exchange of twice its density.
        """
        density = up + down
        spacing = _SPACING / _cube_root(density)
        parts = 2 * up / density, 2 * down / density
        dodging = _gas.correlation(spacing, *parts)
        if self.sloped:
            spins = (_cube_root(parts[0]) ** 2 + _cube_root(parts[1]) ** 2) / 2
            dodging = dodging + less_dodging(steep, spacing, dodging, spins)
        apart = self._apart(2 * up, steep_up) + self._apart(2 * down, steep_down)
        return apart / 2 + density * dodging


local = Functional(sloped=False)
sloped = Functional(sloped=True)
mixed = Functional(sloped=True, exchange=exact("1/4"))

# --- Molecules --------------------------------------------------------------------------------

_FINER = _columns.BITS - 2 * _tensors.BITS
# One spin may be missing somewhere. The rules need a little of it, which changes no energy.
_LEAST, _PART = _ONE // 10**13, 10**9


def _times(x, y):
    return [a * b >> _columns.BITS for a, b in zip(x, y, strict=True)]


def _added(*lists):
    return list(map(sum, zip(*lists, strict=True)))


class _Cloud:
    """The density of one spin at each point, and its slopes."""

    def __init__(self, grid, cloud):
        n, width = grid.values.sizes
        shift = _variation.BITS - _tensors.BITS
        table = _tensors.Table((n, n), [x >> shift for row in cloud for x in row])
        near = _tensors.sums("ij, jp -> ip", table, grid.values).entries

        def along(entries, times):
            both = list(map(int.__mul__, near, entries, strict=True))
            rows = (both[k : k + width] for k in range(0, n * width, width))
            return [times * x << _FINER for x in map(sum, zip(*rows, strict=True))]

        self.density = along(grid.values.entries, 1)
        self.slopes = [along(entries, 2) for entries in grid.slopes]


def _square(slopes):
    return _added(*(_times(x, x) for x in slopes))


def _steep(slopes, density):
    """The square of the slope over that of the density."""
    return [
        (square << _columns.BITS) // (x * x >> _columns.BITS or 1)
        for square, x in zip(_square(slopes), density, strict=True)
    ]


class Density(_orbitals.Molecule):
    """The electrons of a molecule, as orbitals in the field that a functional gives them.

    It has all that a `Molecule` has, such as `energy`, `charges`, and `dipole`. `counted` is the
    number of electrons found by adding up over the points, which shows how good they are.
    """

    def __init__(self, molecule_, functional, radii=30, angles=110, rounds=200):
        """Start from a molecule in `molecular_orbitals`, whose integrals are used again.

        `radii` and `angles` say how many points there are around each atom: see `Grid`.
        """
        if not isinstance(molecule_, _orbitals.Molecule):
            raise ChemError(f"start from a Molecule of `molecular_orbitals`, not {molecule_!r}")
        if not isinstance(functional, Functional):
            raise ChemError(f"give a Functional, such as `sloped`, not {functional!r}")
        self.atoms, self.protons = molecule_.atoms, molecule_.protons
        self.filled, self.owner = molecule_.filled, molecule_.owner
        self.integrals, self.rich = molecule_.integrals, molecule_.rich
        self.functional, self.exchange = functional, functional.exchange
        self._before = molecule_
        self._size = radii, angles
        self._grid = _grids.Grid(self.integrals, radii, angles)
        self._search(rounds)
        self._settle()

    def _start(self):
        return [self._before._cloud(shapes) for shapes in self._before.shapes]

    def _fields(self, clouds):
        fields = super()._fields(clouds)
        _, more = self._added_up(clouds)
        n = self.integrals.count
        shift = _variation.BITS - _tensors.BITS
        found = [
            [
                [x + (y << shift) for x, y in zip(row, new.entries[i * n :], strict=False)]
                for i, row in enumerate(field)
            ]
            for field, new in zip(fields, more, strict=False)
        ]
        return found if len(found) == 2 else found * 2

    def _settle(self):
        """The energy of the state found: the part with bounds, and the sum over the points."""
        super()._settle()
        found, _ = self._added_up([self._cloud(shapes) for shapes in self.shapes])
        self.energy = self.energy + found

    def cloud(self):
        """The cloud of all electrons, as a table between functions, in steps of 2^-128."""
        clouds = [self._cloud(shapes) for shapes in self.shapes]
        return [_added(*rows) for rows in zip(*clouds, strict=True)]

    def density(self):
        """The points, as a `Grid`, and the density of the electrons at each in steps of 2^-160."""
        return self._grid, _Cloud(self._grid, self.cloud()).density

    def _added_up(self, clouds):
        """The energy that the functional gives, and the field in which it puts each spin."""
        if not self._grid.suits(clouds):
            self._grid = _grids.Grid(self.integrals, *self._size, mirrors=False)
        grid = self._grid
        if self.filled[0] == self.filled[1]:
            energies, density, pulls = self._in_pairs(_Cloud(grid, clouds[0]))
        else:
            energies, density, pulls = self._apart(*(_Cloud(grid, cloud) for cloud in clouds))
        self.counted = grid.total(density)
        return grid.total(energies), [self._field(*pull) for pull in pulls]

    def _in_pairs(self, half):
        """For each point: the energy, the density, and what pulls at an electron there."""
        density = [max(2 * x, _LEAST) for x in half.density]
        if not self.functional.sloped:
            n = _Column(entries=density)
            energy = self.functional.paired(n)
            return energy.entries, density, [(_columns.slopes(energy, n)[0].entries, None)]
        slopes = [[2 * x for x in line] for line in half.slopes]
        n, steep = _Column(entries=density), _Column(entries=_steep(slopes, density))
        energy = self.functional.paired(n, steep)
        by_density, by_steep = (x.entries for x in _columns.slopes(energy, n, steep))
        lost, along = _by_slopes(density, steep.entries, by_steep)
        pull = _added(by_density, lost), [_times(along, line) for line in slopes]
        return energy.entries, density, [pull]

    def _apart(self, *clouds):
        """The same for spins that are not all in pairs."""
        both = _added(*(cloud.density for cloud in clouds))
        spins = [
            [max(x, _LEAST, all_ // _PART) for x, all_ in zip(cloud.density, both, strict=True)]
            for cloud in clouds
        ]
        inputs = [_Column(entries=x) for x in spins]
        if not self.functional.sloped:
            energy = self.functional.unpaired(*inputs)
            return (
                energy.entries,
                both,
                [(x.entries, None) for x in _columns.slopes(energy, *inputs)],
            )
        density = _added(*spins)
        slopes = [_added(*lines) for lines in zip(*(c.slopes for c in clouds), strict=True)]
        inputs += [
            _Column(entries=_steep(cloud.slopes, x)) for cloud, x in zip(clouds, spins, strict=True)
        ]
        inputs.append(_Column(entries=_steep(slopes, density)))
        energy = self.functional.unpaired(*inputs)
        found = [x.entries for x in _columns.slopes(energy, *inputs)]
        lost, along = _by_slopes(density, inputs[4].entries, found[4])
        pulls = []
        for s, cloud in enumerate(clouds):
            own, own_along = _by_slopes(spins[s], inputs[2 + s].entries, found[2 + s])
            pulls.append(
                (
                    _added(found[s], lost, own),
                    [
                        _added(_times(along, all_), _times(own_along, mine))
                        for all_, mine in zip(slopes, cloud.slopes, strict=True)
                    ],
                )
            )
        return energy.entries, both, pulls

    def _field(self, value, slopes):
        """The energy of one electron in such a pull, between its functions."""
        grid = self._grid
        n, width = grid.values.sizes
        # Half of the part with two values, as both orders of the functions are added up.
        half = [x * w >> _columns.BITS + 1 for x, w in zip(value, grid.weights, strict=True)]
        lines = [_times(line, grid.weights) for line in slopes or []]
        entries = []
        for k in range(0, n * width, width):
            row = list(map(int.__mul__, half, grid.values.entries[k : k + width], strict=True))
            for line, some in zip(lines, grid.slopes, strict=False):
                row = list(
                    map(
                        int.__add__,
                        row,
                        map(int.__mul__, line, some[k : k + width], strict=True),
                        strict=True,
                    )
                )
            entries += [x >> _columns.BITS for x in row]
        return grid.between(_tensors.Table((n, width), entries))

    def gap(self):
        """How far the lowest empty orbital is above the highest full one. Not a bound."""
        gaps = [
            self.level(n + 1, spin) - self.level(n, spin)
            for spin, n in enumerate(self.filled)
            if 0 < n < len(self.levels[spin])
        ]
        if not gaps:
            raise ChemError("there is no empty orbital here, so no gap; try `rich` orbitals")
        return min(gaps)


def _by_slopes(density, steep, by_steep):
    """Turn how the energy changes with `steep`, the square of slope over density.

    Into how it changes with the density at the same slope, and, times 2, with the square of the
    slope. Times the slope, the second is the pull along it.
    """
    per = [(y << _columns.BITS) // n for y, n in zip(by_steep, density, strict=True)]
    lost = [-2 * x * y >> _columns.BITS for x, y in zip(steep, per, strict=True)]
    return lost, [(2 * y << _columns.BITS) // n for y, n in zip(per, density, strict=True)]


# --- What the rules keep to -------------------------------------------------------------------


def _slopes_of(formula, *numbers):
    """Slopes by the exact rules for series, to compare with those of columns."""
    found = formula(*_calculus.variables(*map(exact, numbers), order=1))
    return [_calculus.derivative(found, k).value for k in range(len(numbers))]


@theorem
def a_density_gives_its_field_away():
    """Hohenberg and Kohn for one electron, where the rule is known.

    The root of the density obeys the equation of Schrodinger, so its curvature tells the field.
    From the density e^(-2 r) alone come the pull of a proton, -1/r, and the energy, -1/2.
    """

    def field(*place):
        point = _calculus.variables(*map(exact, place))
        far = _calculus.root(sum(x * x for x in point))
        cloud = _calculus.root(_exp(-2 * far))
        bent = sum(_calculus.derivative(cloud, k, k).value for k in range(3))
        return bent / (2 * cloud.value)

    return agrees(field(1, 2, 2) - exact("1/2"), -exact("1/3")) and (
        agrees(field(2, 3, 6) - exact("1/2"), -exact("1/7"))
    )


@theorem
def motion_is_why_orbitals_are_kept():
    """Motion as in a gas of the same density misses a twelfth in hydrogen, or 1.1 eV.

    Bonds are a few electronvolts, so this rule (Thomas, 1927, and Fermi) is not good enough for
    them. It takes the density to the power 5/3, whose integral is known for e^(-2 r) / pi.
    """
    total = 4 * pi / exp(5 * log(pi) / 3) * 2 / (exact("10/3")) ** 3
    found = _gas.motion(_SPACING, 2, 0) * total
    return quantity("1 eV") < (exact("1/2") - found) * hartree < quantity("1.2 eV")


@theorem
def where_nothing_changes_it_is_the_gas():
    """Without slopes, and in a spin of which there is hardly any, the rules give the same."""
    density = exact("0.2")
    gas = local.paired(density)
    return (
        agrees(sloped.paired(density, 0), gas)
        and agrees(sloped.unpaired(density / 2, density / 2, 0, 0, 0), gas)
        and agrees(local.unpaired(density / 2, density / 2), gas)
    )


@theorem
def steep_clouds_keep_to_exact_limits():
    """Correlation vanishes where the density changes fast, and exchange stays within a bound.

    The bound of Lieb and Oxford (1981) allows no more than 1.804 times the exchange of the gas.
    Slow changes of exchange and correlation cancel, as they do in the gas.
    """
    spacing, steep = exact(2), exact(10) ** 9
    gas = _gas.correlation(spacing)
    tiny = exact("1e-8")
    more = _gas.exchange(spacing) * (enhancement(tiny, spacing) - 1)
    return (
        abs(gas + less_dodging(steep, spacing, gas)) < exact("1e-6")
        and exact("1.8") < enhancement(steep, spacing) < exact("1.804")
        and abs(more + less_dodging(tiny, spacing, gas)) < abs(more) / 10**6
    )


@theorem
def squeezed_clouds_gain_in_proportion():
    """In a cloud made twice as small, every two electrons are twice as close.

    So exchange doubles. A piece has 8 times the density in 1/8 of the space, and is 4 times as
    steep. This holds for any exact rule, and for these.
    """
    density, steep = exact("0.3"), exact("1.7")
    return agrees(2 * sloped._apart(density, steep), sloped._apart(8 * density, 4 * steep) / 8)


@theorem
def many_places_at_once_have_the_right_slopes():
    """Of the energy by each density and slope: columns against the exact rules for series."""
    at = [("0.3", "0.1", "2", "7", "2.5"), ("0.002", "0.0015", "9", "4", "5")]
    inputs = [_Column([exact(x) for x in some]) for some in zip(*at, strict=True)]
    found = _columns.slopes(sloped.unpaired(*inputs), *inputs)
    known = [_slopes_of(sloped.unpaired, *some) for some in at]
    return all(
        abs(found[k].numbers()[row] - known[row][k]) < exact("1e-15")
        for row in range(len(at))
        for k in range(5)
    )


# --- Molecules, against measurements ----------------------------------------------------------

_hydrogen = _orbitals.Molecule([(H, (0, 0, 0))], unpaired=1, rich=True)
rich_atoms = {
    H: _hydrogen,
    N: _orbitals.Molecule([(N, (0, 0, 0))], unpaired=3, rich=True),
    O: _orbitals.Molecule([(O, (0, 0, 0))], unpaired=2, rich=True),
}
# At its measured length of 1.2075 angstroms, as in `molecular_orbitals`.
rich_oxygen = _orbitals.in_pairs(O, O, exact("2.281844"), unpaired=2, rich=True)
_known = {}


def alone(atom, functional):
    """The energy of an atom by itself, with the richer orbitals. Hydrogen, nitrogen, oxygen."""
    if atom not in rich_atoms:
        raise ChemError(f"there is no atom of {atom} here; use Density with a Molecule of it")
    if (atom, functional) not in _known:
        _known[atom, functional] = Density(rich_atoms[atom], functional).energy
    return _known[atom, functional]


def _clear_choice(found, measured_, density):
    """The rule is `sloped`, with rich orbitals, for a molecule of H, N, and O near its rest.
    That is where, for each spin, the lowest empty orbital is over 6 eV above the highest full one.
    """
    rule = density.functional
    known = density.rich and {atom for atom, _ in density.atoms} <= set(rich_atoms)
    if not (known and rule.sloped and rule.exchange == 0):
        return False
    return density.gap() * hartree > quantity("6 eV")


@law(when=_clear_choice)
def gives_the_bond(found, measured_, density):
    """Approximate: the energy to take a molecule apart is within a quarter of what is measured.

    Most are within a tenth, and oxygen is the worst. In 20 molecules its authors found 33 kJ/mol
    of error on average, and 131 without slopes (with more orbitals than here). The zero-point
    motion of the nuclei, which makes a measured bond 1 to 6% weaker, is not taken off.

    The 6 eV come from pulling bonds apart, and from oxygen alone. At rest it has a gap of 7.2 eV
    and 1.21 times its bond, and at 2.5 Bohr radii 5.5 eV and just over 1.25 times. That is against
    a curve through its measured strength and stiffness (Morse). Others hold on for longer, against
    better methods in PySCF 2.15: hydrogen has 0.83 of its bond at 4.4 eV and 0.69 at 3.7, and
    nitrogen stays within a quarter down to 2. Some good answers are refused too: OH at rest has a
    gap of 0.8, as one of two equal orbitals is half empty, and its bond is still right to a tenth.
    """
    return exact("0.75") < found / measured_ < exact("1.25")


nitrogen = Density(_correlation.rich_nitrogen, sloped)
water_ = Density(_correlation.rich_water, sloped)
oxygen = Density(rich_oxygen, sloped)
kilojoules = hartree * _constants.avogadro


@theorem
def bonds_come_out_where_orbitals_alone_fail():
    """Nitrogen: 994 of 946 kJ/mol. Water: 927 of 927. Oxygen: 610 of 498, which is far too much.

    Orbitals alone give 451, 604, and 123. Both cost about the same.
    """
    cases = [
        (nitrogen, _correlation.rich_nitrogen, (N, N), _molecules.bond_energy(N, N, 3)),
        (water_, _correlation.rich_water, (O, H, H), 2 * _molecules.bond_energy(O, H)),
        (oxygen, rich_oxygen, (O, O), _molecules.bond_energy(O, O, 2)),
    ]
    for density, plain, parts, known in cases:
        found = (sum(alone(x, sloped) for x in parts) - density.energy) * kilojoules
        before = (sum(rich_atoms[x].energy for x in parts) - plain.energy) * kilojoules
        if not gives_the_bond(found, known, density):
            return False
        if not abs(found - known) < abs(before - known):
            return False
    return True


@theorem
def some_exchange_of_orbitals_helps_oxygen():
    """With a quarter of it, the bond of oxygen is 521 kJ/mol instead of 610, and 498 is right."""
    bond = (2 * alone(O, mixed) - Density(rich_oxygen, mixed).energy) * kilojoules
    return abs(bond / _molecules.bond_energy(O, O, 2) - 1) < exact("0.06")


@theorem
def an_electron_pushes_itself():
    """In hydrogen there is nothing to dodge, so orbitals alone are right and the rules are not.

    The gas is off by 0.6 eV. The others are within 0.03 eV, but one is below the lowest energy
    that these orbitals can have: such an energy is no bound.
    """
    exactly = _hydrogen.energy
    errors = [(alone(H, f) - exactly) * hartree for f in (local, sloped, mixed)]
    return (
        quantity("0.5 eV") < errors[0] < quantity("0.7 eV")
        and all(abs(x) < quantity("0.03 eV") for x in errors[1:])
        and errors[2] < quantity("0 eV")
    )


@theorem
def pulled_apart_they_fail_and_are_refused():
    """Two protons and one electron, 6 Bohr radii apart, hold together with 0.2 eV.

    For one electron, orbitals alone are right. The functional says 2.5 eV, as it lets half an
    electron on each side push itself less than a whole one. The gap shows the trouble.
    """
    far = _orbitals.in_pairs(H, H, exact(6), charge=1, unpaired=1)
    atom = _orbitals.Molecule([(H, (0, 0, 0))], unpaired=1)
    right = (atom.energy - far.energy) * hartree
    density = Density(far, sloped)
    found = (Density(atom, sloped).energy - density.energy) * hartree
    return (
        right < quantity("0.2 eV")
        and found > quantity("2 eV")
        and not gives_the_bond.applies(found, right, density)
        and gives_the_bond.applies(found, right, nitrogen)
    )


_slanted = Density(_orbitals.Molecule([(Li, (0, 0, 0)), (H, (1, 2, 2))]), sloped)


@theorem
def points_cost_little_accuracy():
    """More points move nitrogen by less than 0.0001 hartrees, and the electrons are all counted.

    Turning lithium hydride, which changes where the points are, costs less than 0.0002.
    """
    finer = Density(_correlation.rich_nitrogen, sloped, radii=40, angles=194)
    straight = Density(_orbitals.in_pairs(Li, H, exact(3)), sloped)
    return (
        abs(finer.energy - nitrogen.energy) < exact("0.0001")
        and abs(nitrogen.counted - 14) < exact("0.001")
        and abs(straight.energy - _slanted.energy) < exact("0.0002")
    )


@theorem
def fields_are_the_slopes_of_the_energy():
    """Changing the clouds a little changes the energy as the fields say, for each spin.

    If this failed, the search would settle in a state that is not the lowest.
    """
    charged = _orbitals.in_pairs(Li, H, exact(3), charge=1, unpaired=1)
    for density in (_slanted, Density(charged, sloped)):
        clouds = [density._cloud(shapes) for shapes in density.shapes]
        n, step = len(clouds[0]), _variation.ONE // 10**7
        change = [[((i * j + i + j) % 5 - 2) * step for j in range(n)] for i in range(n)]
        same = density.filled[0] == density.filled[1]
        _, fields = density._added_up(clouds)
        for spin in (0,) if same else (0, 1):
            sides = []
            for sign in (1, -1):
                moved = [
                    [
                        [x + sign * y * (same or s == spin) for x, y in zip(*rows, strict=True)]
                        for rows in zip(cloud, change, strict=True)
                    ]
                    for s, cloud in enumerate(clouds)
                ]
                sides.append(density._added_up(moved)[0])
            flat = [x for row in change for x in row]
            said = sum(map(int.__mul__, fields[spin].entries, flat, strict=True)) * (
                2 if same else 1
            )
            said = exact(said) / (_variation.ONE * _tensors.ONE)
            if not abs((sides[0] - sides[1]) / 2 - said) < abs(said) / 10**5:
                return False
    return True


@theorem
def what_does_not_settle_is_refused():
    """One round is not enough for water, and the energy of a half-done search means nothing."""
    try:
        Density(_correlation.rich_water, sloped, rounds=1)
    except ChemError:
        return True
    return False
