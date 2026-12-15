"""Points all over a molecule, so that sums over them stand in for integrals over space.

Some integrals have no formula, such as that of the cube root of a density. They are added up
over points instead. A cloud of charge is sharp at each nucleus and smooth elsewhere, so each
atom gets points on balls around it, closer together near the nucleus. A weight at each point
says how much space it stands for, and space is shared smoothly between atoms (Becke, J. Chem.
Phys. 88, 2547 (1988)).

No bound on the error of such a sum is known here. What can be checked is checked: integrals
that have a formula come out right, and more points change less. Numbers are whole numbers of
steps of 2^-56, as in `tensors`, and lengths are in Bohr radii.
"""

from itertools import combinations as _combinations
from itertools import compress as _compress
from math import isqrt as _isqrt
from weakref import WeakValueDictionary as _WeakValueDictionary

# Many numbers at once, tables of numbers, and Gaussian functions.
_columns = use("columns")
_gaussians = use("gaussian_orbitals")
_tensors = use("tensors")

# Points are kept in steps of 2^-160, and values of functions in steps of
# 2^-56; _SHIFT moves a number from the first to the second.
FINE, _BITS = _columns.BITS, _tensors.BITS
_ONE = 1 << FINE
_SHIFT = FINE - _BITS

# --- Points on a ball -------------------------------------------------------------------------

# Points and weights that give the exact average over a ball for every product of powers of x,
# y, and z, up to a total power of 17 for 110 points and of 23 for 194: Lebedev, USSR Comput.
# Math. Math. Phys. 16, 10 (1976), and Lebedev and Laikov, Dokl. Math. 59, 477 (1999), with the
# digits of their program. Each row stands for all points that follow by swapping axes and
# changing signs, and has the weight of one, and then x and y if the kind of point leaves them
# open: (1, 0, 0), (x, x, 0) and (x, x, x) do not, (x, x, z) and (x, z, 0) need x, and
# (x, y, z) needs both.
_BALLS = {
    110: """
        axes 0.3828270494937162e-2
        corners 0.9793737512487512e-2
        equal 0.8211737283191111e-2 0.1851156353447362
        equal 0.9942814891178103e-2 0.6904210483822922
        equal 0.9595471336070963e-2 0.3956894730559419
        flat 0.9694996361663028e-2 0.4783690288121502
    """,
    194: """
        axes 0.1782340447244611e-2
        edges 0.5716905949977102e-2
        corners 0.5573383178848738e-2
        equal 0.5608704082587997e-2 0.6712973442695226
        equal 0.5158237711805383e-2 0.2892465627575439
        equal 0.5518771467273614e-2 0.4446933178717437
        equal 0.4106777028169394e-2 0.1299335447650067
        flat 0.5051846064614808e-2 0.3457702197611283
        any 0.5530248916233094e-2 0.1590417105383530 0.8360360154824589
    """,
}


def _fine(x):
    """A number or a quantity without units, as the nearest step of 2^-160."""
    return round((x.value if isinstance(x, Quantity) else exact(x)) * _ONE)


def ball(count):
    """Points on a ball of radius 1 with their weights, in steps of 2^-160."""
    if count not in list(_BALLS):
        raise ChemError(f"there are balls of {' and '.join(map(str, _BALLS))} points, not {count}")
    found = {}
    for row in _BALLS[count].strip().splitlines():
        # Read the kind of point, its weight, and the x and y it leaves open.
        kind, weight, *open_ = row.split()
        x, y = ([exact(part) for part in open_] + [exact(0)] * 2)[:2]

        # Build one point of the row; the last coordinate puts it on the ball.
        point = {
            "axes": lambda: (1, 0, 0),
            "edges": lambda: (sqrt(exact("1/2")),) * 2 + (0,),
            "corners": lambda: (sqrt(exact("1/3")),) * 3,
            "equal": lambda x=x: (x, x, sqrt(1 - 2 * x**2)),
            "flat": lambda x=x: (x, sqrt(1 - x**2), 0),
            "any": lambda x=x, y=y: (x, y, sqrt(1 - x**2 - y**2)),
        }[kind]()

        # Every order of the axes and every sign. A dictionary keeps each point
        # once, as when a coordinate is 0 and its sign changes nothing.
        a, b, c = map(_fine, point)
        for spot in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
            for signs in range(8):
                turned = tuple(-v if signs >> k & 1 else v for k, v in enumerate(spot))
                found[turned] = _fine(weight)
    return list(found.items())


def _radii(count):
    """Distances from a nucleus with their weights, in steps of 2^-160.

    The distance is -5 log(1 - x^3), with x at the middles of equal steps from 0 to 1 (Mura and
    Knowles, J. Chem. Phys. 104, 9848 (1996)). The weight is the area of the ball times the
    distance to the next one.
    """
    xs = [exact(2 * k + 1) / (2 * count) for k in range(count)]
    found = []
    for x in xs:
        # The distance, and how fast it grows with x: its slope, which turns
        # a step in x into a step in distance.
        far = -5 * log(1 - x**3)
        slope = 15 * x**2 / (1 - x**3)
        found.append((_fine(far), _fine(4 * pi * far**2 * slope / count)))
    return found


# --- The grid ---------------------------------------------------------------------------------

# Grids already made, by all that decides their points and the values there, for as long as
# something still uses them. A molecule and its parts without some nuclei (`Molecule.part`) often
# have the same grid, and so do two functionals on one molecule.
_made = _WeakValueDictionary()


class Grid:
    """Points around the atoms of a molecule, and the values of its functions there.

    `weights` holds the space that each point stands for, in steps of 2^-160. `values` is a table
    of functions by points, and `slopes` has its slopes along x, y, and z, row after row. If the
    molecule looks the same in a mirror, only the points on one side are kept, and they stand for
    both sides.
    """

    def __init__(self, integrals, radii=30, angles=110, mirrors=True):
        """`integrals` are those of a molecule, with its shells and nuclei."""
        if not isinstance(integrals, _gaussians.Integrals):
            raise ChemError("points need the integrals of a molecule, such as `water.integrals`")
        if not isinstance(radii, int) or isinstance(radii, bool) or radii < 1:
            raise ChemError(f"`radii` is a whole number from 1 up, not {radii!r}")
        self.integrals = integrals
        on_ball = ball(angles)

        # Each nucleus once, moved from steps of 10^-6 to steps of 2^-160.
        places = list(dict.fromkeys(place for _, place in integrals.nuclei))
        self._places = [tuple((x << FINE) // _gaussians.GRID for x in p) for p in places]

        # The axes along which a single mirror leaves the molecule as it was,
        # and the mirrors that flip only those axes.
        turns = integrals.mirrors()
        single = [
            k for k in range(3) if tuple(int(k == j) for j in range(3)) in [t[0] for t in turns]
        ]
        self.flipped = single if mirrors else []
        self._turns = [
            turn[2] for turn in turns if all(k in self.flipped for k in range(3) if turn[0][k])
        ]

        # The points and the values there follow from the places of the nuclei, the
        # mirrors used, the numbers of points, and the shells. A grid made with all
        # of these the same already has them, and they are never changed.
        made = (
            radii,
            angles,
            tuple(self.flipped),
            tuple(self._places),
            tuple(
                (s.place, tuple(s.exponents), tuple(map(tuple, s.weights)), tuple(s.kinds))
                for s in integrals.shells
            ),
        )
        same = _made.get(made)
        if same is not None:
            self.points, self.weights = same.points, same.weights
            self.values, self.slopes = same.values, same.slopes
            return

        # Twice the middle of the molecule along each axis, where a mirror
        # stands.
        ends = [min(xs) + max(xs) for xs in zip(*self._places, strict=True)]

        # Balls of points around each atom, one for each distance. A point on
        # the far side of a mirror is dropped, and one on the near side counts
        # twice, for itself and for its image.
        self.points, self.weights, owners = [], [], []
        for atom, place in enumerate(self._places):
            for far, area in _radii(radii):
                for spot, weight in on_ball:
                    point = [p + (far * x >> FINE) for p, x in zip(place, spot, strict=True)]
                    times = 1
                    for k in self.flipped:
                        side = 2 * point[k] - ends[k]

                        # Points in the mirror itself stand only for themselves.
                        times *= 2 if side > 1024 else 0 if side < -1024 else 1
                    if times:
                        self.points.append(point)
                        self.weights.append(times * (area * weight >> FINE))
                        owners.append(atom)

        # Work out the functions at each point, drop the empty points, then
        # share the space between atoms.
        owners = self._fill(owners)
        self._share(owners)
        _made[made] = self

    def _share(self, owners):
        """Give each atom its part of the space at each point.

        Between two atoms, the share goes smoothly from 1 to 0, along s = (1 - f(f(f(m)))) / 2
        with f(m) = m (3 - m^2) / 2 and m from -1 at the one atom to 1 at the other.
        """
        if len(self._places) == 1:
            return

        # The distance from every atom to every point.
        far = [
            [
                _isqrt(sum((a - b) ** 2 for a, b in zip(point, place, strict=True)))
                for point in self.points
            ]
            for place in self._places
        ]

        # Each atom starts with all of every point, and each other atom cuts
        # its share down.
        shares = [[_ONE] * len(self.points) for _ in self._places]
        for a, b in _combinations(range(len(self._places)), 2):
            apart = _isqrt(
                sum((x - y) ** 2 for x, y in zip(self._places[a], self._places[b], strict=True))
            )
            m = [(x - y << FINE) // apart for x, y in zip(far[a], far[b], strict=True)]

            # f, three times over, makes the step from one atom to the other
            # steep in the middle and flat near each nucleus.
            for _ in range(3):
                m = [x * (3 * _ONE - (x * x >> FINE)) >> FINE + 1 for x in m]
            shares[a] = [x * (_ONE - y) >> FINE + 1 for x, y in zip(shares[a], m, strict=True)]
            shares[b] = [x * (_ONE + y) >> FINE + 1 for x, y in zip(shares[b], m, strict=True)]

        # A point keeps the part of its weight that belongs to the atom whose
        # ball it is on, so that the parts of all atoms add up to the whole.
        totals = [sum(some) for some in zip(*shares, strict=True)]
        self.weights = [
            weight * shares[owner][k] // totals[k]
            for k, (weight, owner) in enumerate(zip(self.weights, owners, strict=True))
        ]

    def _fill(self, owners):
        """The value and the slopes of each function at each point.

        A function is x^a y^b z^c times a sum of w e^(-k r^2), with x, y, and z from its nucleus.
        Points where no function reaches a millionth are dropped: no cloud is there.
        """
        values, slopes, seen = [], ([], [], []), {}
        for shell in self.integrals.shells:
            # x, y, and z of each point as seen from the nucleus of the shell,
            # and the square of its distance. Shells on one nucleus share them.
            if shell.place not in seen:
                place = [(x << FINE) // _gaussians.GRID for x in shell.place]
                away = [[p[k] - place[k] for p in self.points] for k in range(3)]
                square = [
                    (x * x >> FINE) + (y * y >> FINE) + (z * z >> FINE)
                    for x, y, z in zip(*away, strict=True)
                ]
                seen[shell.place] = away, square
            away, square = seen[shell.place]

            # e^(-k r^2) for each exponent k of the shell, at every point.
            falls = [
                _columns.exp_steps([-k * t // _gaussians.FINE for t in square])
                for k in shell.exponents
            ]

            # The radial part depends only on the total power, so it is worked
            # out once for s, once for p, and so on: the sum of w e^(-k r^2),
            # and the sum of -2 w k e^(-k r^2), which gives its slope.
            sizes = {}
            for kind in shell.kinds:
                order = sum(kind)
                if order not in sizes:
                    weights = shell.weights[order]
                    steep = [
                        -2 * w * k // _gaussians.FINE
                        for w, k in zip(weights, shell.exponents, strict=True)
                    ]
                    sizes[order] = [
                        [
                            sum(map(int.__mul__, some, row, strict=True)) // _gaussians.WEIGHT
                            for row in zip(*falls, strict=True)
                        ]
                        for some in (weights, steep)
                    ]
                size, steep = sizes[order]

                # The value: x^a y^b z^c times the radial part.
                shape = self._product(kind, away)
                values += [x * y >> FINE + _SHIFT for x, y in zip(shape, size, strict=True)]

                # The slope along each axis, by the product rule: the radial
                # part changes by x times its steep sum, and x^a by a x^(a-1).
                for k in range(3):
                    line = [
                        (x * s >> FINE) * y >> FINE + _SHIFT
                        for x, s, y in zip(away[k], shape, steep, strict=True)
                    ]
                    if kind[k]:
                        lower = self._product(tuple(n - (j == k) for j, n in enumerate(kind)), away)
                        line = [
                            x + (kind[k] * s * y >> FINE + _SHIFT)
                            for x, s, y in zip(line, lower, size, strict=True)
                        ]
                    slopes[k].extend(line)

        # Keep a point only if some function there reaches a millionth.
        n, width = self.integrals.count, len(self.points)
        small = _tensors.ONE // 10**6
        rows = [values[i * width : (i + 1) * width] for i in range(n)]
        kept = [max(map(abs, some)) > small for some in zip(*rows, strict=True)]
        self.points = list(_compress(self.points, kept))
        self.weights = list(_compress(self.weights, kept))
        self.values = _tensors.Table((n, sum(kept)), list(_compress(values, kept * n)))
        self.slopes = [list(_compress(some, kept * n)) for some in slopes]
        return list(_compress(owners, kept))

    def _product(self, kind, away):
        """x^a y^b z^c at each point."""
        found = [_ONE] * len(self.points)
        for k, power in enumerate(kind):
            for _ in range(power):
                found = [x * y >> FINE for x, y in zip(found, away[k], strict=True)]
        return found

    def suits(self, clouds):
        """Whether these clouds, as tables between functions, look the same in the mirrors too."""
        # Two entries count as the same if they differ by under 2^-30 of the
        # largest entry.
        most = max(abs(x) for cloud in clouds for row in cloud for x in row) >> 30

        # Each mirror takes each pair of functions to another pair, perhaps
        # with a change of sign; the two entries must then agree.
        for cloud in clouds:
            pairs = [x for i, row in enumerate(cloud) for x in row[: i + 1]]
            for some in self._turns:
                for x, (there, odd) in zip(pairs, some, strict=True):
                    if abs(x + pairs[there] if odd else x - pairs[there]) > most:
                        return False
        return True

    def total(self, amounts):
        """The integral of something over space, from its value at each point, as a fraction."""
        return exact(sum(map(int.__mul__, amounts, self.weights, strict=True))) / _ONE**2

    def between(self, table):
        """A sum over points, as a table between functions, from its part for each two of them.

        `table` gives one factor for each function and point, with the weight in it. The other
        factor is the function itself, and both orders are added up.
        """
        found = _tensors.sums("ip, jp -> ij", self.values, table)
        both = found + _tensors.sums("ij -> ji", found)

        # Without a mirror in use, the points cover all of space already.
        if len(self._turns) == 1:
            return both

        # The other sides have the same sum, with functions swapped and signs changed.
        n = self.integrals.count
        pairs = [both.entries[i * n + j] for i in range(n) for j in range(i + 1)]
        sums = [
            sum(-pairs[there] if odd else pairs[there] for there, odd in some)
            for some in zip(*self._turns, strict=True)
        ]
        pair = self.integrals.pair
        return _tensors.Table((n, n), [sums[k] // len(self._turns) for row in pair for k in row])


# --- Checks -----------------------------------------------------------------------------------


def _average(points, powers):
    """The average over a ball of a product of powers of x, y, and z."""
    total = 0

    # Each point adds its weight times x^a y^b z^c; the weights add up to 1.
    for spot, weight in points:
        for x, power in zip(spot, powers, strict=True):
            for _ in range(power):
                weight = weight * x >> FINE
        total += weight
    return exact(total) / _ONE


def _known_average(powers):
    """Exactly: zero if a power is odd, and else a ratio of products of odd numbers."""
    if any(power % 2 for power in powers):
        return exact(0)

    # (a-1)!! (b-1)!! (c-1)!! over (a+b+c+1)!!, where n!! is n (n-2) (n-4)...
    above, below = 1, 1
    for power in powers:
        for k in range(1, power, 2):
            above *= k
    for k in range(3, sum(powers) + 2, 2):
        below *= k
    return exact(above) / below


@theorem
def balls_are_averaged_as_promised():
    """Every product of powers up to the promised total, and not the next ones."""
    for count, top in ((110, 17), (194, 23)):
        points = ball(count)
        if len(points) != count:
            return False

        # Every even a >= b >= c up to the promised total; the ball is the same
        # under swaps of axes, so the other orders follow. Odd powers average 0.
        even = [
            (a, b, total - a - b)
            for total in range(0, top, 2)
            for a in range(0, total + 1, 2)
            for b in range(0, min(a, total - a) + 1, 2)
            if b >= total - a - b
        ]
        good = all(abs(_average(points, p) - _known_average(p)) < exact("1e-14") for p in even)

        # The next even power, x^(top + 1), must be missed: the promise is
        # sharp.
        beyond = (top + 1, 0, 0)
        if not good or abs(_average(points, beyond) - _known_average(beyond)) < exact("1e-9"):
            return False
    return True


# A molecule to try the grid on: a nucleus of charge 6 at the origin with s
# and p functions, and one of charge 1 at (0, 1, 2) Bohr radii with d and s
# functions. No source is named for the exponents and weights: they serve
# only as a test, as the checks below compare with formulas, not with nature.
_shells = [
    _gaussians.Shell((0, 0, 0), [exact(9), exact("0.8")], [exact("0.6"), exact("0.5")]),
    _gaussians.Shell((0, 0, 0), [exact("0.7")], p=[exact(1)]),
    _gaussians.Shell((0, 1, 2), [exact("1.1")], d=[exact(1)]),
    _gaussians.Shell((0, 1, 2), [exact("0.4")], [exact(1)]),
]
_table = _gaussians.Integrals(_shells, [(6, (0, 0, 0)), (1, (0, 1, 2))])
_grid = Grid(_table)


def _largest_error(grid):
    """How far sums over points are from the overlaps of functions, which have a formula."""
    # Overlaps are kept in steps of 2^-128; `steps_` turns them into 2^-56.
    n, steps_ = grid.integrals.count, 1 << 128 - _tensors.BITS

    # Half of each function times the weight, since `between` adds both orders.
    half = [
        value * weight >> FINE + 1
        for row in range(n)
        for value, weight in zip(
            grid.values.part(slice(row, row + 1), slice(None)).entries, grid.weights, strict=True
        )
    ]

    # The sum over points against the overlap from its formula, for every pair.
    found = grid.between(_tensors.Table(grid.values.sizes, half)).entries
    known = [x // steps_ for row in grid.integrals.overlaps for x in row]
    return max(abs(x - y) for x, y in zip(found, known, strict=True)) / exact(_tensors.ONE)


@theorem
def sums_over_points_give_known_integrals():
    """Overlaps of s, p, and d functions on two atoms: to 0.001, or 0.00003 with more points."""
    # 194 points on each ball, in place of 110.
    fine = _largest_error(Grid(_table, angles=194))
    return _largest_error(_grid) < exact("0.001") and fine < exact("0.00003")


@theorem
def mirrors_save_points_and_change_nothing():
    """The two atoms look the same from both sides of a plane, so half of the points will do."""
    whole = Grid(_table, mirrors=False)

    # Both nuclei lie at x = 0, so the plane x = 0 is a mirror. Points in the
    # plane itself are kept, so a bit more than half are left.
    return (
        _grid.flipped == [0]
        and len(_grid.points) < exact("0.6") * len(whole.points)
        and abs(_largest_error(whole) - _largest_error(_grid)) < exact("1e-12")
    )


@theorem
def slopes_are_how_values_change():
    """For every function, between points a thousandth of a Bohr radius apart."""
    # Every 97th point within 3 Bohr radii of the origin, to keep this quick.
    near = [k for k, p in enumerate(_grid.points) if sum(x * x for x in p) < 9 * _ONE**2][::97]
    n, width = _grid.values.sizes
    step = _ONE // 1000
    start = list(_grid.points)

    # Move each point a step forward and a step back along each axis, and
    # work the functions out again there.
    for axis in range(3):
        sides = []
        for sign in (1, -1):
            moved = Grid.__new__(Grid)
            moved.integrals = _table
            moved.points = [
                tuple(x + sign * step * (k == axis) for k, x in enumerate(start[p])) for p in near
            ]
            moved.weights = [_ONE] * len(near)
            moved._fill(near)
            sides.append(moved.values.entries)

        # The change over two steps, times 500, is the change per Bohr radius;
        # it must match the slope to 10^-4.
        for i in range(n):
            for place, p in enumerate(near):
                up, down = (side[i * len(near) + place] for side in sides)
                known = _grid.slopes[axis][i * width + p]
                if abs((up - down) * 500 - known) > _tensors.ONE // 10**4:
                    return False
    return True
