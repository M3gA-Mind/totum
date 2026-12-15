"""How molecules of any shape swing, one symmetry at a time.

`molecule_vibrations` swings molecules with one central atom. Here the nuclei may be joined in any
way: a chain such as acetylene, or two centres such as ethylene. The idea is the same. Move each
nucleus a little from where it rests, solve the electrons of `molecular_orbitals` again, and the
rise of the energy says how the nuclei push. Any small motion is then a sum of steady swings, and
each has a speed of its own.

Three things are done here that `molecule_vibrations` does not do.

- The swings come from a table, the Hessian, and its eigenvalues are found with a bound that holds:
  by Sylvester's law of inertia, the count of negative pivots of `H - x M` is the number of
  eigenvalues under `x`, whatever the rounding (as `levels_below` of `matrices` does for one
  matrix, here for the pair of stiffness `H` and masses `M`). So no eigenvalue is a guess. The bound
  is on the table that was found, not on the table that nature has, since the table comes from
  nudges of 0.02 Bohr radii: see below.
- The count is proved and not assumed. Moving or turning the molecule as a whole costs nothing, and
  a molecule of N nuclei has 3N - 6 swings, or 3N - 5 if it is straight, as turning around its own
  line moves no nucleus. Here the six (or five) motions are written down exactly, taken out of the
  table, and what is left is counted.
- Every swing has a symmetry, and it is not guessed from the numbers. The turns and mirrors that
  carry the nuclei onto each other are found. A swing either keeps or flips under each. The table
  is cut into blocks, one for each way to do that, and each block is solved by itself. So the
  symmetry of a swing is a fact about the block it came from. Two swings of different blocks may
  have the same speed (the two bends of a straight molecule do), and they still stay apart.

The shape has to rest where the electrons push no nucleus. `at_rest` finds that. A molecule has to
be put in its axes: the symmetry found is only that of turns by half a round about x, y, or z, of
mirrors across the planes between them, and of the point where they meet. For a molecule of one
axis, that is z. Formaldehyde has its plane in y and z, and ethylene has its bond along z and its
plane in y and z.

With few orbitals, bonds are too stiff, and swings come out 10 to 28% too fast, and the bends of
straight molecules 34 to 55%: see the theorems at the end. With `orbitals="rich"` (more orbitals),
hydrogen cyanide, tried once in December 2026 and taking about 6 minutes on a busy machine, swings
at 890 (twice), 2438, and 3680 waves per centimetre, where few orbitals give 952, 2541, and 3918,
and the measured fundamentals are 712, 2089, and 3312: 25, 17, and 11% too fast.

These are harmonic swings, those of small motions, and the measured numbers are fundamentals, the
real swings, which are wide. A wide swing is slower, as in `molecule_vibrations`. The gap between
the two was not measured here for these molecules: the one table of harmonic values that was read
(NIST CCCBDB, for hydrogen cyanide) has a harmonic bend equal to the fundamental and a harmonic
stretch of the CN bond below its fundamental, which no anharmonicity of a stretch explains, so it
is not used. So only the sign and the size of the whole gap to the fundamentals are claimed,
and how much of it is anharmonicity is not.

Hessians come from nudges of 0.02 Bohr radii, and no check was made with other nudges here; for
water `molecule_vibrations` found 4 waves per centimetre of change with 0.04 or 0.005. A cited force
field (the method of Wilson, Decius, and Cross) was not needed: ethylene takes about 2 minutes.

Lengths are in Bohr radii, energies in hartrees, and masses in electron masses, unless an answer
has a unit.
"""

from functools import cache as _cache

from totum.units import middle

# Other programs of the library that this one builds on.
_constants = use("constants")
_counting = use("counting")
_isotopes = use("isotopes")
_orbitals = use("molecular_orbitals")
_vibrations = use("molecule_vibrations")

# The mass of an electron, the unit of mass here, and hbar over a hartree, the unit of time.
_electron = use("particles").electron.mass
_moment = _constants.reduced_planck / _orbitals.hartree

# How far a nucleus is moved to feel the push, and how close to rest the molecule has to be: no
# nucleus is pushed with more than this many hartrees per Bohr radius.
_NUDGE, _PUSH = exact("0.02"), exact("0.0005")

# One wave per centimetre, the unit of the numbers below.
_per_centimetre = quantity("100 m^-1")

# How near, in Bohr radii, a nucleus has to land to count as the place of another.
_ALIKE = exact("0.1")

# The turns and mirrors that a molecule may be given, as the sign they put on (x, y, z), in the
# order of the usual character table of the group of a plank (D2h): nothing, a half turn about z,
# y, and x, the point between, and mirrors across xy, xz, and yz.
_OPERATIONS = {
    "E": (1, 1, 1),
    "C2(z)": (-1, -1, 1),
    "C2(y)": (-1, 1, -1),
    "C2(x)": (1, -1, -1),
    "i": (-1, -1, -1),
    "s(xy)": (1, 1, -1),
    "s(xz)": (1, -1, 1),
    "s(yz)": (-1, 1, 1),
}

# What each way to keep or flip is called, by the signs it puts on the operations above, for the
# plank group D2h and for the group C2v of a molecule with its axis along z. Both are as in Cotton,
# Chemical Applications of Group Theory, with the plane of C2v in y and z.
_NAMES = {
    ("E", "C2(z)", "C2(y)", "C2(x)", "i", "s(xy)", "s(xz)", "s(yz)"): {
        (1, 1, 1, 1, 1, 1, 1, 1): "Ag",
        (1, 1, -1, -1, 1, 1, -1, -1): "B1g",
        (1, -1, 1, -1, 1, -1, 1, -1): "B2g",
        (1, -1, -1, 1, 1, -1, -1, 1): "B3g",
        (1, 1, 1, 1, -1, -1, -1, -1): "Au",
        (1, 1, -1, -1, -1, -1, 1, 1): "B1u",
        (1, -1, 1, -1, -1, 1, -1, 1): "B2u",
        (1, -1, -1, 1, -1, 1, 1, -1): "B3u",
    },
    ("E", "C2(z)", "s(xz)", "s(yz)"): {
        (1, 1, 1, 1): "A1",
        (1, 1, -1, -1): "A2",
        (1, -1, 1, -1): "B1",
        (1, -1, -1, 1): "B2",
    },
}


def _near(x):
    """A number as a short fraction. Where the nuclei are tried is ours to choose."""
    plain = x.value if isinstance(x, Quantity) else x
    return exact(round(plain * 10**12)) / 10**12


def _energy(atoms, places, charge, orbitals):
    """The energy of the electrons with the nuclei held at these places, in hartrees."""
    pairs = list(zip(atoms, places, strict=True))
    return _orbitals.Molecule(pairs, charge=charge, rich=orbitals == "rich").energy.value


def _kinds(atoms, orbitals):
    """The elements and the masses of the nuclei, in electron masses, from pairs such as `(H, 1)`.

    The mass of a nucleus is that of its atom less its electrons.
    """
    if orbitals not in ("few", "rich"):
        raise ChemError(f"`orbitals` is one of few or rich, and not {orbitals!r}")
    if len(atoms) < 2:
        raise ChemError("a molecule needs at least two atoms; see `waves` of `moving_nuclei`")
    for atom in atoms:
        if not (isinstance(atom, tuple) and len(atom) == 2 and isinstance(atom[0], type(H))):
            raise ChemError(
                "write each atom as a pair of an element and its mass number, such as (H, 1)"
            )
    found = [_isotopes.isotope(*atom) for atom in atoms]
    return (
        [atom for atom, _ in atoms],
        [_near(i.mass / _electron - i.protons) for i in found],
    )


# Exact arithmetic on tables of fractions, kept to what is needed here.


def _product_of(a, b):
    """The matrix product of two tables."""
    return [
        [sum(x * y for x, y in zip(row, col, strict=True)) for col in zip(*b, strict=True)]
        for row in a
    ]


def _turned(a):
    """The table turned about its diagonal."""
    return [list(row) for row in zip(*a, strict=True)]


def _echelon(rows):
    """The rows cut to a staircase, by exact elimination, with the columns that hold the steps."""
    rows, steps, top = [list(row) for row in rows], [], 0
    for column in range(len(rows[0]) if rows else 0):
        found = next((k for k in range(top, len(rows)) if rows[k][column] != 0), None)
        if found is None:
            continue
        rows[top], rows[found] = rows[found], rows[top]
        rows[top] = [x / rows[top][column] for x in rows[top]]
        for k in range(len(rows)):
            if k != top and rows[k][column] != 0:
                factor = rows[k][column]
                rows[k] = [x - factor * y for x, y in zip(rows[k], rows[top], strict=True)]
        steps.append(column)
        top += 1
    return rows[:top], steps


def _independent(vectors):
    """The vectors, less any that are sums of the ones before it, and so how many are alone."""
    kept = []
    for vector in vectors:
        _, steps = _echelon([*kept, vector])
        if len(steps) > len(kept):
            kept.append(vector)
    return kept


def _null_space(rows, size):
    """Independent vectors that every row sends to zero."""
    if not rows:
        return [[exact(int(i == j)) for j in range(size)] for i in range(size)]
    reduced, steps = _echelon(rows)
    free = [c for c in range(size) if c not in steps]
    found = []
    for column in free:
        vector = [exact(0)] * size
        vector[column] = exact(1)
        for row, step in zip(reduced, steps, strict=True):
            vector[step] = -row[column]
        found.append(vector)
    return found


def _solve(a, b):
    """The vector x with a x = b, for a table with no zero determinant."""
    size = len(b)
    rows, steps = _echelon([[*row, y] for row, y in zip(a, b, strict=True)])
    if steps != list(range(size)):
        raise ChemError("the table of pushes has no inverse, so no step to rest can be found")
    return [row[-1] for row in rows]


# Which nuclei can be put in each other's place by a turn or a mirror.


def _symmetry(kinds, masses, places):
    """What turns and mirrors carry the nuclei onto nuclei of the same kind, and where each goes.

    A pair of its name and the way it moves each nucleus, for every operation of `_OPERATIONS`
    that does so, and the same list of names for naming what is left.
    """
    kept = {}
    for name, signs in _OPERATIONS.items():
        goes = []
        for place in places:
            turned = [s * x for s, x in zip(signs, place, strict=True)]
            near = [
                b
                for b, other in enumerate(places)
                if (kinds[b], masses[b]) == (kinds[len(goes)], masses[len(goes)])
                and all(abs(x - y) < _ALIKE for x, y in zip(turned, other, strict=True))
            ]
            if len(near) != 1:
                break
            goes.append(near[0])
        if len(goes) == len(places) and len(set(goes)) == len(goes):
            kept[name] = (signs, goes)
    return kept


def _group(operations):
    """The group by its names, in the usual order, or an answer that it is none we can name."""
    names = tuple(name for name in _OPERATIONS if name in operations)
    if names not in _NAMES:
        raise ChemError(
            f"the turns and mirrors of this molecule are {', '.join(names)}, and only the group of "
            "a plank (all eight) or of one axis along z (E, C2(z), s(xz), s(yz)) can be named; "
            "put the molecule in its axes, with the axis of a half turn along z"
        )
    return names


def _as_matrix(signs, goes, count):
    """The table that sends a motion of each nucleus to what this operation makes of it."""
    size = 3 * count
    table = [[exact(0)] * size for _ in range(size)]
    for a, b in enumerate(goes):
        for k in range(3):
            table[3 * b + k][3 * a + k] = exact(signs[k])
    return table


def _level(places, operations):
    """The places, changed to the nearest ones that each operation exactly carries to another."""
    names = tuple(operations)
    count = len(places)
    out = []
    for a in range(count):
        total = [exact(0)] * 3
        for name in names:
            signs, goes = operations[name]
            total = [t + s * x for t, s, x in zip(total, signs, places[goes[a]], strict=True)]
        out.append(tuple(_near(t / len(names)) for t in total))
    return out


def _centred(places, masses):
    """The places with the centre of mass at the origin, moved only along axes that stay put."""
    total = sum(masses)
    centre = [
        sum(m * place[k] for m, place in zip(masses, places, strict=True)) / total for k in range(3)
    ]
    return [tuple(_near(x - c) for x, c in zip(place, centre, strict=True)) for place in places]


# The slopes and the curvature of the energy.


def _felt(atoms, places, charge, orbitals, hessian=True):
    """The slope of the energy for each number of each nucleus, and the table of how slopes change.

    Nucleus 0 stays put: moving all nuclei together costs nothing, so its slopes and its rows of the
    table are minus the sums of the others'. What is found for the others is a central difference
    of nudges of `_NUDGE`, and how slopes change is (up + down - 2 level) over the nudge squared for
    one number, and for two, what moving both at once adds to moving each alone.
    """
    count = len(atoms)
    free = [(a, k) for a in range(1, count) for k in range(3)]

    def at(*moves):
        """The energy with each named number nudged one way (1) or the other (-1)."""
        moved = [list(place) for place in places]
        for (a, k), way in moves:
            moved[a][k] += way * _NUDGE
        return _energy(atoms, moved, charge, orbitals)

    up, down = ([at((one, way)) for one in free] for way in (1, -1))
    slopes = [(x - y) / (2 * _NUDGE) for x, y in zip(up, down, strict=True)]
    whole_slopes = [-sum(slopes[k::3]) for k in range(3)] + slopes
    if not hessian:
        return whole_slopes, None

    level = at()
    size = range(len(free))
    table = [[exact(0)] * len(free) for _ in size]
    for i in size:
        table[i][i] = (up[i] + down[i] - 2 * level) / _NUDGE**2
        for j in range(i):
            both = at((free[i], 1), (free[j], 1)) + at((free[i], -1), (free[j], -1))
            alone = up[i] + down[i] + up[j] + down[j] - 2 * level
            table[i][j] = table[j][i] = (both - alone) / (2 * _NUDGE**2)
    rows = [[-sum(row[k::3]) for k in range(3)] + row for row in table]
    top = [[-sum(column) for column in zip(*rows[k::3], strict=True)] for k in range(3)]
    return whole_slopes, [[_near(x) for x in row] for row in top + rows]


def _external(places):
    """The motions that move or turn the molecule as a whole, about the origin.

    Three slides, and three turns, as lists of numbers: one for each direction of each nucleus.
    With the centre of mass at the origin, a slide and a turn never mix. Turns about a straight
    molecule's line are no motion, so only independent ones are kept: six, or five for a straight
    molecule.
    """
    count, found = len(places), []
    for k in range(3):
        found.append([exact(int(i % 3 == k)) for i in range(3 * count)])
    for k in range(3):
        one, two = (k + 1) % 3, (k + 2) % 3
        turn = [exact(0)] * (3 * count)
        for a, place in enumerate(places):
            # Turning about axis k moves a nucleus by (axis) x (place).
            turn[3 * a + one] = -place[two]
            turn[3 * a + two] = place[one]
        found.append(turn)
    return _independent(found)


# Finding rest.


def _outside(places):
    """The table that takes slides and turns out of a motion, leaving the change of shape."""
    moves = _external(places)
    gram = [[sum(x * y for x, y in zip(u, v, strict=True)) for v in moves] for u in moves]
    inverse = [
        _solve(gram, [exact(int(a == b)) for a in range(len(moves))]) for b in range(len(moves))
    ]
    size = 3 * len(places)
    return [
        [
            exact(int(i == j))
            - sum(
                moves[a][i] * inverse[a][b] * moves[b][j]
                for a in range(len(moves))
                for b in range(len(moves))
            )
            for j in range(size)
        ]
        for i in range(size)
    ]


def _step_to_rest(places, slopes, table):
    """How each number must change so that the slopes vanish, if the table were the whole story.

    Slides and turns cost nothing, so the table has no say in them. They are taken out of the
    table and of the slopes, and given a stiffness of 1, which only makes the table invertible.
    """
    out = _outside(places)
    size = len(out)
    curved = _product_of(out, _product_of(table, out))
    stiff = [
        [x + (exact(int(i == j)) - out[i][j]) for j, x in enumerate(row)]
        for i, row in enumerate(curved)
    ]
    push = [sum(out[i][j] * slopes[j] for j in range(size)) for i in range(size)]
    return _solve(stiff, [-x for x in push])


def _symmetric_table(table, operations, count):
    """The table averaged over the operations, so that what nature would have equal is equal."""
    total = [[exact(0)] * (3 * count) for _ in range(3 * count)]
    for signs, goes in operations.values():
        r = _as_matrix(signs, goes, count)
        mid = _product_of(_turned(r), _product_of(table, r))
        total = [
            [x + y for x, y in zip(a, b, strict=True)] for a, b in zip(total, mid, strict=True)
        ]
    return [[_near(x / len(operations)) for x in row] for row in total]


def _flat(places):
    """Every number of every place, in one list."""
    return [x for place in places for x in place]


def _moved(places, step):
    """The places, each number moved by its part of the step."""
    return [
        tuple(_near(x + step[3 * a + k]) for k, x in enumerate(place))
        for a, place in enumerate(places)
    ]


def _checked(atoms, places, orbitals):
    """The places as exact numbers, and the elements and masses, or a refusal."""
    kinds, masses = _kinds(atoms, orbitals)
    if len(places) != len(atoms) or any(len(place) != 3 for place in places):
        raise ChemError("give one place (x, y, z) for each atom")
    return kinds, masses, [tuple(_near(exact(x)) for x in place) for place in places]


def at_rest(atoms, places, charge=0, orbitals="few"):
    """Let the nuclei be pushed by their electrons until nothing pushes them. It gives their places.

    `atoms` is a list of pairs of an element and its mass number, such as `(C, 12)`, and `places` a
    place in Bohr radii for each, from where they begin. Each step solves the table of pushes for
    the first round and then keeps it, as the slopes change little near rest. It stops when no
    nucleus is pushed by 0.0005 hartrees per Bohr radius or more. Turns and mirrors that the start
    has are kept in every step. Eight steps are tried.
    """
    kinds, masses, places = _checked(atoms, places, orbitals)
    operations = _symmetry(kinds, masses, places)
    table = None
    for _ in range(8):
        slopes, found = _felt(kinds, places, charge, orbitals, hessian=table is None)
        table = table or found
        if max(abs(x) for x in slopes) < _PUSH:
            return places
        step = _step_to_rest(places, slopes, table)
        places = _centred(_level(_moved(places, step), operations), masses)
    raise ChemError(
        "these nuclei did not come to rest in 8 steps; give places nearer to where they rest"
    )


def _below(h, m, x):
    """How many eigenvalues of the pair of tables `h` and `m` lie below `x`, or `None`.

    The eigenvalues are the speeds squared. By Sylvester's law of inertia, take `x m` off `h` and
    eliminate row by row: there is one negative pivot for each eigenvalue under `x`. A pivot that is
    zero has no sign, and then `x` itself is an eigenvalue of one of the corners.
    """
    rows = [[a - x * b for a, b in zip(r, s, strict=True)] for r, s in zip(h, m, strict=True)]
    negative = 0
    for k, pivot_row in enumerate(rows):
        pivot = pivot_row[k]
        if pivot == 0:
            return None
        negative += pivot < 0
        for row in rows[k + 1 :]:
            if row[k] != 0:
                factor = row[k] / pivot
                for j in range(k + 1, len(rows)):
                    row[j] = row[j] - factor * pivot_row[j]
    return negative


def _counted(h, m, x):
    """The count of eigenvalues under `x`, moving `x` a little up if a corner has it."""
    nudge = abs(x) / 2**40 or exact(1) / 2**80
    for k in range(40):
        found = _below(h, m, x + k * nudge)
        if found is not None:
            return x + k * nudge, found
    raise ChemError("no value near this one could be told apart from an eigenvalue of a corner")


def _only_swings(h, m):
    """Refuse a table that has a way to fall: it has an eigenvalue under zero, or zero itself."""
    if _counted(h, m, exact(0))[1] != 0:
        raise ChemError(
            "these nuclei rest on a ridge, and would roll off it instead of swinging; the energy "
            "falls in some way that is no slide or turn"
        )


def _eigenvalue(h, m, index, high):
    """The eigenvalue with this number, from 0 up, as a range that holds it, from 0 to `high`.

    Each step halves the range and is certain, because the counting is exact. It stops when the
    range
    is a millionth of its lower end.
    """
    low = exact(0)
    for _ in range(300):
        if high - low < low / 10**6:
            break
        middle_, count = _counted(h, m, (low + high) / 2)
        if count > index:
            high = middle_
        else:
            low = middle_
    return low, high


class Mode:
    """One steady swing: its symmetry, and its speed as waves per length, with bounds.

    `low` and `high` hold the speed for sure, for the table of pushes that was found, and
    `wavenumber` is the middle of them. They say nothing of the error of the table, which comes from
    nudging nuclei by 0.02 Bohr radii: see `Analysis.noise`.
    """

    def __init__(self, species, low, high):
        """Keep the symmetry and the range of the eigenvalue, which is the speed squared."""
        self.species, self.low, self.high = species, low, high
        self.wavenumber = middle(self._waves((low + high) / 2))
        self.least, self.most = middle(self._waves(low)), middle(self._waves(high))

    @staticmethod
    def _waves(stiffness):
        """A stiffness is a speed squared; over 2 pi c and a unit of time, waves per length."""
        return sqrt(stiffness) / _moment / (2 * pi * _constants.speed_of_light)

    def __repr__(self):
        """The symmetry and the swing, in waves per centimetre."""
        return f"{self.species} {float((self.wavenumber / _per_centimetre).value):.0f}"


class Analysis:
    """The swings of a molecule at rest, and what was checked to find them.

    `modes` lists them by symmetry and then slowest first. `slides` is how many motions move or turn
    the molecule as a whole (6, or 5 if it is straight). `noise` is the largest change, in hartrees
    per Bohr radius squared, that making the table obey the symmetry made to it, and so a sign of
    the error of the nudges. `leak` is the cost of the fastest turn, over the cost of the slowest
    swing: it would be 0 at an exact place of rest.
    """

    def __init__(self, modes, slides, group, noise, leak, count):
        """Keep what was found."""
        self.modes, self.slides, self.group = modes, slides, group
        self.noise, self.leak, self.count = noise, leak, count


def analyse(atoms, places, charge=0, orbitals="few"):
    """The steady swings of the molecule whose nuclei are at these places, and their symmetries.

    The places must be a place of rest, from `at_rest`, in the axes described above. The electrons
    are solved with every nucleus but the first moved in turn, the table of pushes is made to obey
    the turns and mirrors of the molecule, and slides and turns of the whole are taken out exactly.
    The rest is cut into blocks by symmetry, and the eigenvalues of each are found with a bound.
    """
    _counting.no_truth_values(charge=charge)
    # The answer is remembered for each molecule, and a cache can only hold tuples.
    return _analysed(
        tuple(tuple(atom) if isinstance(atom, list) else atom for atom in atoms),
        tuple(tuple(place) for place in places),
        charge,
        orbitals,
    )


@_cache
def _analysed(atoms, places, charge, orbitals, /):
    """The same, for a case that is complete, so that it can be remembered."""
    kinds, masses, places = _checked(atoms, places, orbitals)
    count = len(kinds)
    operations = _symmetry(kinds, masses, places)
    names = _group(operations)
    places = _centred(_level(places, operations), masses)

    slopes, table = _felt(kinds, places, charge, orbitals)
    if max(abs(x) for x in slopes) >= _PUSH:
        raise ChemError(
            "these nuclei are not at rest, as the electrons push one by 0.0005 hartrees per Bohr "
            "radius or more; use `at_rest` to find where they rest"
        )
    level = _symmetric_table(table, operations, count)
    noise = max(
        abs(x - y) for r, s in zip(table, level, strict=True) for x, y in zip(r, s, strict=True)
    )

    weights = [masses[i // 3] for i in range(3 * count)]
    external = _external(places)

    # The motions of one symmetry are the image of the projector made from the operations, which
    # keep what the signs of that symmetry keep and send the rest to zero.
    size, modes = 3 * count, []
    matrices = [_as_matrix(*operations[n], count) for n in names]
    for signs, name in _NAMES[names].items():
        projector = [
            [
                sum(c * r[i][j] for c, r in zip(signs, matrices, strict=True)) / len(names)
                for j in range(size)
            ]
            for i in range(size)
        ]
        basis = _independent(_turned(projector))
        # Inside it, leave out what is a slide or a turn: no weight times the motion, along any of
        # them, adds up to anything.
        rows = [
            [sum(e[i] * w * b[i] for i, w in enumerate(weights)) for b in basis] for e in external
        ]
        inside = [
            [sum(c * b[i] for c, b in zip(way, basis, strict=True)) for i in range(size)]
            for way in _null_space(rows, len(basis))
        ]
        if not inside:
            continue
        h = [
            [
                sum(u[i] * level[i][j] * v[j] for i in range(size) for j in range(size))
                for v in inside
            ]
            for u in inside
        ]
        m = [[sum(u[i] * weights[i] * v[i] for i in range(size)) for v in inside] for u in inside]
        h = [[_near(x) for x in row] for row in h]
        high = sum(abs(x) for row in h for x in row) / min(masses) + 1
        for index in range(len(inside)):
            if index == 0:
                _only_swings(h, m)
            low_, high_ = _eigenvalue(h, m, index, high)
            modes.append(Mode(name, low_, high_))

    # How much of the cost of the fastest turn is left over, against the slowest swing.
    cost = max(
        sum(e[i] * level[i][j] * e[j] for i in range(size) for j in range(size))
        / sum(w * x * x for w, x in zip(weights, e, strict=True))
        for e in external[3:]
    )
    least = min(mode.low for mode in modes)
    return Analysis(modes, len(external), names, noise, cost / least, count)


def swings(atoms, places, charge=0, orbitals="few"):
    """How fast a molecule at rest swings in each way, as waves of light per length.

    Each swing is a `Mode`: `swings(atoms, places)` lists them by symmetry, slowest first.
    """
    return analyse(atoms, places, charge, orbitals).modes


# Four molecules that `molecule_vibrations` cannot swing, as none has one centre with all the rest
# around it: the atoms, where they rest with few orbitals (found by `at_rest` and kept to four
# places), and the measured fundamentals by symmetry. The axes are as described above, so that the
# names agree with those of the source.
#
# The fundamentals are in waves per centimetre, from NIST CCCBDB, release 22, experimental
# vibrational frequencies: acetylene from Shimanouchi's tables, ethylene from Van/Wri 1972,
# formaldehyde from Nakanaga, Kondo, and Saeki, J. Chem. Phys. 76, 3860 (1982), and hydrogen
# cyanide from Herzberg (1945). The page states no error for them. One in the last digit is an
# assumption, and not from the source. A Pi swing of a straight molecule counts once for each of
# its two symmetries, as they are the same swing.
_CCCBDB = "NIST CCCBDB, release 22"


def _fundamentals(**by_symmetry):
    """The measured fundamentals, as quantities that give the source, for each symmetry."""
    return {
        name: [measured(f"{text}(1)", _CCCBDB) for text in texts.split()]
        for name, texts in by_symmetry.items()
    }


_MOLECULES = {
    "hydrogen cyanide": (
        ((H, 1), (C, 12), (N, 14)),
        ((0, 0, exact("-3.0761")), (0, 0, exact("-1.0542")), (0, 0, exact("1.1248"))),
        _fundamentals(A1="2089 3312", B1="712", B2="712"),
    ),
    "acetylene": (
        ((H, 1), (C, 12), (C, 12), (H, 1)),
        tuple((0, 0, exact(z)) for z in ("-3.1175", "-1.1040", "1.1040", "3.1175")),
        _fundamentals(Ag="1974 3374", B1u="3289", B2g="612", B3g="612", B2u="730", B3u="730"),
    ),
    "formaldehyde": (
        ((C, 12), (O, 16), (H, 1), (H, 1)),
        (
            (0, 0, exact("-1.1500")),
            (0, 0, exact("1.1494")),
            (0, exact("1.7509"), exact("-2.2754")),
            (0, exact("-1.7509"), exact("-2.2754")),
        ),
        _fundamentals(A1="1500 1746 2782", B1="1167", B2="1249 2843"),
    ),
    "ethylene": (
        ((C, 12), (C, 12), (H, 1), (H, 1), (H, 1), (H, 1)),
        (
            (0, 0, exact("1.2340")),
            (0, 0, exact("-1.2340")),
            (0, exact("1.7308"), exact("2.3227")),
            (0, exact("-1.7308"), exact("2.3227")),
            (0, exact("1.7308"), exact("-2.3227")),
            (0, exact("-1.7308"), exact("-2.3227")),
        ),
        _fundamentals(
            Ag="1342 1623 3026",
            Au="1023",
            B1u="1444 2989",
            B2g="940",
            B2u="826 3105",
            B3g="1217 3086",
            B3u="949",
        ),
    ),
}


def _found(name):
    """The swings found for one of the four molecules, which are remembered."""
    atoms, places, _ = _MOLECULES[name]
    return analyse(atoms, places)


def _against_measurements(name):
    """Each swing found over the measured fundamental of its symmetry, with the symmetry."""
    _, _, seen = _MOLECULES[name]
    modes = _found(name).modes
    pairs = []
    for species, fundamentals in seen.items():
        found = sorted((m for m in modes if m.species == species), key=lambda m: m.low)
        if len(found) != len(fundamentals):
            return None
        pairs += [
            (species, mode.wavenumber / _per_centimetre / fundamental)
            for mode, fundamental in zip(
                found, sorted(fundamentals, key=lambda q: q.value), strict=True
            )
        ]
    return pairs


@theorem
def a_molecule_of_n_nuclei_has_3n_minus_6_swings_or_3n_minus_5_if_it_is_straight():
    """The count is not put in. Slides and turns are written down exactly and taken out.

    What is left, symmetry by symmetry, is counted. Hydrogen cyanide and acetylene are straight,
    and have 4 and 7 swings, with 5 slides and turns. Formaldehyde and ethylene bend, and have 6 and
    12, with 6.
    """
    counts = {
        name: (len(_found(name).modes), _found(name).slides, len(atoms))
        for name, (atoms, _, _) in _MOLECULES.items()
    }
    straight = {"hydrogen cyanide", "acetylene"}
    return all(
        modes == 3 * n - (5 if name in straight else 6) and slides == (5 if name in straight else 6)
        for name, (modes, slides, n) in counts.items()
    )


@theorem
def only_a_straight_molecule_has_one_turn_that_moves_no_nucleus():
    """Without any electrons: three points on a line leave 5 independent slides and turns, and
    three that are not leave 6. So the 3N - 5 and the 3N - 6 are a fact about places."""
    line = [(0, 0, exact(z)) for z in ("-2", "1", "3")]
    bent = [(0, 0, exact("-2")), (0, 0, exact("1")), (exact("1.5"), 0, exact("2"))]
    flat = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)]
    return [len(_external(places)) for places in (line, bent, flat)] == [
        5,
        6,
        6,
    ]


@theorem
def every_swing_has_the_symmetry_that_was_measured():
    """The blocks of the table give the same number of swings in each symmetry as the spectra do.

    That includes the two bends of a straight molecule, which are one swing in two directions and
    are in two blocks. Ethylene has 3 Ag, 1 Au, 2 B1u, 1 B2g, 2 B2u, 2 B3g, and 1 B3u.
    """
    return all(
        sorted(mode.species for mode in _found(name).modes)
        == sorted(species for species, fundamentals in seen.items() for _ in fundamentals)
        for name, (_, _, seen) in _MOLECULES.items()
    )


@theorem
def every_swing_is_5_to_60_percent_too_fast_and_bends_of_straight_molecules_are_the_worst():
    """With few orbitals the electrons hold the nuclei too stiffly, as for two atoms.

    Each swing found, over the measured fundamental of the same symmetry and in the same order,
    is 1.05 to 1.6 for all 29, and 1.3 to 1.6 for the three bends of straight molecules. The
    rest are 1.10 to 1.28. The limits are the round numbers just outside what was found. Part of
    the gap is that real swings are wide, and slower than the small ones here, by a few percent.
    The numbers cannot tell how much, as the minimal orbitals are 10 to 50% off by themselves.
    """
    bends = {"B1", "B2", "B2g", "B3g", "B2u", "B3u"}
    straight = ("hydrogen cyanide", "acetylene")
    every = []
    for name in _MOLECULES:
        pairs = _against_measurements(name)
        if pairs is None:
            return False
        every += [(species in bends and name in straight, ratio) for species, ratio in pairs]
    return (
        len(every) == 29
        and all(exact("1.05") < ratio < exact("1.6") for _, ratio in every)
        and all(exact("1.3") < ratio for bend, ratio in every if bend)
        and all(ratio < exact("1.3") for bend, ratio in every if not bend)
    )


@theorem
def eigenvalues_lie_where_the_counting_says_and_the_ranges_are_narrow():
    """A pair of tables whose eigenvalues are known, and then every swing found.

    Stiffness 2 and 8 over masses 1 and 2 have eigenvalues 2 and 4. Their ranges must hold both.
    For the swings, the range of each eigenvalue is under a millionth wide of its own size.
    """
    h = [[exact(2), exact(0)], [exact(0), exact(8)]]
    m = [[exact(1), exact(0)], [exact(0), exact(2)]]
    one, other = _eigenvalue(h, m, 0, exact(10)), _eigenvalue(h, m, 1, exact(10))
    return (
        one[0] <= 2 <= one[1]
        and other[0] <= 4 <= other[1]
        and all(
            (mode.high - mode.low) / mode.low < exact("1e-6")
            for name in _MOLECULES
            for mode in _found(name).modes
        )
    )


@theorem
def turning_costs_under_1_percent_of_the_slowest_swing():
    """Slides cost nothing, and turns cost nothing at a place of rest. Here rest is found to 0.0005.

    So a turn costs a little. It is at most 0.11% of the slowest swing in these molecules
    (ethylene), and the limit is the next round number. It does not matter for the swings, since
    slides and turns are taken out exactly, and not found from the numbers.
    """
    return all(_found(name).leak < exact("0.01") for name in _MOLECULES)


@theorem
def the_table_obeys_the_symmetry_to_within_0_3_percent_of_its_largest_entry():
    """Nudges of 0.02 and a molecule that rests only to within 0.0005 break the symmetry a little.

    Making the table obey it moves no entry by more than 0.0015 hartrees per Bohr radius squared
    (acetylene) where the largest is about 1, so the limit is 0.003. This is a sign of the error of
    the table, and not a bound on it.
    """
    return all(_found(name).noise < exact("0.003") for name in _MOLECULES)


@theorem
def the_two_bends_of_a_straight_molecule_agree_though_they_are_solved_apart():
    """Pi swings come in two directions, and here each direction is a block of its own.

    Nothing makes their eigenvalues equal, except that the molecule is round. So the agreement
    is a check of the table, not an assumption of the solver.
    """
    modes = _found("acetylene").modes
    pairs = (("B2g", "B3g"), ("B2u", "B3u"))
    return all(
        abs(
            next(m.wavenumber for m in modes if m.species == a)
            / next(m.wavenumber for m in modes if m.species == b)
            - 1
        )
        < exact("0.005")
        for a, b in pairs
    )


@theorem
def a_place_of_rest_found_from_a_rough_start_is_the_place_given_above():
    """Hydrogen cyanide, started 0.1 to 0.2 Bohr radii off on both bonds, rests where kept."""
    atoms, kept, _ = _MOLECULES["hydrogen cyanide"]
    start = [(0, 0, exact("-3.2")), (0, 0, exact("-1.1")), (0, 0, exact("1.0"))]
    found = at_rest(atoms, start)
    # The bonds, not the places, since the whole molecule may sit anywhere along its line.
    lengths = [abs(found[i + 1][2] - found[i][2]) for i in range(2)]
    ours = [abs(kept[i + 1][2] - kept[i][2]) for i in range(2)]
    return all(abs(x - y) < exact("0.002") for x, y in zip(lengths, ours, strict=True))


# Water of light hydrogen, as `molecule_vibrations` writes it.
_WATER = (O, 16), ((H, 1), (H, 1))


@theorem
def water_swings_as_in_molecule_vibrations_with_the_symmetries_of_a_bent_molecule():
    """A molecule with one centre is a case of both programs, and they find the same swings.

    `molecule_vibrations` moves the nuclei around the centre and has no symmetry; here the table is
    cut by it. Water has two swings of its own symmetry (A1) and one that is not (B2), in the plane
    of y and z. The two programs agree to 1%: they nudge by the same 0.02 and settle nuclei by
    their own steps.
    """
    atoms = ((O, 16), (H, 1), (H, 1))
    start = ((0, 0, 0), (0, exact("1.4"), exact("1.1")), (0, exact("-1.4"), exact("1.1")))
    found = analyse(atoms, at_rest(atoms, start))
    mine = sorted(found.modes, key=lambda mode: mode.low)
    theirs = _vibrations.swings(*_WATER)
    return [mode.species for mode in mine] == ["A1", "A1", "B2"] and all(
        abs(mode.wavenumber / speed - 1) < exact("0.01")
        for mode, speed in zip(mine, theirs, strict=True)
    )
