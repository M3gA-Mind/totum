"""Molecules that find their own shape, with nothing to hold them but electrons.

Put nuclei anywhere, and let their electrons push them until nothing pushes any more. Water comes
out bent, ammonia a low pyramid, and hydrogen cyanide straight. No angle goes in, and no rule about
bonds. `moving_nuclei` does the same for the length of one bond.

Chemists get nearly the same from counting. Groups of electrons around an atom keep as far apart
as they can, and n groups spread evenly have angles whose cosine is -1 / (n - 1). Here that formula
is compared with the nuclei that settle.

The electrons come from `molecular_orbitals`, with few orbitals for each atom. So lengths are good
to 6%, and the angles of water and ammonia come out 4.5 and 2.5 degrees too small. With more
orbitals they are within about 1 degree. The nuclei are followed only to where they rest, without
the swinging that quantum mechanics never lets stop.

They stop where the next step would be under 0.15 degrees. From three different starts, angles came
out within 0.1 degrees of each other for water and ammonia, and 0.3 for CH3+ and H3O+.

Lengths are in Bohr radii, energies in hartrees, and angles in degrees.
"""

from functools import cache as _cache

# Arc cosines and arc tangents, molecules drawn
# from their bonds, and the electrons that push.
_calculus = use("calculus")
_counting = use("counting")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")

# One degree, in radians.
_degree = pi / 180


def _near(x):
    """A number as a short fraction. Where the nuclei are tried is ours to choose."""
    plain = x.value if isinstance(x, Quantity) else x
    return exact(round(plain * 10**9)) / 10**9


def _direction(angle, turn):
    """One unit away from the centre, at this angle from the first bond, turned around it."""
    side = sin(angle * _degree)
    return side * cos(turn * _degree), side * sin(turn * _degree), cos(angle * _degree)


def placed(numbers):
    """The place of each neighbour, from its length, angle, and turn around the first bond.

    The first neighbour needs only a length, and the second no turn, since turning the molecule
    as a whole changes nothing.
    """
    first, *rest = numbers

    # The first lies along the axis; the second at an
    # angle and no turn; each other has all three.
    rows = [(first, 0, 0)]
    if rest:
        rows.append((rest[0], rest[1], 0))
    rows += [tuple(rest[k : k + 3]) for k in range(2, len(rest), 3)]

    # Each place is its length times a unit direction.
    return [tuple(_near(size * x) for x in _direction(*way)) for size, *way in rows]


# Where neighbours start: at uneven lengths, and at angles that no molecule here has.
_START = [
    (exact("1.9"),),
    (exact("2.1"), 95),
    (exact(2), 100, 105),
    (exact("2.2"), 85, 230),
]

# How far each number is moved to feel the push. Below that, nuclei count as settled.
# Each holds three: for a length, in Bohr radii,
# then for an angle and a turn, in degrees.
_NUDGES = (exact("0.001"), exact("0.05"), exact("0.05"))
_STILL = (exact("0.003"), exact("0.15"), exact("0.15"))
_LEAPS = (exact("0.3"), 15, 15)  # The furthest that one step may go.


def _times(table, numbers):
    """The table times the list of numbers:
    each row multiplied into it and summed.
    """
    return [sum((x * y for x, y in zip(row, numbers, strict=True)), exact(0)) for row in table]


def _learned(back, step, change):
    """A better guess of how far each push moves the nuclei, from what the last step did.

    It is the rule of Broyden, Fletcher, Goldfarb, and Shanno. `back` is the guess as a table, and
    `change` is how much the slopes changed over the step.
    """
    # How much the slopes changed along the step itself.
    along = sum(x * y for x, y in zip(step, change, strict=True))
    if along <= 0:
        return back  # The curve bends the wrong way here, and would teach nonsense.
    felt = _times(back, change)
    size = range(len(step))
    share = (1 + sum(x * y for x, y in zip(change, felt, strict=True)) / along) / along

    # Add what the step taught, and take out
    # what the old guess had wrong along it.
    return [
        [
            _near(
                back[i][j]
                + share * step[i] * step[j]
                - (felt[i] * step[j] + step[i] * felt[j]) / along
            )
            for j in size
        ]
        for i in size
    ]


def settled(centre, neighbours, charge=0, start=None):
    """Let the nuclei around a central one be pushed by the electrons until they rest.

    It gives the place of each neighbour. The push is found by moving each nucleus a little and
    solving the electrons again. All nuclei are free, so a symmetry in the result is found and not
    assumed. Two to four neighbours.

    `start` says where they begin, as in `_START`: a length for the first, a length and an angle
    for the second, and a turn around the first bond as well for the others.
    """
    # Refuse what cannot be settled, before any electrons are solved.
    if not 2 <= len(neighbours) <= len(_START):
        raise ChemError("an angle needs a central atom with two to four neighbours")
    if not isinstance(charge, int) or isinstance(charge, bool):
        raise ChemError(f"a charge is a whole number, and not {charge!r}")

    # Tuples, so that the remembered `_rested` can look the case up.
    rows = tuple(tuple(row) for row in (start or _START)[: len(neighbours)])
    if [len(row) for row in rows] != [len(row) for row in _START[: len(neighbours)]]:
        raise ChemError("a start needs 1 number for the first neighbour, 2, and then 3 for each")
    return _rested(centre, tuple(neighbours), charge, rows)


@_cache
def _rested(centre, neighbours, charge, start, /):
    """The same, for a case that is complete, so that it can be remembered."""
    # Every number in one list, with its kind
    # beside it: 0 a length, 1 an angle, 2 a turn.
    kinds = [k for row in start for k in range(len(row))]
    now = [exact(x) for row in start for x in row]

    def energy(numbers):
        """The energy of the electrons, in hartrees,
        with the neighbours at these numbers.
        """
        places = zip(neighbours, placed(numbers), strict=True)
        found = _orbitals.Molecule([(centre, (0, 0, 0)), *places], charge=charge).energy
        return found.value

    def nudged(i, way):
        """The energy with number `i` moved one
        nudge forward (way 1) or back (way -1).
        """
        moved = list(now)
        moved[i] += way * _NUDGES[kinds[i]]
        return energy(moved)

    # First feel both ways, which also tells how stiff each number is.
    level, slopes, bends = energy(now), [], []
    for i, kind in enumerate(kinds):
        forth, behind, nudge = nudged(i, 1), nudged(i, -1), _NUDGES[kind]
        slopes.append((forth - behind) / (2 * nudge))
        bends.append(abs(forth + behind - 2 * level) / nudge**2)

    # The first guess of how far a push moves
    # each number: one over its stiffness, alone.
    back = [
        [_near(1 / b) if i == j else exact(0) for j in range(len(now))] for i, b in enumerate(bends)
    ]
    for _ in range(40):
        # Step downhill as the guess says; stop once
        # no number would move more than `_STILL`.
        step = [-x for x in _times(back, slopes)]
        longest = max(abs(x) / _LEAPS[k] for x, k in zip(step, kinds, strict=True))
        if all(abs(x) < _STILL[k] for x, k in zip(step, kinds, strict=True)):
            return placed(now)

        # Shrink the whole step if any number
        # would leap further than `_LEAPS` allows.
        step = [_near(x / max(longest, 1)) for x in step]
        now = [x + y for x, y in zip(now, step, strict=True)]
        before, slopes = slopes, []

        # Feel the push at the new places; electrons
        # that cannot be solved there stop the run.
        try:
            level = energy(now)
            ahead = [nudged(i, 1) for i in range(len(now))]
        except ChemError as problem:
            raise ChemError(
                f"on the way to rest, {problem}. Here the nuclei choose the places, so "
                "give a `start` nearer its shape"
            ) from problem
        for i, kind in enumerate(kinds):
            # One side is enough now. The stiffness at the start corrects for most of the rest, and
            # what remains is a small part of a nudge.
            nudge = _NUDGES[kind]
            slopes.append((ahead[i] - level) / nudge - bends[i] * nudge / 2)

        # Learn from how the slopes changed over the step.
        change = [x - y for x, y in zip(slopes, before, strict=True)]
        back = _learned(back, step, change)
    raise ChemError("these nuclei did not come to rest in 40 steps; give them another `start`")


def between(one, other):
    """The angle between two bonds, from the places of their ends around a centre at 0."""
    # The cosine of the angle is the product of
    # the two, term by term, over both lengths.
    size = sqrt(sum(x**2 for x in one) * sum(x**2 for x in other))
    level = _near(sum(x * y for x, y in zip(one, other, strict=True)) / size)

    # A cosine of -1, or a rounding below it, is a straight line.
    return 180 if level <= -1 else _calculus.arccosine(level) / _degree


def _atoms_of(neighbours):
    """The atoms alone, from a list like that of `compound`, where bonds may have an order."""
    return tuple(n[0] if isinstance(n, tuple) else n for n in neighbours)


def _let_the_nuclei_rest(centre, neighbours, charge=0):
    """Put the nuclei down unevenly, and let their electrons push them until they rest."""
    # The angle between the first two bonds, where the nuclei came to rest.
    first, second, *_ = settled(centre, _atoms_of(neighbours), charge)
    return between(first, second)


def _pairs_spread_evenly(centre, neighbours, charge=0):
    """C, N, or O has two or more bonds, a charge of 0 or 1, and no lone pair near a double bond."""
    if centre not in (C, N, O) or charge not in (0, 1) or len(neighbours) < 2:
        return False

    # Neighbours of H, C, N, and O alone.
    if not set(_atoms_of(neighbours)) <= {H, C, N, O}:
        return False

    # A lone pair beside a double bond takes
    # more room still, so that case is refused.
    drawn = _molecules.compound(centre, *neighbours, charge=charge)
    return not drawn.lone_pairs or all(order == 1 for _, order in drawn.bonds)


@reduction(
    of=_let_the_nuclei_rest,
    when=_pairs_spread_evenly,
    # Water, ammonia, and CH3+: two, one, and no lone pairs.
    tried=[(O, (H, H)), (N, (H, H, H)), (C, (H, H, H), 1)],
    within=exact("0.1"),
)
def bond_angle(centre, neighbours, charge=0):
    """Groups of electrons keep as far apart as they can, so the cosine is -1 / (groups - 1).

    It gives the angle between the first two bonds, in degrees. A group is a bond of any order, or a
    lone pair. Write neighbours as for `compound`, so `(H, (N, 3))` around C is hydrogen cyanide.

    Approximate: lone pairs take more room than bonds, which makes water 5 degrees narrower than
    this and ammonia 3. Beside a double bond, or with a charge of -1, they take more still.

    It is held to 10%, the most that a reduction may be off, and water needs nearly all of that:
    9.5%. Half of the gap is not the formula's. The nuclei it is held against come out 4.5 degrees
    too narrow, for want of orbitals. From the measured angle of water it is 4.8% off.
    """
    _counting.no_truth_values(charge=charge)
    # A bond counts once whatever its order, and each lone pair counts once.
    drawn = _molecules.compound(centre, *neighbours, charge=charge)
    groups = len(drawn.bonds) + drawn.lone_pairs

    # Two groups lie in a line; more spread
    # out with a cosine of -1 / (groups - 1).
    return exact(180) if groups == 2 else _calculus.arccosine(-exact(1) / (groups - 1)) / _degree


# Measured angles in degrees and lengths in angstroms, from NIST CCCBDB, release 22.
_HOY = "Hoy and Bunker (1979), in NIST CCCBDB"
_HERZBERG = "Herzberg (1966), in NIST CCCBDB"
_WATER = measured("104.4776(19)", _HOY)  # At rest, without any swinging.

# CCCBDB states no error for the numbers of Herzberg, and 0.000 for the length in water. One in the
# last digit is an assumption for these, and not from the source.
# The H-N-H angle of ammonia, the O-H length of water,
# and the C-H and C-N lengths of hydrogen cyanide.
_AMMONIA = measured("106.67(1)", _HERZBERG)
_WATER_LENGTH = measured("0.9578(1)", _HOY)
_CYANIDE_LENGTHS = measured("1.064(1)", _HERZBERG), measured("1.156(1)", _HERZBERG)


@theorem
def lone_pairs_squeeze_the_bonds():
    """Methane has none, ammonia one, and water two. Each makes the bonds close up a little more."""
    # `raw` gives the angle where the nuclei rest, and not the formula's.
    water_, ammonia_ = bond_angle.raw(O, (H, H)), bond_angle.raw(N, (H, H, H))
    return water_ + 3 < ammonia_ < bond_angle(C, (H, H, H, H)) - 3


@theorem
def few_orbitals_squeeze_too_much():
    """Water comes out 4.5 degrees too narrow, and ammonia 2.5."""
    water_, ammonia_ = bond_angle.raw(O, (H, H)), bond_angle.raw(N, (H, H, H))

    # Measured less settled: 4 to 5 degrees for water, 2 to 3 for ammonia.
    return 4 < _WATER - water_ < 5 and 2 < _AMMONIA - ammonia_ < 3


@theorem
def more_orbitals_bring_water_within_a_degree():
    """With its bonds as long as measured, the energy is lowest near 105 degrees.

    Tried once, in December 2026: ammonia comes out 0.2 degrees too wide this way. When electrons
    dodge each other too, as in `electron_correlation`, water is 0.9 and ammonia 0.3 too narrow.
    """
    # The measured O-H length, in Bohr radii, for both bonds.
    length = _orbitals.steps(_WATER_LENGTH * _orbitals.angstrom)

    def energy(angle):
        """The energy of water bent to this
        angle, with the richer set of orbitals.
        """
        places = placed([length, length, angle])
        atoms = [(O, (0, 0, 0)), *((H, place) for place in places)]
        return _orbitals.Molecule(atoms, rich=True).energy

    # A parabola through 98, 104, and 110 degrees
    # has its lowest point within 1 of the measured.
    found = _orbitals.lowest_point([(exact(a), energy(exact(a))) for a in (98, 104, 110)])
    return abs(found - _WATER) < 1


@theorem
def symmetry_is_found_and_not_assumed():
    """The nuclei start at uneven lengths and angles, and end with all bonds alike."""
    places = settled(N, (H, H, H))

    # Each bond's length is its distance from the nitrogen,
    # at 0; and every pair of bonds has an angle.
    lengths = [sqrt(sum(x**2 for x in place)) for place in places]
    angles = [between(places[i], places[j]) for i, j in ((0, 1), (0, 2), (1, 2))]

    # All three alike, to 0.01 Bohr radii and 1 degree.
    return max(lengths) - min(lengths) < exact("0.01") and max(angles) - min(angles) < 1


@theorem
def without_lone_pairs_three_bonds_lie_flat():
    """CH3+ has two electrons less than ammonia. Its three angles add up to a full turn."""
    places = settled(C, (H, H, H), 1)
    angles = [between(places[i], places[j]) for i, j in ((0, 1), (0, 2), (1, 2))]

    # Three bonds in one plane around the carbon
    # make 360 degrees; a pyramid makes less.
    return abs(sum(angles) - 360) < 1


@theorem
def hydrogen_cyanide_is_straight():
    """Bending it costs energy, and bending it more costs more. Lengths are from Herzberg (1966).

    Tried once, in December 2026, with all nuclei free: it settles at 179.96 degrees. Methane
    settles with all six angles within 0.3 degrees of the formula. Carbon dioxide
    reaches 179.1, or 179.9 from a `start` nearer its shape: lengths of 2.3 and 2.1 at 130 degrees.
    """
    # The measured C-H and C-N lengths, in Bohr radii.
    lengths = [_orbitals.steps(x * _orbitals.angstrom) for x in _CYANIDE_LENGTHS]

    def energy(angle):
        """The energy of H-C-N bent to this angle, with carbon in the middle."""
        first, second = placed([*lengths, angle])
        return _orbitals.Molecule([(C, (0, 0, 0)), (H, first), (N, second)]).energy

    # The energy climbs from 180 to 165 to 150 degrees, and the formula
    # says 180: a triple bond and a single bond are two groups.
    return energy(180) < energy(165) < energy(150) and bond_angle(C, (H, (N, 3))) == 180


@theorem
def crowded_lone_pairs_are_refused():
    """Nuclei that settle give 95 degrees for NH2-, and HNO 108, where the formula has 109 and 120.

    Those two were worked out once with PySCF, with the same few orbitals.
    """
    # NH2- has a charge of -1, and HNO a lone
    # pair on N beside its double bond to O.
    return not bond_angle.applies(N, (H, H), -1) and not bond_angle.applies(N, (H, (O, 2)))


@theorem
def the_formula_gives_the_angles_of_perfect_shapes():
    """A line, a flat triangle, and a tetrahedron, with twice the angle of tangent sqrt(2)."""
    tetrahedral = 2 * _calculus.arctangent(sqrt(exact(2))) / _degree

    # CO2 is two groups, formaldehyde three, and methane four.
    return (
        bond_angle(C, ((O, 2), (O, 2))) == 180
        and agrees(bond_angle(C, (H, H, (O, 2))), 120)
        and agrees(bond_angle(C, (H, H, H, H)), tetrahedral)
    )
