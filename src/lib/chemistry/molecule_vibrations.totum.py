"""How whole molecules swing, with nothing to hold them but electrons.

Pull one hydrogen of a water molecule and let go. All three nuclei start to move, and the motion
looks like a mess. But it is a sum of three steady swings: the angle opens and closes, both bonds
stretch together, or one stretches while the other shrinks. Each has its own speed, and these are
the colors of infrared light that water takes in.

No spring goes in. `bond_angles` lets the nuclei come to rest. Here each is moved a little from
there, and the electrons of `molecular_orbitals` say how the energy rises. That gives every swing
at once. The result is compared with nuclei that are let go and followed moment by moment.

With few orbitals for each atom, water swings 8 to 32% too fast. `orbitals="rich"` and
`orbitals="dodging"` do better and take longer: see `swings`. The swings are small ones here. Real
ones are wider, as quantum mechanics never lets them stop, and a wide swing is slower by a few
percent.

Lengths are in Bohr radii, energies in hartrees, and masses in electron masses, unless an answer has
a unit.
"""

# A store for answers that take long to work out, so each is found once.
from functools import cache as _cache

# The middle of a bounded number, for estimates that say they are estimates.
from totum.numbers.units import middle

use("sources")

# Other programs of the library that this one builds on.
_angles = use("bond_angles")
_clusters = use("coupled_clusters")
_constants = use("constants")
_counting = use("counting")
_isotopes = use("isotopes")
_orbitals = use("molecular_orbitals")
_variation = use("variation")

# The mass of an electron, the unit of mass here, and hbar over a hartree, the
# unit of time.
_electron = use("particles").electron.mass
_moment = _constants.reduced_planck / _orbitals.hartree  # One unit of time.

# The ways to treat the electrons that `orbitals` may name, and the centre
# atom's place, which is always the origin.
_ORBITALS = ("few", "rich", "dodging")
_CENTRE = (exact(0),) * 3

# How far nuclei are moved to feel how the energy rises, and how close to rest they have to be.
_NUDGE, _AT_REST = exact("0.02"), exact("0.001")
_SMALL = 1000  # Stiffness over mass is tiny, so tables hold this many times as much.


def _near(x):
    """A number as a short fraction. Where the nuclei are tried is ours to choose."""
    plain = x.value if isinstance(x, Quantity) else x
    return exact(round(plain * 10**12)) / 10**12


def _molecule(atoms, places, charge, orbitals="few"):
    """The molecule of `molecular_orbitals` with these atoms at these places.

    "few" gives each atom its small set of orbitals; "rich" and "dodging" give
    it the larger set."""
    pairs = list(zip(atoms, places, strict=True))
    return _orbitals.Molecule(pairs, charge=charge, rich=orbitals != "few")


def _energy(atoms, places, charge, orbitals="few"):
    """The energy of the molecule with its nuclei held at these places, in
    hartrees."""
    found = _molecule(atoms, places, charge, orbitals)

    # With "dodging", `coupled_clusters` adds how the electrons keep out of each
    # other's way.
    if orbitals == "dodging":
        return _clusters.estimate(_clusters.Clusters(found)).value
    return found.energy.value


def _felt(atoms, places, charge, orbitals):
    """How the energy rises when nuclei move: the slope for each number, and how slopes change.

    Only the neighbours are moved. Moving all nuclei together changes nothing, so the centre feels
    the opposite of what all the others feel.
    """
    # Each number that places a neighbour: which neighbour, and which direction
    # (x, y or z).
    free = [(a, k) for a in range(1, len(atoms)) for k in range(3)]

    def at(*moves):
        """The energy with each named number nudged one way (1) or the other
        (-1)."""
        moved = [list(place) for place in places]
        for (a, k), way in moves:
            moved[a][k] += way * _NUDGE
        return _energy(atoms, moved, charge, orbitals)

    # How slopes change, from nudges to both sides: (up + down - 2 level) /
    # nudge^2 for one number, and for two, what moving both at once adds to
    # moving each alone.
    level, size = at(), range(len(free))
    up, down = ([at((one, way)) for one in free] for way in (1, -1))
    table = [[exact(0)] * len(free) for _ in size]
    for i in size:
        table[i][i] = (up[i] + down[i] - 2 * level) / _NUDGE**2
        for j in range(i):
            both = at((free[i], 1), (free[j], 1)) + at((free[i], -1), (free[j], -1))
            alone = up[i] + down[i] + up[j] + down[j] - 2 * level
            table[i][j] = table[j][i] = (both - alone) / (2 * _NUDGE**2)

    # The slope for each number: the energy a nudge up less a nudge down, over
    # the distance.
    slopes = [(x - y) / (2 * _NUDGE) for x, y in zip(up, down, strict=True)]

    # The centre's slopes, and its rows and columns of the table, are minus the
    # sums of the neighbours', direction by direction, so that moving every
    # nucleus at once costs nothing.
    rows = [[-sum(row[k::3]) for k in range(3)] + row for row in table]
    top = [[-sum(column) for column in zip(*rows[k::3], strict=True)] for k in range(3)]
    return [-sum(slopes[k::3]) for k in range(3)] + slopes, top + rows


def _steady(table, masses):
    """Motions in which all nuclei swing in step, as pairs of a stiffness and a direction.

    Places are counted in lengths times the root of the mass. Then the motions are at right angles
    to each other, and each is one body on one spring. The stiffness is the square of its speed.
    """
    # The root of the mass of each nucleus, once for each of its three
    # directions.
    roots = [sqrt(m).value for m in masses for _ in range(3)]
    size = range(len(roots))

    # The table in those places, as whole numbers for `variation`. Its states
    # are the swings; s is the identity, as no two directions overlap.
    h = [
        [_variation.whole(_SMALL * table[i][j] / (roots[i] * roots[j])) for j in size] for i in size
    ]
    s = [[_variation.ONE if i == j else 0 for j in size] for i in size]

    # Back to short fractions, and undo the factor _SMALL on the stiffness.
    return [
        (_variation.as_fraction(level, 80) / _SMALL, [_variation.as_fraction(x, 60) for x in way])
        for level, way in _variation.states(h, s)
    ]


def _inner(motions, places):
    """Leave out the motions of the molecule as a whole, which cost no energy.

    It can fly in three directions and turn in three. A straight one turns in only two, as turning
    around its own line moves no nucleus.
    """
    # Straight: every other neighbour lies more than 178 degrees round from the
    # first.
    ends = places[1:]
    straight = all(_angles.between(ends[0], end) > 178 for end in ends[1:])

    # The five or six cheapest motions are flying and turning; the rest are
    # swings.
    by_cost = sorted(motions, key=lambda motion: abs(motion[0]))
    kept = sorted(by_cost[5 if straight else 6 :])

    # A swing whose stiffness is zero or less means the energy falls that way:
    # no place of rest.
    if kept[0][0] <= 0:
        raise ChemError("these nuclei rest on a ridge, and would roll off it instead of swinging")
    return kept


def _swings_only(motions, places):
    """The same at rest, where the swings must stand well clear of flying and turning.

    Turning costs a little here, as the place of rest is not found exactly. In seven
    molecules tried it was at most 0.2% of the slowest swing. Above 5% the two could be mixed up, so
    that is refused.
    """
    kept = _inner(motions, places)

    # The dearest of the left-out motions must cost under a twentieth of the
    # slowest swing.
    costs = sorted(abs(cost) for cost, _ in motions)
    if costs[-len(kept) - 1] * 20 > costs[-len(kept)]:
        raise ChemError("the slowest swing is so soft that it cannot be told from turning")
    return kept


def _at_rest(centre, neighbours, charge=0, orbitals="few", start=None):
    """Where the nuclei rest, and how the energy rises around there."""
    # The cache can only remember tuples, so a `start` given as lists is turned
    # into tuples.
    start = None if start is None else tuple(tuple(row) for row in start)

    # Remembered by where `bond_angles` let the neighbours rest, and not by the `start` that took
    # them there. Starts that end in the same places, such as none and the one `bond_angles` takes
    # when given none, are then settled here once.
    rested = tuple(_angles.settled(centre, neighbours, charge, start))
    return _settled(centre, neighbours, charge, orbitals, rested)


@_cache
def _settled(centre, neighbours, charge, orbitals, rested, /):
    """The places of rest and the table of `_felt` there, remembered for each
    molecule.

    It starts from the places of the neighbours that `bond_angles` finds, and
    steps toward rest up to eight times."""
    # The centre sits at the origin, and the neighbours where `bond_angles` let
    # them rest.
    atoms = (centre, *neighbours)
    places = [_CENTRE, *rested]

    # Each pass feels the slopes again with these electrons, and steps to where
    # they vanish.
    for _ in range(8):
        slopes, table = _felt(atoms, places, charge, orbitals)

        # On a spring of this stiffness, how far is it from here to where nothing pushes?
        step = [exact(0)] * len(slopes)
        for stiffness, way in _inner(_steady(table, [exact(1)] * len(atoms)), places):
            far = -sum(x * y for x, y in zip(way, slopes, strict=True)) / stiffness
            step = [x + far * y for x, y in zip(step, way, strict=True)]

        # Close enough to rest: no number would move by as much as _AT_REST.
        if max(map(abs, step)) < _AT_REST:
            return places, table

        # Take the step, then shift every nucleus so that the centre is at the
        # origin again.
        moved = [
            [x + y for x, y in zip(place, step[3 * a :], strict=False)]
            for a, place in enumerate(places)
        ]
        places = [
            tuple(_near(x - y) for x, y in zip(place, moved[0], strict=True)) for place in moved
        ]
    raise ChemError("these nuclei did not come to rest in 8 steps")


def _need_pairs(centre, neighbours):
    """Refuse atoms that do not say which isotope they are."""
    for atom in (centre, *neighbours):
        if not (isinstance(atom, tuple) and len(atom) == 2 and isinstance(atom[0], type(H))):
            raise ChemError(
                "write each atom as a pair of an element and its mass number, such as (H, 1)"
            )


def _split(centre, neighbours, orbitals="few"):
    """The elements, and the masses of the nuclei, from pairs such as `(H, 1)`."""
    if orbitals not in _ORBITALS:
        raise ChemError(f"`orbitals` is one of {', '.join(_ORBITALS)}, and not {orbitals!r}")
    _need_pairs(centre, neighbours)
    if not 2 <= len(neighbours) <= 4:
        raise ChemError(
            "this needs a centre with two to four neighbours; for two atoms, see `waves` in "
            "`moving_nuclei`"
        )

    # The mass of a nucleus is that of its atom less its electrons, counted in
    # electron masses.
    atoms = [_isotopes.isotope(*atom) for atom in (centre, *neighbours)]
    masses = [atom.mass / _electron - atom.protons for atom in atoms]
    return (centre[0], tuple(atom for atom, _ in neighbours)), masses


def motions(centre, neighbours, charge=0, orbitals="few", start=None):
    """Every way to swing, slowest first: a number of waves, and how far each nucleus goes.

    The second part lists a direction (x, y, z) for each nucleus, with the centre first.
    """
    kinds, masses = _split(centre, neighbours, orbitals)

    # The orbitals hold electrons two by two, so an odd number of electrons is
    # refused.
    electrons = sum(_isotopes.atomic_number(atom) for atom in (kinds[0], *kinds[1])) - charge
    if electrons % 2:
        raise ChemError(
            f"the {electrons} electrons here cannot all be in pairs; try another charge"
        )

    # The root of a stiffness is an angular speed, per unit of time; over 2 pi c
    # it is waves per length. Each direction is divided by the root of its
    # nucleus's mass, back to plain lengths.
    places, table = _at_rest(*kinds, charge, orbitals, start)
    roots = [sqrt(m).value for m in masses]
    return [
        (
            middle(sqrt(stiffness) / _moment / (2 * pi * _constants.speed_of_light)),
            [tuple(x / root for x in way[3 * a : 3 * a + 3]) for a, root in enumerate(roots)],
        )
        for stiffness, way in _swings_only(_steady(table, masses), places)
    ]


def swings(centre, neighbours, charge=0, orbitals="few", start=None):
    """How fast a molecule swings in each way, slowest first, as waves of light per length.

    Each atom is a pair of an element and its mass number: `swings((O, 16), ((H, 1), (H, 1)))`.
    The centre has two to four neighbours, and all electrons are in pairs. `start` says where the
    neighbours begin their way to rest, as in `settled` of `bond_angles`.

    These are estimates without a bound. Moving the nuclei by 0.04 or 0.005 instead of 0.02 shifts
    the swings of water by up to 4 waves per centimetre.

    `orbitals` is "few", or "rich" for more of them, or "dodging" for electrons that also dodge each
    other, as in `coupled_clusters`. For water, tried once in December 2026, the swings were off by

        few        +32%    +8%   +11%     in 5 seconds
        rich       +11%    +6%    +6%     in 2 minutes
        dodging     +6%    -3%    -2%     in 5 minutes

    Also tried once, with few orbitals, in waves per centimetre, and next to what CCCBDB has for the
    real and wider swings. Swings listed twice are the same one in two directions.

        hydrogen cyanide   952 (twice), 2541, 3918      712, 2089, 3312
        carbon dioxide     567 (twice), 1435, 2536      667, 1333, 2349
        ammonia            1413, 2077 (twice), 3833, 4106 and 4109
        methane            1676 (3 times), 1904 (twice), 3527, 3787 (3 times)

    So a bend can be a third too fast or a sixth too slow. If the nuclei do not come to rest, give a
    `start` nearer their shape, such as ((exact("2.3"),), (exact("2.1"), 130)) for carbon dioxide.
    """
    return [speed for speed, _ in motions(centre, neighbours, charge, orbitals, start)]


# How far one nucleus is pulled out, and the steps in time for following it. The fastest swing of
# hydrogen takes over 7 femtoseconds.
_PULL, _STEP = exact("0.02"), _near(quantity("0.5 fs") / _moment)


def _pulled(places):
    """The nuclei with the first neighbour a little further out than where it rests."""
    size = sqrt(sum(x**2 for x in places[1])).value
    return [places[0], tuple(_near(x * (1 + _PULL / size)) for x in places[1]), *places[2:]]


def _apart(places):
    """How far the first two neighbours are from each other."""
    return sqrt(sum((x - y) ** 2 for x, y in zip(places[1], places[2], strict=True)))


def _when_it_turns(distances, step, turns):
    """The moment at which a distance stops growing or shrinking, for the first time or a later one.

    `distances` gives it at equal steps in time. A parabola through three says when it turned.
    """
    # It turned where the change from one step to the next flips its sign.
    before, now = next(distances), next(distances)
    for passed, after in enumerate(distances, start=1):
        if (now - before) * (after - now) < 0:
            turns -= 1

            # The top of the parabola through the last three, in steps, and then
            # in time.
            if turns == 0:
                return (passed + (before - after) / (before - 2 * now + after) / 2) * step * _moment
        before, now = now, after


def _follow_the_nuclei(centre, neighbours, turns):
    """Pull one nucleus out, let go, and move all as their electrons push, until they turn back.

    At each step the electrons are solved with each neighbour moved a little to both sides, and the
    difference in energy is the push. The centre is pushed the other way.
    """
    kinds, masses = _split(centre, neighbours)

    # A neighbour is nudged by half the pull to each side to feel its push.
    atoms, aside = (kinds[0], *kinds[1]), _PULL / 2
    rest, _ = _at_rest(*kinds)

    def rates(places):
        """How fast each speed changes: the push on each nucleus over its
        mass."""
        pushes = [[exact(0)] * 3 for _ in atoms]
        for a in range(1, len(atoms)):
            # Three nuclei lie in a plane, here that of x and z, and nothing pushes them out of it.
            for k in (0, 2):
                ahead, behind = ([list(place) for place in places] for _ in range(2))
                ahead[a][k] += aside
                behind[a][k] -= aside

                # The push is the fall of the energy per length, and the centre
                # feels it back.
                push = (_energy(atoms, behind, 0) - _energy(atoms, ahead, 0)) / (2 * aside)
                pushes[a][k] = push
                pushes[0][k] -= push
        return [[_near(x / m) for x in push] for push, m in zip(pushes, masses, strict=True)]

    def after(old, changes, time):
        """Each number moved on by its rate of change over this time."""
        return [
            [_near(x + time * y) for x, y in zip(p, q, strict=True)]
            for p, q in zip(old, changes, strict=True)
        ]

    def distances():
        """How far apart the two hydrogens are at each step, from the moment
        they are let go.

        The speeds are kept half a step ahead of the places: the leapfrog way of
        stepping."""
        places = _pulled(rest)
        yield _apart(places)
        speeds = after([[exact(0)] * 3] * len(atoms), rates(places), _STEP / 2)
        while True:
            places = after(places, speeds, _STEP)
            yield _apart(places)
            speeds = after(speeds, rates(places), _STEP)

    return _when_it_turns(distances(), _STEP, turns)


def _water_for_two_turns(centre, neighbours, turns):
    """The molecule is water, of any isotopes, and the hydrogens turn back once or twice."""
    _need_pairs(centre, neighbours)
    kinds = centre[0], tuple(atom for atom, _ in neighbours)
    return kinds == (O, (H, H)) and turns in (1, 2)


@reduction(
    of=_follow_the_nuclei,
    when=_water_for_two_turns,
    # With two different hydrogens, all three swings take part. Two turns include the first.
    tried=[((O, 16), ((H, 1), (H, 2)), 2)],
    within=exact("0.02"),
)
def turning_time(centre, neighbours, turns):
    """Any small motion of a molecule is a sum of steady swings, each with a speed of its own.

    So the swings say where the nuclei are at any moment. Here one hydrogen is pulled out by 0.02,
    and the answer is when the two hydrogens are closest, after one turn, or furthest again, after
    two. A moment is compared and not a place, because a place passes through zero, and a share of
    nothing means nothing: the first try compared places, and failed there.

    Approximate: a wide swing is slower, by about 2% for a pull of 0.3 and 6% for 0.6. Most of
    the gap seen here, 0.6%, is the step in time of the nuclei that are followed: it is 2.8% with
    steps of 1 femtosecond, and 0.06% with a quarter of one.
    """
    _counting.no_truth_values(turns=turns)
    kinds, masses = _split(centre, neighbours)
    places, table = _at_rest(*kinds)
    roots = [sqrt(m).value for m in masses for _ in range(3)]

    # The pull, as how far each number of each nucleus is moved from rest.
    flat = [x for place in places for x in place]
    start = [x - y for x, y in zip((x for p in _pulled(places) for x in p), flat, strict=True)]

    # Share the pull among the steady swings: each keeps its speed and its part
    # of the pull.
    parts = []
    for stiffness, way in _inner(_steady(table, masses), places):
        share = sum(x * y * root for x, y, root in zip(way, start, roots, strict=True))
        parts.append(
            (sqrt(stiffness), [share * x / root for x, root in zip(way, roots, strict=True)])
        )

    def distances():
        """How far apart the two hydrogens are at each step, as a sum of the
        steady swings."""
        # What is no swing stays as it was put: nothing pushes on the molecule as a whole.
        still = [x + y for x, y in zip(flat, start, strict=True)]
        passed = 0

        # Each swing starts at its full part of the pull, and after a time t is
        # cos(speed t) of it.
        while True:
            now = still
            for speed, way in parts:
                back = cos(speed * passed * _STEP) - 1
                now = [x + back * y for x, y in zip(now, way, strict=True)]
            yield _apart([now[k : k + 3] for k in range(0, len(now), 3)])
            passed += 1

    return _when_it_turns(distances(), _STEP, turns)


# Water and heavy water, each atom a pair of an element and its mass number.
_WATER = (O, 16), ((H, 1), (H, 1))
_HEAVY_WATER = (O, 16), ((H, 2), (H, 2))

# In waves per centimetre, from NIST CCCBDB, release 22. First water as if its swings were tiny, as
# they are here, and then both as they are. It states no errors there. One in the last digit is an
# assumption, and not from the source.
_TINY = [measured(text, "nist-cccbdb-22") for text in ("1649(1)", "3832(1)", "3943(1)")]
_LIGHT = [measured(text, "nist-cccbdb-22") for text in ("1595(1)", "3657(1)", "3756(1)")]
_HEAVY = [measured(text, "nist-cccbdb-22") for text in ("1178(1)", "2671(1)", "2788(1)")]

# One wave per centimetre, the unit of the numbers above.
_per_centimetre = quantity("100 m^-1")


@theorem
def water_swings_in_three_ways_5_to_35_percent_too_fast():
    """Bonds are too stiff with few orbitals, and electrons that feel each other only on average.

    The bend is 32% too fast, and the two stretches 8 and 11%.
    """
    # Each swing found, over the measured one for tiny swings, is 1.05 to 1.35.
    found = swings(*_WATER)
    return len(found) == 3 and all(
        exact("1.05") < speed / _per_centimetre / seen < exact("1.35")
        for speed, seen in zip(found, _TINY, strict=True)
    )


@theorem
def heavy_water_swings_slower_by_the_measured_factors():
    """The same electrons, and nuclei twice as heavy. Most of the error above drops out."""
    # Heavy water over water, found and measured; the two ratios must agree to
    # 2%.
    ratios = [x / y for x, y in zip(swings(*_HEAVY_WATER), swings(*_WATER), strict=True)]
    seen = [x / y for x, y in zip(_HEAVY, _LIGHT, strict=True)]
    return all(abs(x / y - 1) < exact("0.02") for x, y in zip(ratios, seen, strict=True))


@theorem
def water_bends_and_its_bonds_stretch_together_or_in_turn():
    """Slowest is the angle. Then both bonds stretch at once, and fastest is one after the other."""
    places, _ = _at_rest(O, (H, H))

    def stretches(way):
        """How much each bond grows in this motion: the move of its hydrogen
        less the centre's, along the bond."""
        size = sqrt(sum(x**2 for x in places[1]))
        return [
            sum((x - y) * z for x, y, z in zip(way[a], way[0], places[a], strict=True)) / size
            for a in (1, 2)
        ]

    def moved(way):
        """How far the first hydrogen goes in this motion."""
        return sqrt(sum(x**2 for x in way[1]))

    # The bend hardly stretches a bond; the even stretch grows both, and the odd
    # one grows one bond as the other shrinks.
    bend, even, odd = (way for _, way in motions(*_WATER))
    (a, b), (c, d) = stretches(even), stretches(odd)
    along = max(abs(x) for x in stretches(bend))
    return along < moved(bend) / 5 and a * b > 0 > c * d


@theorem
def flying_and_turning_are_no_swings():
    """Nine numbers place three nuclei, but only three of the nine motions cost energy.

    The other six move or turn the molecule as a whole. That is not put in: it comes out of the
    electrons. Turning costs 0.06% as much as the slowest swing, and not nothing. That is because
    nudges of 0.02 find the place of rest only to within a slope of about 0.0001. The limit here is
    the next round number, 0.1%.
    """
    # All nine motions, with the masses of water: the six cheapest cost under a
    # thousandth.
    _, table = _at_rest(O, (H, H))
    costs = sorted(abs(cost) for cost, _ in _steady(table, _split(*_WATER)[1]))
    return len(costs) == 9 and costs[5] < costs[6] / 1000


@theorem
def carbon_dioxide_takes_in_light_only_when_it_is_lopsided():
    """Light pulls on charge. When both bonds stretch together, the charges stay balanced.

    When the molecule bends, or one bond is longer than the other, they do not. Those swings take in
    infrared light, which is how this gas keeps the Earth warm.

    The shapes are put in by hand, and not taken from `motions`, which needs a minute for this
    molecule: bonds of 2.3 or 2.2, and a middle moved by 0.2. The squares of the dipoles are then
    0.0076 and 0.0129, next to 0 from rounding alone, so 0.005 only separates them from nothing.
    """
    long, short = exact("2.3"), exact("2.2")

    def lopsided(one, other):
        """The square of the dipole of carbon dioxide, with its oxygens at these
        places."""
        dipole = _molecule((C, O, O), [_CENTRE, one, other], 0).dipole
        return sum(x**2 for x in dipole)

    # Both bonds long; one long and one short; and both short, with the oxygens
    # off the line.
    both = lopsided((0, 0, long), (0, 0, -long))
    turn = lopsided((0, 0, long), (0, 0, -short))
    bent = lopsided((exact("0.2"), 0, short), (exact("0.2"), 0, -short))
    return both < exact("1e-30") and turn > exact("0.005") and bent > exact("0.005")


@theorem
def only_water_is_followed_here():
    """Ammonia, and a third turn of water, lie outside the range of
    `turning_time`."""
    return not turning_time.applies((N, 14), ((H, 1),) * 3, 1) and not turning_time.applies(
        *_WATER, 3
    )
