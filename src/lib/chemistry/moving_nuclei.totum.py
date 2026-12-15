"""Molecules that find their own length and swing, with nothing to hold them but electrons.

No spring and no bond goes in. At every moment the electrons are solved for where the nuclei are,
the energy says how hard the nuclei are pushed, and they move as Newton says. A bond is what comes
out: a length at which nothing pushes, and a swing around it.

Electrons are far lighter than nuclei and settle at once (Born and Oppenheimer). They come from
`molecular_orbitals`, where they dodge each other only on average, so lengths are good to a few
percent and bonds are too stiff: they swing 10 to 35% too fast.

`dodging_waves` does better. It uses more orbitals, and `electron_correlation` lets the electrons
dodge each other from moment to moment. Bonds then come out up to 2% too long and swing up to 4%
too slowly. It takes seconds for hydrogen bound to one other atom, and about a minute for N2 or CO.

The nuclei move without quantum mechanics, which would keep even the coldest molecule swinging a
little.

Lengths are in Bohr radii, energies in hartrees, and masses in electron masses, unless an answer
has a unit.
"""

# A store for answers that take long to work out, so each is found once.
from functools import cache as _cache

# Other programs of the library that this one builds on.
_bodies = use("interacting_bodies")
_constants = use("constants")
_correlation = use("electron_correlation")
_counting = use("counting")
_isotopes = use("isotopes")
_orbitals = use("molecular_orbitals")
_oscillations = use("oscillations")
_statistical = use("statistical_mechanics")

# The mass of an electron, the unit of mass here.
_electron = use("particles").electron.mass

# How long one unit of time is when hbar, the electron mass, and the hartree are all 1.
_moment = _constants.reduced_planck / _orbitals.hartree
_picometre = quantity("1 pm")

# How many hydrogens fill up an atom, and the corners of a tetrahedron that they sit at. The angle
# in ammonia and water is a few degrees smaller, which hardly changes their lengths.
_CORNERS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
_HYDROGENS = {C: 4, N: 3, O: 2}


def _near(length):
    """A length as a short fraction, since the electrons are solved for an exact place."""
    plain = length.value if isinstance(length, Quantity) else length
    return exact(round(plain * 10**9)) / 10**9


# Many questions below share the same lengths, and solving for the electrons takes a while.
@_cache
def _two_atoms(first, second, length, charge, unpaired, /):
    """The energy of two atoms this far apart, with electrons from
    `molecular_orbitals`."""
    return _orbitals.in_pairs(first, second, length, charge=charge, unpaired=unpaired).energy


@_cache
def _filled_with_hydrogen(centre, length, /):
    """The energy of C, N, or O with all its hydrogens, each this far away."""
    # A corner (1, 1, 1) times the side is sqrt(3) sides from the centre.
    side = _near(length / sqrt(3))
    corners = _CORNERS[: _HYDROGENS[centre]]
    hydrogens = [(H, tuple(side * x for x in corner)) for corner in corners]
    return _orbitals.Molecule([(centre, (0, 0, 0)), *hydrogens]).energy


def energy_at(first, second, order, length):
    """The energy of a molecule whose bonds all have this length.

    For a single bond between C, N, or O and H, every place for a hydrogen is filled, as in
    methane, ammonia, and water. H2, N2, O2, and CO are molecules of two atoms. There are no
    others, as two bare atoms of carbon, say, are not the single bond that joins them in ethane.
    """
    _counting.no_truth_values(order=order)
    if second == H and first in _HYDROGENS and order == 1:
        return _filled_with_hydrogen(first, _near(length))
    if (first, second, order) == (O, O, 2):
        # Two of its electrons stay alone. In the others, none do.
        return _two_atoms(first, second, _near(length), 0, 2)
    if (first, second, order) not in [(H, H, 1), (N, N, 3), (C, O, 3), (O, C, 3)]:
        raise ChemError(f"no molecule here has a {first}-{second} bond of order {order}")
    return _two_atoms(first, second, _near(length), 0, 0)


def _valley(energy, *widths):
    """Where a curve of energies is lowest, and how fast it rises to both sides.

    It walks downhill until both neighbours are higher, and draws a parabola through the three.
    Then it does so again around the lowest place, with the points closer together. How fast the
    curve rises changes along it, so that needs one more round than the place.
    """
    # Start at 2 Bohr radii, near most bond lengths, and step by the first
    # width.
    known, middle, step = {}, exact(2), widths[0]

    def at(x):
        """The energy at length x, worked out once and then remembered."""
        if x not in known:
            known[x] = energy(x)
        return known[x]

    # Walk in while the energy falls inward, then out while it falls outward.
    # Past 8 Bohr radii the atoms are taken never to have settled.
    while not at(middle) < at(middle - step):
        middle -= step
    while not at(middle) < at(middle + step):
        middle += step
        if middle > 8:
            raise ChemError("these atoms never settle: they push each other apart at any length")

    # A parabola through three points, again and closer each time; the
    # lowest place is kept to a millionth.
    for width in widths:
        points = [(x, at(x)) for x in (middle - width, middle, middle + width)]
        lowest = _orbitals.lowest_point(points)
        middle = exact(round(lowest.value * 10**6)) / 10**6

    # How fast it rises: the second difference of the last three points.
    below, level, above = (value for _, value in points)
    return lowest, (below - 2 * level + above) / width**2


def _let_the_nuclei_settle(first, second, order):
    """Solve the electrons for one length after another, until the nuclei are not pushed."""
    # Two rounds, with points 0.2 and then 0.05 Bohr radii apart.
    widths = exact("0.2"), exact("0.05")
    lowest, _ = _valley(lambda x: energy_at(first, second, order, x), *widths)
    return lowest * _orbitals.bohr


# The size of an atom in picometres, in single, double, and triple bonds: Pyykko and Atsumi,
# Chem. Eur. J. 15, 186 and 12770 (2009), and Pyykko, Riedel, and Patzschke, ibid. 11, 3511 (2005).
_RADII = {C: (75, 67, 60), N: (71, 60, 54), O: (63, 57, 53), H: (32,)}


def _ordinary_bond(first, second, order):
    """The bond joins C, N, or O to another of them or to H, and is single, double, or triple."""
    return (
        first in _HYDROGENS
        and second in _RADII
        and (isinstance(order, int) and not isinstance(order, bool))
        and 1 <= order <= len(_RADII[second])
    )


@reduction(
    of=_let_the_nuclei_settle,
    when=_ordinary_bond,
    tried=[(C, H, 1), (O, H, 1), (N, N, 3), (C, O, 3)],
    within=exact("0.06"),
)
def bond_length(first, second, order):
    """An atom has nearly the same size in every molecule, so a length is the sum of two sizes.

    Approximate: to a few percent. The sizes were fitted to measured molecules, and not to these
    electrons.
    """
    # Each atom's size for a bond of this order, added.
    return (_RADII[first][order - 1] + _RADII[second][order - 1]) * _picometre


def spring(first, second, charge=0):
    """The length of the bond between two atoms, and how stiff it is, from a few energies."""
    _counting.no_truth_values(charge=charge)
    return _spring(first, second, charge)


@_cache
def _spring(first, second, charge, /):
    """`spring`, remembered: three rounds, with points ever closer."""
    widths = (exact(width) for width in ("0.2", "0.05", "0.02"))
    return _valley(lambda x: _two_atoms(first, second, _near(x), charge, 0), *widths)


def _nuclei(one, other):
    """The masses of two nuclei: of the atoms, without their electrons."""
    # Counted in electron masses, so each electron takes off exactly 1.
    atoms = (_isotopes.isotope(*atom) for atom in (one, other))
    return [atom.mass / _electron - atom.protons for atom in atoms]


def _let_the_nuclei_swing(one, other, charge):
    """Pull two nuclei apart, let go, and move them as their electrons push, until they turn back.

    At each moment the electrons are solved twice, with the nuclei a little nearer and a little
    further apart, and the difference in energy is the push. The way in is half a swing.
    """
    (first, _), (second, _) = one, other

    # How far the nuclei are moved each way to feel the push.
    aside = exact("0.01")

    def energy(length):
        """The energy of the two atoms at this length, worked out afresh."""
        # Not remembered, so that the formula does not seem faster than it is.
        return _orbitals.in_pairs(first, second, length, charge=charge).energy

    def push(left, right):
        """How hard the bond pulls the nuclei together: the rise of the energy
        per length."""
        length = _near(right.place[0] - left.place[0])
        return [(energy(length + aside) - energy(length - aside)) / (2 * aside)]

    # Any start will do, but a wide swing is slower than a small one, as a bond is no ideal spring.
    lowest, _ = _valley(energy, exact("0.2"), exact("0.05"))
    start = _near(lowest) + exact("0.03")

    # Both nuclei start at rest, 0.03 Bohr radii further apart than the bond.
    light, heavy = _nuclei(one, other)
    nuclei = [
        _bodies.body(light, (exact(0),), (exact(0),)),
        _bodies.body(heavy, (start,), (exact(0),)),
    ]

    # The step in time grows with the root of the reduced mass, as the time
    # of a swing does. Follow the nuclei until they start to part again.
    step, before = sqrt(light * heavy / (light + heavy)) / 10, None
    for passed, (left, right) in enumerate(_bodies.follow(nuclei, push, step), start=1):
        parting = right.velocity[0] - left.velocity[0]
        if parting > 0:
            # It turned around during the last step.
            over = parting / (parting - before)
            return 2 * (passed - over) * step * _moment
        before = parting


def _all_in_pairs(one, other, charge):
    """The atoms are H, He, Li, C, N, or O, and the molecule is not O2, so its electrons pair up."""
    # Count the electrons: the protons of both atoms, less the charge.
    atoms = [one[0], other[0]]
    electrons = sum(_isotopes.atomic_number(atom) for atom in atoms) - charge
    known = all(atom in (H, He, Li, C, N, O) for atom in atoms)
    return known and electrons % 2 == 0 and atoms != [O, O]


@reduction(
    of=_let_the_nuclei_swing,
    when=_all_in_pairs,
    tried=[((H, 1), (H, 1), 0), ((He, 4), (H, 1), 1)],
    within=exact("0.01"),
)
def swing_time(one, other, charge):
    """A bond swings like a spring, so three energies near its lowest point set the time.

    Each atom is a pair of an element and its mass number, such as `(H, 1)`. Approximate: a wide
    swing takes longer.
    """
    _counting.no_truth_values(charge=charge)
    # The period of a spring, 2 pi sqrt(mu / k), in the unit of time, then
    # in seconds.
    (first, _), (second, _) = one, other
    _, stiffness = spring(first, second, charge)
    return _oscillations.vibration_period(*_nuclei(one, other), stiffness) * _moment


def waves(one, other, charge=0):
    """How fast a bond swings, as the number of waves of light per length that swing as fast."""
    _counting.no_truth_values(charge=charge)
    # Light with the same period has a wavelength of c times it.
    return 1 / (swing_time(one, other, charge) * _constants.speed_of_light)


# How hard an arrangement must pull to be counted, and how far apart the lengths are. The search
# picks slightly different arrangements at each length, which shakes the energies a little. Points
# closer together than this would magnify that.
_CUTOFF, _SPACING = exact("0.003"), exact("0.2")


def _plain(energy):
    """The number in an energy, whether or not it carries a unit."""
    return energy.value if isinstance(energy, Quantity) else energy


@_cache
def _rich(first, second, unpaired, length, /):
    """The molecule with more orbitals, whose electrons do not dodge each other."""
    return _orbitals.in_pairs(first, second, length, unpaired=unpaired, rich=True)


@_cache
def _rich_energy(first, second, unpaired, length, dodge, /):
    """The energy with more orbitals: with electrons that do not dodge each other, or that do.

    Each is worked out only where it is asked for. A length tried only without dodging takes no
    mixture, which is the slow part.
    """
    molecule_ = _rich(first, second, unpaired, length)
    if not dodge:
        return _plain(molecule_.energy)

    # `electron_correlation` mixes in other arrangements of the electrons
    # that pull hard enough, which lets them dodge each other.
    mixture = _correlation.correlated(molecule_, _CUTOFF)
    return _plain(_correlation.estimate(mixture))


def _bottom(energies):
    """Where the curve through five energies at equal steps is lowest, and how fast it rises there.

    Places are counted in steps from the middle one, and the curve has powers up to the fourth.
    Newton's method finds where it is level.
    """
    # The slope, the bend, and the next two rates of change at the middle,
    # from differences of the five energies.
    a, b, c, d, e = energies
    slope = (a - 8 * b + 8 * d - e) / 12
    bend = (16 * (b + d) - a - e - 30 * c) / 12
    third, fourth = (e - a + 2 * (b - d)) / 2, a + e - 4 * (b + d) + 6 * c

    # Eight steps of Newton's method on the slope, from the middle point.
    place = exact(0)
    for _ in range(8):
        level = slope + place * (bend + place * (third / 2 + place * fourth / 6))
        rise = bend + place * (third + place * fourth / 2)
        place = _near(place - level / rise)
    return place, bend + place * (third + place * fourth / 2)


def dodging_spring(first, second, unpaired=0, dodge=True, spacing=_SPACING):
    """The same as `spring`, with more orbitals and with electrons that dodge each other.

    For H, C, N, and O. `unpaired` electrons stay alone, such as one in OH and two in NH. With
    `dodge=False` the orbitals are the same, but electrons feel each other only on average. This is
    an estimate without a bound, since no search finds every arrangement.

    Five energies, at lengths about `spacing` apart, give a curve in 1 / length. A bond is harder to
    squeeze than to stretch, and such a curve fits that far better than one in the length itself
    (Simons, Parr, and Finlan, J. Chem. Phys. 59, 3229 (1973)).
    """
    _counting.no_truth_values(unpaired=unpaired)
    return _dodging_spring(first, second, unpaired, dodge, spacing)


@_cache
def _dodging_spring(first, second, unpaired, dodge, spacing, /):
    """`dodging_spring`, remembered: the length and the stiffness."""
    # The quick way is good enough to say where to look.
    near, _ = _valley(lambda x: _two_atoms(first, second, _near(x), 0, unpaired), exact("0.2"))

    # Steps are equal in 1 / length; near the bond, one is about `spacing`
    # in length.
    near = _plain(near)
    start, step = _near(1 / near), _near(spacing / near**2)

    def energy(k):
        """The energy k steps from the start, with or without dodging."""
        return _rich_energy(first, second, unpaired, _near(1 / (start + k * step)), dodge)

    # But it can be off by more than a step. A curve is only good between its points, so the
    # lowest of the five must be the middle one.
    middle = 0
    while energy(middle - 1) < energy(middle):
        middle -= 1
    while energy(middle + 1) < energy(middle):
        middle += 1

    # The bottom of the curve through the five, in steps; then in 1 / length.
    place, rise = _bottom([energy(middle + k) for k in range(-2, 3)])
    inverse = start + (middle + place) * step

    # The slope of 1 / x is -1 / x^2, and where the curve is level only its square counts.
    return 1 / inverse, rise / step**2 * inverse**4


def dodging_waves(one, other, unpaired=0, dodge=True):
    """The same as `waves`, with the stiffness from `dodging_spring`.

    Theorems here try H2 and OH. The others take longer and were tried once, in December 2026. They
    were below the measured swings by 0.9% for D2, 0.8% for CH, 1.9% for NH, 0.9% for N2, and 0.5%
    for CO. Without dodging, N2 was 17% above and CO 12%. A search three times finer moved these by
    up to 1.2%, and half the spacing by up to 3.5%, so a closer match than that is luck.
    """
    _counting.no_truth_values(unpaired=unpaired)
    # As in `swing_time` and `waves`: the period of the spring, then light
    # that swings as fast.
    (first, _), (second, _) = one, other
    _, stiffness = dodging_spring(first, second, unpaired, dodge)
    time = _oscillations.vibration_period(*_nuclei(one, other), stiffness) * _moment
    return 1 / (time * _constants.speed_of_light)


# Measured lengths, and swings in waves per centimetre: Huber and Herzberg (1979), in the NIST
# Chemistry WebBook, https://webbook.nist.gov.
_MEASURED = {
    ((H, 1), (H, 1)): ("74.144", "4401.21"),
    ((Li, 7), (H, 1)): ("159.57", "1405.65"),
    ((N, 14), (N, 14)): ("109.768", "2358.57"),
    ((C, 12), (O, 16)): ("112.8323", "2169.81358"),
}

# One wave per centimetre, the unit of the swings above.
_per_centimetre = quantity("100 m^-1")

# The same for hydrogen with one other atom, and how many electrons stay alone.
_WITH_HYDROGEN = {
    ((H, 1), (H, 1), 0): ("74.144", "4401.21"),
    ((O, 16), (H, 1), 1): ("96.966", "3737.761"),
}


@theorem
def lengths_come_out_within_6_percent():
    """Nothing about these molecules went in, except which nuclei they have."""
    # Each length found, in Bohr radii turned into picometres, over the
    # measured one.
    return all(
        abs(spring(a, b)[0] * _orbitals.bohr / (exact(length) * _picometre) - 1) < exact("0.06")
        for ((a, _), (b, _)), (length, _) in _MEASURED.items()
    )


@theorem
def bonds_swing_10_to_35_percent_too_fast():
    """Electrons that do not dodge each other hold the nuclei too stiffly."""
    return all(
        exact("1.1") < waves(*atoms) / (exact(speed) * _per_centimetre) < exact("1.35")
        for atoms, (_, speed) in _MEASURED.items()
    )


@theorem
def heavy_hydrogen_swings_slower_by_the_measured_factor():
    """The error in the stiffness drops out. Measured: 3115.50 for D2 and 4401.21 for H2."""
    # Same electrons, so the same spring; only the masses differ.
    ratio = waves((H, 2), (H, 2)) / waves((H, 1), (H, 1))
    return abs(ratio - exact("3115.50") / exact("4401.21")) < exact("0.001")


@theorem
def dodging_slows_the_swing_to_within_5_percent():
    """H2 and OH. With the same orbitals and no dodging, they swing 5 to 8% too fast.

    So the dodging is what loosens a bond. It goes a little too far with these orbitals.
    """

    def off(atoms, speed, dodge):
        """How far the swing found is from the measured one, as a share."""
        return dodging_waves(*atoms, dodge=dodge) / (exact(speed) * _per_centimetre) - 1

    return all(
        -exact("0.05") < off(atoms, speed, True) < 0
        and exact("0.05") < off(atoms, speed, False) < exact("0.08")
        for atoms, (_, speed) in _WITH_HYDROGEN.items()
    )


@theorem
def lengths_come_out_within_2_percent_when_electrons_dodge():
    """Both are too long. Without dodging, with the same orbitals, both are too short."""

    def off(first, second, unpaired, length, dodge):
        """How far the length found is from the measured one, as a share."""
        found, _ = dodging_spring(first, second, unpaired, dodge)
        return found * _orbitals.bohr / (exact(length) * _picometre) - 1

    return all(
        0 < off(a, b, alone, length, True) < exact("0.02") and off(a, b, alone, length, False) < 0
        for ((a, _), (b, _), alone), (length, _) in _WITH_HYDROGEN.items()
    )


@theorem
def shared_pairs_pull_atoms_together():
    """Methane, ammonia, and water: the more protons in the middle, the shorter the bond."""
    # Found from the electrons (`raw`), not from the sizes of the atoms.
    lengths = [bond_length.raw(atom, H, 1) for atom in (C, N, O)]
    return lengths[0] > lengths[1] > lengths[2]


@theorem
def two_hydrogens_are_not_the_sum_of_their_sizes():
    """Hydrogen has no inner electrons to keep its shape, and its own molecule is an exception."""
    return not bond_length.applies(H, H, 1) and bond_length.gap(H, H, 1) > exact("0.08")


@theorem
def no_bond_is_fourfold_here():
    """Sizes go up to triple bonds, so a fourfold bond is out of range;
    a single C-C bond is two carbons of 75 pm."""
    return not bond_length.applies(C, C, 4) and bond_length(C, C, 1) == quantity("150 pm")


@theorem
def oxygen_is_left_out_of_the_swings():
    """Two of its electrons stay alone, and `spring` would force them into a pair."""
    return not swing_time.applies((O, 16), (O, 16), 0)


@theorem
def air_is_too_cold_to_swing():
    """One quantum of swinging in nitrogen is far more than a collision in warm air can give."""
    # A quantum is h times the frequency. At 300 K, a molecule is under
    # 1e-4 times as likely to have one as to be still.
    quantum = _constants.planck / swing_time((N, 14), (N, 14), 0)
    return _statistical.boltzmann_ratio(quantum, quantity("300 K")) < exact("1e-4")
