"""The weak pull between molecules that have no bond: dipoles, induced dipoles, and London's pull.

Two dipoles that turn with the heat, a dipole and an atom it bends, and two atoms whose electrons
sway together all pull with an energy that falls as 1/r^6. This program writes each
formula and holds it against what it replaces: charges added up one by one, dipoles turned in every
direction, and two coupled oscillators. Three atoms pull a little differently than their three pairs
do, which nine coupled swings show. It compares argon's pair with the Lennard-Jones shape and
with the van der Waals constants of `gases`, and shows that a crude scaling of the weak pulls
leaves water boiling about 100 K later than it does, a gap that hydrogen bonds are thought to fill
(they are not computed here).
"""

use("sources")

# Coulomb's constant k, Boltzmann's constant (named _kt, as it comes in kT),
# and the reduced Planck constant hbar.
_constants = use("constants")
_k = _constants.coulomb
_kt = _constants.boltzmann
_hbar = _constants.reduced_planck

# Other programs of the library: charges at rest, the middle of a number's
# bounds, gases, hydrogen atoms far apart, and a solver for swings.
_electrostatics = use("electrostatics")
_simulation = use("simulation")
_gases = use("gases")
_far = use("far_atoms")
_variation = use("variation")

# One debye is 1e-21 / c coulomb metres.
_debye = quantity("1e-21 C m^2/s") / _constants.speed_of_light
_hartree = _constants.hartree_energy_codata
_bohr = _constants.bohr_radius_codata


def _above_zero(**values):
    """Refuse a size, a temperature, or a distance that is zero or less, and say which one."""
    for name, value in values.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _dot(a, b):
    """The dot product: the sum of the products of the components."""
    return sum(x * y for x, y in zip(a, b, strict=True))


def _direction(name, u):
    """Refuse a direction without three components, or not one unit long, and say which one."""
    if not isinstance(u, (tuple, list)) or len(u) != 3:
        raise ChemError(f"the {name} must have 3 components, x, y and z: it is {u}")
    if not _one_unit_long(u):
        raise ChemError(f"the {name} must be one unit long: divide {u} by its length")


def _one_unit_long(u):
    """Whether a direction has length 1, to a thousandth, so that rounded components will do."""
    return abs(_simulation.middle(_dot(u, u)) - 1) < exact("1/500")


def _leading_term(u1, u2):
    """The factor u1.u2 - 3 u1z u2z of the energy of two point dipoles."""
    return _dot(u1, u2) - 3 * u1[2] * u2[2]


# Dipoles: charges at rest, added up.


def point_dipoles(q, d, u1, u2, r):
    """The energy of two small dipoles, each a charge q and -q a distance d apart, along unit
    vectors u1 and u2, with the second one a distance r away along the third axis."""
    _above_zero(length=d, distance=r)
    _direction("first direction", u1)
    _direction("second direction", u2)

    # The dipole moment p is the charge times the distance between the two.
    p = q * d
    return _k * p * p / r**3 * _leading_term(u1, u2)


def _add_up_four_charges(q, d, u1, u2, r):
    """Place the four charges in space and add up the Coulomb energy of the four pairs across."""
    # Each charge of the first dipole with each charge of the second. The
    # charges sit half a length either side of each centre, and the second
    # centre is r along the third axis.
    total = quantity("0 J")
    for s1 in (1, -1):
        for s2 in (1, -1):
            a = [s1 * d / 2 * x for x in u1]
            b = [s2 * d / 2 * x for x in u2]
            b[2] = b[2] + r
            gap = sqrt(sum((x - y) ** 2 for x, y in zip(a, b, strict=True)))
            total += _electrostatics.potential_energy(s1 * q, s2 * q, gap)
    return total


def _far_apart(q, d, u1, u2, r):
    """The dipoles are more than 20 lengths apart, and u1.u2 - 3 u1z u2z is at least a half.

    The point formula is the first term of a sum, wrong by about (d / r)^2 of the size of a pair
    at its strongest. Where that first term nearly vanishes, as for two parallel dipoles at 54.7
    degrees from the line between them, the next term is all that is left and the formula fails:
    there the gap was 1.0, and 3 degrees away 1.15%. A half keeps the gap under 0.42%: 0.41% was
    the most in a scan of 400,000 directions at 20 lengths, with both dipoles in one plane near 45
    degrees. A direction that is not one unit long is out of the range.
    """
    # A direction that is not three components one unit long is out of range.
    for u in (u1, u2):
        if not isinstance(u, (tuple, list)) or len(u) != 3 or not _one_unit_long(u):
            return False
    return d > 0 * d and r > 20 * d and abs(_leading_term(u1, u2)) >= exact("1/2")


@reduction(
    of=_add_up_four_charges,
    when=_far_apart,
    # Each case: a charge, the length between its two, two directions, and a
    # distance. The charge is about that of an electron, the length 0.1 nm.
    tried=[
        (quantity("1.6e-19 C"), quantity("0.1 nm"), (0, 0, 1), (0, 0, 1), quantity("2.5 nm")),
        (quantity("1.6e-19 C"), quantity("0.1 nm"), (1, 0, 0), (1, 0, 0), quantity("2.5 nm")),
        (
            quantity("1.6e-19 C"),
            quantity("0.1 nm"),
            (exact("3/5"), 0, exact("4/5")),
            (0, exact("3/5"), exact("4/5")),
            quantity("3.5 nm"),
        ),
        # The leading term is 0.556, near the least that the range allows, at the edge in distance.
        (
            quantity("1.6e-19 C"),
            quantity("0.1 nm"),
            (exact("12/13"), 0, exact("5/13")),
            (exact("12/13"), 0, exact("5/13")),
            quantity("2.0001 nm"),
        ),
        # The worst that was found: 45 degrees, where the leading term is -0.502.
        (
            quantity("1.6e-19 C"),
            quantity("0.1 nm"),
            (exact("696/985"), 0, exact("697/985")),
            (exact("696/985"), 0, exact("697/985")),
            quantity("2.0001 nm"),
        ),
    ],
    within=exact("0.005"),
)
def dipole_dipole(q, d, u1, u2, r):
    """Far from each other, two dipoles have energy k p1 p2 (u1.u2 - 3 u1z u2z) / r^3.

    Approximate: it is the first term of the sum over charges, wrong by about (d / r)^2.
    """
    # The formula is that of point dipoles.
    return point_dipoles(q, d, u1, u2, r)


# Dipoles turning with the heat: Keesom.


def keesom_c6(p1, p2, temperature):
    """The constant C in the average energy -C / r^6 of two dipoles that turn freely."""
    _above_zero(temperature=temperature)

    # The energy of the pair, squared, over kT: turned so that they pull is
    # a little more likely, by the Boltzmann factor.
    return 2 * (_k * p1 * p2) ** 2 / (3 * _kt * temperature)


def _turn_in_every_direction(p1, p2, temperature, r):
    """Average the energy of two dipoles over all their directions, each weighted by its
    Boltzmann factor. Directions: 24 slices of equal area for each polar angle, and 24 turns.

    With 8 of each the average at the edge of the range moved by 1.2% when the count was doubled,
    and with 24 it moves by 0.1% when doubled again (to 48), so 24 is used. The bounds of the
    quantities do not cover the grid."""
    n = 24
    coupling = _k * p1 * p2 / r**3

    # The cosine of each turn about the line between them.
    turns = [cos(2 * pi * j / n) for j in range(n)]

    # Sum energy times weight, and weight alone; their ratio is the average.
    top, bottom = quantity("0 J"), exact(0)
    for i in range(n):
        # Steps in the cosine of a polar angle cover equal areas of a sphere.
        c1 = exact(2 * i + 1) / n - 1
        for j in range(n):
            c2 = exact(2 * j + 1) / n - 1
            s = sqrt((1 - c1**2) * (1 - c2**2))
            for cos_turn in turns:
                # u1.u2 - 3 u1z u2z, written with the angles.
                energy = coupling * (s * cos_turn - 2 * c1 * c2)
                weight = exp(-energy / (_kt * temperature))
                top += energy * weight
                bottom += weight
    return top / bottom


def _warm(p1, p2, temperature, r):
    """The distance and the temperature are above zero, and the energy of two dipoles side by side
    is under a fifth of kT."""
    if not (r > 0 * r and temperature > 0 * temperature):
        return False

    # k p1 p2 / r^3 is the size of the energy of two dipoles side by side.
    return 5 * _k * p1 * p2 / r**3 < _kt * temperature


@reduction(
    of=_turn_in_every_direction,
    when=_warm,
    # Each case: two dipoles, a temperature, and a distance; the last is just
    # inside the edge of the range.
    tried=[
        (2 * _debye, 2 * _debye, quantity("300 K"), quantity("0.8 nm")),
        (_debye, 3 * _debye, quantity("150 K"), quantity("1 nm")),
        (2 * _debye, 2 * _debye, quantity("300 K"), quantity("0.8 nm") * exact("1.0001")),
    ],
    within=exact("0.01"),
)
def keesom(p1, p2, temperature, r):
    """Dipoles that turn freely with the heat attract with energy -2 (k p1 p2)^2 / 3 kT r^6.

    Approximate: it keeps only the first term in (energy / kT), so it holds when the pull is
    small against heat. Colder or closer, dipoles lock in line and it fails.
    At the edge of the range, whatever the dipoles or the heat, the grid of 24 steps gives 0.5%
    below the formula, so `within` is twice that. Most of that is the next order of the physics,
    which a finer grid does not remove: it is 0.38% with 96 steps, and the grid adds the rest.
    """
    _above_zero(distance=r)

    # The pull is the constant over r^6, and it is negative: an attraction.
    return -keesom_c6(p1, p2, temperature) / r**6


# An atom bent by a dipole: Debye.


def _field_energy(p, polarizability_volume, r):
    """Bend an atom by the field of a dipole, made of two charges 0.01 nm apart and found with
    `electrostatics`, with the dipole along each of the 3 axes in turn. The energy of the bent
    atom is -1/2 a E^2, where the polarizability a is a' over k. Average the 3 turns."""
    # Charges 0.01 nm apart that make the dipole p, and the atom at r on the
    # third axis.
    d = quantity("0.01 nm")
    q = p / d
    zero = quantity("0 m")
    here = (zero, zero, r)

    # Point the dipole along each axis in turn, and add the energy of each.
    total = quantity("0 J")
    for axis in range(3):
        up, down = [zero, zero, zero], [zero, zero, zero]
        up[axis], down[axis] = d / 2, -d / 2
        field = _electrostatics.field([(q, tuple(up)), (-q, tuple(down))], here)
        total += -polarizability_volume / (2 * _k) * sum(e**2 for e in field)
    return total / 3


def _beyond_the_charges(p, polarizability_volume, r):
    """The atom is further than 0.25 nm from the dipole, 25 times the gap between its charges."""
    return r > quantity("0.25 nm")


@reduction(
    of=_field_energy,
    when=_beyond_the_charges,
    # Each case: a dipole, a polarizability volume, and a distance.
    tried=[
        (2 * _debye, quantity("1.5e-30 m^3"), quantity("0.5 nm")),
        (_debye, quantity("3.6e-30 m^3"), quantity("0.3 nm")),
        (4 * _debye, quantity("0.1e-30 m^3"), quantity("0.2501 nm")),  # the edge
    ],
    within=exact("0.001"),
)
def debye_induction(p, polarizability_volume, r):
    """A dipole p bends an atom of polarizability volume a' and pulls it: energy -k a' p^2 / r^6.

    This is the average over the directions of the dipole, and it needs no heat.
    Approximate: the atom is bent in proportion to the field, which fails for very strong ones.
    The raw side has charges 0.01 nm apart, so its pull differs from the formula by 1e-3 at
    0.2 nm and 6.7e-4 at 0.25 nm, the edge of the range; the bounds do not cover that gap.
    """
    _above_zero(polarizability_volume=polarizability_volume, distance=r)

    # The field of a dipole, squared and averaged over its directions, is
    # 2 (k p)^2 / r^6; half of a times that is the energy.
    return -_k * polarizability_volume * p**2 / r**6


# The pull between all atoms: London.


def london_c6(i1, i2, a1, a2):
    """London's constant C in the energy -C / r^6: (3/2) I1 I2 / (I1 + I2) a1' a2'.

    I are ionization energies and a' polarizability volumes, the polarizability over 4 pi eps0.
    """
    _above_zero(first_ionization=i1, second_ionization=i2, first_volume=a1, second_volume=a2)
    return exact("3/2") * i1 * i2 / (i1 + i2) * a1 * a2


def _volume(q, m, w):
    """The polarizability volume of a charge q and mass m on a spring of angular frequency w."""
    _above_zero(mass=m, angular_frequency=w)

    # A field E moves the charge q E / (m w^2), a dipole of q^2 E / (m w^2);
    # k times the dipole for each unit of field is the volume.
    return _k * q**2 / (m * w**2)


def _swaying_electrons(q1, m1, w1, q2, m2, w2, r):
    """Two charges on springs, one in each atom, pull on each other as dipoles do. Find the normal
    modes exactly, 3 pairs, and take the drop of the zero-point energy, a half hbar w a mode."""
    # How strongly the two swings are coupled, per unit of mass.
    g = _k * q1 * q2 / (r**3 * sqrt(m1 * m2))
    middle, half = (w1**2 + w2**2) / 2, (w1**2 - w2**2) / 2

    # Along the line between them the coupling is twice that across it. Each
    # pair of coupled swings has two new speeds, the roots of a 2 by 2 matrix.
    shift = quantity("0 J")
    for strength in (2, 1, 1):
        root = sqrt(half**2 + (strength * g) ** 2)
        shift += _hbar / 2 * (sqrt(middle + root) + sqrt(middle - root) - w1 - w2)
    return shift


def _loose(q1, m1, w1, q2, m2, w2, r):
    """The atoms are so far apart that 25 times the product of their polarizability volumes is
    less than r^6."""
    return 25 * _volume(q1, m1, w1) * _volume(q2, m2, w2) < r**6


# The charge and measured mass of an electron, and two angular frequencies
# of sway for the model atoms below (chosen, not measured).
_electron = use("particles").electron
_e, _me = _constants.elementary_charge, _electron.mass
_fast, _slow = quantity("2.4e16 s^-1"), quantity("1.0e16 s^-1")


@reduction(
    of=_swaying_electrons,
    when=_loose,
    # Each case: charge, mass, and speed of each atom's sway, and a distance.
    tried=[
        (_e, _me / 4, _fast, _e, _me / 4, _fast, quantity("0.5 nm")),
        (_e, _me / 4, _fast, _e, _me / 2, _slow, quantity("0.7 nm")),
        (_e, _me / 4, _fast, _e, _me / 4, _fast, quantity("0.21 nm")),
    ],
    within=exact("0.05"),
)
def london_of_oscillators(q1, m1, w1, q2, m2, w2, r):
    """The pull between two atoms is London's -(3/2) I1 I2 / (I1 + I2) a1' a2' / r^6, with
    I = hbar w for each atom's one swaying charge.

    Approximate: it keeps the first term in a1' a2' / r^6. Light takes time to cross, which
    weakens the pull beyond about 10 nm; that is not in this model.
    At the edge of the range the formula is 3.2% to 3.9% off, for five pairs of atoms, so `within`
    is the gap at the edge, rounded up.
    """
    _above_zero(distance=r)

    # Each swaying charge stands for an atom with I = hbar w.
    i1, i2 = _hbar * w1, _hbar * w2
    return -london_c6(i1, i2, _volume(q1, m1, w1), _volume(q2, m2, w2)) / r**6


# Three atoms at once: Axilrod and Teller.


def _apart(a, b):
    """The vector from `b` to `a`."""
    return [x - y for x, y in zip(a, b, strict=True)]


def _swaying_three(atoms):
    """A charge on a spring in each of three atoms, 9 swings in all, coupled as dipoles are. Find
    their speeds, and take the drop of the zero-point energy that no two atoms by themselves have.
    """

    _corners(atoms)  # Refuses what are not three atoms.

    def zero_point(some):
        """The zero-point energy of the coupled swings of these atoms.

        Speeds are measured against that of the first atom.
        """
        # One row for each atom and each axis: 3 swings an atom.
        rows = []
        for a, (volume, speed, place) in enumerate(some):
            for i in range(3):
                row = []
                for b, (other, its_speed, its_place) in enumerate(some):
                    # An atom's own swing: its speed squared, on its own axis.
                    if a == b:
                        row += [(speed / some[0][1]) ** 2 if i == j else exact(0) for j in range(3)]
                        continue

                    # Another atom's swing pulls on this one as a dipole
                    # does: (delta_ij - 3 n_i n_j) / r^3, with n the unit
                    # vector between them.
                    away = _apart(place, its_place)
                    far = sqrt(_dot(away, away))
                    link = sqrt(volume * other) / far**3 * speed * its_speed / some[0][1] ** 2
                    bend = [3 * away[i] * away[j] / far**2 for j in range(3)]
                    row += [link * (int(i == j) - bend[j]) for j in range(3)]
                rows.append([_variation.whole(x) for x in row])

        # The squares of the speeds of the coupled swings are the matrix's
        # eigenvalues; each swing keeps half a quantum, hbar w / 2.
        alone = [[_variation.ONE * (i == j) for j in range(len(rows))] for i in range(len(rows))]
        squares = [exact(x) / _variation.ONE for x, _ in _variation.states(rows, alone)]
        return _hbar * some[0][1] / 2 * sum(sqrt(x) for x in squares)

    # Take away what each pair has by itself.
    pairs = [[atoms[0], atoms[1]], [atoms[0], atoms[2]], [atoms[1], atoms[2]]]
    single = sum(3 * _hbar * speed / 2 for _, speed, _ in atoms)
    # Three pairs count each atom twice, and it is there only once.
    return zero_point(atoms) - sum(map(zero_point, pairs)) + single


def _corners(atoms):
    """The squares of the three sides, the cosine of the angle at each atom times the two sides
    there, and 1 + 3 cos a cos b cos c for the three angles.

    This is where atoms that make no sense are refused, for the formula and the raw physics.
    """
    if len(atoms) != 3:
        raise ChemError(f"give three atoms, not {len(atoms)}")
    _three_above_zero(*((volume, speed) for volume, speed, _ in atoms))
    if any(len(place) != 3 for _, _, place in atoms):
        raise ChemError("the place of each atom must have 3 components, x, y and z")

    # The three sides, each from one atom to the next around the triangle.
    places = [place for _, _, place in atoms]
    sides = [_apart(places[j], places[i]) for i, j in ((0, 1), (1, 2), (2, 0))]
    squares = [_dot(side, side) for side in sides]
    if not all(square > 0 * square for square in squares):
        raise ChemError("two of the atoms are in the same place; give each a place of its own")
    # At each corner, the angle between two sides that both start there.
    bends = [-_dot(sides[k], sides[k - 1]) for k in range(3)]

    # The three cosines, multiplied: the product of the bends over the
    # squares of all three sides.
    turned = 3 * bends[0] * bends[1] * bends[2] / (squares[0] * squares[1] * squares[2])
    return squares, bends, 1 + turned


def _three_loose(atoms):
    """The next term is at most 1/25 of the first: 3/2 of the sum over the atoms of
    a (1 + cos^2) (far / (near near'))^3, over the size of 1 + 3 cos cos cos. For each atom, a is
    its volume, the angle is its own, near and near' are its two sides, and far is the third.

    In the first term the sway goes around the triangle. In the next one it goes from an atom to
    another and back, and then to the third and back, so the atom in the middle leans twice. That
    is why the volume of one atom alone counts, and not only products of two. How it sways makes
    the term a little smaller than here, and never larger. In 40,000 triangles of unlike atoms,
    tried apart from this library, the formula was at most 4.1% off.
    """
    try:
        squares, bends, turned = _corners(atoms)
    except ChemError:
        return False  # What are not three atoms is outside, and the formula says why.
    if turned == 0:
        return False

    # The size of the next term, from each atom in turn.
    total = exact(0)
    for k, (volume, _, _) in enumerate(atoms):
        near = squares[k] * squares[k - 1]
        far = squares[(k + 1) % 3]
        total = total + volume * (1 + bends[k] ** 2 / near) * sqrt((far / near) ** 3)
    return exact("3/2") * total <= abs(turned) / 25


def _three_above_zero(one, two, three):
    """Refuse a volume or a speed that is zero or less, and say whose."""
    (a, u), (b, v), (c, w) = one, two, three
    _above_zero(first_volume=a, second_volume=b, third_volume=c)
    _above_zero(first_speed=u, second_speed=v, third_speed=w)


def three_constant(one, two, three):
    """The constant of the pull of three atoms, from a volume and a speed of sway for each.

    For three alike it is 9/16 of the cube of the volume times hbar and the speed.
    """
    _three_above_zero(one, two, three)
    (a, u), (b, v), (c, w) = one, two, three

    # A mean of the three speeds that is 3 u / 8 when all three are u.
    speeds = u * v * w * (u + v + w) / ((u + v) * (v + w) * (w + u))
    return exact("3/2") * _hbar * speeds * a * b * c


def _triangle(side, other=None, height=None):
    """Two atoms at a distance, and a third one beside the first."""
    zero = 0 * side
    return (zero, zero, zero), (side, zero, zero), (other or side / 2, height or zero, zero)


# A polarizability volume like argon's (its measured value is given below),
# and a distance between atoms for the cases that follow.
_small = quantity("1.664e-30 m^3")  # As argon.
_near = quantity("0.9 nm")


@reduction(
    of=_swaying_three,
    when=_three_loose,
    # A triangle of equal sides (0.8660254 is root 3 over 2), three atoms in a
    # line, and three unlike atoms in a right triangle.
    tried=[
        ([(_small, _fast, p) for p in _triangle(_near, height=_near * exact("0.8660254"))],),
        ([(_small, _fast, p) for p in _triangle(_near, other=2 * _near)],),
        (
            [
                (volume, speed, p)
                for volume, speed, p in zip(
                    (_small, _small / 2, 2 * _small),
                    (_fast, _slow, _fast / 2),
                    _triangle(_near, other=0 * _near, height=exact("6/5") * _near),
                    strict=True,
                )
            ],
        ),
    ],
    within=exact("0.05"),
)
def axilrod_teller(atoms):
    """Three atoms have an energy that no two of them have: C (1 + 3 cos a cos b cos c) / (r s t)^3.

    The three angles and sides are those of their triangle. Give each atom as its polarizability
    volume, the speed of its sway, and its place. In a triangle of equal sides the atoms are pushed
    apart, and in a line they are pulled together.
    Approximate: it keeps the first term in the volumes over the cubes of the distances. The next
    one always pulls, and grows with the largest atom. Without it, the formula is 11% off for three
    argon atoms that touch, and 25% if they stand in a line.
    """
    # (r s t)^3 is the product of the squares of the sides, to the power 3/2.
    squares, _, turned = _corners(atoms)
    product = squares[0] * squares[1] * squares[2]
    constant = three_constant(*((volume, speed) for volume, speed, _ in atoms))
    return constant * turned / (product * sqrt(product))


# The shape of the whole pair: Lennard-Jones.


def _a_pair_with_a_depth_and_a_distance(energy, epsilon, sigma, r):
    """The depth, the size, and the distance are above zero."""
    return epsilon > 0 * epsilon and sigma > 0 * sigma and r > 0 * r


@law(
    when=_a_pair_with_a_depth_and_a_distance,
    source="Lennard-Jones, Proc. R. Soc. A 106:463 (1924), doi:10.1098/rspa.1924.0082",
)
def lennard_jones(energy, epsilon, sigma, r):
    """The energy of two atoms is 4 e ((s/r)^12 - (s/r)^6): the pull falls as 1/r^6, and a wall
    that rises as 1/r^12 stops them. It is zero at r = s and lowest, -e, at 2^(1/6) s.

    Approximate: the 1/r^12 is chosen for easy sums and has no basis in theory.
    """
    # The given energy agrees with the formula, to its bounds.
    return agrees(energy, lennard_jones_energy(epsilon, sigma, r))


def lennard_jones_energy(epsilon, sigma, r):
    """The Lennard-Jones energy of a pair."""
    _above_zero(depth=epsilon, sigma=sigma, distance=r)

    # x is (s/r)^6, so x squared is (s/r)^12.
    x = (sigma / r) ** 6
    return 4 * epsilon * (x * x - x)


def lowest_point(sigma):
    """The distance where the Lennard-Jones pair has the least energy."""
    _above_zero(sigma=sigma)

    # The sixth root of two, times sigma.
    return sigma * exp(log(2) / 6)


# Many atoms at their least energy: how close two of them can come.

_CROWD = (
    "Yuhjtman, A sensible estimate for the stability constant of the Lennard-Jones potential,"
    " J. Stat. Phys. 160, 1684 (2015), doi:10.1007/s10955-015-1300-3, arXiv:1501.05248,"
    " Corollary 3.3"
)

# Yuhjtman's bound in units of the pair's lowest point: he writes the pair energy as
# r^-12 - 2 r^-6, which is least at r = 1.
closest_fraction = exact("0.684")


def _a_cluster_with_a_size(closest, sigma):
    """The size and the closest distance are above zero."""
    return sigma > 0 * sigma and closest > 0 * closest


@law(when=_a_cluster_with_a_size, source=_CROWD)
def no_two_atoms_crowd(closest, sigma):
    """In a least-energy cluster of Lennard-Jones atoms, no two are closer than 0.684 of the
    pair's lowest point 2^(1/6) sigma, that is about 0.768 sigma.

    It is proved, not computed, for any number of atoms in three dimensions, all of one kind,
    whose energy is the sum of Lennard-Jones pair energies with no three-body term. It says
    nothing about an arrangement that is not of least energy.
    """
    return closest > closest_fraction * lowest_point(sigma)


# Measured. Argon pair, from a spectrum of the dimer: depth 99.2(10) per cm and distance 3.761(3) A,
# Herman et al., quoted in arXiv:2304.14719, section 1. Its C6 of 64.2295 atomic units is a
# calculation (same paper, section 3), not a measurement.
# The depth is in waves per cm; h c turns it into an energy.
_depth = (
    _constants.planck * _constants.speed_of_light * measured("99.2(10) cm^-1", "herman-2304-14719")
)
_distance = measured("0.3761(3) nm", "herman-2304-14719")
argon_c6_atomic_units = exact("64.2295")
_c6_published = argon_c6_atomic_units * _hartree * _bohr**6

# Argon: ionization energy NIST WebBook, polarizability volume CCCBDB (1997Oln/Can).
_argon_i = measured("15.759(1) eV", "nist-webbook")
_argon_a = measured("1.664(1)e-30 m^3", "nist-cccbdb-22")

# Argon's van der Waals constants, Wikipedia "Van der Waals constants (data page)".
argon = thing(
    "argon",
    attraction=exact("1.355") * quantity("1 L^2 bar mol^-2"),
    size=exact("0.03201") * quantity("1 L/mol"),
)

# The atomic unit of C6 (hartree times bohr^6), Avogadro's number, and a
# room temperature of 300 K.
_au = _hartree * _bohr**6
_n_a = _constants.avogadro
_room = quantity("300 K")

# Boiling points. Water and hydrogen sulfide: NIST WebBook, "Tboil" and "T boil" (Goodwin, 1983).
# Hydrogen selenide and telluride: Wikipedia chemboxes, -41.25 C and -2.2 C. It gives no error, so
# the last digit is taken as good to one unit, and H2Te decomposes above -2 C.
# NIST WebBook, water, Tboil, average of 7 values
_boil = {
    "water": measured("373.17(4) K", "nist-webbook"),
    "hydrogen sulfide": measured("212.87(7) K", "nist-webbook"),
    "hydrogen selenide": measured("231.90(10) K", "wikipedia-hydrogen-selenide"),
    "hydrogen telluride": measured("270.9(10) K", "wikipedia-hydrogen-telluride"),
}
# Ionization energy: NIST WebBook. Polarizability volume: NIST CCCBDB list of experimental
# polarizabilities. Dipole moment: NIST CCCBDB list of experimental dipole moments, which gives no
# uncertainty, so one unit in the last digit is taken (the bound is three of them).
_water = thing(
    "water",
    ionization=measured("12.621(2) eV", "nist-webbook"),
    volume=measured("1.501(1)e-30 m^3", "nist-cccbdb-22"),
    dipole=measured("1.857(1)", "nist-cccbdb-22") * _debye,
)
# The dipole of a water molecule in the gas, for programs that build on this one.
water_dipole = _water.dipole
_sulfide = thing(
    "hydrogen sulfide",
    ionization=measured("10.457(12) eV", "nist-webbook"),
    volume=measured("3.631(1)e-30 m^3", "nist-cccbdb-22"),
    dipole=measured("0.977(1)", "nist-cccbdb-22") * _debye,
)


def weak_pull(molecule_, temperature):
    """The constant of -C / r^6 for two alike molecules: London's, Keesom's, and Debye's, which
    is twice k a' p^2 since each molecule bends the other."""
    # All three parts fall as 1/r^6, so their constants add.
    return (
        london_c6(molecule_.ionization, molecule_.ionization, molecule_.volume, molecule_.volume)
        + keesom_c6(molecule_.dipole, molecule_.dipole, temperature)
        + 2 * _k * molecule_.volume * molecule_.dipole**2
    )


@theorem
def a_distance_or_a_temperature_of_zero_or_less_is_refused():
    """A negative distance gave an energy; zero or less is refused with what to change.

    A reduction is silent outside its range, so a negative distance is outside the range of
    `keesom` and it is the formula that refuses it. A direction with two components is refused too.
    """
    # Sample values: two debye, 1 nm, and a Lennard-Jones pair.
    p, r = 2 * _debye, quantity("1 nm")
    sigma, eps = quantity("0.335 nm"), quantity("2e-21 J")
    nothing = quantity("0 K")

    # Each must be refused, with a message that says what to change.
    refusals = (
        lambda: keesom_c6(p, p, nothing),
        lambda: keesom.formula(p, p, _room, -r),
        lambda: point_dipoles(_e, quantity("0.1 nm"), (0, 0, 1), (0, 0, 1), -r),
        lambda: lennard_jones_energy(eps, sigma, -sigma),
        lambda: lennard_jones_energy(eps, 0 * sigma, sigma),
        lambda: point_dipoles(_e, quantity("0.1 nm"), (0, 1), (0, 0, 1), r),
    )
    refused = 0
    for ask in refusals:
        try:
            ask()
        except ChemError as error:
            refused += "must be above zero" in str(error) or "3 components" in str(error)
    return refused == len(refusals) and not keesom.applies(p, p, _room, -r)


@theorem
def dipoles_in_a_line_pull_and_dipoles_side_by_side_push():
    """Head to tail dipoles attract, and parallel ones side by side repel, by half as much."""
    q, d, r = quantity("1e-19 C"), quantity("0.1 nm"), quantity("3 nm")

    # Along the line between them (z), and across it (x).
    z, x = (0, 0, 1), (1, 0, 0)
    line, side = point_dipoles(q, d, z, z, r), point_dipoles(q, d, x, x, r)
    return line < 0 * line and side > 0 * side and agrees(line, -2 * side)


@theorem
def dipoles_closer_than_20_lengths_are_not_points():
    """At 3 lengths the point formula is 5% or more off, and the range says so."""
    # Two dipoles in a line, 0.3 nm apart: three times their own length.
    case = quantity("1.6e-19 C"), quantity("0.1 nm"), (0, 0, 1), (0, 0, 1), quantity("0.3 nm")
    return not dipole_dipole.applies(*case) and abs(
        dipole_dipole.raw(*case) / dipole_dipole.formula(*case) - 1
    ) > exact("0.05")


@theorem
def dipoles_whose_leading_term_vanishes_are_not_points():
    """Two parallel dipoles at 54.7 degrees from the line between them have no first term, so the
    point formula says 0 and the charges do not: the range refuses them."""
    sin, cos = exact("0.8164965809"), exact("0.5773502692")  # tan^2 = 2, to ten digits

    # Both dipoles point the same way, 54.7 degrees from the third axis.
    u = (sin, 0, cos)
    case = quantity("1.6e-19 C"), quantity("0.1 nm"), u, u, quantity("2.0001 nm")
    return not dipole_dipole.applies(*case) and dipole_dipole.gap(*case) > exact("0.5")


@theorem
def dipoles_that_turn_attract_as_1_over_r_6_and_1_over_t():
    """Double the distance, and the pull falls 64 times. Double the heat, and it halves."""
    # Two dipoles of two debye each, 1 nm apart at 300 K.
    p, r = 2 * _debye, quantity("1 nm")
    base = keesom(p, p, _room, r)
    return (
        base < 0 * base
        and agrees(keesom(p, p, _room, 2 * r), base / 64)
        and agrees(keesom(p, p, 2 * _room, r), base / 2)
    )


@theorem
def two_waters_in_contact_are_too_close_for_turning_dipoles():
    """At 0.28 nm, the contact of a hydrogen bond, the energy is 3 kT and the dipoles lock.

    The free-turning formula fails: the true average, found by weighing every direction, is
    at least 20% weaker than it says (the grid of directions is coarse there, so no closer claim).
    """
    # Two waters at about their boiling point, 0.28 nm apart.
    case = _water.dipole, _water.dipole, quantity("373 K"), quantity("0.28 nm")

    # Out of range; the full average is still a pull, but under 80% of the
    # formula's.
    return (
        not keesom.applies(*case)
        and keesom.raw(*case) < 0 * keesom.formula(*case)
        and keesom.raw(*case) / keesom.formula(*case) < exact("0.8")
    )


@theorem
def a_dipole_bends_an_atom_and_pulls_it_with_no_heat_needed():
    """The pull on a polarizable atom is an attraction, and it falls 64 times when the distance
    doubles. It takes no temperature."""
    # A dipole of two debye, and an atom about as polarizable as argon.
    p, a = 2 * _debye, quantity("1.6e-30 m^3")
    near, far = quantity("0.4 nm"), quantity("0.8 nm")
    pull = debye_induction(p, a, near)
    return pull < 0 * pull and agrees(debye_induction(p, a, far), pull / 64)


@theorem
def inside_the_range_of_0_25_nm_the_bent_atom_formula_is_refused():
    """A water dipole 0.05 nm from an argon atom is closer than the charges
    allow, so the formula for a bent atom is not offered."""
    case = _water.dipole, _argon_a, quantity("0.05 nm")
    return not debye_induction.applies(*case)


@theorem
def london_pulls_atoms_with_no_dipole_and_falls_as_1_over_r_6():
    """Two atoms with no dipole still attract, by the sway of their charges,
    and the pull falls 64 times when the distance doubles."""
    # Model atoms: an electron's charge on a quarter of its mass.
    q, m = _e, _me / 4
    near, far = quantity("0.6 nm"), quantity("1.2 nm")
    pull = london_of_oscillators(q, m, _fast, q, m, _fast, near)
    return pull < 0 * pull and agrees(
        london_of_oscillators(q, m, _fast, q, m, _fast, far), pull / 64
    )


@theorem
def london_needs_the_atoms_apart_and_fails_when_they_nearly_overlap():
    """Pressed to 0.17 nm, the swaying charges lock together: the true pull is 16% stronger."""
    # The same model atoms, pressed to 0.17 nm.
    case = _e, _me / 4, _fast, _e, _me / 4, _fast, quantity("0.17 nm")
    return not london_of_oscillators.applies(*case) and abs(
        london_of_oscillators.raw(*case) / london_of_oscillators.formula(*case) - 1
    ) > exact("0.05")


@theorem
def london_gives_argon_85_percent_of_the_published_c6():
    """Measured ionization energy and polarizability give 54.8 atomic units. The published
    ab initio value is 64.2295, so London's formula is about 15% low; it uses one sway only."""
    # London's C6 from argon's measured numbers, over the published one.
    ratio = london_c6(_argon_i, _argon_i, _argon_a, _argon_a) / _c6_published
    return exact("0.8") < ratio < exact("0.9")


def _argon_three(*places):
    """Three atoms that sway like argon, at places in units of the distance where two touch."""
    return [(_small, _fast, tuple(x * _contact for x in place)) for place in places]


# Where two argon atoms touch: the distance of the measured pair, Herman et al.
_contact = _simulation.middle(_distance)


@theorem
def three_atoms_push_in_a_triangle_and_pull_in_a_line():
    """Three pulls do not add up to the energy of three. In a line the third atom helps."""
    # Argon-like atoms 0.9 nm apart, in a triangle of equal sides and in a line.
    triangle = [(_small, _fast, p) for p in _triangle(_near, height=_near * exact("0.8660254"))]
    line = [(_small, _fast, p) for p in _triangle(_near, other=2 * _near)]
    nothing = quantity("0 J")

    # A positive energy pushes, and a negative one pulls.
    return axilrod_teller(triangle) > nothing > axilrod_teller(line)


@theorem
def three_alike_have_nine_sixteenths():
    """Their constant is 9/16 of hbar and the speed times the cube of the volume."""
    one = _small, _fast
    return agrees(three_constant(one, one, one), exact("9/16") * _hbar * _fast * _small**3)


@theorem
def three_argon_atoms_that_touch_lose_a_hundredth():
    """The raw swings push them apart by 1% of the pulls between pairs. It adds up in a crystal,
    where each atom is in many triangles.

    They are too close for the formula, which is 11% off there, so its range refuses them.
    """
    # Three argon-like atoms, each touching the other two.
    three = _argon_three((0, 0, 0), (1, 0, 0), (exact("1/2"), exact("0.8660254"), 0))

    # The three pair pulls, by London's formula, and the share of them that
    # the raw swings of three take back.
    sway = _hbar * _fast
    pairs = 3 * london_c6(sway, sway, _small, _small) / _contact**6
    lost = axilrod_teller.raw(three) / pairs
    return (
        not axilrod_teller.applies(three)
        and exact("0.009") < lost < exact("0.012")
        and abs(axilrod_teller.formula(three) / axilrod_teller.raw(three) - 1) > exact("0.05")
    )


@theorem
def at_117_degrees_three_atoms_have_no_first_term():
    """There 1 + 3 cos a cos b cos c is zero, so what is left is the next term, which the formula
    does not have. The range keeps away from such angles."""
    # The third atom at cos = -0.454, sin = 0.891 from the first: an angle of
    # about 117 degrees there, in units of the contact distance.
    bent = [(0, 0, 0), (2, 0, 0), (2 * exact("-0.454"), 2 * exact("0.891"), 0)]
    three = _argon_three(*bent)
    return not axilrod_teller.applies(three) and axilrod_teller.gap(three) > exact("0.5")


@theorem
def london_gives_hydrogen_a_sixth_too_much():
    """Here the right answer is known, from `far_atoms`: one sway is not the whole atom.

    With the energy that takes hydrogen apart, 1/2 hartree, and its volume, 9/2 cubic Bohr radii,
    London's formula gives 7.6 for two atoms and 25.6 for three. Right are 6.5 and 21.6.
    """
    # Hydrogen as one sway: its ionization energy and its volume.
    energy, volume = _hartree / 2, _far.polarizability() * _bohr**3
    one = volume, energy / _hbar

    # London's constants for two and for three, in atomic units.
    two = london_c6(energy, energy, volume, volume) / (_hartree * _bohr**6)
    three = three_constant(one, one, one) / (_hartree * _bohr**9)

    # The right answers: bounds on C6 for two, and five sways for three.
    low, high = _far.london_constant()
    sways = _far.sways(5)
    return (
        exact("1.16") < two / high
        and two / low < exact("1.18")
        and exact("1.17") < three / _far.constant_of_three(sways, sways, sways) < exact("1.19")
    )


@theorem
def lennard_jones_is_lowest_at_the_sixth_root_of_two_sigma():
    """At 2^(1/6) sigma the energy is -e, it is zero at sigma, and 3% closer
    or further it is higher."""
    # A sample pair; the claim holds for any sigma and depth.
    sigma, eps = quantity("0.335 nm"), quantity("2e-21 J")
    there = lowest_point(sigma)
    return (
        lennard_jones(-eps, eps, sigma, there)
        and lennard_jones(quantity("0 J"), eps, sigma, sigma)
        and agrees(lennard_jones_energy(eps, sigma, there), -eps)
        and lennard_jones_energy(eps, sigma, there * exact("0.97")) > -eps
        and lennard_jones_energy(eps, sigma, there * exact("1.03")) > -eps
    )


@theorem
def lennard_jones_refuses_a_wrong_depth_and_a_wrong_power():
    """The law is false for twice the depth at the lowest point, and for an
    energy with the powers 6 and 3 in place of 12 and 6."""
    eps, sigma = quantity("2e-21 J"), quantity("0.335 nm")

    # (s/r)^3 at r = 2 s, for the wrong powers.
    x = (sigma / (2 * sigma)) ** 3
    return not lennard_jones(-2 * eps, eps, sigma, lowest_point(sigma)) and not lennard_jones(
        -4 * eps * (x - x * x), eps, sigma, 2 * sigma
    )


@theorem
def one_lennard_jones_shape_cannot_fit_argon_depth_and_c6():
    """With argon's measured depth and distance, Lennard-Jones has a C6 of 2 e Rm^6, 1.8 times
    the published one. Fit to the pull, it would be too shallow. The 1/r^12 wall is to blame."""
    # 4 e s^6 with s = Rm / 2^(1/6) is 2 e Rm^6.
    c6_shape = 2 * _depth * _distance**6
    return exact("1.7") < c6_shape / _c6_published < exact("1.9")


@theorem
def argons_pull_alone_at_the_minimum_is_about_its_depth():
    """-C6 / Rm^6 is 1.10 times the depth; the wall and the next terms take up the difference."""
    return exact("1.0") < _c6_published / _distance**6 / _depth < exact("1.2")


@theorem
def argons_van_der_waals_constants_give_its_critical_temperature():
    """The gas of `gases` has Tc = 8 a / 27 R b = 150.9 K, and the measured is 150.86(10) K
    (NIST WebBook, argon, Tc, TRC 0.1 K)."""
    return agrees(_gases.critical_temperature(argon), measured("150.86(10) K", "nist-webbook"))


@theorem
def the_pair_pull_gives_argons_van_der_waals_a_about_a_third_too_big():
    """Count the pull -C6 / r^6 outside a hard ball whose size b fixes: a = 4 pi^2 N^3 C6 / 9 b.

    It gives 1.84 against the measured 1.355 (L^2 bar / mol^2): the atoms are not hard, and
    some pairs are further apart than the ball. The size of `a` is right to within 40%, and
    the critical temperature that goes with it, too high by a third, shows the error.
    """
    a = 4 * pi**2 * _n_a**3 * _c6_published / (9 * argon.size)

    # A gas with that attraction and argon's size, to find its critical point.
    pair = thing("pair", attraction=a, size=argon.size)
    return exact("1.2") < a / argon.attraction < exact("1.5") and _gases.critical_temperature(
        pair
    ) > quantity("190 K")


@theorem
def at_equal_spacing_water_pulls_only_a_quarter_harder_than_hydrogen_sulfide():
    """At 300 K, with London's, Keesom's, and Debye's parts, water's pull -C / r^6 is 25% above
    that of hydrogen sulfide, whose boiling point is 212.87 K. If the boiling point followed the
    pull, water would boil near 266 K. It boils at 373.17 K, 107 K later.

    This is a crude comparison, not a law, and it does not show that hydrogen bonds are the
    reason. It holds the spacing equal, but a water molecule is smaller than one of hydrogen
    sulfide, so at contact its pull would be larger. It shows only that water is not much more
    polar or polarizable per molecule than its neighbour.
    """
    # Scale H2S's boiling point by how much harder water pulls.
    ratio = weak_pull(_water, _room) / weak_pull(_sulfide, _room)
    guess = ratio * _boil["hydrogen sulfide"]
    return exact("1.15") < ratio < exact("1.35") and guess + quantity("80 K") < _boil["water"]


@theorem
def the_heavier_hydrides_boil_later_as_their_polarizability_grows():
    """H2S, H2Se, H2Te: London's pull grows with size, and so does the boiling point.

    Water breaks the trend: from H2S and H2Se, a straight line in polarizability volume gives
    about 177 K at water's 1.501, and water boils almost 200 K above it. A line through two points
    is crude, and polarizability stands for size here; the usual reading is hydrogen bonding.
    """
    s, se = _boil["hydrogen sulfide"], _boil["hydrogen selenide"]
    te = _boil["hydrogen telluride"]
    a_s, a_se = _sulfide.volume, measured("4.770(1)e-30 m^3", "nist-cccbdb-22")

    # A straight line through H2S and H2Se, read at water's volume.
    line = s + (se - s) * (_water.volume - a_s) / (a_se - a_s)
    return s < se < te and a_s < a_se and _boil["water"] - line > quantity("150 K")


@theorem
def the_pair_has_a_depth_a_size_and_a_distance_above_zero():
    """A pair at no distance, or with no depth, is refused and not found to be wrong."""
    depth, size = quantity("1 kJ/mol"), quantity("300 pm")
    return lennard_jones.applies(0 * depth, depth, size, size) and not any(
        lennard_jones.applies(0 * depth, e, s, r)
        for e, s, r in ((0 * depth, size, size), (depth, 0 * size, size), (depth, size, 0 * size))
    )


@theorem
def two_atoms_at_their_lowest_point_keep_the_bound():
    """The least-energy cluster of two atoms is the pair at its lowest point, 2^(1/6) sigma,
    which is further than the bound; the bound is about 0.768 sigma, so more than half a sigma,
    and a pair at 0.6 of the lowest point breaks it."""
    sigma = quantity("0.34 nm")
    there = lowest_point(sigma)
    bound = closest_fraction * there
    return (
        no_two_atoms_crowd(there, sigma)
        and not no_two_atoms_crowd(exact("0.6") * there, sigma)
        and bound < there
        and 2 * bound > sigma
        and exact("0.767") * sigma < bound < exact("0.768") * sigma
        and not no_two_atoms_crowd.applies(there, 0 * sigma)
    )


@theorem
def every_pair_closer_than_0_65_passes_the_proof_s_hand_step():
    """The step of Yuhjtman's proof that he checks by hand, for every distance a with
    0 < a <= 0.65, in the pair's own units where the lowest point is 1:
    -a^-12 + 2 a^-6 + 26.95 a^-3 < 0, that is 2 a^6 + 26.95 a^9 < 1.

    Only this inequality is proved here. That an atom so placed has energy to spare, and the rest
    of Corollary 3.3, are Yuhjtman's and not checked here.
    """
    a = unknown("closest distance in units of the lowest point")
    with given(a > 0, a <= exact("0.65")):
        energy_to_spare = show(-(a**-12) + 2 * a**-6 + exact("26.95") * a**-3 < 0)
        cleared = show(2 * a**6 + exact("26.95") * a**9 < 1)
        return energy_to_spare and cleared
