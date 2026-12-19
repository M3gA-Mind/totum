"""Many atoms that sway together: the weak attraction when every atom feels all the others at once.

`weak_attractions` adds the pull up over pairs of atoms, and over three. In a chain, a film, or a
crystal each atom sways in the field of all the rest, and the sums over pairs and triples are only
the first terms of what happens. This program keeps all of it, with the model of Tkatchenko and
others (Phys. Rev. Lett. 108, 236402 (2012)): each atom is one charge on a spring, whose sways
along x, y, and z are 3 oscillators, and they pull on each other as dipoles do.

For N atoms the swings are the eigenvectors of a 3N by 3N matrix. Block i, i has the square of the
frequency of atom i, w_i^2, on the diagonal. Block i, j has w_i w_j sqrt(a_i a_j) T_ij, where a is
the polarizability and T_ij = (1 - 3 n n) / R^3 is the field of a dipole, with n the unit vector
between the atoms (Ambrosetti and others, J. Chem. Phys. 140, 18A508 (2014), eqs. A2 and A3). If
l_p are the eigenvalues, the energy of the weak attraction is the fall of the zero-point energy:

    E = 1/2 sum_p sqrt(l_p) - 3/2 sum_i w_i.

Every eigenvalue is found by `matrices` with a bound that is certain, and `sway_energy` carries the
bound into the energy. Atoms so near that a swing has no spring left (an eigenvalue at or below
0) are refused.

What comes out of the matrix is the sum over pairs and triples, and more:

- To second order in the coupling it is London's pull between each pair, -(3/2) w_i w_j / (w_i +
  w_j) a_i a_j / R^6, and `pair_sway` is that. For alike atoms the sum is tr(T^2) a^2 / 16 w, and
  tr(T^2) is 6 / R^6 for each ordered pair.
- To third order it adds the triple dipole energy of Axilrod, Teller, and Muto, `triple_sway`,
  which agrees with `weak_attractions.axilrod_teller` and, for alike atoms, with a^3 tr(T^3) w /
  32 (Willby and others, arXiv:2407.04111, eq. 3).
- What is left is the many-body part: `nonadditive` is the energy of all atoms less that of each
  pair, worked out the same way. It grows with the number of atoms around each one, and has either
  sign.

Atoms are given as their polarizability, the frequency of their sway, and their place, as a number
of Bohr radii cubed, hartrees (h-bar is 1), and Bohr radii. Argon is from Lang, Przybytek and
Lesiuk (arXiv:2304.14719): a static polarizability of 11.08 (their ref. 71) and C6 of 64.2295
(their fit of the pair potential, a calculation). The one frequency that gives that C6 by London's
formula is w = 4 C6 / (3 a^2).

This is the model of dipoles and not the whole atom. It has no overlap of clouds and no exchange, so
it is for atoms that do not touch, and it has one frequency for each atom, as `weak_attractions`
does. With the undamped coupling, atoms nearer than about (2 a)^(1/3) (2.8 for argon) have no
spring left. `damped_energy` attenuates the coupling at short range before solving the same
oscillator problem. `cloud_attraction` supplies the polarizabilities and radii for molecules.
"""

from fractions import Fraction as _Fraction
from math import factorial as _factorial
from math import isqrt as _isqrt

_counting = use("counting")
_matrices = use("matrices")
_variation = use("variation")
_weak = use("weak_attractions")
_far = use("far_atoms")
_hydrogen = use("hydrogen")
_constants = use("constants")

# Atomic units: the hartree and the Bohr radius, in SI.
hartree = _far.hartree
bohr = _hydrogen.bohr_radius

# Argon, in atomic units. Static polarizability 11.08, and the C6 of the pair 64.2295: Lang,
# Przybytek and Lesiuk, arXiv:2304.14719, section 3 and the text after eq. 25. Neither comes with
# an error here, so none is claimed for what follows from them. The distance is that of the minimum
# of the pair, 3.761 angstroms (Herman and others, in the same paper), 7.107 Bohr radii, taken as
# 71/10.
ARGON_POLARIZABILITY = exact("11.08")
ARGON_C6 = _weak.argon_c6_atomic_units
ARGON_FREQUENCY = 4 * ARGON_C6 / (3 * ARGON_POLARIZABILITY**2)
ARGON_DISTANCE = exact("7.1")


def argon(*place):
    """An atom with the polarizability and the frequency of argon, at a place in Bohr radii."""
    return ARGON_POLARIZABILITY, ARGON_FREQUENCY, tuple(exact(x) for x in place)


# --- The matrix of swings -----------------------------------------------------------------------


def _atoms_checked(atoms):
    """Refuse what are not at least two atoms, each with a polarizability, a frequency, and a
    place of its own, and say which."""
    if len(atoms) < 2:
        raise ChemError(f"give two atoms or more, not {len(atoms)}")
    places = set()
    for number, atom in enumerate(atoms):
        if len(atom) != 3 or len(atom[2]) != 3:
            raise ChemError(
                f"atom {number} needs a polarizability, a frequency, and a place with x, y, z"
            )
        polarizability, frequency, place = atom
        if not (polarizability > 0 and frequency > 0):
            raise ChemError(f"the polarizability and frequency of atom {number} must be above 0")
        if tuple(place) in places:
            raise ChemError("two atoms are in the same place; give each a place of its own")
        places.add(tuple(place))


def _length(square):
    """The root of a square distance: exact if it is a whole root, and with a bound if not."""
    fraction = _Fraction(exact(square))
    top, bottom = _isqrt(fraction.numerator), _isqrt(fraction.denominator)
    if top * top == fraction.numerator and bottom * bottom == fraction.denominator:
        return exact(_Fraction(top, bottom))
    return sqrt(exact(square))


def _between(one, other):
    """The vector from `other` to `one`, and its length, as the exact square and the root."""
    away = [x - y for x, y in zip(one, other, strict=True)]
    square = sum(x * x for x in away)
    return away, square, _length(square)


def _dipole_field(one, other, damping_range=None):
    """The 3 by 3 block T of the field that a dipole at `other` makes at `one`, per unit dipole."""
    away, square, length = _between(one, other)
    field = 1 / (square * length)
    if damping_range is not None:
        # Ambrosetti et al., Eqs. (13) and (14): damp the tensor, before diagonalization.
        field /= 1 + exp(6 * (1 - length / damping_range))
    return [
        [(int(i == j) - 3 * away[i] * away[j] / square) * field for j in range(3)] for i in range(3)
    ]


def coupling(atoms):
    """The matrix T of dipoles on dipoles, 3N by 3N, with zeros down the blocks of the diagonal."""
    return _coupling(atoms)


def _coupling(atoms, ranges=None):
    """Build the dipole blocks once, damping them if pair ranges were supplied."""
    _atoms_checked(atoms)
    zero = [[exact(0)] * 3] * 3
    blocks = [[zero for _ in atoms] for _ in atoms]
    for i, (_, _, one) in enumerate(atoms):
        for j, (_, _, other) in enumerate(atoms[:i]):
            damping_range = None if ranges is None else ranges[i] + ranges[j]
            blocks[i][j] = blocks[j][i] = _dipole_field(one, other, damping_range)
    return _matrices.Matrix(
        [entry for block in row for entry in block[axis]] for row in blocks for axis in range(3)
    )


def _swings(atoms, ranges=None):
    """The matrix whose eigenvalues are the squares of the 3N frequencies of the coupled swings."""
    field = _coupling(atoms, ranges)
    rows = []
    for a, (alpha, omega, _) in enumerate(atoms):
        for i in range(3):
            row = []
            for b, (other_alpha, other_omega, _) in enumerate(atoms):
                if a == b:
                    row += [omega**2 if i == j else exact(0) for j in range(3)]
                else:
                    strength = omega * other_omega * sqrt(alpha * other_alpha)
                    row += [strength * field.rows[3 * a + i][3 * b + j] for j in range(3)]
            rows.append(row)
    return _matrices.Matrix(rows)


def _most(x):
    """The most that a number or a number with a bound can be."""
    return x.most if hasattr(x, "most") else x


def swing_squares(atoms):
    """The squares of the 3N frequencies of the swings, lowest first, each with its bound."""
    table = _swings(atoms)
    size = table.shape[0]

    # No eigenvalue is above the largest sum of a row of entries without their signs, Gershgorin's
    # bound. One that is not above 0 means that the swings do not hold together.
    high = max(sum(abs(_most(x)) for x in row) for row in table.rows) + 1
    if _matrices.levels_below(table, 0) > 0:
        raise ChemError("the atoms are so near that a swing has no spring left; move them apart")
    return [_matrices.eigenvalue(table, i, 0, high, halvings=50) for i in range(size)]


def sway_energy(atoms):
    """The energy of all atoms swaying together, less that of each by itself, in hartrees.

    It is the half sum of the roots of the eigenvalues, less the half sum of the frequencies of
    each swing alone (3 swings an atom). Below zero is a pull. The bound on it is certain.
    """
    squares = swing_squares(atoms)
    return sum(sqrt(x) for x in squares) / 2 - 3 * sum(w for _, w, _ in atoms) / 2


def _row_bound(table):
    """Bound the spectral norm of a symmetric table by its largest absolute row sum."""
    return max(sum(_most(abs(x)) for x in row) for row in table.rows)


def _bounded_squares(table):
    """Guess the spectrum cheaply, then bound each eigenvalue by the Rayleigh quotient."""
    n = table.shape[0]
    eye = _matrices.identity(n)
    guesses = _variation.states(
        [[_variation.whole(x) for x in row] for row in table.rows],
        [[_variation.whole(x) for x in row] for row in eye.rows],
    )
    vectors = _matrices.Matrix([_variation.as_fraction(x) for x in state] for _, state in guesses)
    levels = [_variation.as_fraction(level) for level, _ in guesses]
    diagonal = _matrices.diagonal(*levels)
    # In this basis the Rayleigh quotient is x^T (D + E) x / x^T (I + G) x.
    # If ||G|| < 1 the basis spans the space. For unit x the quotient differs
    # from x^T D x by at most (||E|| + ||D|| ||G||) / (1 - ||G||).
    # The min-max principle gives the same bound for each sorted eigenvalue.
    overlap = _row_bound(vectors @ vectors.transpose - eye)
    if overlap >= 1:
        raise ChemError("cannot bound the swings; give a system with better separated modes")
    residual = _row_bound(vectors @ table @ vectors.transpose - diagonal)
    error = (residual + max(map(abs, levels)) * overlap) / (1 - overlap)
    return [Quantity.bounded(level, (0,) * 7, error) for level in levels]


def damped_energy(atoms, radii, beta):
    """Coupled dipoles with short-range Fermi damping, in hartrees.

    Give two or more oscillators as in sway_energy, a positive radius in Bohr for each,
    and the positive range parameter beta. This is the unscreened MBD@TS Hamiltonian
    of Ambrosetti et al., J. Chem. Phys. 140, 18A508 (2014), Eqs. (13)-(14) and Appendix A.
    Only stable finite systems, with all squared frequencies strictly above zero, are accepted.
    """
    _counting.no_truth_values(beta=beta)
    for radius in radii:
        _counting.no_truth_values(radius=radius)
    if len(radii) != len(atoms) or any(radius <= 0 for radius in radii):
        raise ChemError("give one positive damping radius for each atom")
    if beta <= 0:
        raise ChemError("the damping range parameter beta must be positive")
    squares = _bounded_squares(_swings(atoms, [beta * radius for radius in radii]))
    if any(square.least <= 0 for square in squares):
        raise ChemError("cannot certify a positive spring for every swing; move the atoms apart")
    return sum(sqrt(x) for x in squares) / 2 - 3 * sum(w for _, w, _ in atoms) / 2


def nonadditive(atoms):
    """What all the atoms together add to the energies of each pair by itself, in hartrees.

    Each pair is worked out as two atoms swaying together, to every order, so that what is left is
    the part that needs a third atom or more. Above zero pushes apart, below zero pulls together.
    """
    _atoms_checked(atoms)
    pairs = sum(sway_energy([a, b]) for i, a in enumerate(atoms) for b in atoms[:i])
    return sway_energy(atoms) - pairs


# --- The first two terms ------------------------------------------------------------------------


def pair_sway(atoms):
    """London's pull between every two atoms, added up: -(3/2) w w' / (w + w') a a' / R^6."""
    _atoms_checked(atoms)
    total = exact(0)
    for i, (a, u, one) in enumerate(atoms):
        for b, v, other in atoms[:i]:
            _, square, _ = _between(one, other)
            total -= exact("3/2") * u * v / (u + v) * a * b / square**3
    return total


def triple_sway(atoms):
    """The triple dipole energy of Axilrod, Teller, and Muto, added up over every three atoms.

    For each three it is C (1 + 3 cos A cos B cos C) / (r s t)^3, with C = 3/2 a a' a'' w w' w''
    (w + w' + w'') / ((w + w') (w' + w'') (w'' + w)) and the angles those of their triangle.
    """
    _atoms_checked(atoms)
    total = exact(0)
    n = len(atoms)
    for i in range(n):
        for j in range(i):
            for k in range(j):
                total += _triple(atoms[i], atoms[j], atoms[k])
    return total


def _triple(one, two, three):
    """The energy of three atoms from the formula of Axilrod, Teller, and Muto."""
    (a, u, p), (b, v, q), (c, w, r) = one, two, three
    sides = [_between(p, q), _between(q, r), _between(r, p)]
    squares = [side[1] for side in sides]

    # The cosine at each corner is minus the dot product of the two sides that meet there, over
    # their lengths. Three of them multiplied have the sides as squares, so no root is needed.
    bends = [
        -sum(x * y for x, y in zip(sides[k][0], sides[k - 1][0], strict=True)) for k in range(3)
    ]
    turned = 3 * bends[0] * bends[1] * bends[2] / (squares[0] * squares[1] * squares[2])
    product = squares[0] * squares[1] * squares[2]
    speeds = u * v * w * (u + v + w) / ((u + v) * (v + w) * (w + u))
    return exact("3/2") * speeds * a * b * c * (1 + turned) / (product * _length(product))


def _coupling_size(atoms):
    """The most that any atom is coupled: the sum over the others of 2 sqrt(a a') / R^3.

    The two roots of a block of T that are not zero sum to 2 / R^3 at most, so this bounds the
    spectral radius of the dimensionless coupling a T.
    """
    worst = exact(0)
    for i, (a, _, one) in enumerate(atoms):
        total = exact(0)
        for j, (b, _, other) in enumerate(atoms):
            if i != j:
                _, square, length = _between(one, other)
                total += 2 * sqrt(a * b) / (square * length)
        worst = max(worst, _most(total))
    return worst


def _weakly_coupled(atoms):
    """At least two atoms, and no atom coupled by more than 1/4: sum of 2 sqrt(a a') / R^3 <= 1/4.

    A series in the coupling x, written for alike atoms, has terms after the third that sum to
    under 2.4% of the pair term at x = 1/4 (Willby and others, eq. 3: the k-th term is at most
    (2k-3)!! / (2^(k+1) k!) x^(k-2) times 16 times the second one). The pair and triple terms leave
    at most 2.8% of the whole. Atoms that differ are no longer held by this bound.
    """
    try:
        _atoms_checked(atoms)
    except ChemError:
        return False
    return _coupling_size(atoms) <= exact("1/4")


# Argon atoms at the minimum of their pair, in a line, a triangle of equal sides, and a square. The
# last one has two atoms that differ, by a factor of two in polarizability and 3/2 in frequency.
_R = ARGON_DISTANCE


@reduction(
    of=sway_energy,
    when=_weakly_coupled,
    tried=[
        ([argon(0, 0, k * _R) for k in range(3)],),
        ([argon(0, 0, 0), argon(_R, 0, 0), argon(_R / 2, _R * exact("0.866"), 0)],),
        ([argon(0, 0, k * _R) for k in range(6)],),
        ([argon(x * _R, y * _R, 0) for x in (0, 1) for y in (0, 1)],),
        (
            [
                argon(0, 0, 0),
                (2 * ARGON_POLARIZABILITY, 3 * ARGON_FREQUENCY / 2, (0, 0, _R)),
                argon(0, 0, 2 * _R),
            ],
        ),
    ],
    within=exact("0.04"),
)
def pairs_and_triples(atoms):
    """The sum over pairs of London's pull and over triples of Axilrod, Teller, and Muto's.

    Approximate: it stops at the third order in the coupling. For alike atoms with no atom coupled
    by more than 1/4, what is left is at most 2.8% of the whole (see `_weakly_coupled`), so `within`
    is 4%, a little above that. For atoms that differ the 4% rests on the cases that were tried.
    Light takes time to cross the gap, which `weak_attractions` shows to matter beyond some nm; this
    does not have it.
    """
    return pair_sway(atoms) + triple_sway(atoms)


# --- The series of Willby and others ------------------------------------------------------------


def _term_size(k):
    """The factor (2k-3)!! / (2^(k+1) k!) of the k-th term of the energy of alike atoms."""
    double = 1
    for odd in range(1, 2 * k - 2, 2):
        double *= odd
    return exact(_Fraction(double, 2 ** (k + 1) * _factorial(k)))


def series_term(atoms, k):
    """The k-th term of the series in the coupling, for atoms that are all alike, in hartrees.

    It is (-1)^k (2k-3)!! / (2^(k+1) k!) a^k tr(T^k) w, and the energy is minus their sum from k = 2
    (Willby and others, arXiv:2407.04111, eq. 3). The trace of T is zero, so k = 1 has none.
    """
    if not isinstance(k, int) or isinstance(k, bool) or k < 2:
        raise ChemError(f"the term number is a whole number from 2 up, not {k!r}")
    _atoms_checked(atoms)
    if len({(a, w) for a, w, _ in atoms}) != 1:
        raise ChemError("this series is written for atoms that are all alike")
    alpha, omega, _ = atoms[0]
    field = coupling(atoms)
    power = field
    for _ in range(k - 1):
        power = power @ field
    return (-1) ** k * _term_size(k) * alpha**k * power.trace * omega


# --- Against what is known ----------------------------------------------------------------------

_hbar = _constants.reduced_planck


def _line(count):
    """Argon atoms in a line, a distance of the pair minimum apart."""
    return [argon(0, 0, k * _R) for k in range(count)]


def _triangle():
    """Three argon atoms at the corners of a triangle of equal sides (0.866025 is root 3 over 2,
    rounded, so that the sides are 1 part in 1e6 apart)."""
    return [argon(0, 0, 0), argon(_R, 0, 0), argon(_R / 2, _R * exact("0.866025"), 0)]


def _rectangle():
    """Four argon atoms at the corners of a rectangle 9 by 12 Bohr radii, so that all six
    distances (9, 12, 15) are whole numbers and every number below is exact."""
    return [argon(x, y, 0) for x in (0, 9) for y in (0, 12)]


@theorem
def two_argon_atoms_pull_by_the_published_c6_and_nine_in_ten_thousand_more():
    """London's formula with the frequency that C6 gives is -C6 / R^6, and the matrix adds 0.09%.

    The first part follows from how the frequency was chosen. The matrix keeps the terms of higher
    order in the coupling, which here are 0.09% of the pair at its minimum.
    """
    pair = _line(2)
    formula = pair_sway(pair)
    ratio = sway_energy(pair) / formula
    return formula == -ARGON_C6 / _R**6 and exact("1.0008") < ratio < exact("1.0010")


@theorem
def to_second_order_all_atoms_sway_as_the_sum_of_pairs():
    """For alike atoms the pairs of London are tr(T^2) a^2 w / 16, with 6 / R^6 in it for each
    ordered pair, in exact arithmetic."""
    atoms = _rectangle()
    pairs = [(i, j) for i in range(4) for j in range(i)]
    squares = [
        sum((x - y) ** 2 for x, y in zip(atoms[i][2], atoms[j][2], strict=True)) for i, j in pairs
    ]
    trace = (coupling(atoms) @ coupling(atoms)).trace
    return trace == 12 * sum(1 / square**3 for square in squares) and pair_sway(
        atoms
    ) == -series_term(atoms, 2)


@theorem
def to_third_order_all_atoms_sway_as_the_triples_of_axilrod_teller():
    """The terms of third order are a^3 tr(T^3) w / 32, which is the sum of the triple dipole
    energy over every three atoms (exact for a rectangle), and the first of the series of Willby
    and others."""
    atoms = _rectangle()
    return triple_sway(atoms) == -series_term(atoms, 3) and triple_sway(atoms) > 0


@theorem
def the_triple_dipole_energy_is_that_of_weak_attractions():
    """Three argon atoms at the corners of a triangle: the sum of triples here equals the formula
    of `axilrod_teller`, written in SI units there."""
    atoms = _triangle()
    in_si = [
        (a * bohr**3, w * hartree / _hbar, tuple(x * bohr for x in place)) for a, w, place in atoms
    ]
    return agrees(triple_sway(atoms) * hartree, _weak.axilrod_teller.formula(in_si))


@theorem
def the_series_in_the_coupling_adds_up_to_the_energy_of_the_eigenvalues():
    """For 4 argon atoms in a line, the terms of Willby and others, up to the 8th, leave what the
    rest of the series can hold: at most its 9th term size times x^7 / (1 - x), x being the largest
    coupling of an atom. The eigenvalues come from counting levels, and the series from
    traces of powers of T, so they share no step."""
    atoms = _line(4)
    x = _coupling_size(atoms)
    partial = sum(series_term(atoms, k) for k in range(2, 9))

    # The 9th term is at most this factor of the 2nd times x^7, and each one after it is less than
    # the last by a factor under 1, by the ratio (2k - 1) / (2k + 2) of one factor to the next.
    scale = series_term(atoms, 2) * 16
    bound = _term_size(9) * scale * x**7 / (1 - x) / 16
    left = sway_energy(atoms) + partial
    return x < exact("1/4") and abs(left) < bound and abs(left) > 0


@theorem
def triples_leave_a_quarter_of_three_atoms_in_a_line_and_a_tenth_of_a_triangle():
    """At the minimum of their pair, three argon atoms in a line pull together by 1.33 times what
    the triple dipole formula says, and in a triangle push apart by 0.90 times as much.

    These are the energies of the three together less that of each pair alone, each to every order.
    The rest is the next order in the coupling. It is of the same kind as the 25% that
    `weak_attractions` finds for the triple dipole formula in a line, for atoms that touch.
    """
    line, triangle = _line(3), _triangle()
    one = nonadditive(line) / triple_sway(line)
    other = nonadditive(triangle) / triple_sway(triangle)
    return (
        nonadditive(line) < 0 < nonadditive(triangle)
        and exact("1.31") < one < exact("1.35")
        and exact("0.88") < other < exact("0.92")
    )


@theorem
def a_needle_of_atoms_pulls_and_a_plane_pushes_as_gatica_and_others_find():
    """An argon atom 3 pair distances from a line of 4 atoms that points at it is pulled in more
    than the pairs say, and from a square of 4 atoms across its way it is pulled in less.

    Gatica, Calbi, Cole, and Velegol (arXiv:cond-mat/0304589, section 3 and discussion): lines
    of atoms pointing at the atom pull on it with three-body forces, and planes across the way
    push. They sum the triple dipole formula only. Here the whole sway of 5 atoms is worked out,
    and the three-body part is 1.34 times the triple dipole sum for the needle and 0.78 for the
    plane. In both it is 0.5% to 0.6% of the pulls of the pairs, and the bound on it is 1e-13.
    """
    far = 3 * _R
    needle = [argon(0, 0, far)] + [argon(0, 0, -k * _R) for k in range(4)]
    plane = [argon(0, 0, far)] + [argon(x * _R, y * _R, 0) for x in (-1, 0) for y in (-1, 0)]
    pulls, pushes = nonadditive(needle), nonadditive(plane)
    share = [abs(x) / abs(pair_sway(atoms)) for x, atoms in ((pulls, needle), (pushes, plane))]
    return (
        pulls.most < 0 < pushes.least
        and all(exact("0.004") < x < exact("0.007") for x in share)
        and max(pulls.error, pushes.error) < exact("1e-12")
    )


@theorem
def six_atoms_in_a_line_have_more_than_the_triples_say():
    """Six argon atoms in a line: the many-body part is -1.67e-5 hartrees, 1.35 times the triples,
    which would be 3 atoms in the middle each with two neighbours either side."""
    atoms = _line(6)
    found, triples = nonadditive(atoms), triple_sway(atoms)
    return found.most < 0 and exact("1.3") < found / triples < exact("1.4")


@theorem
def pairs_and_triples_hold_only_where_the_coupling_is_weak():
    """Two argon atoms 5 Bohr radii apart are inside the range and 0.7% off. At 3.5 they are
    outside it, and 6.7% off; at 3 the formula is 20% off. Below 2.8 they have no spring left."""
    near, apart = [argon(0, 0, 0), argon(0, 0, exact("3.5"))], [argon(0, 0, 0), argon(0, 0, 5)]
    return (
        pairs_and_triples.applies(apart)
        and not pairs_and_triples.applies(near)
        and pairs_and_triples.gap(apart) < exact("0.01")
        and pairs_and_triples.gap(near) > exact("0.04")
    )


@theorem
def what_cannot_sway_is_refused():
    """One atom, two in a place, an atom without a frequency, atoms with no spring left, a series
    of atoms that differ, and a term number below 2."""
    cases = [
        lambda: sway_energy([argon(0, 0, 0)]),
        lambda: sway_energy([argon(0, 0, 0), argon(0, 0, 0)]),
        lambda: sway_energy([(ARGON_POLARIZABILITY, 0, (0, 0, 0)), argon(0, 0, 9)]),
        lambda: sway_energy([argon(0, 0, 0), argon(0, 0, 2)]),
        lambda: series_term([argon(0, 0, 0), (1, ARGON_FREQUENCY, (0, 0, 9))], 2),
        lambda: series_term(_line(2), 1),
    ]
    refused = 0
    for case in cases:
        try:
            case()
        except ChemError:
            refused += 1
    return refused == len(cases)
