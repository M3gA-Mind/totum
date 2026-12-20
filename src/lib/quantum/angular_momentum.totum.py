"""Angular momentum: why it comes in steps, and how two of them add up.

It is written in units of hbar. The total is named by j, a whole or half number, and the part
along one axis by m, which runs from -j to j in steps of 1. The three parts do not commute, so
only one of them can be sharp at a time.
"""

from math import factorial as _factorial

# Other programs this one builds on: matrices, and the spin of one electron.
_counting = use("counting")
_m = use("matrices")
_spin = use("spin")

# One half, and i, the square root of -1, kept exact.
_half = exact("1/2")
_i = amplitude(0, 1)


def _check(*numbers):
    """Refuse any size that is not 0, 1/2, 1, 3/2, and so on."""
    for j in numbers:
        if j < 0 or (2 * j) % 1:
            raise ChemError(f"an angular momentum is 0, 1/2, 1, 3/2, ..., not {j}")


def directions(j):
    """Every value of the part along an axis, from the highest."""
    _check(j)
    return [j - k for k in range(int(2 * j) + 1)]


def raising(j):
    """The matrix that adds one unit along the axis, and gives nothing at the top."""
    steps = directions(j)

    # The step from m up to m + 1 has the size sqrt(j (j + 1) - m (m + 1)).
    return _m.Matrix(
        [sqrt(j * (j + 1) - m * (m + 1)) if n == m + 1 else exact(0) for m in steps] for n in steps
    )


def components(j):
    """The matrices of the parts along x, y, and z."""
    # Lowering is raising turned over (its conjugate transpose); x and y are
    # made from the two.
    up = raising(j) * amplitude(1)
    down = up.dagger
    return (
        (up + down) / 2,
        (up - down) * (-_i) / 2,
        _m.diagonal(*directions(j)) * amplitude(1),
    )


def total_squared(parts):
    """The square of the whole, from its three parts."""
    x, y, z = parts
    return x @ x + y @ y + z @ z


def _three_matrices_of_one_size(parts):
    """The argument is three square matrices of one size."""
    return (
        len(parts) == 3
        and all(isinstance(part, _m.Matrix) for part in parts)
        and all(part.shape == parts[0].shape for part in parts)
        and parts[0].shape[0] == parts[0].shape[1]
    )


@law(
    when=_three_matrices_of_one_size,
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §4.1.1, Angular Momentum "
        "Commutation Relations"
    ),
)
def components_turn_into_each_other(parts):
    """[x, y] = i z, and so on around. Everything else about angular momentum follows."""
    x, y, z = parts
    return all(
        _m.same(_m.commutator(a, b), c * _i) for a, b, c in ((x, y, z), (y, z, x), (z, x, y))
    )


def _a_whole_or_half_whole_spin(j):
    """The spin is a whole or half whole number, 0 or more."""
    return j >= 0 and 2 * j == int(2 * j)


@law(
    when=_a_whole_or_half_whole_spin,
    source=(
        "R. Fitzpatrick, Quantum Mechanics (2010), section 11.2 General Principles, eq "
        "(787): J^2 psi = j(j+1) hbar^2 psi for integer or half-integer j, "
        "https://farside.ph.utexas.edu/teaching/qmech/Quantum/node95.html"
    ),
)
def whole_is_j_times_j_plus_one(j):
    """The square of the whole is j (j + 1), which is more than the largest part squared."""
    size = int(2 * j) + 1
    return _m.same(total_squared(components(j)), _m.identity(size) * (j * (j + 1)))


def possible_totals(a, b):
    """What two angular momenta can add up to: from their difference to their sum, by ones."""
    _counting.no_truth_values(a=a, b=b)
    _check(a, b)
    least = abs(a - b)
    return [least + k for k in range(int(a + b - least) + 1)]


def coupling(a, m_a, b, m_b, j, m):
    """The amplitude for two parts to make a whole (Clebsch-Gordan, by Racah's formula).

    Read it as <a m_a; b m_b | j m>, with the usual choice of signs (Condon and Shortley).
    """
    allowed = j in possible_totals(a, b) and m_a + m_b == m
    if not allowed or m_a not in directions(a) or m_b not in directions(b):
        return exact(0)
    if m not in directions(j):
        return exact(0)

    def f(x):
        """The factorial of a whole number that is held as an exact fraction."""
        return _factorial(int(x))

    # Racah's formula: the square root of a product of factorials, times a sum
    # over k whose terms change sign. Only the terms where every factorial is of
    # zero or more count.
    size = (2 * j + 1) * f(a + b - j) * f(a - b + j) * f(b - a + j) / f(a + b + j + 1)
    size *= f(j + m) * f(j - m) * f(a - m_a) * f(a + m_a) * f(b - m_b) * f(b + m_b)
    total = exact(0)
    for k in range(int(a + b - j) + 1):
        others = (a + b - j - k, a - m_a - k, b + m_b - k, j - b + m_a + k, j - a - m_b + k)
        if min(others) >= 0:
            below = _factorial(k)
            for x in others:
                below *= f(x)
            total += exact((-1) ** k) / below
    return total * sqrt(size)


def coupled_state(a, b, j, m):
    """The state of two systems with a definite total, as a column over every pair of parts."""
    return _m.column(*(coupling(a, x, b, y, j, m) for x in directions(a) for y in directions(b)))


def combined(a, b):
    """The parts of the total, as matrices on both systems together."""
    one_a, one_b = _m.identity(int(2 * a) + 1), _m.identity(int(2 * b) + 1)
    pairs = zip(components(a), components(b), strict=True)
    return tuple(_m.together(x, one_b) + _m.together(one_a, y) for x, y in pairs)


def dot(a, b, j):
    """The value of A . B when A and B add up to j, from (A + B)^2."""
    _counting.no_truth_values(a=a, b=b, j=j)
    return (j * (j + 1) - a * (a + 1) - b * (b + 1)) / 2


def dipole_allowed(before, after):
    """Whether one photon of the usual kind can join two states, written as (j, m, parity)."""
    (j, m, parity), (j2, m2, parity2) = before, after

    # Parity must flip, m may change by at most 1, j by at most 1, and never
    # from 0 to 0.
    return parity != parity2 and abs(m - m2) <= 1 and j2 in possible_totals(j, 1) and j + j2 > 0


# A few sizes to try the rules on: 1/2, 1, 3/2, and 2.
_SOME = (_half, exact(1), 3 * _half, exact(2))


@theorem
def every_size_obeys_the_same_rules():
    """For j of 1/2, 1, 3/2, and 2, the parts obey [x, y] = i z, and the whole
    is j (j + 1).

    One rule about the parts fixes how big the whole can be, for every size.
    """
    return all(
        components_turn_into_each_other(components(j)) and whole_is_j_times_j_plus_one(j)
        for j in _SOME
    )


@theorem
def half_a_unit_gives_the_pauli_matrices():
    """For spin 1/2 the three parts are half the Pauli matrices, as the
    electron's spin needs."""
    return all(_m.same(part * 2, s) for part, s in zip(components(_half), _m.pauli, strict=True))


@theorem
def swapping_two_axes_breaks_the_rule():
    """The rule tells the axes apart: with x and y swapped, it fails, so it is a
    real test."""
    x, y, z = components(exact(1))
    return not components_turn_into_each_other((y, x, z))


@theorem
def no_states_are_lost_or_made_by_adding():
    """Two systems have (2a + 1)(2b + 1) states, however they are sorted."""
    return all(
        sum(2 * j + 1 for j in possible_totals(a, b)) == (2 * a + 1) * (2 * b + 1)
        for a in _SOME
        for b in _SOME
    )


@theorem
def coupled_states_have_a_definite_total():
    """Check each one against the matrix of the total squared, for 1 and 1/2, and 1 and 1."""

    def holds(a, b):
        """Whether every coupled state of a and b has its own total and its own
        part along z."""
        whole = combined(a, b)
        squared = total_squared(whole)
        return all(
            _m.is_eigenstate(squared, coupled_state(a, b, j, m), j * (j + 1))
            and _m.is_eigenstate(whole[2], coupled_state(a, b, j, m), m)
            for j in possible_totals(a, b)
            for m in directions(j)
        )

    return holds(exact(1), _half) and holds(exact(1), exact(1))


@theorem
def couplings_are_chances():
    """Over all the parts that can make one whole, the chances add up to 1."""
    a, b = 3 * _half, exact(1)
    return all(
        agrees(sum(coupling(a, x, b, m - x, j, m) ** 2 for x in directions(a)), 1)
        for j in possible_totals(a, b)
        for m in directions(j)
    )


@theorem
def two_spins_make_the_singlet_of_spin():
    """The state with a total of zero is the entangled pair in the `spin` program."""
    state = coupled_state(_half, _half, exact(0), exact(0))
    ((_,), (up_down,), (down_up,), (_,)) = state.rows
    pair = _spin.singlet
    return agrees(up_down, pair["up", "down"].re) and agrees(down_up, pair["down", "up"].re)


@theorem
def published_values_come_out():
    """Two from the table of the Particle Data Group: sqrt(2/3) and -sqrt(1/3)."""
    one = exact(1)
    first = coupling(one, one, _half, -_half, _half, _half)
    second = coupling(one, exact(0), _half, _half, _half, _half)
    return agrees(first, sqrt(exact("2/3"))) and agrees(second, -sqrt(exact("1/3")))


@theorem
def spin_and_orbit_pull_opposite_ways():
    """For one unit of orbit, l . s is 1/2 when they line up, and -1 when they do not."""
    return dot(exact(1), _half, 3 * _half) == _half and dot(exact(1), _half, _half) == -1


@theorem
def nothing_goes_from_zero_to_zero():
    """One photon cannot join two states with j = 0, nor two of the same parity.

    It can join j = 0 to j = 1 with opposite parity, the usual way that atoms
    emit light.
    """
    zero, one = exact(0), exact(1)
    return dipole_allowed((zero, zero, 1), (one, zero, -1)) and not any(
        dipole_allowed(*case)
        for case in (((zero, zero, 1), (zero, zero, -1)), ((one, zero, 1), (one, zero, 1)))
    )


def _tensor_projections(j, m, rank, q, final_j, final_m, *elements):
    """Both states and the tensor component have allowed angular projections."""
    _counting.no_truth_values(j=j, m=m, rank=rank, q=q, final_j=final_j, final_m=final_m)
    return m in directions(j) and q in directions(rank) and final_m in directions(final_j)


def tensor_element(j, m, rank, q, final_j, final_m, reduced):
    """Give a spherical tensor matrix element from a reduced element and a CG coefficient.

    The convention absorbs the factor 1/√(2 final_j + 1) into the supplied reduced
    element. It may be real or complex. The coefficient makes forbidden transitions
    vanish, including when final_m differs from m + q.
    """
    if not _tensor_projections(j, m, rank, q, final_j, final_m):
        raise ChemError("give allowed state and tensor projections")
    return reduced * coupling(j, m, rank, q, final_j, final_m)


@law(when=_tensor_projections, source="Littlejohn, Quantum Mechanics, The Wigner-Eckart Theorem")
def wigner_eckart(j, m, rank, q, final_j, final_m, reduced, element):
    """A spherical tensor's matrix elements share one reduced element for each j, rank, final_j.

    Requires an irreducible spherical tensor and a fixed pair of initial and final
    multiplets, including any labels besides angular momentum. Each pair can have
    its own reduced matrix element.
    The general derivation by tensor transformation and uniqueness of the intertwiner
    awaits symbolic representation theory under https://github.com/tinyhumansai/totum/issues/321.
    https://openscienceteam.github.io/Quantum-Mechanics/wigeck/
    """
    difference = (element - tensor_element(j, m, rank, q, final_j, final_m, reduced)) * amplitude(1)
    return agrees(difference.re, 0 * difference.re) and agrees(difference.im, 0 * difference.im)


@theorem
def the_vector_of_angular_momentum_uses_one_reduced_element():
    """Compare J in spherical components with its independently built ladder matrices."""
    j = exact(1)
    magnetic = directions(j)
    reduced = sqrt(j * (j + 1))
    up = raising(j)
    components = {1: -up / sqrt(2), 0: _m.diagonal(*magnetic), -1: up.dagger / sqrt(2)}
    return all(
        wigner_eckart(j, m, 1, q, j, final_m, reduced, matrix.rows[row][col])
        for q, matrix in components.items()
        for row, final_m in enumerate(magnetic)
        for col, m in enumerate(magnetic)
    ) and not wigner_eckart.applies(j, 2, 1, 0, j, 0, reduced, 0)


@theorem
def only_three_matrices_of_one_size_are_checked_as_angular_momentum():
    """Two matrices, or three of different sizes, are refused, and not found to fail."""
    x, y, z = components(exact("1/2"))
    bigger = components(1)[2]
    return (
        components_turn_into_each_other.applies((x, y, z))
        and not components_turn_into_each_other.applies((x, y))
        and not components_turn_into_each_other.applies((x, y, bigger))
    )


@theorem
def a_spin_is_a_whole_or_half_whole_number_from_zero():
    """A third, and a spin below zero, are refused, and not found to fail."""
    return whole_is_j_times_j_plus_one.applies(exact("3/2")) and not any(
        whole_is_j_times_j_plus_one.applies(j) for j in (exact("1/3"), exact(-1))
    )
