"""How a level moves when a setting of H is turned: the theorem of Hellmann and Feynman.

If a level is an exact state of H(x), its slope is the average of the slope of H in that state:
dE/dx = <dH/dx>. How the state itself changes is not needed, which is why the force on a nucleus,
<1/r> of hydrogen, and the push on the wall of a box can be read off a state. It holds for the best
state of a family that does not move with x. It fails for any other state, for a level that
crosses another, and for orbitals that move with the nuclei (the force of Pulay). The slope of a
level comes from levels at nearby settings, and its error is an estimate (see `slope_estimate`).
The average comes from a state. A quantity with no unit is in atomic units: Bohr radii and
hartrees.
"""

from fractions import Fraction as _Fraction
from functools import cache as _cache
from math import factorial as _fact

from totum.numbers.units import Quantity as _Quantity

_constants = use("constants")
_gaussians = use("gaussian_orbitals")
_hydrogen = use("hydrogen")
_matrices = use("matrices")
_perturbation = use("perturbation")
_semiclassical = use("semiclassical")
_variation = use("variation")
_wells = use("wells")
_hbar = _constants.reduced_planck
_electron = use("particles").electron.mass
_PLUS_MINUS = _Quantity.bounded(exact(0), (0,) * 7, exact(1))
_STEP = exact("1/1000")


def _number(x):
    return isinstance(x, int | _Fraction | _Quantity) and not isinstance(x, bool)


def slope_estimate(level, x, step):
    """The slope of `level(x)` from values at x to each side, with an estimate of what is left.

    The central difference at a step has an error that goes as the square of the step, if the
    level is smooth over the step. So the difference between the slopes at `step` and at half of it
    is three times the error of the second. The answer is the second slope with that error taken
    off. The error that was taken off is kept as its bound: what is left is much smaller (it goes
    as the fourth power of the step), so the bound is generous. It is an estimate and not a
    proof: a level that bends sharply between the points will fool it. The bounds of the values
    themselves are carried through. A level that is a line or a square in x gives no error left.
    """
    if not callable(level):
        raise ChemError("`level` must be a function that gives the level at a setting")
    if not (_number(x) and _number(step)):
        raise ChemError(f"the setting and the step must be numbers, not {x!r} and {step!r}")
    if not step > 0 * step:
        raise ChemError(f"the step must be above zero, not {step}")

    def value(y):
        found = level(y)
        if not _number(found):
            raise ChemError(f"`level` must give a number or a quantity, not {found!r} at {y}")
        return found

    def central(h):
        return (value(x + h) - value(x - h)) / (2 * h)

    coarse, fine = central(step), central(step / 2)
    return fine + (fine - coarse) / 3 + abs(coarse - fine) / 3 * _PLUS_MINUS


# --- Matrices of any setting ---------------------------------------------------------------


def _determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum(
        (-1) ** j * x * _determinant([row[:j] + row[j + 1 :] for row in rows[1:]])
        for j, x in enumerate(rows[0])
    )


def _bracket(matrix):
    """Two values with every eigenvalue between them: a row's sum of sizes bounds them all."""
    reach = max(sum(abs(x) for x in row) for row in matrix.rows)
    return -reach - exact("1/7"), reach + exact("1/7")


def _surely_above_zero(x):
    return (x.least if isinstance(x, _Quantity) else x) > 0


def _eigenstate(matrix, value):
    """The state of a level of a real symmetric matrix, as a column, from the level's value.

    A row of cofactors of (matrix - value) is one, since its product with a row is a determinant
    that is zero. A level shared by several states has none, and is refused.
    """
    size = matrix.shape[0]
    rows = (matrix - _matrices.identity(size) * value).rows
    for i in range(size):
        left = [r for k, r in enumerate(rows) if k != i]
        found = [
            (-1) ** (i + j) * _determinant([r[:j] + r[j + 1 :] for r in left]) if left else exact(1)
            for j in range(size)
        ]
        if _surely_above_zero(sum(x * x for x in found)):
            return _matrices.column(*found)
    raise ChemError("this level is shared by several states, so no one state belongs to it")


def _levels(matrix, halvings):
    low, high = _bracket(matrix)
    return [_matrices.eigenvalue(matrix, k, low, high, halvings) for k in range(matrix.shape[0])]


def _level_state(matrix, index):
    return _eigenstate(matrix, _levels(matrix, 30)[index])


def _level_gap(matrix, index):
    """A distance that a level surely keeps from every other level of a matrix."""
    found = _levels(matrix, 12)
    mine = found[index]
    return min(
        max(a.least - mine.most, mine.least - a.most, 0) for k, a in enumerate(found) if k != index
    )


def _state_average(dh, state):
    """The average of a matrix in a state, which need not have size 1."""
    size = _matrices.identity(state.shape[0])
    return _matrices.average(dh, state) / _matrices.average(size, state)


def _slope_of_level(h, x, index):
    """The slope of a level from the levels of H at two settings, with its estimated error."""
    return slope_estimate(lambda y: _levels(h(y), 40)[index], x, _STEP)


def _alone(h, dh, x, index):
    """H and dH are real symmetric matrices of one size at x, `index` counts a level of H from 0
    at the bottom, and no other level touches it at x or a thousandth to either side.
    """
    if not (callable(h) and callable(dh) and _number(x) and not isinstance(x, _Quantity)):
        return False
    if not isinstance(index, int) or isinstance(index, bool):
        return False
    try:
        around = [h(x - _STEP), h(x), h(x + _STEP)]
        slope = dh(x)
        if not all(isinstance(m, _matrices.Matrix) for m in [*around, slope]):
            return False
        size = around[1].shape
        if size[0] != size[1] or slope.shape != size or any(m.shape != size for m in around):
            return False
        return 0 <= index < size[0] and all(_level_gap(m, index) > 0 for m in around)
    except ChemError:
        return False


@law(
    when=_alone,
    source=(
        "R. P. Feynman, Forces in Molecules, Phys. Rev. 56, 340 (1939), doi:10.1103/PhysRev.56.340"
    ),
)
def hellmann_feynman(h, dh, x, index):
    """The slope of a level is the average of the slope of H in its state (Hellmann, Feynman).

    `h(x)` and `dh(x)` are the matrix H at a setting and its slope. Both sides are worked out here
    and not given: the slope from the level at x - 1/1000 and x + 1/1000 and at half those steps,
    with the error estimated by `slope_estimate`, and the average of dH in the state of the
    level, found at x. The two must overlap, and their bounds together must be under 1e-5, or
    the answer is an error. The state is exact. Where two levels cross, the level has a corner
    and no slope, so it is not asked. Proof: E = <H> and <psi|psi> = 1, so dE/dx = <dH/dx> +
    2 Re <dpsi|H - E|psi> = <dH/dx>, as H|psi> = E|psi>.

    The symbolic two-level proof is below. A named-premise certificate from
    `schrodinger.stationary` is open under issue #321. It needs symbolic eigenstate families,
    differentiation of their inner products, and self-adjointness on a common domain.
    """
    average = _state_average(dh(x), _level_state(h(x), index))
    return agrees(_slope_of_level(h, x, index), average, within=exact("1e-5"))


# --- Proof for every two-level matrix ---------------------------------------------------------
# H = [[a, b], [b, d]] in a state (p, q) of size 1, which only turns, at the rate w, so its size
# stays 1 whatever else changes. H changes at rates a', b', d' that nobody has chosen.

_a, _b, _d, _p, _q = (unknown(name) for name in "abdpq")
_da, _db, _dd, _w = (unknown(name) for name in ("a'", "b'", "d'", "w"))
_mean = _a * _p**2 + 2 * _b * _p * _q + _d * _q**2
_mean_slope = _da * _p**2 + 2 * _db * _p * _q + _dd * _q**2
# What H does to the state along the state at a right angle to it. It is zero exactly if H leaves
# the state pointing the same way, which is what being a level of H means.
_sideways = _b * (_p**2 - _q**2) + (_d - _a) * _p * _q
_changes = [(_a, _da), (_b, _db), (_d, _dd)]


@theorem
def every_two_level_matrix_obeys_the_theorem_whichever_way_its_state_turns():
    """For any H, any rates of change of H, and a level that turns at any rate w, up or down."""
    with given(_sideways == 0, _w >= 0):
        up = change(_mean, [*_changes, (_p, -_w * _q), (_q, _w * _p)])
        down = change(_mean, [*_changes, (_p, _w * _q), (_q, -_w * _p)])
        return show(up == _mean_slope) and show(down == _mean_slope)


@theorem
def a_state_that_is_not_a_level_misses_by_twice_the_turn_times_the_sideways_push():
    """If the state is no level, d<H>/dx and <dH/dx> differ by 2 w times what H does sideways."""
    with given(_w > 0):
        slope = change(_mean, [*_changes, (_p, -_w * _q), (_q, _w * _p)])
        return show(slope == _mean_slope + 2 * _w * _sideways)


# --- Matrices, with the raw levels -----------------------------------------------------------


def _two_h(x):
    return _matrices.Matrix([[x, 1], [1, -x]])


def _two_dh(x):
    return _matrices.Matrix([[1, 0], [0, -1]])


def _three_h(x):
    return _matrices.Matrix([[0, 1, 0], [1, x, x], [0, x, 2 - x * x]])


def _three_dh(x):
    return _matrices.Matrix([[0, 0, 0], [0, 1, 1], [0, 1, -2 * x]])


def _crossing_h(x):
    return _matrices.diagonal(x, -x)


def _crossing_dh(x):
    return _matrices.diagonal(exact(1), exact(-1))


@theorem
def levels_of_matrices_of_any_setting_have_the_slope_of_their_state_average():
    """Every level of two matrices at two settings each: slope from levels, average from states."""
    cases = [(_two_h, _two_dh, exact("3/4"), 2), (_three_h, _three_dh, exact("-1/3"), 3)]
    cases += [(_three_h, _three_dh, exact("1/2"), 3), (_two_h, _two_dh, exact("-2"), 2)]
    return all(hellmann_feynman(h, dh, x, i) for h, dh, x, size in cases for i in range(size))


@theorem
def a_two_level_matrix_has_the_slope_of_its_state_average_as_exact_fractions():
    """H = [[x, 1], [1, -x]] at x = 3/4 has levels +-5/4 with slope x / E = +-3/5.

    The slope is from E^2 = x^2 + 1. The state of the upper level is (1, 1/2), and the average
    of dH = diag(1, -1) in it is (1 - 1/4) / (1 + 1/4), as fractions.
    """
    x, upper = exact("3/4"), exact("5/4")
    state = _eigenstate(_two_h(x), upper)
    average = _state_average(_two_dh(x), state)
    return (
        _matrices.is_eigenstate(_two_h(x), state, upper)
        and average == exact("3/5") == x / upper
        and agrees(_slope_of_level(_two_h, x, 1), average, within=exact("1e-5"))
    )


@theorem
def a_state_that_is_not_the_level_breaks_the_theorem():
    """The state (1, 0) is no level of that matrix. Its average of dH is 1, not the slope 3/5."""
    x = exact("3/4")
    state = _matrices.column(exact(1), exact(0))
    average = _state_average(_two_dh(x), state)
    return average == 1 and not agrees(_slope_of_level(_two_h, x, 1), average)


@theorem
def levels_that_cross_are_not_asked_and_have_a_corner():
    """H = diag(x, -x) at x = 0 has both levels at 0: the law refuses it, and the lowest level has
    a corner, with slope +1 from the left and -1 from the right. At x = 1/2 the law holds.
    """
    h, step = _crossing_h, _STEP
    left = (_levels(h(0), 40)[0] - _levels(h(-step), 40)[0]) / step
    right = (_levels(h(step), 40)[0] - _levels(h(0), 40)[0]) / step
    try:
        hellmann_feynman(h, _crossing_dh, exact(0), 0)
    except ChemError as error:
        refused = "does not cover this case" in str(error)
    else:
        refused = False
    return (
        refused
        and not hellmann_feynman.applies(h, _crossing_dh, exact(0), 0)
        and hellmann_feynman.applies(h, _crossing_dh, exact("1/2"), 0)
        and hellmann_feynman(h, _crossing_dh, exact("1/2"), 0)
        and agrees(left, 1)
        and agrees(right, -1)
    )


@theorem
def the_law_does_not_cover_a_level_that_the_matrix_does_not_have_or_unequal_sizes():
    """A third level of a two-state matrix, a level that is not a whole number, or a slope of
    the wrong size are outside the range, which says so and does not raise.
    """
    x = exact("3/4")
    return (
        not hellmann_feynman.applies(_two_h, _two_dh, x, 2)
        and not hellmann_feynman.applies(_two_h, _two_dh, x, True)
        and not hellmann_feynman.applies(_two_h, _three_dh, x, 0)
        and not hellmann_feynman.applies(_two_h, _two_dh, "x", 0)
    )


# --- Hydrogen: the slopes in the charge and in the angular momentum ---------------------------
# A radial state is u = P(r) e^(-k r). P is kept as its powers of r with their weights. A power
# need not be whole, so that l can be any number from 0 up.


def _radial_part(nodes, ang, z):
    """P for a state with `nodes` nodes: a Laguerre polynomial of degree 2 l + 1 in 2 k r."""
    whole = isinstance(nodes, int) and not isinstance(nodes, bool)
    if not (whole and _number(ang) and _number(z)) or nodes < 0 or ang < 0 or z <= 0:
        raise ChemError(
            f"need whole nodes and l from 0 and a charge above 0, as plain numbers, "
            f"not {nodes!r}, {ang!r}, {z!r}"
        )
    if isinstance(ang, _Quantity) or isinstance(z, _Quantity):
        raise ChemError("l and the charge are plain numbers, without a unit")
    k2, top, found = 2 * z / (nodes + ang + 1), nodes + 2 * ang + 1, {}
    for j in range(nodes + 1):
        choose = exact(1)
        for i in range(nodes - j):
            choose = choose * (top - i) / (i + 1)
        found[ang + 1 + j] = (-1) ** j * choose * k2**j / _fact(j)
    return found


def hydrogen_level(nodes, ang, z):
    """The energy of the radial state with these nodes: -z^2 / (2 (nodes + l + 1)^2).

    It is given only once P e^(-k r) is shown, power by power, to solve -u''/2 +
    (l (l + 1) / (2 r^2) - z / r) u = E u. Then it is an exact state, and the lowest with that many
    nodes, so it is level number `nodes` of this l.
    """
    poly, n = _radial_part(nodes, ang, z), nodes + ang + 1
    k, energy, left = z / n, -z * z / (2 * n * n), {}
    for e, c in poly.items():
        for power, weight in (
            (e - 2, ang * (ang + 1) / 2 - e * (e - 1) / 2),
            (e - 1, k * e - z),
            (e, -k * k / 2 - energy),
        ):
            left[power] = left.get(power, 0) + c * weight
    if any(left.values()):
        raise ChemError(f"nodes={nodes}, l={ang}, z={z} is not a state of this radial equation")
    return energy


def radial_average(nodes, ang, z, power):
    """The average of r^power in that state. Integrals of r^s e^(-2 k r) are Gamma functions.

    All are written next to Gamma(2 l + 3), so that every number is a fraction.
    """
    if not isinstance(power, int) or isinstance(power, bool):
        raise ChemError(f"the power of r must be a whole number, not {power!r}")
    poly, g = _radial_part(nodes, ang, z), 2 * ang + 3
    if g + power <= 0:
        raise ChemError(f"<r^{power}> does not exist for l = {ang}: the integral blows up at 0")
    k2 = 2 * z / (nodes + ang + 1)

    def next_to_gamma(m):  # Gamma(g + m) / Gamma(g), divided by k2^m.
        found = exact(1)
        for t in range(m) if m >= 0 else range(m, 0):
            found *= g + t
        return (found if m >= 0 else 1 / found) / k2**m

    def total(extra):
        return sum(
            a * b * next_to_gamma(int(e + f - 2 * ang - 2) + extra)
            for e, a in poly.items()
            for f, b in poly.items()
        )

    return total(power) / total(0)


_STATES = [(0, 0, 1), (1, 0, 1), (1, 1, 2), (2, 1, exact("3/2")), (0, 2, 1)]  # nodes, l, charge


@theorem
def the_charge_slope_of_a_hydrogen_level_is_minus_the_average_of_one_over_r():
    """For five states, the slope of the level in z is -<1/r>, from two different sums.

    The slope is from levels at z to each side, each shown to solve the radial equation. A level
    is a square in z, so the central difference has no error. The average is from integrals of the
    squared state. The average of 1/r in another state, the 2s, is not the slope of the 1s.
    """
    slopes = [
        slope_estimate(lambda z, s=state: hydrogen_level(s[0], s[1], z), state[2], _STEP)
        for state in _STATES
    ]
    return all(
        agrees(slope, -radial_average(*state, -1))
        for slope, state in zip(slopes, _STATES, strict=True)
    ) and not agrees(slopes[0], -radial_average(1, 0, 1, -1))


@theorem
def the_slope_of_a_level_in_l_is_the_average_of_one_over_r_squared():
    """Treat l as a setting: the slope is (2 l + 1) <1/r^2> / 2, also for a fraction as l.

    The slope comes from levels at l to each side and at half of that, which leaves an estimated
    error. The average without the half, (2 l + 1) <1/r^2>, is not the slope.
    """
    cases = [(0, exact("1/2"), 1), (1, exact("3/2"), 1), (0, 1, 2)]
    slopes = [
        slope_estimate(lambda a, s=state: hydrogen_level(s[0], a, s[2]), state[1], _STEP)
        for state in cases
    ]
    return all(
        agrees(slope, (2 * state[1] + 1) / 2 * radial_average(*state, -2))
        and not agrees(slope, (2 * state[1] + 1) * radial_average(*state, -2))
        for slope, state in zip(slopes, cases, strict=True)
    )


# --- A trial state that is only the best of its family -------------------------------------


def _gaussian_energy(a, z):
    """The energy of the trial state e^(-a r^2) in the charge z: 3 a / 2 - 2 z sqrt(2 a / pi)."""
    return 3 * a / 2 - 2 * z * sqrt(2 * a / pi)


def _gaussian_inverse_radius(a):
    """The average of 1/r in e^(-a r^2): 2 sqrt(2 a / pi)."""
    return 2 * sqrt(2 * a / pi)


def _best_gaussian_energy(z):
    """The least energy of the family, at the width a = 8 z^2 / (9 pi) where it is a minimum."""
    return _gaussian_energy(8 * z**2 / (9 * pi), z)


@theorem
def the_best_gaussian_of_its_family_obeys_the_theorem_and_another_does_not():
    """The trial state e^(-a r^2) has its least energy at a = 8 z^2 / (9 pi).

    There the slope of that least energy in z is -<1/r>. With a = 1/2, which is not the best,
    the average is -1.128, not the slope -0.849. The least energy lying above the exact level is
    the variational principle (Rayleigh, Ritz).
    """
    z, a = exact(1), 8 / (9 * pi)
    around = [_gaussian_energy(a * (1 + s), z) > _gaussian_energy(a, z) for s in (-_STEP, _STEP)]
    slope = slope_estimate(_best_gaussian_energy, z, _STEP)
    return (
        all(around)
        and _best_gaussian_energy(z) > hydrogen_level(0, 0, z)
        and agrees(slope, -_gaussian_inverse_radius(a))
        and not agrees(slope, -_gaussian_inverse_radius(exact("1/2")))
    )


# --- The swing and the box -------------------------------------------------------------------

_MASS = quantity("1.6726e-27 kg")  # Any mass will do: the answer does not depend on it.
_RATE = quantity("5e14 s^-1")


def _swing_slope(level, frequency):
    """The slope of a level of a swing with its angular frequency, from levels to each side."""
    return slope_estimate(
        lambda w: _wells.harmonic_energy(level, w / (2 * pi)), frequency, frequency / 1000
    )


def _swing_average(level, mass, frequency):
    """The average of the slope of p^2 / 2m + m w^2 x^2 / 2 with w, which is m w <x^2>.

    <x^2> comes from raising and lowering in the ladder, in units of hbar / (m w).
    """
    state = {level: exact(1)}
    squared = _perturbation.position_squared(state)
    shape = _perturbation.overlap(state, squared) / _perturbation.overlap(state, state)
    return mass * frequency * shape * _hbar / (mass * frequency)


@theorem
def the_slope_of_a_swing_level_with_its_frequency_is_m_omega_x_squared():
    """The level (n + 1/2) hbar w has slope (n + 1/2) hbar, and so has m w <x^2> from the ladder.

    A level is a line in w, so the central difference has no error.
    """
    return all(
        agrees(_swing_slope(n, _RATE), _swing_average(n, _MASS, _RATE)) for n in range(5)
    ) and not agrees(_swing_slope(1, _RATE), _swing_average(2, _MASS, _RATE))


def _wall_force(level, mass, width):
    """The push on a wall, hbar^2 |u'|^2 / 2m there, for u = sqrt(2 / L) sin(n pi x / L).

    At the wall |u'|^2 = 2 (n pi / L)^2 / L, as the cosine is plus or minus 1 there.
    """
    return _hbar**2 / (2 * mass) * 2 * (level * pi / width) ** 2 / width


def _box_slope(level, mass, width):
    """The slope of a level with the width: it goes as 1 / L^2, so it is exactly -2 E / L."""
    return -2 * _wells.box_energy(level, mass, width) / width


@theorem
def the_slope_of_a_box_level_with_its_width_is_minus_the_push_on_the_wall():
    """The slope is minus hbar^2 |u'|^2 / 2m at the wall: levels 1, 2, 3 of an electron in 1 nm.

    The slope is exact, -2 E / L. A central difference of the levels, with its estimated error, is
    no different from it. The push of level 2 is not the slope of level 1.
    """
    width = quantity("1 nm")

    def estimate(n):
        return slope_estimate(lambda w: _wells.box_energy(n, _electron, w), width, width / 1000)

    return all(
        agrees(_box_slope(n, _electron, width), -_wall_force(n, _electron, width))
        and agrees(estimate(n), _box_slope(n, _electron, width))
        for n in (1, 2, 3)
    ) and not agrees(_box_slope(1, _electron, width), -_wall_force(2, _electron, width))


# --- Two protons and an electron: the force on a nucleus -------------------------------------
# Two Gaussians, each a function of the electron's place only, and two protons. Every entry of the
# tables of integrals has the bound that `gaussian_orbitals` gives for it, and the bounds are
# carried through the sums, so that an energy has a bound of its own.

_REACH = exact("2/5")  # How fast each Gaussian falls off. It is not tuned: any would do.


@_cache
def _table(centre, nucleus, /):
    """H and the overlaps for Gaussians at 0 and `centre`, with protons at 0 and `nucleus`."""
    shells = [_gaussians.Shell((0, 0, z), [_REACH], [1]) for z in (0, centre)]
    both = _gaussians.Integrals(shells, [(1, (0, 0, 0)), (1, (0, 0, nucleus))])
    spread = exact(both.off) / _variation.ONE * _PLUS_MINUS
    return tuple(
        tuple(tuple(exact(x) / _variation.ONE + spread for x in row) for row in t)
        for t in (both.energies, both.overlaps)
    )


def _even_energy(centre, nucleus):
    """The energy of the sum of the two functions, with the protons pushing apart.

    With the protons alike this is the best state of the two, by symmetry.
    """
    h, s = _table(centre, nucleus)

    def mean(t):
        return t[0][0] + t[1][1] + 2 * t[0][1]

    return mean(h) / mean(s) + 1 / exact(nucleus)


def _best_energy(centre, nucleus):
    """The lower level of the two functions: the lower root of det(H - E S) = 0, with the push."""
    h, s = _table(centre, nucleus)
    a = s[0][0] * s[1][1] - s[0][1] ** 2
    b = -(h[0][0] * s[1][1] + h[1][1] * s[0][0] - 2 * h[0][1] * s[0][1])
    c = h[0][0] * h[1][1] - h[0][1] ** 2
    return (-b - sqrt(b * b - 4 * a * c)) / (2 * a) + 1 / exact(nucleus)


def _nucleus_slopes(distance):
    """Slopes of the energy of H2+ with the place of one proton, four ways.

    `moving`: the proton and its Gaussian go together. `frozen`: only the proton goes, so this is
    the average of the slope of H in the state as it was. `basis`: only the Gaussian goes.
    `fixed`: only the proton goes, and the best state of the same two functions is found again.
    """
    d = distance
    ways = {
        "moving": lambda e: _even_energy(d + e, d + e),
        "frozen": lambda e: _even_energy(d, d + e),
        "basis": lambda e: _even_energy(d + e, d),
        "fixed": lambda e: _best_energy(d, d + e),
    }
    return {name: slope_estimate(f, 0, _STEP) for name, f in ways.items()}


@theorem
def the_best_state_of_a_fixed_basis_gives_the_force_from_the_average():
    """Two Gaussians stay put, one proton moves, and the best state is found again each time.

    The slope of that energy is the average of the slope of H in the state that was best before.
    That second slope is of a state that does not change as the proton moves, and the first is
    of one that does, so they are two sums. They are for two Gaussians in H2+ at 2 Bohr radii, not
    for H2, and not compared with a measured bond length.
    """
    found = _nucleus_slopes(exact(2))
    return agrees(found["fixed"], found["frozen"]) and not agrees(found["fixed"], found["basis"])


@theorem
def orbitals_that_move_with_the_nuclei_add_the_force_of_pulay():
    """With a Gaussian that follows its proton, the slope is not the average of the slope of H.

    The slope of the energy is -0.018, and the average is -0.066. The rest, +0.048, is the slope
    from moving the Gaussian alone. They add up, as the chain rule says, from separate integrals.
    A complete basis would have none of it.
    """
    found = _nucleus_slopes(exact(2))
    return (
        not agrees(found["moving"], found["frozen"])
        and agrees(found["moving"], found["frozen"] + found["basis"])
        and found["basis"] > 0
    )


# --- What NIST tabulates ---------------------------------------------------------------------

# Ionization energies of H I, He II, and Li III, NIST Atomic Spectra Database ver. 5.12 (Kramida
# and others, doi 10.18434/T4W30F). Opened 2026-12-11. They are not all measured. NIST gives
# H I the reference HDEL (the hydrogen and deuterium energy levels of NIST), whose page gives no
# detail, so how that value is made is not checked here. He II and Li III both cite Yerokhin and
# Shabaev, J. Phys. Chem. Ref. Data 44, 033103 (2015), "Lamb shift of n = 1 and n = 2 states of
# hydrogen-like atoms, 1 <= Z <= 110": values of a calculation (relativity and radiation
# included), so they are tests against a more complete theory and not measurements. The bound is
# the uncertainty that NIST prints (one such unit, not three).


def _tabulated(text, error):
    return quantity(text) + quantity(error) * _PLUS_MINUS


_TABLE = {
    1: _tabulated("13.598434599702 eV", "1.2e-11 eV"),
    2: _tabulated("54.4177655282 eV", "1.0e-9 eV"),
    3: _tabulated("122.45435913 eV", "1.1e-7 eV"),
}


@theorem
def adding_up_slopes_in_the_charge_gives_the_tabulated_ionisation_energies():
    """The slope of the 1s level in z is -z, so the level goes from -1/2 at z = 1 to -z^2 / 2.

    Adding the slope halfway along gives this exactly, as the slope is straight. The tabulated
    ratios of He+ and Li2+ to H are 4.0018 and 9.0050, 0.04% and 0.06% above 4 and 9. The
    reduced mass of hydrogen (0.05%) leaves most of that, so this holds to 0.1%. A slope of half
    the size gives (z^2 + 1) / 2, which is 2.5 and 5. The 1s energy of the library for a fixed
    nucleus is the same as H I to 0.1%.
    """

    def ground(z):
        return slope_estimate(lambda y: hydrogen_level(0, 0, y), z, _STEP)

    start, results = hydrogen_level(0, 0, 1), []
    for z in (2, 3):
        predicted = (start + (z - 1) * (ground(1) + ground(z)) / 2) / start
        ratio = _TABLE[z] / _TABLE[1]
        results += [agrees(predicted, z**2), abs(ratio - predicted) < predicted / 1000]
        results.append(not abs(ratio - (z**2 + 1) / 2) < predicted / 1000)
    return all(results) and abs(_TABLE[1] - _hydrogen.rydberg_energy) < _TABLE[1] / 1000


@theorem
def the_coulomb_states_have_kinetic_energy_opposite_to_their_total_energy():
    """Hydrogen's k = -1 gives <T> = -E for the ground state and several excited states."""
    for nodes, angular in ((0, 0), (1, 0), (0, 1), (1, 1)):
        energy = hydrogen_level(nodes, angular, 1)
        potential = -radial_average(nodes, angular, 1, -1)
        kinetic = energy - potential
        if not _semiclassical.quantum_virial(-1, kinetic, potential) or kinetic != -energy:
            return False
    return not _semiclassical.quantum_virial.applies(-1, exact("-1/2"), -1)
