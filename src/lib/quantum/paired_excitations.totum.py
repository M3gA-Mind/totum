"""Bosonic modes mixed with their adjoints, and sound in a dilute Bose condensate.

A real symplectic matrix on the position and momentum quadratures is a paraunitary
Bogoliubov transformation in creation and annihilation coordinates. This works for any
finite number of modes. In a uniform condensate the opposite-momentum pairs have
excitation energy sqrt(e (e + 2 g n)), whose long-wave slope is sqrt(g n / m).
"""

from fractions import Fraction as _Fraction

from totum import *

_many = use("many_particles")
_ladder = use("ladder_states")
_constants = use("constants")
_I = turn(1 / 4)
_ONE = turn(0)
_HBAR = _constants.reduced_planck


def _rational(x):
    return type(x) in (int, _Fraction)


def _canonical_coordinates(mixing):
    """The matrix has even square size, exact rational entries, and preserves the symplectic form."""
    if not isinstance(mixing, Matrix):
        return False
    size, columns = mixing.shape
    if size != columns or size % 2 or not all(_rational(x) for row in mixing.rows for x in row):
        return False
    form = _symplectic_form(size // 2)
    return _commutator_matrix(mixing, form) == form


def _symplectic_form(modes):
    return matrix(
        *(
            tuple(int(j == i + modes) - int(i == j + modes) for j in range(2 * modes))
            for i in range(2 * modes)
        )
    )


def _commutator_matrix(mixing, form):
    return mixing @ form @ transpose(mixing)


def _annihilation_row(mixing, mode):
    """Coefficients of every a and a-dagger in b = (x' + i p') / 2."""
    modes = mixing.shape[0] // 2
    x, p = mixing.rows[mode], mixing.rows[mode + modes]
    return tuple(
        (
            (_ONE * (x[j] + p[j + modes]) + _I * (p[j] - x[j + modes])) / 2,
            (_ONE * (x[j] - p[j + modes]) + _I * (p[j] + x[j + modes])) / 2,
        )
        for j in range(modes)
    )


def bosonic_modes(mixing):
    """Return (annihilator, creator) for each mode of an exact symplectic quadrature matrix.

    Supply a Totum matrix acting on x_1,...,x_n,p_1,...,p_n, with x = a + a-dagger and
    p = -i(a - a-dagger). The supplied matrix must preserve the symplectic form exactly.
    Each returned operator acts on a many_particles occupation state.
    """
    if not _canonical_coordinates(mixing):
        raise ChemError("give an even square rational matrix preserving the symplectic form")
    modes = []
    for mode in range(mixing.shape[0] // 2):
        row = _annihilation_row(mixing, mode)
        lower, raise_ = [], []
        for j, (u, v) in enumerate(row):
            a, adjoint = _many.remove_boson(j), _many.add_boson(j)
            lower.extend(((u, a), (v, adjoint)))
            raise_.extend(((v.conjugate, a), (u.conjugate, adjoint)))
        modes.append((_many.mixed(lower), _many.mixed(raise_)))
    return tuple(modes)


@law(when=_canonical_coordinates)
def bogoliubov_keeps_commutators(mixing):
    """Canonical quadrature mixing preserves [b_i, b_j-dagger] = delta_ij and [b_i, b_j] = 0.

    The matrix has even square size, exact rational entries, and preserves the symplectic form.
    The algebraic identity holds over the reals for every mixing, including a squeeze with
    u^2 - v^2 = 1. The operator interface takes rational quadrature entries.
    """
    rows = [_annihilation_row(mixing, j) for j in range(mixing.shape[0] // 2)]
    for i, row_i in enumerate(rows):
        for j, row_j in enumerate(rows):
            pairs = tuple(zip(row_i, row_j, strict=True))
            if sum(u * s.conjugate - v * t.conjugate for (u, v), (s, t) in pairs) != _ONE * int(
                i == j
            ):
                return False
            if sum(u * t - v * s for (u, v), (s, t) in pairs) != 0 * _ONE:
                return False
    return True


def _unit(x, unit):
    return isinstance(x, (Quantity, Unknown)) and x.dimension == quantity("1 " + unit).dimension


def _positive(x, unit, name):
    if not (_unit(x, unit) and x > 0 * x):
        raise ChemError(f"the {name} must be a quantity in {unit} above zero: {x!r}")


def push_energy(density, mass, length):
    """Return the mean-field energy g n with g = 4 pi hbar^2 a / m."""
    _positive(density, "m^-3", "density")
    _positive(mass, "kg", "mass")
    _positive(length, "m", "scattering length")
    return 4 * pi * _HBAR**2 * length * density / mass


def excitation_energy(kinetic, push):
    """Return sqrt(e (e + 2 g n)) for nonnegative free energy e and positive push g n."""
    if not (_unit(kinetic, "J") and kinetic >= 0 * kinetic):
        raise ChemError("the kinetic energy must be a quantity in J at or above zero")
    _positive(push, "J", "push")
    return sqrt(kinetic * (kinetic + 2 * push))


def sound_speed(density, mass, length):
    """Return the uniform-gas prediction sqrt(g n / m) for a cold repulsive condensate."""
    return sqrt(push_energy(density, mass, length) / mass)


def _cold_dilute(density, mass, length, thermal_share):
    return (
        _unit(density, "m^-3")
        and _unit(mass, "kg")
        and _unit(length, "m")
        and density > 0 * density
        and mass > 0 * mass
        and length > 0 * length
        and density * length**3 < exact("1/1000")
        and _rational(thermal_share)
        and 0 <= thermal_share <= exact("1/10")
    )


def _spectrum_range(energy, momentum, density, mass, length, thermal_share):
    """The uniform condensate has positive mass, density and scattering length, n a^3 below 1/1000, at most a tenth of its atoms thermally depleted, and 0 <= p a < hbar/10. The comparison takes an energy."""
    return (
        _unit(energy, "J")
        and _unit(momentum, "kg m/s")
        and _cold_dilute(density, mass, length, thermal_share)
        and momentum >= 0 * momentum
        and momentum * length < _HBAR / 10
    )


@law(when=_spectrum_range)
def bogoliubov_spectrum(energy, momentum, density, mass, length, thermal_share):
    """In a uniform condensate an excitation of momentum p costs sqrt(e (e + 2 g n)), e = p^2 / (2 m).

    The uniform condensate has positive mass, density and scattering length, n a^3 below 1/1000,
    at most a tenth of its atoms thermally depleted, and 0 <= p a < hbar/10. The comparison takes
    an energy. The formula is exact for the quadratic model. For a gas it is a leading-order,
    zero-temperature prediction. The range selects cold, dilute samples and long waves compared
    with the scattering length. It supplies no bound on corrections to the model.
    """
    return agrees(
        energy, excitation_energy(momentum**2 / (2 * mass), push_energy(density, mass, length))
    )


def _sound_range(speed, density, mass, length, thermal_share):
    """The uniform condensate has positive mass, density and scattering length, n a^3 below 1/1000, and at most a tenth of its atoms thermally depleted. The comparison takes a speed."""
    return _unit(speed, "m/s") and _cold_dilute(density, mass, length, thermal_share)


@law(when=_sound_range)
def bogoliubov_sound(speed, density, mass, length, thermal_share):
    """The long-wave slope in a uniform condensate is the sound speed sqrt(g n / m).

    The uniform condensate has positive mass, density and scattering length, n a^3 below 1/1000,
    and at most a tenth of its atoms thermally depleted. The comparison takes a speed.
    This is the zero-temperature slope of the quadratic spectrum. Finite temperature and
    terms beyond the quadratic approximation can shift a measured speed.
    """
    return agrees(speed, sound_speed(density, mass, length))


@theorem
def commutators_follow_the_symplectic_form_for_every_mixing():
    """Each input mode contributes to the two output quadrature rows by bilinearity.

    Write the two rows' coefficients on one input (x,p) as (a,b) and (c,d).
    Their commutator, in units of 2i, is the entry of S J S^T. Different input
    modes commute, so adding over any number of modes gives that matrix.
    The final two identities convert the canonical entries back to the b brackets,
    in units of 1/2, as real and imaginary parts.
    """
    a, b, c, d = (unknown(name) for name in ("a", "b", "c", "d"))
    rows = matrix((a, b), (c, d))
    bracket = _commutator_matrix(rows, _symplectic_form(1)).rows
    u, v = unknown("u"), unknown("v")
    squeeze = matrix((u + v, 0), (0, u - v))
    norm = _commutator_matrix(squeeze, _symplectic_form(1)).rows[0][1]
    delta = unknown("Kronecker delta")
    # [x_i,x_j] and [p_i,p_j] vanish, while [x_i,p_j] = 2i delta_ij.
    xx, xp, px, pp = 0 * delta, delta, -delta, 0 * delta
    return (
        show(bracket[0][0] == 0)
        and show(bracket[0][1] == a * d - b * c)
        and show(bracket[1][0] == b * c - a * d)
        and show(bracket[1][1] == 0)
        and show(norm == u**2 - v**2)
        and show((xp - px) / 2 == delta)
        and show((xx + pp) / 2 == 0)
        and show((xx - pp) / 2 == 0)
        and show((xp + px) / 2 == 0)
    )


@theorem
def each_pair_has_the_bogoliubov_spectrum_and_long_wave_slope():
    """For e > 0 and q = g n > 0, the pair generator has eigenvalues +/- E.

    In (a_k, a_-k dagger) coordinates the generator has rows (e+q,q), (-q,-e-q).
    Its square is E^2 I. For momentum p > 0, (E/p)^2 = q/m + p^2/(4 m^2).
    The second term goes to zero at p = 0, leaving the square of the sound speed.
    """
    e, q = unknown("e", "J", above=0), unknown("g n", "J", above=0)
    a = e + q
    generator = matrix((a, q), (-q, -a))
    squared = (generator @ generator).rows
    energy = sqrt(e * (e + 2 * q))
    p = unknown("p", "kg m/s", above=0)
    mass = unknown("m", "kg", above=0)
    free = p**2 / (2 * mass)
    slope_squared = free * (free + 2 * q) / p**2
    return (
        show(squared[0][0] == energy**2)
        and show(squared[1][1] == energy**2)
        and show(squared[0][1] == 0)
        and show(squared[1][0] == 0)
        and show(energy > 0)
        and show(slope_squared == q / mass + p**2 / (4 * mass**2))
        and show(sqrt(q / mass) ** 2 == q / mass)
    )
