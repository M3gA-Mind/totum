"""Phase currents, broken global symmetry, and free relativistic fields.

The fields use natural units and the spacetime metric (+, -, -, -). The scalar
is complex, with its real and imaginary parts normalized so that its kinetic
term is the sum of their squared gradients. The Dirac density is taken in its
Hermitian form, with the derivative acting in both directions. It differs
from the usual one-sided form by a total divergence.

The broken phase is a classical, canonically normalized real O(N) multiplet.
The free-mode energy test uses canonical particle and antiparticle modes
with strictly positive frequencies and subtracts the vacuum energy. These
are exact model identities. The light hadron classification uses flavor SU(2)
in the isospin limit.
"""

from totum import *

_dirac = use("dirac")
_METRIC = _dirac.METRIC
_TONG = "David Tong, Quantum Field Theory, https://www.damtp.cam.ac.uk/user/tong/qft/"
_CPT = "Masao Takeuchi, CPT, Majorana Fermions, and Particle Physics Beyond the Standard Model, doi:10.1093/ptep/ptae014"
_PROVER = "https://github.com/tinyhumansai/totum/issues/321"

_m = unknown("mass")
_k = unknown("kinetic")
_u, _v = unknown("real field"), unknown("imaginary field")
_l = unknown("density")
_du, _dv = unknown("real gradient"), unknown("imaginary gradient")
_a = unknown("phase gradient")
_j = unknown("vector current")
_b = unknown("scalar bilinear")
_c = unknown("transformed density")


def _scalar_range(mass_, kinetic, real, imag, density):
    """A free complex scalar with nonnegative mass."""
    return mass_ >= 0


@law(when=_scalar_range, over=(_m, _k, _u, _v, _l), source=_TONG + " §§1.1, 2.4")
def free_scalar_lagrangian(mass_, kinetic, real, imag, density):
    """L = ∂φ*·∂φ − m²|φ|² for a free complex scalar with nonnegative mass.

    Kinetic is the Lorentz contraction of the two real gradients with themselves.
    """
    return density == kinetic - mass_**2 * (real**2 + imag**2)


def _dirac_range(mass_, imag_kinetic, scalar_bilinear, density):
    """A free Dirac field with nonnegative mass."""
    return mass_ >= 0


@law(when=_dirac_range, over=(_m, _k, _b, _l), source=_TONG + " §4.3")
def free_dirac_lagrangian(mass_, imag_kinetic, scalar_bilinear, density):
    """L = (i/2) ψ̄ γ^μ ↔∂_μ ψ − m ψ̄ψ for a free Dirac field with nonnegative mass.

    The Hermitian kinetic term is minus the imaginary part of ψ̄ γ^μ ∂_μ ψ.
    The real scalar bilinear is ψ̄ψ. These inputs are contractions of the field
    and its first derivatives at the event under examination.
    """
    return density == -imag_kinetic - mass_ * scalar_bilinear


def _scalar_phase_range(mass_, real, imag, dx, dy, phase_gradient, kinetic, density, varied):
    """A free complex scalar with nonnegative mass and a real local phase jet."""
    return mass_ >= 0


# Work in an orthonormal spacetime frame, with one phase-gradient component at a
# time. The other gradient contributions are unchanged and included in kinetic.
def _scalar_phase_kinetic(real, imag, dx, dy, phase_gradient, kinetic, sign):
    return kinetic + sign * (
        (dx - imag * phase_gradient) ** 2 + (dy + real * phase_gradient) ** 2 - dx**2 - dy**2
    )


# Certify the two metric signs as one identity by carrying the sign explicitly.
_sign = unknown("metric sign")


def _scalar_phase_jet_range(mass_, real, imag, dx, dy, phase_gradient, kinetic, sign, density, varied):
    """A free complex scalar with nonnegative mass and a real local phase jet in one frame direction."""
    return mass_ >= 0, sign**2 == 1


@law(
    when=_scalar_phase_jet_range,
    over=(_m, _u, _v, _du, _dv, _a, _k, _sign, _l, _c),
    from_=[
        (free_scalar_lagrangian, (_m, _k, _u, _v, _l)),
        (
            free_scalar_lagrangian,
            (_m, _scalar_phase_kinetic(_u, _v, _du, _dv, _a, _k, _sign), _u, _v, _c),
        ),
    ],
    example=[_m == 0, _u == 0, _v == 0, _du == 0, _dv == 0, _a == 0,
             _k == 0, _sign == 1, _l == 0, _c == 0],
)
def scalar_phase_current(mass_, real, imag, dx, dy, phase_gradient, kinetic, sign, density, varied):
    """For a free complex scalar with nonnegative mass and a real local phase jet in one
    frame direction, the coefficient of ∂_μ α under φ → e^(iα)φ is the Noether
    current j^μ = 2(Re φ ∂^μ Im φ − Im φ ∂^μ Re φ).

    A constant phase can be removed at the event. The derivatives then shift by
    (−Im φ, Re φ) ∂_μ α. The formula checks the whole density change including
    the quadratic term. In an orthonormal frame one can add the four component
    changes, since the Lorentz metric is diagonal.
    """
    return varied - density == sign * (
        2 * (real * dy - imag * dx) * phase_gradient + (real**2 + imag**2) * phase_gradient**2
    )


def _dirac_phase_range(mass_, imag_kinetic, scalar_bilinear, current, phase_gradient, density, varied):
    """A free Dirac field with nonnegative mass and a real local phase jet."""
    return mass_ >= 0


@law(
    when=_dirac_phase_range,
    over=(_m, _k, _b, _j, _a, _l, _c),
    from_=[
        (free_dirac_lagrangian, (_m, _k, _b, _l)),
        (free_dirac_lagrangian, (_m, _k + _a * _j, _b, _c)),
    ],
)
def dirac_phase_current(mass_, imag_kinetic, scalar_bilinear, current, phase_gradient, density, varied):
    """For a free Dirac field with nonnegative mass and a real local phase jet,
    ψ → e^(−iα) ψ has the conventional current ψ̄ γ^μ ψ.

    Here the variation uses the inverse phase e^(iα). The derivative of that
    phase adds i j^μ ∂_μ α to the one-sided kinetic bilinear, so the density
    variation is −j^μ ∂_μ α. One component is shown. Linearity gives the sum.
    """
    return varied - density == -current * phase_gradient


_stiffness, _radius = unknown("quartic stiffness"), unknown("vacuum radius")
_norm = unknown("squared field norm")
_parallel, _tangent_sq = unknown("radial displacement"), unknown("squared tangent displacement")
_step = unknown("displacement parameter")


def _potential_range(stiffness, radius, norm_squared, density):
    """Positive quartic stiffness and vacuum radius, and a nonnegative squared field norm."""
    return stiffness > 0, radius > 0, norm_squared >= 0


@law(
    when=_potential_range,
    over=(_stiffness, _radius, _norm, _l),
    source="David Tong, Standard Model, §3.1, https://www.damtp.cam.ac.uk/user/tong/sm/",
)
def radial_quartic_potential(stiffness, radius, norm_squared, density):
    """V = λ/4 (|φ|² − v²)² for positive quartic stiffness and vacuum radius,
    and a nonnegative squared field norm. Orthogonal rotations preserve |φ|².
    The zero of energy is the sphere of minima of radius v.
    """
    return 4 * density == stiffness * (norm_squared - radius**2) ** 2


def _line_range(stiffness, radius, parallel, tangent_squared, step, density):
    """Positive quartic stiffness and vacuum radius, and a nonnegative squared tangent displacement."""
    return stiffness > 0, radius > 0, tangent_squared >= 0


@law(
    when=_line_range,
    over=(_stiffness, _radius, _parallel, _tangent_sq, _step, _l),
    from_=[
        (
            radial_quartic_potential,
            (
                _stiffness,
                _radius,
                (_radius + _step * _parallel) ** 2 + _step**2 * _tangent_sq,
                _l,
            ),
        ),
    ],
    example=[_stiffness == 1, _radius == 1, _parallel == 0, _tangent_sq == 0,
             _step == 0, _l == 0],
)
def radial_quartic_line(stiffness, radius, parallel, tangent_squared, step, density):
    """For positive quartic stiffness and vacuum radius, and a nonnegative squared
    tangent displacement, expand V at a vacuum along an arbitrary straight line.

    Parallel is the signed component of the line direction along the unit vacuum
    vector. Tangent_squared is the squared length of its orthogonal component.
    The linear term vanishes. Twice the quadratic coefficient is the Hessian
    quadratic form, 2 λ v² parallel², for every N. The cubic and quartic terms
    are kept exactly.
    """
    size = parallel**2 + tangent_squared
    return 4 * density == stiffness * (
        4 * radius**2 * parallel**2 * step**2
        + 4 * radius * parallel * size * step**3
        + size**2 * step**4
    )


def goldstone_modes(dimension, stiffness, radius):
    """Count massless modes of the radial quartic at its broken minimum.

    Dimension is a positive integer. Stiffness and radius must be positive
    exact numbers. In an orthonormal basis with the vacuum along the first
    axis, the Hessian has one positive radial entry and a zero block on all
    N−1 remaining coordinates. With the canonical kinetic term the Hessian
    eigenvalues are squared masses.
    """
    if type(dimension) is not int or dimension < 1:
        raise ChemError("the field dimension must be a positive integer")
    if not radial_quartic_potential.applies(stiffness, radius, 0, 0):
        raise ChemError("the quartic stiffness and vacuum radius must be positive")
    return dimension - 1


@theorem
def the_goldstone_kernel_has_one_direction_per_tangent_coordinate():
    """The certified line expansion gives the Hessian in every direction.
    Its only nonzero entry in a vacuum-aligned basis is 2 λ v². The free
    coordinates of its kernel are precisely the tail of that basis.
    Their count is certified by induction on the length of the tail.
    """
    stiffness = unknown("positive stiffness", above=0)
    radius = unknown("positive radius", above=0)
    parallel = unknown("radial direction")
    curvature = 2 * stiffness * radius**2 * parallel**2
    show(2 * stiffness * radius**2 > 0)
    with given(curvature == 0):
        show(parallel == 0)
    with given(parallel == 0):
        show(curvature == 0)
    n = unknown("tangent coordinates")
    return sum_prefix(1, by=n, closed=n)


_frequency = unknown("positive frequency")
_field = unknown("field sign")
_exchange = unknown("exchange sign")
_gap = unknown("one-particle energy above vacuum")
_reordered = unknown("reordered antiparticle pair")
_occupation = unknown("occupation")


def _mode_range(frequency, field_sign, ordered_pair, energy):
    """One strictly positive-frequency free mode, with scalar sign +1 or Dirac sign −1."""
    return frequency > 0, field_sign**2 == 1


@law(when=_mode_range, over=(_frequency, _field, _reordered, _l), source=_TONG + " §§2.4, 5.1")
def antiparticle_mode_energy(frequency, field_sign, ordered_pair, energy):
    """The antiparticle part of the free Hamiltonian is +ω bb† for a scalar
    or −ω bb† for a Dirac mode, with strictly positive ω.
    """
    return energy == field_sign * frequency * ordered_pair


def _exchange_range(exchange_sign, occupation, ordered_pair):
    """A canonical mode with commutator sign +1 or anticommutator sign −1."""
    return exchange_sign**2 == 1


@law(when=_exchange_range, over=(_exchange, _occupation, _reordered), source=_TONG + " §§2.4, 5.1")
def canonical_mode_order(exchange_sign, occupation, ordered_pair):
    """bb† − s b†b = 1 for a canonical mode, with s = +1 for a commutator
    or s = −1 for an anticommutator. Occupation denotes b†b.
    """
    return ordered_pair == 1 + exchange_sign * occupation


_pair0, _pair1 = unknown("vacuum ordered pair"), unknown("occupied ordered pair")
_energy0, _energy1 = unknown("vacuum energy"), unknown("occupied energy")


def _free_mode_range(frequency, field_sign, exchange_sign, gap):
    """A strictly positive-frequency free mode with scalar or Dirac sign and canonical exchange sign."""
    return frequency > 0, field_sign**2 == 1, exchange_sign**2 == 1


@law(
    when=_free_mode_range,
    over=(_frequency, _field, _exchange, _gap),
    context=(_pair0, _pair1, _energy0, _energy1),
    assuming=lambda frequency, field_sign, exchange_sign, gap, pair0, pair1, energy0, energy1: (),
    from_=[
        (canonical_mode_order, (_exchange, 0, _pair0)),
        (canonical_mode_order, (_exchange, 1, _pair1)),
        (antiparticle_mode_energy, (_frequency, _field, _pair0, _energy0)),
        (antiparticle_mode_energy, (_frequency, _field, _pair1, _energy1)),
    ],
    example=[_frequency == 1, _field == 1, _exchange == 1, _gap == 1,
             _pair0 == 1, _pair1 == 2, _energy0 == 1, _energy1 == 2],
)
def positive_free_mode_energy(frequency, field_sign, exchange_sign, gap):
    """In a strictly positive-frequency free mode with scalar or Dirac sign and
    canonical exchange sign, the antiparticle excitation costs ω times the
    product of the two signs. Scalar excitations have positive energy above
    the Fock vacuum only for commutators, Dirac excitations only for
    anticommutators. Particle excitations already have coefficient +ω.
    In any finite collection of independent modes a wrong sign can be
    detected by exciting just that mode. With the right signs all nonvacuum
    excitations cost energy.
    """
    return gap == frequency * field_sign * exchange_sign
