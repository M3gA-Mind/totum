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

from fractions import Fraction as _Fraction

from totum import *

_dirac = use("dirac")
_counting = use("counting")
_kg = use("klein_gordon")
_TONG = "David Tong, Quantum Field Theory, https://www.damtp.cam.ac.uk/user/tong/qft/"
_CPT = (
    "CPT, Majorana Fermions, and Particle Physics Beyond the Standard Model, "
    "https://academic.oup.com/ptep/article/2024/8/08C101/7687822"
)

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
    """L = ∂φ*·∂φ - m²|φ|² for a free complex scalar with nonnegative mass.

    Kinetic is the Lorentz contraction of the two real gradients with themselves.
    """
    return density == kinetic - mass_**2 * (real**2 + imag**2)


def _dirac_range(mass_, imag_kinetic, scalar_bilinear, density):
    """A free Dirac field with nonnegative mass."""
    return mass_ >= 0


@law(when=_dirac_range, over=(_m, _k, _b, _l), source=_TONG + " §4.3")
def free_dirac_lagrangian(mass_, imag_kinetic, scalar_bilinear, density):
    """L = (i/2) ψ̄ gamma^μ ↔∂_μ ψ - m ψ̄ψ for a free Dirac field with nonnegative mass.

    The Hermitian kinetic term is minus the imaginary part of ψ̄ gamma^μ ∂_μ ψ.
    The real scalar bilinear is ψ̄ψ. These inputs are contractions of the field
    and its first derivatives at the event under examination.
    """
    return density == -imag_kinetic - mass_ * scalar_bilinear


# Work in an orthonormal spacetime frame, with one phase-gradient component at a
# time. The other gradient contributions are unchanged and included in kinetic.
def _scalar_phase_kinetic(real, imag, dx, dy, phase_gradient, kinetic, sign):
    return kinetic + sign * (
        (dx - imag * phase_gradient) ** 2 + (dy + real * phase_gradient) ** 2 - dx**2 - dy**2
    )


# Certify the two metric signs as one identity by carrying the sign explicitly.
_sign = unknown("metric sign")


def _scalar_phase_jet_range(
    mass_, real, imag, dx, dy, phase_gradient, kinetic, sign, density, varied
):
    """A free complex scalar with nonnegative mass and a real local phase jet
    in one frame direction.
    """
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
    example=[
        _m == 0,
        _u == 0,
        _v == 0,
        _du == 0,
        _dv == 0,
        _a == 0,
        _k == 0,
        _sign == 1,
        _l == 0,
        _c == 0,
    ],
)
def scalar_phase_current(mass_, real, imag, dx, dy, phase_gradient, kinetic, sign, density, varied):
    """For a free complex scalar with nonnegative mass and a real local phase jet in one
    frame direction, the coefficient of ∂_μ a under φ → e^(ia)φ is the Noether
    current j^μ = 2(Re φ ∂^μ Im φ - Im φ ∂^μ Re φ).

    A constant phase can be removed at the event. The derivatives then shift by
    (-Im φ, Re φ) ∂_μ a. The formula checks the whole density change including
    the quadratic term. In an orthonormal frame one can add the four component
    changes, since the Lorentz metric is diagonal.
    """
    return varied - density == sign * (
        2 * (real * dy - imag * dx) * phase_gradient + (real**2 + imag**2) * phase_gradient**2
    )


def _dirac_phase_range(
    mass_, imag_kinetic, scalar_bilinear, current, phase_gradient, density, varied
):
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
def dirac_phase_current(
    mass_, imag_kinetic, scalar_bilinear, current, phase_gradient, density, varied
):
    """For a free Dirac field with nonnegative mass and a real local phase jet,
    ψ → e^(-ia) ψ has the conventional current ψ̄ gamma^μ ψ.

    Here the variation uses the inverse phase e^(ia). The derivative of that
    phase adds i j^μ ∂_μ a to the one-sided kinetic bilinear, so the density
    variation is -j^μ ∂_μ a. One component is shown. Linearity gives the sum.

    On shell i ψ̄ gamma^μ ∂_μ ψ = m ψ̄ψ is Hermitian, so the real part of
    ψ̄ gamma^μ ∂_μ ψ vanishes. The adjoint equation makes the divergence
    of the vector current twice that real part. A proof over operator
    fields and their derivatives awaits issue #321.
    """
    return varied - density == -current * phase_gradient


_box_real = unknown("wave operator on real field")
_box_imag = unknown("wave operator on imaginary field")


def _scalar_on_shell_range(mass_, real, imag, box_real, box_imag):
    """A free complex scalar on shell with nonnegative mass."""
    return mass_ >= 0


@law(
    when=_scalar_on_shell_range,
    over=(_m, _u, _v, _box_real, _box_imag),
    from_=[
        (_kg.klein_gordon_equation, (_u, _box_real, 0, _m)),
        (_kg.klein_gordon_equation, (_v, _box_imag, 0, _m)),
    ],
)
def scalar_phase_current_conservation(mass_, real, imag, box_real, box_imag):
    """A free complex scalar on shell with nonnegative mass has zero phase-current divergence.

    The derivative products from differentiating the current cancel pairwise.
    Half the divergence is Re φ times Box Im φ minus Im φ times Box Re φ.
    Only the difference of the time second derivative and the spatial
    Laplacian enters each named Klein-Gordon premise.
    """
    return real * box_imag - imag * box_real == 0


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
    """V = λ/4 (|φ|² - v²)² for positive quartic stiffness and vacuum radius,
    and a nonnegative squared field norm. Orthogonal rotations preserve |φ|².
    The zero of energy is the sphere of minima of radius v.
    """
    return 4 * density == stiffness * (norm_squared - radius**2) ** 2


def _line_range(stiffness, radius, parallel, tangent_squared, step, density):
    """Positive quartic stiffness and vacuum radius, and a nonnegative squared
    tangent displacement.
    """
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
    example=[_stiffness == 1, _radius == 1, _parallel == 0, _tangent_sq == 0, _step == 0, _l == 0],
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


def _radial_curvature(stiffness, radius):
    return 2 * stiffness * radius**2


def goldstone_modes(dimension, stiffness, radius):
    """Count massless modes of the radial quartic at its broken minimum.

    Dimension is a positive integer. Stiffness and radius must be positive
    exact numbers. In an orthonormal basis with the vacuum along the first
    axis, the Hessian has one positive radial entry and a zero block on all
    N-1 remaining coordinates. With the canonical kinetic term the Hessian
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
    radial = _radial_curvature(stiffness, radius)
    show(radial > 0)
    with given(parallel != 0):
        show(radial * parallel**2 > 0)
    with given(parallel == 0):
        show(radial * parallel**2 == 0)
    n = unknown("tangent coordinates")
    return sum_prefix(1, by=n, closed=n)


@theorem
def the_four_component_hessian_has_the_expected_certified_kernel():
    """An explicit rank and kernel witness for the four-component case."""
    stiffness = unknown("quartic stiffness", above=0)
    radius = unknown("vacuum radius", above=0)
    hessian = matrix(
        [_radial_curvature(stiffness, radius), 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]
    )
    return rank(hessian) == 1 and len(null_space(hessian)) == goldstone_modes(4, 1, 1)


_frequency = unknown("positive frequency")
_field = unknown("field sign")
_exchange = unknown("exchange sign")
_gap = unknown("one particle energy above vacuum")
_reordered = unknown("reordered antiparticle pair")
_occupation = unknown("occupation")


def _mode_range(frequency, field_sign, ordered_pair, energy):
    """One strictly positive-frequency free mode, with scalar sign +1 or Dirac sign -1."""
    return frequency > 0, field_sign**2 == 1


@law(when=_mode_range, over=(_frequency, _field, _reordered, _l), source=_TONG + " §§2.4, 5.1")
def antiparticle_mode_energy(frequency, field_sign, ordered_pair, energy):
    """The antiparticle part of the free Hamiltonian is +ω bb† for a scalar
    or -ω bb† for a Dirac mode, with strictly positive ω.
    """
    return energy == field_sign * frequency * ordered_pair


def _exchange_range(exchange_sign, occupation, ordered_pair):
    """A canonical mode with commutator sign +1 or anticommutator sign -1."""
    return exchange_sign**2 == 1


@law(when=_exchange_range, over=(_exchange, _occupation, _reordered), source=_TONG + " §§2.4, 5.1")
def canonical_mode_order(exchange_sign, occupation, ordered_pair):
    """bb† - s b†b = 1 for a canonical mode, with s = +1 for a commutator
    or s = -1 for an anticommutator. Occupation denotes b†b.
    """
    return ordered_pair == 1 + exchange_sign * occupation


_pair0, _pair1 = unknown("vacuum ordered pair"), unknown("occupied ordered pair")
_energy0 = unknown("vacuum energy")


def _free_mode_range(frequency, field_sign, exchange_sign, gap):
    """A strictly positive-frequency free mode with scalar or Dirac sign
    and canonical exchange sign.
    """
    return frequency > 0, field_sign**2 == 1, exchange_sign**2 == 1


@law(
    when=_free_mode_range,
    over=(_frequency, _field, _exchange, _gap),
    context=(_pair0, _pair1, _energy0),
    from_=[
        (canonical_mode_order, (_exchange, 0, _pair0)),
        (canonical_mode_order, (_exchange, 1, _pair1)),
        (antiparticle_mode_energy, (_frequency, _field, _pair0, _energy0)),
        (antiparticle_mode_energy, (_frequency, _field, _pair1, _energy0 + _gap)),
    ],
    example=[
        _frequency == 1,
        _field == 1,
        _exchange == 1,
        _gap == 1,
        _pair0 == 1,
        _pair1 == 2,
        _energy0 == 1,
    ],
)
def free_mode_energy_gap(frequency, field_sign, exchange_sign, gap):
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


def _scalar_cpt_range(mass_, kinetic, real, imag, density, reflected):
    """A free complex scalar with nonnegative mass."""
    return mass_ >= 0


@law(
    when=_scalar_cpt_range,
    over=(_m, _k, _u, _v, _l, _c),
    from_=[
        (free_scalar_lagrangian, (_m, _k, _u, _v, _l)),
        (free_scalar_lagrangian, (_m, _k, _u, -_v, _c)),
    ],
)
def free_scalar_cpt(mass_, kinetic, real, imag, density, reflected):
    """A free complex scalar with nonnegative mass has the same density under
    CPT, evaluated at the reflected event.

    In the commuting scalar density the conjugation exchanges the two factors
    of each norm. The kinetic contraction has two derivative reflection signs.
    The kinetic and mass coefficients are real, so antiunitarity leaves them fixed.
    """
    return reflected == density


_original = unknown("original bilinear component")
_image = unknown("reflected bilinear component")
_vector_sign, _reflection_sign = unknown("gamma sign"), unknown("derivative sign")
_reflected_kinetic = unknown("reflected kinetic component")
_reflected_scalar = unknown("reflected scalar component")


def _dirac_bilinear_range(original, vector_sign, reflection_sign, image):
    """A Hermitian Dirac bilinear component with gamma and derivative signs of +1 or -1."""
    return vector_sign**2 == 1, reflection_sign**2 == 1


@law(
    when=_dirac_bilinear_range,
    over=(_original, _vector_sign, _reflection_sign, _image),
    source=_CPT + " Eq. (3)",
)
def dirac_bilinear_cpt(original, vector_sign, reflection_sign, image):
    """Transform a Hermitian Dirac bilinear with gamma and derivative signs each equal to +1 or -1.

    Fermi statistics gives the adjoint in the CPT bilinear rule. A scalar
    has gamma sign +1 and a vector has gamma sign -1, from conjugating
    by gamma5. Each derivative gives a sign -1 under reflection. The real
    Hermitian component uses the same rule for a real part and for an
    imaginary part. Taking the imaginary part introduces two minus signs,
    one from the adjoint and one from antiunitary conjugation of i.
    The operator transformation is a sourced premise awaiting issue #321.
    """
    return image == vector_sign * reflection_sign * original


def _dirac_cpt_range(mass_, imag_kinetic, scalar_bilinear, density, reflected, exchange_sign):
    """A free Dirac field with nonnegative mass and canonical Fermi statistics."""
    return mass_ >= 0, exchange_sign == -1


@law(
    when=_dirac_cpt_range,
    over=(_m, _k, _b, _l, _c, _exchange),
    context=(_reflected_kinetic, _reflected_scalar),
    from_=[
        (free_dirac_lagrangian, (_m, _k, _b, _l)),
        (dirac_bilinear_cpt, (_k, -1, -1, _reflected_kinetic)),
        (dirac_bilinear_cpt, (_b, 1, 1, _reflected_scalar)),
        (free_dirac_lagrangian, (_m, _reflected_kinetic, _reflected_scalar, _c)),
    ],
)
def free_dirac_cpt(mass_, imag_kinetic, scalar_bilinear, density, reflected, exchange_sign):
    """A free Dirac field with nonnegative mass and canonical Fermi statistics
    has the same Hermitian density under CPT, evaluated at the reflected event.

    Use the CPT bilinear rule (Eq. 3 of the cited CPT review). The scalar
    bilinear goes to its adjoint, which equals itself. The gamma-vector
    sign cancels the derivative reflection sign. The one-sided kinetic
    bilinear then goes to its adjoint. The adjoint reverses its imaginary
    part, and antiunitarity reverses i in taking that part. Both signs
    are needed. The bilinear rule assumes fermion anticommutation.
    The prover checks the density identity after that operator rule is
    applied. Formal operator CPT transformations await issue #321.
    """
    return reflected == density


@theorem
def chirality_keeps_the_scalar_and_reverses_the_vector():
    """Check the gamma factors in the Dirac CPT bilinear rule in the library's representation."""
    matrices = use("matrices")
    g5 = _dirac.chirality
    return matrices.same(g5 @ g5, matrices.identity(4)) and all(
        matrices.same(g5 @ gamma @ g5, -gamma) for gamma in _dirac.gamma
    )


def _noether_range(divergence, variational_symmetry):
    """A differentiable continuous global variational symmetry of a local action, on shell."""
    _counting.no_truth_values(divergence=divergence)
    return variational_symmetry is True


@law(
    when=_noether_range,
    source="Emmy Noether, Invariant Variation Problems (1918), arXiv:physics/0503066",
)
def noether_current_conservation(divergence, variational_symmetry):
    """A differentiable continuous global variational symmetry of a local
    action gives a current with zero divergence on solutions of the field equations.

    Pass True to assert those hypotheses. This is a sourced core statement.
    A proof for arbitrary field actions awaits functional laws under issue #321.
    """
    return divergence == 0


def _quantum_goldstone_range(massless_excitation, broken_current):
    """A Lorentz-invariant vacuum breaking a continuous global symmetry
    with a conserved local current.
    """
    return broken_current is True


@law(
    when=_quantum_goldstone_range,
    source="Goldstone, Salam and Weinberg, Broken Symmetries (1962), doi:10.1103/PhysRev.127.965",
)
def quantum_goldstone(massless_excitation, broken_current):
    """In a local relativistic quantum field theory, a Lorentz-invariant
    vacuum that breaks a continuous global symmetry with a conserved local
    current requires a massless excitation coupled to the broken current.

    Pass True to assert those hypotheses. This is a sourced core statement.
    Its spectral proof awaits quantum field operators under issue #321.
    """
    return massless_excitation is True


def _spin_statistics_range(twice_spin, exchange_sign, local_positive_theory):
    """A nonnegative integer twice-spin in a positive-metric local
    relativistic field theory with the spectrum condition.
    """
    _counting.no_truth_values(twice_spin=twice_spin, exchange_sign=exchange_sign)
    return type(twice_spin) is int and twice_spin >= 0 and local_positive_theory is True


@law(when=_spin_statistics_range, source="Wolfgang Pauli, doi:10.1103/PhysRev.58.716")
def relativistic_spin_statistics(twice_spin, exchange_sign, local_positive_theory):
    """In a local relativistic field theory with positive Hilbert-space metric,
    invariant vacuum and the spectrum condition, physical integer-spin
    particles obey Bose statistics and half-odd-integer-spin particles obey
    Fermi statistics. Give twice the spin and the exchange sign (+1 or -1).

    Pass True to assert the field theory hypotheses, including local (graded)
    commutativity. This is a sourced core statement. A general proof awaits
    axiomatic quantum field theory under issue #321.
    """
    return exchange_sign == (-1) ** (twice_spin % 2)


def _cpt_theorem_range(expectation, transformed, wightman_theory):
    """A quantum field theory satisfying the Wightman axioms."""
    _counting.no_truth_values(expectation=expectation, transformed=transformed)
    return wightman_theory is True


@law(when=_cpt_theorem_range, source=_CPT + " §2")
def relativistic_cpt(expectation, transformed, wightman_theory):
    """The Wightman axioms imply an antiunitary CPT operator implementing
    spacetime reflection and conjugation of the fields. For a Hermitian
    observable and state, its real expectation equals the expectation of
    the CPT image of the observable in the CPT image of the state.

    Pass True to assert the axioms. This is a sourced core statement. Its
    general proof awaits analytic continuation of field correlators under issue #321.
    """
    return transformed == expectation


def _axial_anomaly_range(charge_, field_dual_contraction, scaled_divergence, massless_qed):
    """One massless Dirac species in four-dimensional QED with a conserved vector current."""
    _counting.no_truth_values(
        charge=charge_,
        field_dual_contraction=field_dual_contraction,
        scaled_divergence=scaled_divergence,
    )
    return massless_qed is True


@law(
    when=_axial_anomaly_range,
    source="Stephen Adler, doi:10.1103/PhysRev.177.2426. Bell and Jackiw, doi:10.1007/BF02823296",
)
def abelian_axial_anomaly(charge_, field_dual_contraction, scaled_divergence, massless_qed):
    """For one massless Dirac species in four-dimensional QED, the axial
    current has divergence -e² F·F̃ /(8π²), with the dual convention
    F·F̃ = -4 E·B and axial-current sign fixed by that formula.

    Supply π² times the divergence so the comparison uses exact arithmetic.
    Pass True to assert the massless QED model and vector-current conservation.
    The anomaly is a sourced core statement. Its regularized quantum
    derivation awaits operator and loop calculations under issue #321.
    """
    return 8 * scaled_divergence == -(charge_**2) * field_dual_contraction


def _abelian_gauge_range(charges, four_dimensional_u1):
    """A nonempty list or tuple of exact left-handed charges for a four-dimensional U(1) gauge theory."""
    if four_dimensional_u1 is not True or not isinstance(charges, list | tuple) or not charges:
        return False
    _counting.no_truth_values(**{f"charge {i}": charge for i, charge in enumerate(charges)})
    return all(isinstance(charge, int | _Fraction) for charge in charges)


@law(
    when=_abelian_gauge_range,
    source="David Tong, Gauge Theory, §4, https://www.damtp.cam.ac.uk/user/tong/gaugetheory.html",
)
def abelian_gauge_anomaly_cancellation(charges, four_dimensional_u1):
    """In four dimensions the local U(1) cubic and mixed gravitational anomalies
    cancel when the sums of the cubed and linear left-handed charges both vanish.

    List all left-handed species including multiplicities. Represent each
    right-handed field by its left-handed conjugate of opposite charge.
    This is a sourced core statement. A derivation by regularizing the quantum
    theory awaits issue #321. The additional mixed electroweak and color sums
    for the Standard Model family are checked in electroweak.
    """
    return sum(charges) == 0 and sum(charge**3 for charge in charges) == 0


@theorem
def free_field_laws_cover_their_physical_ranges():
    """Check concrete calls on both sides of each free-field range."""
    return (
        free_scalar_lagrangian(2, 8, 1, 2, -12)
        and not free_scalar_lagrangian.applies(-2, 8, 1, 2, -12)
        and free_dirac_lagrangian(2, 8, 3, -14)
        and not free_dirac_lagrangian.applies(-2, 8, 3, -14)
        and scalar_phase_current(0, 1, 2, 3, 4, 1, 25, 1, 25, 26)
        and not scalar_phase_current.applies(0, 1, 2, 3, 4, 1, 25, 0, 25, 26)
        and scalar_phase_current_conservation(2, 1, 2, -4, -8)
        and not scalar_phase_current_conservation.applies(-2, 1, 2, -4, -8)
        and dirac_phase_current(0, 8, 3, 2, 4, -8, -16)
        and not dirac_phase_current.applies(-1, 8, 3, 2, 4, -8, -16)
        and radial_quartic_potential(2, 3, 9, 0)
        and not radial_quartic_potential.applies(2, 0, 9, 0)
        and radial_quartic_line(2, 3, 1, 5, 2, 648)
        and not radial_quartic_line.applies(2, 3, 1, -5, 2, 648)
        and free_scalar_cpt(2, 8, 1, 2, -12, -12)
        and not free_scalar_cpt.applies(-2, 8, 1, 2, -12, -12)
        and dirac_bilinear_cpt(8, -1, -1, 8)
        and not dirac_bilinear_cpt.applies(8, 0, -1, 8)
        and free_dirac_cpt(2, 8, 3, -14, -14, -1)
        and not free_dirac_cpt.applies(2, 8, 3, -14, -14, 1)
        and antiparticle_mode_energy(5, -1, 2, -10)
        and not antiparticle_mode_energy.applies(0, -1, 2, -10)
        and canonical_mode_order(-1, 1, 0)
        and not canonical_mode_order.applies(0, 1, 0)
        and free_mode_energy_gap(5, -1, -1, 5)
        and not free_mode_energy_gap.applies(0, -1, -1, 0)
    )


@theorem
def source_statements_refuse_cases_without_their_hypotheses():
    """Exercise the tests for the sourced statements on admitted and excluded inputs."""
    return (
        noether_current_conservation(0, True)
        and not noether_current_conservation.applies(0, False)
        and quantum_goldstone(True, True)
        and not quantum_goldstone.applies(True, False)
        and relativistic_spin_statistics(3, -1, True)
        and not relativistic_spin_statistics.applies(3, -1, False)
        and relativistic_cpt(1, 1, True)
        and not relativistic_cpt.applies(1, 1, False)
        and abelian_axial_anomaly(2, -4, 2, True)
        and not abelian_axial_anomaly.applies(2, -4, 2, False)
        and abelian_gauge_anomaly_cancellation((-2, 2), True)
        and not abelian_gauge_anomaly_cancellation((2, -1, -1), True)
        and not abelian_gauge_anomaly_cancellation.applies((), True)
    )


_particles = use("particles")
_hadrons = use("hadrons")
_quark_model_source = (
    "PDG 2025, Quark Model §§15.2-15.5, "
    "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-quark-model.pdf"
)

_hadron_charge = unknown("hadron_charge")
_net_up, _net_down, _net_strange = (unknown(name) for name in ("net_up", "net_down", "net_strange"))
_light_charge_arguments = (_hadron_charge, _net_up, _net_down, _net_strange)


def _ordinary_light_counts(charge, up, down, strange):
    """Each signed light flavor count lies between minus three and three."""
    return tuple(claim for count in (up, down, strange) for claim in (count >= -3, count <= 3))


@law(when=_ordinary_light_counts, over=_light_charge_arguments, source=_quark_model_source)
def light_valence_charge(charge, up, down, strange):
    """Light-quark charges add with each signed flavor count between minus three and three.

    This is the light-flavor specialization of the particles program's additive
    charge rule. A signed count subtracts antiquarks of the same flavor.
    """
    return charge == (
        up * _particles.up.charge
        + down * _particles.down.charge
        + strange * _particles.strange.charge
    )


def _flavor_numbers(up, down, strange):
    """Compute the third isospin component, baryon number, and strangeness."""
    return (up - down) / 2, (up + down + strange) / 3, -strange


@law(when=_ordinary_light_counts, over=_light_charge_arguments, from_=[light_valence_charge])
def gell_mann_nishijima(charge, up, down, strange):
    """Q = I3 + (B + S)/2 for signed light flavor counts between minus three and three.

    Only up, down, and strange flavors contribute. Q is in elementary charge units.
    """
    isospin_z, baryon_number, strangeness = _flavor_numbers(up, down, strange)
    return charge == isospin_z + (baryon_number + strangeness) / 2


_light_quark_names = tuple(q.name for q in (_particles.up, _particles.down, _particles.strange))
_light_antiquark_names = tuple(
    _particles.antiparticle(q).name for q in (_particles.up, _particles.down, _particles.strange)
)
_light_names = (*_light_quark_names, *_light_antiquark_names)


def _light_counts(hadron):
    """Read signed up, down, and strange constituent counts from a light hadron."""
    names = tuple(q.name for q in hadron.quarks)
    if any(name not in _light_names for name in names):
        raise ChemError("use a hadron with only up, down, and strange constituents")
    return tuple(
        names.count(quark) - names.count(antiquark)
        for quark, antiquark in zip(_light_quark_names, _light_antiquark_names, strict=True)
    )


def light_flavor_numbers(hadron):
    """Return (I3, B, S) from the signed constituent counts of a light hadron.

    For an entry that represents a mixture, these are the numbers of the
    constituent assignment in the catalogue. The long and short neutral
    kaons mix opposite strangenesses.
    """
    return _flavor_numbers(*_light_counts(hadron))


_lowest_weight, _highest_weight, _weight_count = (
    unknown(name) for name in ("lowest_weight", "highest_weight", "weight_count")
)
_weight_arguments = (_lowest_weight, _highest_weight, _weight_count)


def _isospin_weight_range(low, high, count):
    """The lowest weight is nonpositive, the highest nonnegative, and the count positive."""
    return low <= 0, high >= 0, count >= 1


@law(when=_isospin_weight_range, over=_weight_arguments, source=_quark_model_source)
def isospin_weight_reflection(low, high, count):
    """In one irreducible isospin multiplet the lowest weight is minus the highest.

    The lowest weight is nonpositive, the highest nonnegative, and the count positive.
    """
    return low == -high


@law(when=_isospin_weight_range, over=_weight_arguments, source=_quark_model_source)
def isospin_weight_ladder(low, high, count):
    """One irreducible isospin multiplet has one state per weight in unit steps.

    The lowest weight is nonpositive, the highest nonnegative, and the count positive.
    """
    return count - 1 == high - low


@law(
    when=_isospin_weight_range,
    over=_weight_arguments,
    from_=[isospin_weight_reflection, isospin_weight_ladder],
)
def isospin_multiplet_size(low, high, count):
    """An irreducible isospin multiplet of highest weight I has 2 I + 1 states.

    The lowest weight is nonpositive, the highest nonnegative, and the count positive.
    """
    return count == 2 * high + 1


_isospin_laws = (isospin_weight_reflection, isospin_weight_ladder, isospin_multiplet_size)


def light_isospin_multiplets():
    """Return (family name, isospin I, members in increasing I3) for the ground-state families.

    The PDG quark model identifies the pion and kaon families and the octet and
    decuplet baryon families. Within each family the library constituents give I3.
    Its largest value is I. This is the light-flavor isospin limit with equal
    up and down quark masses and electromagnetism omitted.
    """
    h = _hadrons.hadron
    families = (
        ("pion", (_particles.antiparticle(h(211)), h(111), h(211))),
        ("kaon", (h(311), h(321))),
        ("antikaon", (_particles.antiparticle(h(321)), _particles.antiparticle(h(311)))),
        ("nucleon", (h(2112), h(2212))),
        ("lambda", (h(3122),)),
        ("sigma", (h(3112), h(3212), h(3222))),
        ("xi", (h(3312), h(3322))),
        ("delta", (h(1114), h(2114), h(2214), h(2224))),
        ("sigma(1385)", (h(3114), h(3214), h(3224))),
        ("xi(1530)", (h(3314), h(3324))),
        ("omega", (h(3334),)),
    )
    return tuple(
        (name, max(light_flavor_numbers(member)[0] for member in members), members)
        for name, members in families
    )


@theorem
def the_light_hadron_catalogue_follows_gell_mann_nishijima():
    """Each light-flavor valence assignment and its conjugate give the catalogue charge."""
    light = [h for h in _hadrons.hadrons() if all(q.name in _light_names for q in h.quarks)]
    return (
        not light_valence_charge.applies(0, 4, 0, 0)
        and not gell_mann_nishijima.applies(0, 4, 0, 0)
        and all(
            light_valence_charge(h.charge, *_light_counts(h))
            and gell_mann_nishijima(h.charge, *_light_counts(h))
            for h in (*light, *(_particles.antiparticle(h) for h in light))
        )
    )


@theorem
def the_light_families_fill_their_isospin_ladders():
    """Every listed family has each weight from minus I through I once, at fixed B and S."""
    for _, isospin, members in light_isospin_multiplets():
        weights = tuple(light_flavor_numbers(h)[0] for h in members)
        if weights != tuple(-isospin + step for step in range(len(members))):
            return False
        ladder = (weights[0], weights[-1], len(weights))
        if not all(rule(*ladder) for rule in _isospin_laws):
            return False
        if len({light_flavor_numbers(h)[1:] for h in members}) != 1:
            return False
    return all(not rule.applies(1, 1, 1) for rule in _isospin_laws)


@theorem
def the_nucleon_masses_split_outside_the_isospin_limit():
    """The neutron exceeds the proton by 1.29333251 ± 0.00000232 MeV.

    Exact isospin in an invariant Hamiltonian would give zero splitting.
    The two measured mass energies are the CODATA 2022 neutron and proton
    entries (mnc2mev and mpc2mev), determined without this degeneracy.
    The bound uses the sum of three times each reported standard uncertainty,
    rounded outward to the displayed decimal place.
    """
    difference = (_particles.neutron_rest_energy - _particles.proton_rest_energy) / quantity(
        "1 MeV"
    )
    return (
        difference.measured
        and difference.least >= exact("1.29333019")
        and difference.most <= exact("1.29333483")
    )
