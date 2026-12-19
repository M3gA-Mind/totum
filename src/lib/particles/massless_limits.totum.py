"""The Weinberg-Witten bounds from rotations of massless helicity states.

A massless state of positive energy and signed helicity h acquires turn(h * angle) under
a rotation about its momentum, with angle in revolutions. This is the rotation part of
the massless little group. For the finite-helicity representations used here its null
translations act trivially. Helicity is invariant under proper orthochronous Lorentz
transformations. These are representation-theoretic premises.

For equal-helicity states of opposite momenta the bra is conjugated and its rotation
is reversed, so the matrix element acquires turn(2 * h * angle). In a circular basis
a four-vector has weights 0, 0, -1, 1. Each index of a rank-two tensor contributes one
such weight. Covariance under all rotations forces each component of weight w to
equal itself times turn((2 * h - w) * angle). If the weights differ, use the angle
1 / (2 * (2 * h - w)). The relative phase is exactly -1, even for arbitrarily large h.

Equations (1)-(7) and footnote 3 of Weinberg and Witten, “Limits on massless particles”,
Physics Letters B 96 (1980), 59-62, doi:10.1016/0370-2693(80)90212-9.
A pair with spacelike transfer has timelike total momentum. In its rest frame the
two spatial momenta are opposite. Proper Lorentz covariance transports the zero matrix
element back to the original frame. For the forward step it suffices to approach a
fixed nonzero null momentum along one spacelike path, as the paper's spacelike limit
applies along that path. With the common normalization removed, the time component of
the vector approaches the particle's charge, and the time-time component of the tensor
approaches its energy. These normalizations come from the conserved generators and are
premises here. No continuity from the spacelike region to exactly zero transfer is used.

Gluon color is outside the vector theorem's hypotheses: the color current is not
gauge invariant, so it cannot give the required covariant matrix elements of physical
helicity states. In general relativity the graviton's energy is outside the tensor
hypotheses: the gravitational energy-momentum pseudotensor is not a covariant local
stress tensor on physical helicity states. These are claims about theories. No
measurement applies.
"""

from fractions import Fraction as _Fraction
from itertools import product as _product

from totum import *

_HALF = exact("1/2")
_VECTOR_WEIGHTS = (0, 0, -1, 1)
_TENSOR_WEIGHTS = tuple(sorted({a + b for a in _VECTOR_WEIGHTS for b in _VECTOR_WEIGHTS}))
_PAPER = (
    "Weinberg and Witten, Limits on massless particles (1980), doi:10.1016/0370-2693(80)90212-9"
)


def _rational(value):
    return isinstance(value, int | _Fraction) and not isinstance(value, bool)


def _helicity(value):
    if not _rational(value) or (2 * value) % 1:
        raise ChemError("helicity must be a signed exact whole or half number")
    return value


def _angle(value):
    if not _rational(value):
        raise ChemError("the rotation angle must be an exact number of revolutions")
    return value


def helicity_phase(helicity, angle):
    """The exact rotation phase about a state's momentum, for a signed integer or half-integer h."""
    return turn(_helicity(helicity) * _angle(angle))


def opposite_momentum_phase(helicity, angle):
    """The exact phase of the same-helicity bra and ket for opposite momenta."""
    return turn(2 * _helicity(helicity) * _angle(angle))


def _weight_difference(helicity, weight):
    return 2 * helicity - weight


def _gap(helicity, weight):
    if not _rational(weight) or weight % 1:
        raise ChemError("a tensor rotation weight must be an exact whole number")
    return _weight_difference(_helicity(helicity), weight)


def relative_phase(helicity, weight, angle):
    """Divide out the tensor's phase before evaluating the remaining exact turn."""
    return turn(_gap(helicity, weight) * _angle(angle))


def _half_turn_angle(gap):
    return _HALF / gap


def separating_turn(helicity, weight):
    """Return a rational angle at which a matrix element and tensor weight have opposite phases."""
    gap = _gap(helicity, weight)
    if gap == 0:
        raise ChemError("a separating turn needs distinct rotation weights")
    return _half_turn_angle(gap)


def _massless_state(helicity, mass_, energy):
    _helicity(helicity)
    if not _rational(energy) or energy <= 0:
        raise ChemError("energy must be a positive exact number in a fixed system of natural units")
    if not isinstance(mass_, Quantity) or mass_.dimension != quantity("1 kg").dimension:
        raise ChemError("mass must be a quantity with units of mass")
    return not mass_.measured and mass_.error == 0 and mass_.value == 0


def _current_range(helicity, mass_, energy, charge, current_hypotheses):
    """An exactly massless positive-energy finite-helicity state with a Lorentz-covariant
    conserved current whose spacelike forward normalization gives the charge.
    """
    massless = _massless_state(helicity, mass_, energy)
    if not _rational(charge):
        raise ChemError("charge must be an exact number in a fixed charge unit")
    return massless and current_hypotheses is True


def _stress_range(helicity, mass_, energy, stress_hypotheses):
    """An exactly massless positive-energy finite-helicity state with a Lorentz-covariant
    conserved stress tensor whose spacelike forward normalization gives the momentum.
    """
    return _massless_state(helicity, mass_, energy) and stress_hypotheses is True


@law(when=_current_range, source=_PAPER)
def charge_needs_helicity_up_to_half(helicity, mass_, energy, charge, current_hypotheses: bool):
    """A massless particle with |helicity| greater than 1/2 carries zero charge of this current.

    Pass True for current_hypotheses to assert the conserved covariant current and its spacelike
    forward normalization described in the range. Gluon color fails this hypothesis because its
    current is gauge dependent. No measurement applies.
    """
    return charge == 0 or 2 * helicity in _VECTOR_WEIGHTS


@law(when=_stress_range, source=_PAPER)
def momentum_needs_helicity_up_to_one(helicity, mass_, energy, stress_hypotheses: bool):
    """A massless particle whose momentum is generated by this tensor has |helicity| at most 1.

    Pass True for stress_hypotheses to assert the conserved covariant stress tensor and its
    spacelike forward normalization described in the range. The graviton in general relativity
    fails this hypothesis because its gravitational energy-momentum pseudotensor is gauge
    dependent. No measurement applies.
    """
    return 2 * helicity in _TENSOR_WEIGHTS


@theorem
def circular_basis_has_the_vector_weights():
    """The two transverse circular vectors diagonalize the rotation; time and the axis stay fixed.

    Its transverse block is cos(angle) I + sin(angle) J. Checking J on the circular
    vectors establishes the weights for all cos(angle) and sin(angle).
    """
    i = turn(exact("1/4"))
    for weight in _VECTOR_WEIGHTS[2:]:
        x, y = 1, -weight * i
        if (-y, x) != (weight * i * x, weight * i * y):
            return False
    return _VECTOR_WEIGHTS[:2] == (0, 0)


@theorem
def the_boost_and_spacelike_forward_path():
    """Check a family of opposite momenta boosted to a spacelike approach to (E, 0, 0, E).

    In the lab, the two momenta are (E, ±E*s, 0, E*b). Use the inverse boost along z
    with speed b and Lorentz factor 1/s. In the lab a spatial rotation sends the first
    momentum to (E, 0, 0, E) and leaves time indices unchanged. The second momentum
    has x/E = -2*s*b and z/E = 1 - 2*s² in these fixed-momentum coordinates. As the
    rational parameter t approaches zero from above, s=2t/(1+t²) approaches zero
    with |b| ≤ 1. The transfer stays spacelike for every t>0.
    """
    e = unknown("lab energy", above=0)
    t = unknown("forward path parameter", above=0)
    d = 1 + t**2
    s, b = 2 * t / d, (1 - t**2) / d
    show(d > 0)
    show(s > 0)
    show(s**2 + b**2 == 1)
    show(e**2 - (e * s) ** 2 - (e * b) ** 2 == 0)
    show(-((2 * e * s) ** 2) < 0)
    show((e - b * e * b) / s == e * s)
    show((e * b - b * e) / s == 0)
    # Spatial rotation in the x-z plane, with cosine b and sine s.
    show(b * (e * s) - s * (e * b) == 0)
    show(s * (e * s) + b * (e * b) == e)
    show(b * (-e * s) - s * (e * b) == -2 * e * s * b)
    show(s * (-e * s) + b * (e * b) == e * (1 - 2 * s**2))
    show(b**2 <= 1)
    return show(s <= 2 * t)


def _forward_components(rank):
    # The rest-frame momentum axis is x. In the circular basis take the transverse
    # vectors e_z -/+ i e_y, both with z component 1. The boost along z has time row
    # (1, 0, b, b)/s in the basis (time, axis, transverse minus, transverse plus).
    s = unknown("inverse Lorentz factor", above=0)
    b = unknown("boost speed")
    # The axis entry contributes zero. Group the other entries by rotation weight
    # and power of b. Every sum in a group still transforms by the same phase.
    row = tuple(zip((_VECTOR_WEIGHTS[0], *_VECTOR_WEIGHTS[2:]), (0, 1, 1), strict=True))
    groups = sorted(
        {
            (sum(w for w, _ in indices), sum(power for _, power in indices))
            for indices in _product(row, repeat=rank)
        }
    )
    parts = [
        (w, b**power, unknown(f"real rest component sum {j}"))
        for j, (w, power) in enumerate(groups)
    ]

    # The covariance equation at each component's separating turn is (-1) A = A.
    # It holds also for the real part. A common change of state phase between frames
    # can be absorbed into all rest components before taking the real part.
    flip = turn(_HALF).re.as_quantity().value
    boosted = sum(c * a for _, c, a in parts) / s**rank
    covariance = tuple(flip * a == a for _, _, a in parts)
    return boosted, parts, covariance


def _forward_separation(helicity, direction, limit, boosted, parts):
    for weight in sorted({w for w, _, _ in parts}):
        gap = _weight_difference(helicity, weight)
        show(direction * gap > 0)
        show(gap * _half_turn_angle(gap) == _HALF)
    for _, coefficient, component in parts:
        show(component == 0)
        show(coefficient * component == 0)
    show(boosted == 0)
    # Epsilon equal to half the putative positive limit contradicts the limit definition.
    return show(limit - boosted > limit / 2)


@theorem
def weinberg_witten_current():
    """For every |h| > 1/2, the zero spacelike current has a zero charge in the forward limit."""
    h = unknown("absolute helicity", above=_HALF)
    charge = unknown("absolute nonzero charge", above=0)
    boosted, parts, covariance = _forward_components(1)
    # Apply the same covariance and normalization to minus the current for a negative charge.
    for direction in (-1, 1):
        with given(*covariance):
            _forward_separation(direction * h, direction, charge, boosted, parts)
    return True


@theorem
def weinberg_witten_stress_tensor():
    """For every |h| > 1, the vanishing spacelike tensor conflicts with positive forward energy."""
    h = unknown("absolute helicity", above=1)
    energy = unknown("positive forward energy", above=0)
    boosted, parts, covariance = _forward_components(2)
    for direction in (-1, 1):
        with given(*covariance):
            _forward_separation(direction * h, direction, energy, boosted, parts)
    return True


@theorem
def the_laws_check_their_hypotheses_and_include_the_thresholds():
    """Try both ranges using hypothetical covariant operators and a massless state."""
    m = quantity("0 kg")
    return (
        charge_needs_helicity_up_to_half(_HALF, m, 1, 1, True)
        and momentum_needs_helicity_up_to_one(1, m, 1, True)
        and not charge_needs_helicity_up_to_half.applies(1, m, 1, 1, False)
        and not momentum_needs_helicity_up_to_one.applies(2, m, 1, False)
    )
