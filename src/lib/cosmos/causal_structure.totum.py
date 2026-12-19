"""How radial light rays expand in Schwarzschild, and when converging rays must focus.

Expansion is the fractional rate of change of an area across the rays. We use four spacetime
dimensions, signature (-,+,+,+), geometric units G = c = 1, and a fixed affine clock along
each ray. The focusing result assumes zero twist and nonnegative null Ricci curvature along
the ray. Its finite endpoint is the first zero of reciprocal expansion if the motion continues.
"""

_geodesics = use("geodesics")
_einstein = use("einstein_equations")


def ingoing_schwarzschild(mass_):
    """The Schwarzschild metric in ingoing Eddington–Finkelstein coordinates.

    Use positive mass and radius, with -1 < u < 1 for the cosine of the polar angle.
    The chart crosses the future horizon at r = 2M. Away from the horizon it comes
    from replacing Schwarzschild time by advanced time, with dv = dt + dr/(1 - 2M/r).
    """

    def metric(v, r, u, angle):
        """Return the metric at advanced time v, areal radius r, and angles u and angle."""
        side = 1 - u**2
        return [
            [-1 + 2 * mass_ / r, 1, 0, 0],
            [1, 0, 0, 0],
            [0, 0, r**2 / side, 0],
            [0, 0, 0, r**2 * side],
        ]

    return metric


def _optical_range(theta, rate, shear_squared, twist_squared, ricci):
    """The squared shear and twist norms are both nonnegative."""
    return shear_squared >= 0, twist_squared >= 0


_theta, _rate, _shear, _twist, _ricci = (
    unknown(name) for name in ("theta", "theta_rate", "shear_squared", "twist_squared", "Rkk")
)


@law(
    source="Wald, General Relativity (1984), §9.2, eq. (9.2.32)",
    when=_optical_range,
    over=[_theta, _rate, _shear, _twist, _ricci],
)
def null_raychaudhuri(theta, rate, shear_squared, twist_squared, ricci):
    """The expansion rate for a smooth affinely parametrized null geodesic congruence in 4D.

    The optical scalars are measured on the two-dimensional transverse screen. Its squared
    shear and twist norms are nonnegative. Ricci is R_ab k^a k^b for the affine tangent k.
    The identity for a general supplied congruence is a geometric premise.
    """
    return rate, -(theta**2) / 2 - shear_squared + twist_squared - ricci


@theorem
def radial_schwarzschild_obeys_raychaudhuri():
    """Both radial affine null directions satisfy Raychaudhuri at every chart event.

    Use positive mass and radius, with -1 < u < 1. The proof includes r = 2M and
    both sides. Spherical radial congruences have zero shear because their angular
    metric changes by a common factor, and zero twist because their normal covector
    has only time and radial components depending on time and radius.
    """
    event = tuple(unknown(name) for name in ("v", "r", "u", "angle"))
    _, r, u, _ = event
    momenta = tuple(unknown(name) for name in ("p_v", "p_r", "p_u", "p_angle"))
    _, _, p_u, p_angle = momenta
    mass_ = unknown("M", above=0)
    metric = ingoing_schwarzschild(mass_)
    with given(r > 0, u > -1, u < 1):
        motion = _geodesics.rates(metric, event, momenta)
        shell = _geodesics.mass_shell(metric, event, momenta)
        screen = metric(*event)
        area_squared = screen[2][2] * screen[3][3]
        theta = change(area_squared, motion) / (2 * area_squared)
        rate = change(theta, motion)
        curvature = _einstein.Curvature(metric, event)
        with given(
            p_u == 0,
            p_angle == 0,
            shell == 0,
            example=[mass_ == 1, r == 2, u == 0, momenta[0] == 0, momenta[1] == 1],
        ):
            return (
                _einstein.empty_space(curvature)
                and show(theta == 2 * change(r, motion) / r)
                and show(null_raychaudhuri(theta, rate, 0, 0, 0))
            )


def _twist_free_expansion_rate(theta, shear_squared, ricci):
    """The expansion rate in Raychaudhuri's equation with zero twist."""
    return -(theta**2) / 2 - shear_squared - ricci


def inverse_expansion_rate(q, shear_squared, ricci):
    """Return the regular rate of reciprocal expansion for a twist-free null congruence.

    Before a first zero, q is 1/theta on the converging branch. The rate is defined at
    q = 0 as well. Nonnegative squared shear and Ricci contraction are required for
    the focusing bound, while this scalar rate also describes negative Ricci contraction.
    """
    return 1 / 2 + q**2 * (shear_squared + ricci)


@theorem
def inverse_expansion_is_the_reciprocal_before_the_hit():
    """Differentiating 1/theta on the converging branch gives the regular rate at q = 1/theta."""
    theta, shear_squared, ricci = (unknown(name) for name in ("theta", "shear_squared", "Rkk"))
    with given(theta < 0, shear_squared >= 0):
        dq = change(1 / theta, [(theta, _twist_free_expansion_rate(theta, shear_squared, ricci))])
        return show(dq == inverse_expansion_rate(1 / theta, shear_squared, ricci))


@theorem
def converging_initial_expansion_sets_the_deadline():
    """A negative initial expansion starts the reciprocal below zero with deadline 2/|theta0|."""
    theta0, lam0 = unknown("theta0"), unknown("lam0")
    with given(theta0 < 0):
        q0 = 1 / theta0
        deadline = lam0 - 2 * q0
        return show(q0 < 0) and show(q0 + (deadline - lam0) / 2 == 0)


@theorem
def inverse_expansion_hits_zero():
    """The reciprocal first reaches zero within affine length 2/|theta0| if the motion continues.

    Start with theta0 < 0 and q = 1/theta0 at lam = lam0. The squared shear and
    null Ricci contraction are nonnegative throughout, and the twist is zero.
    Before the hit, the geometry must identify q with 1/theta. As q reaches zero
    from below, the expansion tends to minus infinity and the regular family ends.
    """
    q, lam = unknown("q"), unknown("lam")
    theta0, lam0 = unknown("theta0"), unknown("lam0")
    shear_squared, ricci = unknown("shear_squared"), unknown("Rkk")
    with given(theta0 < 0):
        return hits(
            q,
            [(q, inverse_expansion_rate(q, shear_squared, ricci)), (lam, 1)],
            rising_by=1 / 2,
            clock=lam,
            deadline=lam0 - 2 / theta0,
            throughout=[shear_squared >= 0, ricci >= 0],
        )


@theorem
def the_focusing_deadline_rescales_with_the_affine_parameter():
    """Multiplying affine lengths by a positive scale divides expansion by the same scale."""
    scale = unknown("scale", above=0)
    theta0, elapsed = unknown("theta0"), unknown("elapsed")
    with given(theta0 < 0):
        rescaled_theta = theta0 / scale
        return show(rescaled_theta * (scale * elapsed) == theta0 * elapsed) and show(
            -2 / rescaled_theta == scale * (-2 / theta0)
        )


@theorem
def negative_curvature_can_prevent_focusing():
    """Zero shear and twist with Rkk = -1/2 admit constant expansion theta = -1 forever."""
    t = unknown("lam")
    theta = -1 + 0 * t
    q = 1 / theta
    motion = [(t, 1)]
    return (
        show(null_raychaudhuri(theta, change(theta, motion), 0, 0, -1 / 2))
        and show(change(q, motion) == inverse_expansion_rate(q, 0, -1 / 2))
        and show(q < 0)
    )


@theorem
def optical_norms_are_nonnegative():
    """Vacuum radial expansion satisfies the optical law, which refuses a negative squared norm."""
    return null_raychaudhuri(-1, -1 / 2, 0, 0, 0) and not null_raychaudhuri.applies(0, 0, -1, 0, 0)
