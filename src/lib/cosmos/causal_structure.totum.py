"""How radial light rays expand in Schwarzschild, and when converging rays must focus.

Expansion is the fractional rate of change of an area across the rays. We use four spacetime
dimensions, signature (-,+,+,+), geometric units G = c = 1, and a fixed affine clock along
each ray. The focusing result assumes zero twist and nonnegative null Ricci curvature along
the ray. Its finite endpoint is the first zero of reciprocal expansion if the motion continues.
"""

_geodesics = use("geodesics")
_einstein = use("einstein_equations")


def ingoing_schwarzschild(mass_):
    """The Schwarzschild metric in ingoing Eddington-Finkelstein coordinates.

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


def _expansion_rate(theta, shear_squared, twist_squared, ricci):
    """Evaluate the optical rate in the null Raychaudhuri equation."""
    return -(theta**2) / 2 - shear_squared + twist_squared - ricci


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
    return rate == _expansion_rate(theta, shear_squared, twist_squared, ricci)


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
    p_v, p_r, p_u, p_angle = momenta
    mass_ = unknown("M", above=0)
    metric = ingoing_schwarzschild(mass_)
    with given(r > 0, u > -1, u < 1):
        motion = _geodesics.rates(metric, event, momenta)
        shell = _geodesics.mass_shell(metric, event, momenta)
        screen = metric(*event)
        area_squared = r**4
        show(screen[2][2] * screen[3][3] == area_squared)
        curvature = _einstein.Curvature(metric, event)
        show(_einstein.empty_space(curvature))
        f = -screen[0][0]
        side = 1 - u**2
        angular = side * p_u**2 + p_angle**2 / side
        radial_shell = 2 * p_v * p_r + f * p_r**2
        rdot = p_v + f * p_r
        p_r_dot = -mass_ * p_r**2 / r**2
        show(shell == radial_shell + angular / r**2)
        show(change(r, motion) == rdot)
        show(change(p_v, motion) == 0)
        show(change(p_r, motion) == p_r_dot + angular / r**3)

        # For radial rays the angular part vanishes. Only r, p_v and p_r occur
        # in the area and its rate, so only their rates enter the differentiation.
        radial_motion = [(r, rdot), (p_v, 0), (p_r, p_r_dot)]
        theta = change(area_squared, radial_motion) / (2 * area_squared)
        rate = change(theta, radial_motion)
        with given(
            p_u == 0,
            p_angle == 0,
            shell == 0,
            example=[mass_ == 1, r == 2, u == 0, p_v == 0, p_r == 1, p_u == 0, p_angle == 0],
        ):
            show(angular == 0)
            show(radial_shell == 0, using=[angular == 0, shell == radial_shell + angular / r**2])
            show(change(p_r, motion) == p_r_dot, using=[angular == 0])
            show(theta == 2 * rdot / r)
            show(rate + theta**2 / 2 == 2 * mass_ * radial_shell / r**3)
            return show(
                null_raychaudhuri(theta, rate, 0, 0, 0),
                using=[radial_shell == 0, rate + theta**2 / 2 == 2 * mass_ * radial_shell / r**3],
            )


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
        dq = change(1 / theta, [(theta, _expansion_rate(theta, shear_squared, 0, ricci))])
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


def _hawking_flux_range(radius, mass_rate, advanced_rate, stress):
    """The radius is positive, the mass rate is negative, and the advanced-time rate is positive."""
    return radius > 0, mass_rate < 0, advanced_rate > 0


_flux_r, _flux_dm, _flux_kv, _flux_stress = (
    unknown("r"),
    unknown("dM_dv"),
    unknown("k_v_component"),
    unknown("eight_pi_Tkk"),
)
_flux_example = [_flux_r == 4, _flux_dm == -1 / 8, _flux_kv == 2, _flux_stress == -1 / 16]


@law(
    when=_hawking_flux_range,
    over=(_flux_r, _flux_dm, _flux_kv, _flux_stress),
    source="Matsuo, JHEP 12 (2023) 050, §2.2, eqs. (2.16)-(2.20), "
    "https://doi.org/10.1007/JHEP12(2023)050",
    example=_flux_example,
)
def hawking_null_stress(radius, mass_rate, advanced_rate, stress):
    """In the near-horizon ingoing Vaidya model, 8 pi T(k,k) = 2 M'(v) (k^v)^2 / r^2.

    This is a semiclassical effective stress for slow spherical evaporation in the s-wave
    approximation after collapse. In geometric units its only component is
    T_vv = M'(v) / (4 pi r^2). The radius is positive, the mass rate is negative, and the
    advanced-time rate is positive. Supply the contraction scaled by 8 pi so the check uses
    exact rational formulas. The fixed-background spectrum in hawking_quanta does not
    supply this stress tensor.
    """
    return radius**2 * stress == 2 * mass_rate * advanced_rate**2


@theorem
def hawking_flux_breaks_the_null_energy_condition():
    """Outgoing radial null rays see T(k,k) < 0 in the ingoing Vaidya model of evaporation.

    At each event the metric has the same entries as ingoing Schwarzschild with the local
    mass M(v). Outgoing radial null tangents have k^r = (1 - 2 M(v)/r) k^v / 2 and k^v > 0.
    This sign also applies to an outgoing horizon generator within the model. The terms
    proportional to the metric in Einstein's equation vanish on a null tangent, so
    R(k,k) = 8 pi T(k,k) < 0. This removes the null energy premise of the classical area law.
    """
    radius, mass_, advanced_rate = (
        unknown("r", above=0),
        unknown("M", above=0),
        unknown("k^v", above=0),
    )
    mass_rate, stress, trace_term = unknown("dM_dv", below=0), unknown("8pi_Tkk"), unknown("trace")
    metric = ingoing_schwarzschild(mass_)(0, radius, 0, 0)
    radial_rate = -metric[0][0] * advanced_rate / 2
    null_length = metric[0][0] * advanced_rate**2 + 2 * metric[0][1] * advanced_rate * radial_rate
    show(null_length == 0)
    case = [radius == 4, mass_ == 2, advanced_rate == 2, mass_rate == -1 / 8, stress == -1 / 16]
    with given(hawking_null_stress(radius, mass_rate, advanced_rate, stress), example=case):
        expected = 2 * mass_rate * advanced_rate**2 / radius**2
        show(stress == expected)
        show(stress < 0, using=[stress == expected])
        return show(stress + trace_term * null_length < 0, using=[stress < 0])


@theorem
def the_evaporation_stress_refuses_other_fluxes():
    """Check the effective stress range at positive radius and on each excluded boundary."""
    return (
        hawking_null_stress.applies(exact(4), exact("-1/8"), exact(2), exact("-1/16"))
        and not hawking_null_stress.applies(exact(0), exact("-1/8"), exact(2), exact("-1/16"))
        and not hawking_null_stress.applies(exact(4), exact(0), exact(2), exact(0))
        and not hawking_null_stress.applies(exact(4), exact("-1/8"), exact(0), exact(0))
    )
