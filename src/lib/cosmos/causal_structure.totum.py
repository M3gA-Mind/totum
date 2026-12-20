"""Trapped spheres, the focusing of light rays, and the area of future horizons.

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


@theorem
def kretschmann_is_the_same_in_schwarzschild_and_eddington_finkelstein_charts():
    """Both charts give 48 M^2/r^6 throughout their overlap.

    Use M > 0, r > 0, -1 < u < 1, and either side of r = 2M. Schwarzschild time
    is t = v - r - 2M log(|r - 2M|), up to an additive constant. The other
    coordinates are unchanged. The map is a clock translation at fixed radius
    and angle, with a smooth inverse on each side.
    """
    v, r, u, angle = (unknown(name) for name in ("v", "r", "u", "angle"))
    mass_ = unknown("M", above=0)
    gap = r - 2 * mass_
    old, ingoing = _einstein.kerr(mass_, 0), ingoing_schwarzschild(mass_)
    event = (v, r, u, angle)
    with given(r > 0, u > -1, u < 1):
        new_table = ingoing(*event)
        new_strength = _einstein.Curvature(ingoing, event).strength
        show(new_strength == 48 * mass_**2 / r**6)
        for side in (1, -1):
            with given(side * gap > 0):

                def to_schwarzschild(v, r, u, angle, side=side):
                    return v - r - 2 * mass_ * log(side * (r - 2 * mass_)), r, u, angle

                pulled = _einstein.pulled_back(old, to_schwarzschild)(*event)
                for i in range(4):
                    for j in range(i, 4):
                        show(pulled[i][j] == new_table[i][j])

                # The old metric is stationary, so its curvature at t(v,r)
                # equals its curvature at an arbitrary independent time v.
                old_strength = _einstein.Curvature(old, event).strength
                show(old_strength == new_strength)
    return True


@theorem
def the_horizon_is_not_a_curvature_singularity():
    """The ingoing chart is regular at the future horizon, and strength diverges at r = 0.

    Use M > 0, r > 0 and -1 < u < 1. At r = 2M the ingoing chart has Kretschmann
    scalar 3/(4M^4). The reciprocal radial entry in the Schwarzschild chart
    has a zero denominator there. Toward the center at fixed mass, every
    positive curvature bound B is exceeded for r < 1 and r < 48 M^2/B.
    """
    v, r, u, angle = (unknown(name) for name in ("v", "r", "u", "angle"))
    mass_, bound = unknown("M", above=0), unknown("B", above=0)
    metric = ingoing_schwarzschild(mass_)
    with given(r > 0, u > -1, u < 1):
        curvature = _einstein.Curvature(metric, (v, r, u, angle))
        strength = curvature.strength
        show(strength == 48 * mass_**2 / r**6)
        with given(r == 2 * mass_):
            # The determinant stays nonzero wherever the angular chart is defined.
            table = curvature.metric
            radial_det = table[0][0] * table[1][1] - table[0][1] * table[1][0]
            show(radial_det * table[2][2] * table[3][3] == -(r**4))
            show(1 - 2 * mass_ / r == 0)
            show(strength == 3 / (4 * mass_**4))
        with given(r < 1, r < 48 * mass_**2 / bound):
            show(r**6 < r)
            show(bound * r < 48 * mass_**2)
            show(bound * r**6 < 48 * mass_**2)
            show(strength > bound)
    return True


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
            radial_shell == 0,
            example=[mass_ == 1, r == 2, u == 0, p_v == 0, p_r == 1, p_u == 0, p_angle == 0],
        ):
            show(angular == 0)
            show(change(p_r, motion) == p_r_dot, using=[angular == 0])
            show(theta == 2 * rdot / r)
            show(rate + theta**2 / 2 == 2 * mass_ * radial_shell / r**3)
            return show(
                null_raychaudhuri(theta, rate, 0, 0, 0),
                using=[radial_shell == 0, rate + theta**2 / 2 == 2 * mass_ * radial_shell / r**3],
            )


def radial_null_expansions(radius, lapse, outgoing_scale, ingoing_scale):
    """Return the outgoing and ingoing expansions of a round sphere with positive radius.

    The ingoing chart has radial metric -lapse dv^2 + 2 dv dr. Use positive scales
    for the outgoing tangent (1, lapse/2) and the ingoing tangent (0, -1). The scales
    specify the tangents at the sphere, where each can be used as an affine initial
    velocity. Both expansions are negative exactly when the sphere is future trapped.
    """
    return lapse * outgoing_scale / radius, -2 * ingoing_scale / radius


@theorem
def future_radial_null_expansions():
    """The two future null normals have expansions 2 r'/r for the indicated radial rates.

    The time orientation is supplied by the sum of the two unit-scaled null normals.
    It is timelike even through a future horizon. The angular area density in the
    chart with u = cos(polar angle) is r^2, away from the coordinate poles.
    """
    radius = unknown("r", above=0)
    lapse = unknown("f")
    outgoing_scale = unknown("outgoing_scale", above=0)
    ingoing_scale = unknown("ingoing_scale", above=0)
    outgoing_normal = (outgoing_scale, lapse * outgoing_scale / 2)
    ingoing_normal = (0, -ingoing_scale)
    future = (1, lapse / 2 - 1)

    def inner(left, right):
        left_v, left_r = left
        right_v, right_r = right
        return -lapse * left_v * right_v + left_v * right_r + left_r * right_v

    show(inner(future, future) == -2)
    show(inner(outgoing_normal, outgoing_normal) == 0)
    show(inner(ingoing_normal, ingoing_normal) == 0)
    show(inner(future, outgoing_normal) == -outgoing_scale)
    show(inner(future, ingoing_normal) == -ingoing_scale)
    outgoing, ingoing = radial_null_expansions(radius, lapse, outgoing_scale, ingoing_scale)
    area = radius**2
    return show(outgoing == change(area, [(radius, outgoing_normal[1])]) / area) and show(
        ingoing == change(area, [(radius, ingoing_normal[1])]) / area
    )


@theorem
def schwarzschild_interior_spheres_are_trapped():
    """Both future radial expansions are negative for 0 < r < 2M with M > 0.

    Use the future black-hole patch of the ingoing Schwarzschild chart. The signs
    hold for every positive normalization of each null normal.
    """
    mass_, radius = unknown("M", above=0), unknown("r", above=0)
    outgoing_scale = unknown("outgoing_scale", above=0)
    ingoing_scale = unknown("ingoing_scale", above=0)
    with given(radius < 2 * mass_):
        lapse = -ingoing_schwarzschild(mass_)(0, radius, 0, 0)[0][0]
        outgoing, ingoing = radial_null_expansions(radius, lapse, outgoing_scale, ingoing_scale)
        return show(outgoing < 0) and show(ingoing < 0)


def _charged_expansions(radius, mass_, charge_, outgoing_scale, ingoing_scale):
    """Use the Reissner-Nordström lapse in the ingoing chart."""
    lapse = 1 - 2 * mass_ / radius + charge_**2 / radius**2
    return radial_null_expansions(radius, lapse, outgoing_scale, ingoing_scale)


@theorem
def reissner_nordstrom_between_horizons_is_trapped():
    """Both expansions are negative for r_- < r < r_+ in the future black-hole patch.

    In geometric units M > 0 and 0 < |Q| < M. The horizons are r_± = M ± sqrt(M^2-Q^2).
    Both null normals may be scaled by any positive factor. The horizons are excluded.
    """
    mass_, radius = unknown("M", above=0), unknown("r", above=0)
    charge_, gap = unknown("Q"), unknown("gap", above=0)
    outgoing_scale = unknown("outgoing_scale", above=0)
    ingoing_scale = unknown("ingoing_scale", above=0)
    inner, outer = mass_ - gap, mass_ + gap
    with given(
        charge_**2 > 0,
        gap**2 == mass_**2 - charge_**2,
        inner < radius,
        radius < outer,
        example=[mass_ == 5, charge_ == 4, gap == 3, radius == 4],
    ):
        outgoing, ingoing = _charged_expansions(
            radius, mass_, charge_, outgoing_scale, ingoing_scale
        )
        factored = (radius - inner) * (radius - outer) * outgoing_scale / radius**3
        show(outgoing == factored)
        show(factored < 0)
        return show(outgoing < 0, using=[outgoing == factored, factored < 0]) and show(ingoing < 0)


@theorem
def reissner_nordstrom_below_inner_horizon_is_untrapped():
    """For 0 < r < r_- the future outgoing expansion is positive and the ingoing stays negative.

    The range is subextremal Reissner-Nordström with M > 0 and 0 < |Q| < M, in the
    ingoing chart with the continued future orientation. This removes the trapped-sphere
    hypothesis in the inner region. Trapped spheres still exist between the horizons.
    The inner horizon is a Cauchy horizon in the maximal extension, so global
    hyperbolicity, a hypothesis of Penrose's incompleteness theorem, fails there.
    """
    mass_, radius = unknown("M", above=0), unknown("r", above=0)
    charge_, gap = unknown("Q"), unknown("gap", above=0)
    outgoing_scale = unknown("outgoing_scale", above=0)
    ingoing_scale = unknown("ingoing_scale", above=0)
    inner, outer = mass_ - gap, mass_ + gap
    with given(
        charge_**2 > 0,
        gap**2 == mass_**2 - charge_**2,
        radius < inner,
        example=[mass_ == 5, charge_ == 4, gap == 3, radius == 1],
    ):
        outgoing, ingoing = _charged_expansions(
            radius, mass_, charge_, outgoing_scale, ingoing_scale
        )
        factored = (inner - radius) * (outer - radius) * outgoing_scale / radius**3
        show(radius < outer)
        show(outgoing == factored)
        show(factored > 0)
        return show(outgoing > 0, using=[outgoing == factored, factored > 0]) and show(ingoing < 0)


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


_focus_q, _focus_lam = unknown("q"), unknown("lam")
_focus_theta0, _focus_lam0 = unknown("theta0"), unknown("lam0")
_focus_shear, _focus_ricci = unknown("shear_squared"), unknown("Rkk")
_focus_theta_in = unknown("theta_in")


@theorem
def inverse_expansion_hits_zero():
    """The reciprocal first reaches zero within affine length 2/|theta0| if the motion continues.

    Start with theta0 < 0 and q = 1/theta0 at lam = lam0. The squared shear and
    null Ricci contraction are nonnegative throughout, and the twist is zero.
    Before the hit, the geometry must identify q with 1/theta. As q reaches zero
    from below, the expansion tends to minus infinity and the regular family ends.
    """
    with given(_focus_theta0 < 0):
        return hits(
            _focus_q,
            [
                (_focus_q, inverse_expansion_rate(_focus_q, _focus_shear, _focus_ricci)),
                (_focus_lam, 1),
            ],
            rising_by=1 / 2,
            clock=_focus_lam,
            deadline=_focus_lam0 - 2 / _focus_theta0,
            throughout=[_focus_shear >= 0, _focus_ricci >= 0],
        )


@theorem
def trapped_sphere_outgoing_rays_focus():
    """The outgoing null normals of a trapped sphere focus by 2/|theta0| in affine length.

    The trapped sphere supplies negative initial expansion in both future families.
    Here theta0 is the outgoing expansion; the same argument applies to the ingoing
    family with its own initial expansion. Spherical radial normals have zero shear
    and twist. Einstein's equation on a null tangent gives R(k,k) = 8 pi T(k,k), so
    the null energy condition supplies the nonnegative curvature throughout the motion.

    If the reciprocal motion continues to the bound and agrees with 1/theta up to its
    first zero, theta tends to minus infinity there. This is the focusing step of
    Penrose's argument (1965, Phys. Rev. Lett. 14, 57). A ray may extend through a
    caustic. The global argument is in penrose_trapped_sphere_implies_future_null_incompleteness.
    """
    with given(_focus_theta0 < 0, _focus_theta_in < 0):
        deadline = _focus_lam0 - 2 / _focus_theta0
        return joined(
            [inverse_expansion_hits_zero.where([(_focus_shear, 0)])],
            [(_focus_q, inverse_expansion_rate(_focus_q, 0, _focus_ricci)), (_focus_lam, 1)],
            once=[_focus_q == 0, _focus_lam <= deadline],
            start=[_focus_q == 1 / _focus_theta0, _focus_lam == _focus_lam0],
            throughout=[_focus_ricci >= 0],
            example=[
                _focus_theta0 == -1,
                _focus_theta_in == -2,
                _focus_q == -1,
                _focus_lam == 0,
                _focus_lam0 == 0,
                _focus_ricci == 0,
            ],
        )


def _proposition(name, description):
    # Interpret the endpoints as false and true. The inequalities hold even on the relaxation.
    return unknown(name, between=(0, 1), description=description)


_normal_continuation = _proposition(
    "normal_continuation", "Every normalized future null normal extends through the affine span."
)
_boundary_covered = _proposition(
    "boundary_covered", "The future boundary is contained in the normal image through the span."
)
_boundary_compact = _proposition("boundary_compact", "The future boundary is compact.")
_projection_compact = _proposition(
    "projection_compact", "The timelike projection of the future boundary is compact."
)
_slice_compact = _proposition("slice_compact", "The connected Cauchy surface is compact.")

# These are the set and projection lemmas for the same trapped surface and Cauchy slice.
_penrose_topology = (
    _boundary_compact >= _normal_continuation + _boundary_covered - 1,
    _projection_compact >= _boundary_compact,
    _slice_compact >= _projection_compact,
    _slice_compact == 0,
)

# Under continuation, an uncovered point is reached by a normal beyond the span. The
# segment has no earlier focal point, so q on this witness stays negative through the span.
_boundary_witness = _focus_q < 1 - _normal_continuation + _boundary_covered


@theorem
def noncompact_cauchy_surface_rules_out_full_normal_coverage():
    """If the normals reach the span, their bounded image misses part of the future boundary.

    In a connected, time-oriented, globally hyperbolic four-dimensional spacetime,
    let T be a nonempty closed trapped surface and B = boundary(I+(T)) = J+(T) minus
    I+(T). Normalize both future null normals to initial expansion -1, so the
    common affine span is 2. This is a continuous rescaling of the compact bundle
    obtained by normalizing against a smooth timelike field on T.
    If all those normals extend through the span, their continuous affine image
    through that span is compact. If it covers B, B is compact since B is closed.

    Project B along an everywhere timelike flow onto a connected noncompact Cauchy
    surface. The flow meets the slice once on each inextendible orbit. The nonempty
    achronal boundary is a topological hypersurface without edge. Its projection is
    continuous and injective by achronality, and open by invariance of domain. If B
    is compact, the projection is compact and hence closed in the Hausdorff slice.
    Being nonempty, open and closed it is the entire slice, making the slice compact.

    Global hyperbolicity supplies a normal segment from T to each point of B outside
    T. If all normals continue and a point of B is missed by the bounded normal image,
    its segment in B extends beyond the span. A focal point strictly before its end
    would put the endpoint in I+(T). Thus its reciprocal expansion is strictly negative
    through the span. The comparisons assume these geometric lemmas and use 0 for
    false and 1 for true. See Reall, Black Holes (2020), sections 4.10-4.12.
    """
    with given(*_penrose_topology):
        return show(_normal_continuation + _boundary_covered <= 1)


_penrose_example = [
    _focus_q == -1,
    _focus_lam == 0,
    _focus_ricci == 0,
    _normal_continuation == 0,
    _boundary_covered == 0,
    _boundary_compact == 0,
    _projection_compact == 0,
    _slice_compact == 0,
]


@theorem
def penrose_trapped_sphere_implies_future_null_incompleteness():
    """A trapped sphere forces a future-incomplete null normal under the global premises.

    Normalize both radial families to expansion -1 at the sphere, giving each
    a focal deadline of 2. Either family can furnish the boundary witness, since
    the spherical focusing proof applies with that family's expansion as theta0.
    The null convergence condition holds along the normals, with zero shear and twist.
    Apply the future boundary and Cauchy projection lemmas. If all normals
    reach the span, the noncompact slice forces an uncovered boundary point. Its
    normal segment extends beyond the span and is focal-free through it. The
    reciprocal motion therefore exists through the deadline, discharging the
    first-hit's continuation condition in this case. The hit contradicts full
    continuation. Some maximal future null normal has affine length at most the span.
    """
    with given(*_penrose_topology, example=_penrose_example):
        return joined(
            [
                noncompact_cauchy_surface_rules_out_full_normal_coverage,
                trapped_sphere_outgoing_rays_focus.where(
                    [(_focus_theta0, -1), (_focus_theta_in, -1), (_focus_lam0, 0)]
                ),
            ],
            [(_focus_q, inverse_expansion_rate(_focus_q, 0, _focus_ricci)), (_focus_lam, 1)],
            once=[_normal_continuation < 1, _focus_lam <= 2],
            start=[_focus_q == -1, _focus_lam == 0],
            throughout=[_focus_ricci >= 0, _boundary_witness],
            example=_penrose_example,
        )


@theorem
def penrose_trapped_surface_implies_future_null_incompleteness():
    """The same global obstruction works for a closed trapped surface of any shape.

    Normalize the two future null directions at each point by a smooth timelike
    field. Their bundle over the compact surface is compact even without a global
    labeling of the two branches. Rescale each tangent by the negative reciprocal
    of its initial expansion. This continuous positive rescaling preserves
    compactness of the bundle and makes every initial expansion -1, so all focal
    deadlines are 2. Before a focal point, the normal congruence is
    twist-free. Its squared shear can vary and need only be nonnegative, and null
    convergence holds along the rays. Under the same global premises as for the
    sphere, full continuation would produce a boundary segment beyond the span.
    Its focal-free segment through the span supplies the reciprocal motion needed
    for the first hit, so some maximal future null normal has affine length at
    most the span.
    """
    with given(*_penrose_topology, example=_penrose_example):
        return joined(
            [
                noncompact_cauchy_surface_rules_out_full_normal_coverage,
                inverse_expansion_hits_zero.where([(_focus_theta0, -1), (_focus_lam0, 0)]),
            ],
            [
                (_focus_q, inverse_expansion_rate(_focus_q, _focus_shear, _focus_ricci)),
                (_focus_lam, 1),
            ],
            once=[_normal_continuation < 1, _focus_lam <= 2],
            start=[_focus_q == -1, _focus_lam == 0],
            throughout=[_focus_shear >= 0, _focus_ricci >= 0, _boundary_witness],
            example=[*_penrose_example, _focus_shear == 1],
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


@theorem
def negative_expansion_focuses_within_a_supplied_affine_span():
    """If theta0 times the affine span is at most -2, a continued ray focuses by its end.

    For zero twist, nonnegative squared shear and null convergence, the reciprocal
    first hit gives the deadline. Hence a congruence regular through that span must
    have theta0 times the span strictly greater than -2. If a horizon generator
    continues through the prospective deadline and achronality forbids a focal point
    followed by a horizon segment, negative expansion is impossible. Thus theta >= 0
    there, and the positive area density J has rate theta J >= 0.
    """
    span = unknown("affine_span", above=0)
    with given(
        _focus_theta0 < 0,
        _focus_theta0 * span <= -2,
        example=[_focus_theta0 == -1, span == 2],
    ):
        return joined(
            [inverse_expansion_hits_zero],
            [
                (_focus_q, inverse_expansion_rate(_focus_q, _focus_shear, _focus_ricci)),
                (_focus_lam, 1),
            ],
            once=[_focus_q == 0, _focus_lam <= _focus_lam0 + span],
            start=[_focus_q == 1 / _focus_theta0, _focus_lam == _focus_lam0],
            throughout=[_focus_shear >= 0, _focus_ricci >= 0],
            example=[
                _focus_theta0 == -1,
                span == 2,
                _focus_q == -1,
                _focus_lam == 0,
                _focus_lam0 == 0,
                _focus_shear == 0,
                _focus_ricci == 0,
            ],
        )


def _horizon_transport_range(early_area, carried_area, margin):
    """Both cut areas and the finite focusing margin are positive."""
    return early_area > 0, carried_area > 0, margin > 0


_early_area, _carried_area, _focusing_margin = (
    unknown(name) for name in ("early_area", "carried_area", "focusing_margin")
)


@law(
    when=_horizon_transport_range,
    over=(_early_area, _carried_area, _focusing_margin),
    source="Reall, Black Holes (2020), §§4.9-4.11, "
    "https://www.damtp.cam.ac.uk/user/hsr1000/black_holes_lectures_2020.pdf",
)
def integrated_horizon_focusing_bound(early_area, carried_area, margin):
    """Finite focusing bound integrated over the generators transported between two cuts.

    Assume a smooth affine, twist-free congruence on an achronal future horizon obeying
    the null energy condition under Einstein's equation. Assume the generators have
    no future end points, continue as generators through the supplied affine lookahead
    L > 0 from each point of the transported strip, and cannot have a focal point
    followed by a segment on the horizon. These causal premises and the cut transport
    are supplied by the geometry.

    The reciprocal first-hit theorem gives theta > -2/L at every point of that strip.
    With density J > 0 and J' = theta J, integrate J' > -2 J/L first along each
    generator and then over the labels on the earlier cut. The left side is the
    transported area change. Here margin is 2/L times the integral of J over the
    strip (each generator is integrated up to its intersection with the later cut).
    Both cut areas and the finite focusing margin are positive. The strip has positive
    affine extent on a set of positive area. The late cut lies at or to the future of
    the early cut along each transported generator.
    """
    return carried_area - early_area + margin > 0


def _area_theorem_range(early_area, carried_area, margin):
    """Both cut areas and the margin are positive. If area fell, the margin is at most the loss."""
    loss = early_area - carried_area
    return (
        *_horizon_transport_range(early_area, carried_area, margin),
        loss * (loss - margin) >= 0,
    )


@law(
    when=_area_theorem_range,
    over=(_early_area, _carried_area, _focusing_margin),
    from_=[integrated_horizon_focusing_bound],
    example=[_early_area == 1, _carried_area == 2, _focusing_margin == 1],
)
def transported_horizon_area_never_shrinks(early_area, carried_area, margin):
    """The area carried from the earlier cut cannot shrink.

    Assume the geometry and the null energy condition of the integrated focusing bound.
    Choose a lookahead L large enough that, if the transported area fell, the margin
    2 ∫J/L would be at most that loss. The assumed future continuation must cover
    this finite lookahead. Both cut areas and the margin are positive. If area fell,
    the margin is at most the loss. Focusing would require it to be strictly larger.
    """
    return carried_area >= early_area


@theorem
def the_area_theorem_checks_the_lookahead():
    """A margin at the supposed loss is in range and contradicts regular transport."""
    area = transported_horizon_area_never_shrinks
    bound = integrated_horizon_focusing_bound
    return (
        bound(1, 1, 1)
        and not bound.applies(1, 1, 0)
        and area(1, 1, 1)
        and not area(2, 1, 1)
        and not area.applies(2, 1, 2)
    )
