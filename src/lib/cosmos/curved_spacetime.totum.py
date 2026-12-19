"""Space and time around one round, still mass (Einstein and Schwarzschild).

As in `orbits`, gravity is written as `pull`: the gravitational constant times the mass.
"""

_c = use("constants").speed_of_light
_calculus = use("calculus")
_counting = use("counting")
_orbits = use("orbits")
_spacetime = use("spacetime")

# An arcsecond in radians: a half circle, pi, holds 648,000 of them.
arcsecond = pi / 648000


def schwarzschild_radius(pull):
    """The radius inside which nothing can leave. Only a black hole is this small."""
    return 2 * pull / _c**2


def _schwarzschild_factor(mass_, radius):
    """The factor multiplying the time component of the squared interval."""
    return 1 - 2 * mass_ / radius


def _outside_horizon(mass_, radius, time, outward, sideways, squared_interval):
    """Radius is positive and strictly greater than twice the mass."""
    return radius > 0, radius > 2 * mass_


_mass, _radius = unknown("mass"), unknown("radius")
_time, _outward, _sideways = unknown("time"), unknown("outward"), unknown("sideways")
_squared_interval = unknown("squared interval")


@law(
    when=_outside_horizon,
    over=(_mass, _radius, _time, _outward, _sideways, _squared_interval),
    source="Schwarzschild, 1916, On the Gravitational Field of a Mass Point",
)
def schwarzschild_metric(mass_, radius, time, outward, sideways, squared_interval):
    """The squared interval of nearby events outside a round, still mass.

    In units with G = c = 1, radius is positive and strictly greater than twice the mass.
    The time term has coefficient f = 1 - 2 M / r, or -g_tt in the opposite signature.
    The radial term has coefficient -1/f. The squared transverse displacement is subtracted,
    where the transverse displacement is measured along the sphere of areal radius r.
    The equality is written with denominators cleared.

    Schwarzschild's 1916 solution is available at https://arxiv.org/abs/physics/9905030.
    The independent vacuum curvature check for every positive mass and exterior event is
    `einstein_equations.schwarzschild_is_empty_at_every_event`.
    """
    above_horizon = radius - 2 * mass_
    return (squared_interval + sideways**2) * radius * above_horizon == (
        above_horizon**2 * time**2 - radius**2 * outward**2
    )


def clock_rate(pull, distance):
    """How fast a still clock runs at a distance, compared with one far away."""
    factor = _schwarzschild_factor(pull / _c**2, distance)
    if not factor > 0:
        raise ChemError("nothing can stand still inside the Schwarzschild radius")
    return sqrt(factor)


def orbiting_clock_rate(pull, distance):
    """How fast a clock in a circular orbit runs, compared with a still one far away."""
    ratio = schwarzschild_radius(pull) / distance
    if not ratio * 3 < 2:
        raise ChemError("there is no circular orbit this close to the mass")
    return sqrt(1 - ratio * 3 / 2)


def interval(pull, distance, time, outward, sideways):
    """The squared interval between two nearby events, at a distance from the mass.

    `time` and `outward` are steps on the clocks and rulers of someone far away.
    """
    slowing = _schwarzschild_factor(pull / _c**2, distance)
    return slowing * (_c * time) ** 2 - outward**2 / slowing - sideways**2


def _still_clock_range(shown, far_away, pull, distance):
    """The clock is at a positive distance strictly beyond the Schwarzschild radius."""
    return distance > 0, distance > schwarzschild_radius(pull)


_shown, _far_away = unknown("shown", "s"), unknown("far away", "s")
_pull, _distance = unknown("pull", "m^3/s^2"), unknown("distance", "m")
_metre, _second = quantity("1 m"), quantity("1 s")


@law(
    when=_still_clock_range,
    over=(_shown, _far_away, _pull, _distance),
    from_=[
        (
            schwarzschild_metric,
            (
                _pull / (_c**2 * _metre),
                _distance / _metre,
                _far_away / _second,
                0,
                0,
                (_shown / _second) ** 2,
            ),
        ),
    ],
    example=[
        _shown == _second,
        _far_away == 2 * _second,
        _pull == 3 * _metre * _c**2,
        _distance == 8 * _metre,
    ],
    agreement=True,
)
def gravity_slows_time(shown, far_away, pull, distance):
    """A still clock's squared rate is 1 - 2 M / r, where M = pull / c².

    The clock is at a positive distance strictly beyond the Schwarzschild radius.
    `shown` and `far_away` are elapsed durations on the still clock and a clock far away.
    The spatial displacements in the metric are zero, so the squared durations agree after
    multiplying the far-away one by the time coefficient. The comparison uses magnitudes
    and does not tell the direction of a signed time step. For bounded inputs, the two
    cleared polynomials are bounded separately, so their bounds can overlap even when the
    bounds on the durations scaled by the positive `clock_rate` are disjoint.
    """
    return distance * shown**2, (distance - schwarzschild_radius(pull)) * far_away**2


def effective_potential(mass_, radius, momentum_squared, normalization):
    """The radial effective potential V in (dr/dλ)^2 + V = E^2, with G = c = 1.

    λ is proper time for a massive body and an affine parameter for light. Use normalization
    1 for a massive body and 0 for light, and pass the square of the conserved angular
    momentum L. This formula describes equatorial geodesics outside the horizon.
    """
    _counting.no_truth_values(normalization=normalization)
    return _schwarzschild_factor(mass_, radius) * (normalization + momentum_squared / radius**2)


def photon_sphere_radius(mass_):
    """The radius of a circular light ray around a positive mass, in units with G = c = 1."""
    return 3 * mass_


def last_stable_orbit_radius(mass_):
    """The marginally stable circular orbit of a massive test body, with G = c = 1."""
    return 6 * mass_


@theorem
def the_metric_gives_the_radial_effective_potential():
    """The equatorial metric gives (dr/dλ)^2 + V = E^2 for any exterior motion.

    Time and azimuth are cyclic coordinates of the geodesic Lagrangian. Their conserved
    momenta are E = f dt/dλ and L = r^2 dφ/dλ, where f = 1 - 2M/r. The azimuthal step in
    the metric is r dφ/dλ = L/r. Substitute those momenta into the interval of the tangent.
    """
    mass_, radius = unknown("M", above=0), unknown("r")
    time, outward, momentum = unknown("time rate"), unknown("radial rate"), unknown("L")
    normalization = unknown("normalization")
    example = [mass_ == 1, radius == 4, time == 2, outward == 0, momentum == 4, normalization == 1]
    with given(radius > 2 * mass_, example=example):
        energy = _schwarzschild_factor(mass_, radius) * time
        with given(
            schwarzschild_metric(mass_, radius, time, outward, momentum / radius, normalization),
            example=example,
        ):
            return show(
                outward**2 + effective_potential(mass_, radius, momentum**2, normalization)
                == energy**2
            )


@theorem
def the_photon_sphere_is_the_only_circular_light_orbit():
    """For every positive mass and nonzero angular momentum, V has a maximum at r = 3M."""
    mass_, radius = unknown("M", above=0), unknown("r")
    momentum_squared = unknown("L^2", above=0)
    with given(radius > 2 * mass_, example=[mass_ == 1, radius == 4, momentum_squared == 1]):
        potential = effective_potential(mass_, radius, momentum_squared, 0)
        slope = change(potential, [(radius, 1)])
        circle = photon_sphere_radius(mass_)
        # The factor of radius to the fourth and L² are positive.
        return show(slope * radius**4 == 2 * momentum_squared * (circle - radius)) and show(
            change(slope, [(radius, 1)]) * radius**5 == 6 * momentum_squared * (radius - 4 * mass_),
        )


@theorem
def the_last_stable_orbit_is_at_six_masses():
    """For every positive mass, timelike circles exist above 3M and are stable above 6M.

    Solve V' = 0 for L², then test V'' at that L², holding it fixed while taking both
    derivatives. The marginal circle is at 6M. Below 6M the circles are unstable.
    """
    mass_, radius = unknown("M", above=0), unknown("r")
    momentum_squared = unknown("L^2")
    with given(radius > 2 * mass_, example=[mass_ == 1, radius == 7, momentum_squared == 1]):
        potential = effective_potential(mass_, radius, momentum_squared, 1)
        slope = change(potential, [(radius, 1)])
        curvature = change(slope, [(radius, 1)])
        if not show(
            slope * radius**4 / 2 == mass_ * radius**2 - momentum_squared * (radius - 3 * mass_)
        ):
            return False
        with given(
            momentum_squared * (radius - 3 * mass_) == mass_ * radius**2,
            momentum_squared > 0,
            example=[mass_ == 1, radius == 6, momentum_squared == 12],
        ):
            return show(radius > 3 * mass_) and show(
                curvature * radius**3 * (radius - 3 * mass_)
                == 2 * mass_ * (radius - last_stable_orbit_radius(mass_)),
            )


def _weak(pull, distance):
    """Gravity is weak: the distance is over 1000 times pull / c^2."""
    return pull * 1000 < distance * _c**2


def _weak_bend(angle, pull, distance):
    """Light passes over 1000 times further out than pull / c^2."""
    return _weak(pull, distance)


def _weak_turn(angle, pull, path):
    """The closest point of the orbit is over 1000 times further out than pull / c^2."""
    return _weak(pull, path.half_length * (1 - path.eccentricity))


def bend_of_light(pull, distance):
    """The angle by which a mass turns light that passes at a distance."""
    # Newton's laws, with light as a fast body, give half of this.
    return 4 * pull / (_c**2 * distance)


def bend_from_path(pull, closest):
    """The same angle, by following the exact path of light past its closest point.

    With u as the closest distance over the distance, the path turns by
    du / sqrt(1 - s - u^2 + s u^3), where s is the Schwarzschild radius over the closest
    distance. Setting u to the sine of an angle removes the endless slope at the closest point. A
    straight line turns by half a circle, and taking that away inside the integral leaves the
    small angle without any cancelling.
    """
    # s: the Schwarzschild radius over the closest distance.
    small = schwarzschild_radius(pull) / closest
    if not small * 3 < 2:
        raise ChemError("light that comes this close to a black hole does not get away")

    def extra(angle):
        """How much the path turns beyond a straight line, at this angle."""
        sine = _calculus.sine(angle)
        x = small * (1 + sine + sine**2) / (1 + sine)
        left = _calculus.root(1 - x)
        return x / (left * (1 + left))

    # Twice: on the way in, and on the way out.
    return 2 * _calculus.integral(extra, exact(0), pi / 2)


@law(when=_weak_bend)
def light_bends(angle, pull, distance):
    """Gravity turns light twice as much as Newton's laws would suggest.

    This is the leading weak-field term. The exact path uses a sine substitution and a
    reciprocal square root. The symbolic integral rules cover polynomial substitutions and
    cannot certify this expansion and its error throughout the weak-field range.
    """
    return agrees(angle, bend_of_light(pull, distance))


def turn_per_orbit(pull, path):
    """How far the closest point of an orbit moves on with each orbit, in weak gravity."""
    return 6 * pi * pull / (_c**2 * path.half_length * (1 - path.eccentricity**2))


@law(when=_weak_turn)
def orbits_turn(angle, pull, path):
    """An orbit is not quite a closed ellipse: it turns a little with every lap.

    Approximate: the error is about as small as pull / c^2 is next to the orbit.
    """
    expected = turn_per_orbit(pull, path)
    return abs(angle - expected) < expected / 100


def _mean_error(small, near, far, steps):
    """How far the mean of the sum over `steps` points can be from the mean it stands for.

    The sum is the midpoint rule on an even function of the angle, so it is the trapezoid rule
    on a whole period with n = 2 * steps points. In terms of the angle t, the term is
    f = g^(-1/2) with g = c + w cos t, where w = s (near - far) / 2 and
    c = 1 - 3 s (near + far) / 2. The smallest g on the real line is
    low = c - w = 1 - s (2 near + far), which must be above 0.

    Take a strip |Im t| <= a. There cos(x + iy) = cos x cosh y - i sin x sinh y, so
    Re g >= low - w (cosh a - 1). Choose a with w (cosh a - 1) = low / 2. Then Re g >= low / 2 in
    the strip, f is analytic there, and |f| <= M = sqrt(2 / low). The Fourier coefficients of
    such a function satisfy |c_k| <= M exp(-a |k|), and the trapezoid rule errs by the sum of the
    coefficients at the multiples of n, which is at most 2 M r / (1 - r) with r = exp(-a n).

    Here exp(a) = R = 1 + q + sqrt(q^2 + 2 q) with q = low / (2 w). A rational lower bound for
    it is 2 (q + 1) - 1 / (q + 1), since sqrt((q+1)^2 - 1) >= (q + 1) - 1 / (q + 1). A smaller R
    only makes the bound weaker, and sqrt(x) <= (x + 1) / 2 gives 2 M <= 2 / low + 1. Every
    number is taken from the end of its bound that makes the error larger.
    """
    low = (1 - small * (2 * near + far)).least
    wiggle = (small * (near - far) / 2).most
    if not low > 0:
        raise ChemError(
            "this path is too close to the mass: the bound on the sum needs the Schwarzschild "
            "radius times (2 / closest + 1 / furthest) to be below 1"
        )
    if wiggle <= 0:
        return exact(0)  # A circle, or no mass: every term is the same.
    q = low / (2 * wiggle)
    ratio = (2 * (q + 1) - 1 / (q + 1)) ** (-2 * steps)
    return (2 / low + 1) * ratio / (1 - ratio)


def turn_from_geodesic(pull, path, steps=24):
    """The same turn, by following the exact curved path from the closest point and back.

    The path has the same closest and furthest points as the ellipse. The sum is over a smooth
    periodic function, for which equal steps converge faster than any power of their size. What
    it leaves out is bounded in `_mean_error`, and is part of the bound of the answer, so
    estimates with different numbers of steps agree. The bound is loose: for an orbit of 5
    Schwarzschild radii with an eccentricity of 1/2, it is far above the true difference of
    2e-20 between 24 and 96 steps. The bound needs s (2 near + far) to be below 1, where s is
    the Schwarzschild radius and near and far are one over the closest and furthest distances.
    A path that fails this is refused, and that is more than the paths inside the Schwarzschild
    radius: a circle closer than 3 Schwarzschild radii is refused too.
    """
    _counting.no_truth_values(steps=steps)
    small = schwarzschild_radius(pull)

    # One over the distance at the furthest and at the closest point.
    far = 1 / (path.half_length * (1 + path.eccentricity))
    near = 1 / (path.half_length * (1 - path.eccentricity))
    leftover = _mean_error(small, near, far, steps)
    total = exact(0)

    # The midpoints of equal steps of the angle t, as `_mean_error` says.
    for i in range(steps):
        inverse = (near + far) / 2 - (near - far) / 2 * cos(pi * (2 * i + 1) / (2 * steps))
        total = total + 1 / sqrt(1 - small * (near + far + inverse))

    # The mean, widened by the most that the sum can leave out.
    mean = total / steps + leftover * Quantity.bounded(exact(0), (0,) * 7, exact(1))

    # A closed ellipse would give a mean of 1. What is beyond that turns it.
    return 2 * pi * (mean - 1)


# The Sun and the Earth, and a century of 36525 days.
_sun, _earth = _orbits.sun, _orbits.earth
_century = 36525 * quantity("1 day")


@theorem
def the_sun_would_have_to_shrink_to_3_kilometres():
    """Squeezed into 2.953 km, the Sun would be a black hole."""
    return abs(schwarzschild_radius(_sun.pull) - quantity("2.953 km")) < quantity("0.001 km")


@theorem
def even_newton_lets_no_light_out_of_a_black_hole():
    """At this radius, the escape speed of `orbits` is the speed of light."""
    edge = schwarzschild_radius(_sun.pull)
    return agrees(_orbits.escape_speed(_sun.pull, edge), _c)


@theorem
def without_mass_this_is_flat_spacetime():
    """The interval becomes the one in `spacetime`."""
    time, outward, none = quantity("1 us"), quantity("100 m"), quantity("0 m")
    empty = interval(0 * _sun.pull, quantity("1 km"), time, outward, none)
    return agrees(empty, _spacetime.interval((time, outward)))


@theorem
def satellite_clocks_gain_38_microseconds_a_day():
    """GPS orbits at 26,562 km would fail within minutes without this correction."""
    # A clock on the ground, and one in orbit 26,562 km from the Earth's middle.
    day, ground = quantity("1 day"), clock_rate(_earth.pull, _earth.radius)
    gain = day * (orbiting_clock_rate(_earth.pull, quantity("26562 km")) / ground - 1)
    return gravity_slows_time(day * ground, day, _earth.pull, _earth.radius) and abs(
        gain - quantity("38.5 us")
    ) < quantity("0.2 us")


@theorem
def the_exterior_metric_and_clock_stop_at_the_horizon():
    """The exterior law works above the horizon and refuses a clock on or below it."""
    pull = _c**2 * quantity("1 m")
    duration = quantity("1 s")
    return (
        schwarzschild_metric(1, 4, 4, 1, 2, 2)
        and not schwarzschild_metric.applies(1, 2, 4, 0, 0, 0)
        and not gravity_slows_time.applies(duration, duration, pull, quantity("1 m"))
    )


@theorem
def the_sun_turns_starlight_by_1_75_arcseconds():
    """Eddington's team tested this during the eclipse of 1919."""
    angle = bend_of_light(_sun.pull, _sun.radius)
    return light_bends(angle, _sun.pull, _sun.radius) and abs(
        angle / arcsecond - exact("1.751")
    ) < exact("0.001")


@theorem
def light_on_the_exact_path_bends_as_the_weak_formula_says():
    """What is left over near the Sun is the next term, (15 pi / 16 - 1) / 2 times s.

    That is 4 parts in a million of the angle. Near a black hole light bends far more.
    """
    weak = bend_of_light(_sun.pull, _sun.radius)

    # s: the Schwarzschild radius over the closest distance.
    small = schwarzschild_radius(_sun.pull) / _sun.radius
    left_over = bend_from_path(_sun.pull, _sun.radius) / weak - 1

    # Three Schwarzschild radii out, light bends by over 1.3 times the formula.
    near = 3 * schwarzschild_radius(_sun.pull)
    return (
        light_bends.applies(weak, _sun.pull, _sun.radius)
        and abs(left_over / (small * (15 * pi / 16 - 1) / 2) - 1) < exact("1e-4")
        and agrees(bend_from_path(0 * _sun.pull, _sun.radius), 0)
        and bend_from_path(_sun.pull, near) > exact("1.3") * bend_of_light(_sun.pull, near)
    )


@theorem
def the_orbit_of_mercury_turns_43_arcseconds_per_century():
    """Newton's laws could not explain this part of its motion."""
    path = _orbits.mercury_orbit
    turn = turn_per_orbit(_sun.pull, path)

    # How many laps Mercury makes in a century.
    laps = _century / _orbits.orbit_period(path.half_length, _sun.pull)
    return abs(turn * laps / arcsecond - exact("42.98")) < exact("0.01")


@theorem
def the_weak_formula_matches_the_exact_path():
    """Mercury's exact path turns as the weak formula says, to a millionth.

    Without a mass it does not turn at all.
    """
    path = _orbits.mercury_orbit
    exact_turn = turn_from_geodesic(_sun.pull, path)
    return (
        orbits_turn(exact_turn, _sun.pull, path)
        and abs(exact_turn / turn_per_orbit(_sun.pull, path) - 1) < exact("1e-6")
        and agrees(turn_from_geodesic(0 * _sun.pull, path), 0)
    )


@theorem
def near_a_black_hole_the_weak_formulas_do_not_apply():
    """Ten Schwarzschild radii from the Sun's mass, both weak formulas are
    refused.
    """
    close = 10 * schwarzschild_radius(_sun.pull)
    path = thing("a tight orbit", half_length=close, eccentricity=exact(0))
    return not (
        light_bends.applies(exact(0), _sun.pull, close)
        or orbits_turn.applies(exact(0), _sun.pull, path)
    )


@theorem
def light_seems_slower_near_a_mass():
    """Light always has a zero interval. Seen from far away, its steps shrink near the mass."""
    edge, time, none = schwarzschild_radius(_sun.pull), quantity("1 ns"), quantity("0 m")
    step = _c * time

    # At twice the radius of a black hole, the factor is a half.
    outward = interval(_sun.pull, 2 * edge, time, step / 2, none)
    sideways = interval(_sun.pull, 2 * edge, time, none, step / sqrt(2))
    return agrees(outward, quantity("0 m^2")) and agrees(sideways, quantity("0 m^2"))


@theorem
def a_satellite_clock_feels_both_gravity_and_speed():
    """In a circular orbit the two effects of `spacetime` and gravity combine."""
    close = 10 * schwarzschild_radius(_sun.pull)
    still = clock_rate(_sun.pull, close)

    # The speed that someone standing still beside the orbit measures.
    speed = sqrt(_sun.pull / close) / still
    return agrees(orbiting_clock_rate(_sun.pull, close), still / _spacetime.gamma(speed))


@theorem
def an_orbit_that_does_not_turn_is_refused():
    """An orbit that does not turn breaks the law, so the law can fail."""
    return not orbits_turn(exact(0), _sun.pull, _orbits.mercury_orbit)


@theorem
def this_spacetime_solves_the_equation_of_einstein():
    """`einstein_equations` checks the same clocks and rulers against the curvature itself."""
    einstein = use("einstein_equations")
    found = einstein.Curvature(einstein.kerr(1, 0), (0, 10, 0, 0))
    metre, still = quantity("1 m"), quantity("0 m")
    pull = _c**2 * metre  # So that G M / c^2 is one metre.
    clock = interval(pull, 10 * metre, metre / _c, still, still) / metre**2
    ruler = interval(pull, 10 * metre, still / _c, metre, still) / metre**2
    return (
        einstein.empty_space(found)
        and agrees(clock, -found.metric[0][0])
        and agrees(ruler, -found.metric[1][1])
    )
