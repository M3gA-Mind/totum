"""Seismic rays in an Earth whose speed changes only with depth: the ray parameter and travel times.

Across flat layers a ray keeps p = sin i / v, with i its angle from the vertical; in a sphere it
keeps p = r sin i / v. Where the speed grows with depth a ray bends back up, and it turns where
v = 1 / p. The slope dt/dx of the travel-time curve at the distance where a ray returns is its p.
Wiechert and Herglotz wrote the distance of return as an integral over depth, and turned it
round to read the speed at depth from a measured travel-time curve. Here both are checked for a
speed that grows evenly with depth: the distance of return against its closed form, and the
inversion, which reads the depth of each turning point from the travel-time curve alone.

Speeds and depths are lengths per time and lengths. Nothing here holds where the speed changes
sideways, or where a ray meets a layer it cannot enter.
"""

_calculus = use("calculus")

_NMSOP = (
    "Bormann, Engdahl and Kind, Seismic wave propagation and Earth models, in New Manual of"
    " Seismological Observatory Practice 2, chapter 2 (GFZ Potsdam, 2012),"
    " doi:10.2312/GFZ.NMSOP-2_CH2, section 2.5"
)


def _need(**values):
    """Refuse a value that is not above zero, saying which it was."""
    for name, x in values.items():
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def ray_parameter(sine, speed):
    """p = sin i / v, for a ray at angle i from the vertical where the speed is v (eq. 2.12)."""
    _need(speed=speed)
    return sine / speed


def spherical_ray_parameter(radius, sine, speed):
    """p = r sin i / v, kept along a ray in a sphere whose speed changes only with r (eq. 2.15)."""
    _need(radius=radius, speed=speed)
    return radius * sine / speed


def _two_layers(sine_above, speed_above, sine_below, speed_below):
    """Both speeds are above zero and both sines are from 0 to 1: the ray is in both layers."""
    return (
        speed_above > 0 * speed_above
        and speed_below > 0 * speed_below
        and all(0 <= s <= 1 for s in (sine_above, sine_below))
    )


@law(when=_two_layers, source=_NMSOP + ", eqs. 2.12-2.13")
def snell_layers(sine_above, speed_above, sine_below, speed_below):
    """A ray crossing a flat boundary keeps sin i / v: sin i1 / v1 = sin i2 / v2.

    It follows from Fermat's principle in layers whose speed changes only with depth. Past the
    critical angle, where sin i2 would exceed one, no ray goes on into the lower layer.
    """
    return agrees(sine_above / speed_above, sine_below / speed_below)


def return_distance(ray, surface_speed, gradient):
    """D(p) = 2 sqrt(1 - (p v0)^2) / (g p): where a ray of parameter p comes back up, when the
    speed grows evenly with depth as v = v0 + g z, with the source at the surface."""
    _need(ray_parameter=ray, surface_speed=surface_speed, gradient=gradient)
    if not ray * surface_speed < 1:
        raise ChemError(f"a ray with p v0 = {ray * surface_speed} never leaves the surface")
    return 2 * sqrt(1 - (ray * surface_speed) ** 2) / (gradient * ray)


def wiechert_herglotz_distance(ray, surface_speed, gradient, pieces=4, order=12):
    """D(p) = 2 integral from 0 to z(p) of p v / sqrt(1 - p^2 v^2) dz (eq. 2.21), for v = v0 + g z.

    It is summed up from the turning depth, u = z(p) - z, where 1 - p^2 v^2 = p g u (2 - p g u):
    so the integrand is a smooth part times u^(-1/2), which `integral_from_zero` takes exactly.
    """
    _need(ray_parameter=ray, surface_speed=surface_speed, gradient=gradient)
    turning = (1 / ray - surface_speed) / gradient
    if not turning > 0 * turning:
        raise ChemError(f"a ray with p v0 = {ray * surface_speed} never leaves the surface")
    # In units of the turning depth, so that the integral is of a plain number.
    pg = ray * gradient * turning

    def smooth(w):
        """p v / sqrt(p g (2 - p g u) / turning), with u = w turning."""
        speed = ray * (1 / ray - gradient * turning * w)
        return speed / _calculus.root(pg * (2 - pg * w))

    return 2 * turning * _calculus.integral_from_zero(smooth, exact("1/2"), 1, pieces, order)


def _turning_ray(slope, turning_speed):
    """The speed at the turning point is above zero."""
    return turning_speed > 0 * turning_speed


@law(when=_turning_ray, source=_NMSOP + ", section 2.5.3.1")
def travel_time_slope(slope, turning_speed):
    """The slope dt/dx of the travel-time curve where a ray comes back is its ray parameter, and
    that is 1 / v at its turning point, where the ray runs level.

    It holds where the speed changes only with depth and the travel-time curve is single, not
    where it folds back on itself.
    """
    return agrees(slope, 1 / turning_speed)


@theorem
def a_reflected_ray_s_travel_time_slopes_by_its_ray_parameter():
    """Off a flat bed at depth h under a layer of speed v, t = sqrt(x^2 + 4 h^2) / v, and its
    slope dt/dx is sin i / v, with sin i = x / sqrt(x^2 + 4 h^2): the ray parameter."""
    x, h = unknown("distance", "m"), unknown("depth", "m")
    v = unknown("speed", "m/s")
    with given(x > 0, h > 0, v > 0):
        path = sqrt(x**2 + 4 * h**2)
        time = path / v
        return show(change(time, [(x, 1)]) == (x / path) / v)


@theorem
def a_head_wave_slopes_by_the_lower_speed():
    """A head wave along the top of a faster half-space, t = x / v2 + 2 h sqrt(1/v1^2 - 1/v2^2),
    has slope 1 / v2: the ray parameter of the ray at the critical angle, sin i = v1 / v2."""
    x, h = unknown("distance", "m"), unknown("depth", "m")
    v1, v2 = unknown("upper speed", "m/s"), unknown("lower speed", "m/s")
    with given(x > 0, h > 0, v1 > 0, v2 > v1):
        time = x / v2 + 2 * h * sqrt(1 / v1**2 - 1 / v2**2)
        return show(change(time, [(x, 1)]) == ray_parameter(v1 / v2, v1))


@theorem
def the_wiechert_herglotz_integral_gives_the_distance_of_return():
    """For v = 5 km/s + 0.02 s^-1 z and p = 1/8 s/km, eq. 2.21 summed with certain bounds gives
    the closed form 2 sqrt(1 - (p v0)^2) / (g p) = 100 sqrt(39) km, about 624.5 km; the ray
    turns at 150 km, where v = 8 km/s = 1 / p."""
    v0, g = quantity("5 km/s"), quantity("0.02 s^-1")
    p = quantity("0.125 s/km")
    closed = return_distance(p, v0, g)
    summed = wiechert_herglotz_distance(p, v0, g)
    turning = (1 / p - v0) / g
    return (
        abs(summed - closed) < quantity("1 m")
        and agrees(closed, 100 * sqrt(exact(39)) * quantity("1 km"))
        and agrees(turning, quantity("150 km"))
        and travel_time_slope(p, v0 + g * turning)
        and not travel_time_slope(p, v0)
        and travel_time_slope.applies(p, v0 + g * turning)
        # A ray that turns where the speed is zero has no slope to compare.
        and not travel_time_slope.applies(p, 0 * v0)
    )


@theorem
def a_ray_entering_faster_rock_bends_away_from_the_vertical():
    """From 4 km/s at 30 degrees (sin 1/2) into 6 km/s, sin i2 = 3/4; into 8 km/s at sin 1/2 the
    ray would need sin i2 = 1, the critical angle, and beyond that cannot enter."""
    slow, fast, faster = quantity("4 km/s"), quantity("6 km/s"), quantity("8 km/s")
    half = exact("1/2")
    return (
        snell_layers(half, slow, exact("3/4"), fast)
        and not snell_layers(half, slow, half, fast)
        and ray_parameter(half, slow) == ray_parameter(exact("3/4"), fast)
        and snell_layers.applies(half, slow, 1, faster)
        # Past the critical angle the ray would need a sine above one: there is no such ray.
        and not snell_layers.applies(half, slow, exact("9/8"), quantity("9 km/s"))
        and spherical_ray_parameter(quantity("6371 km"), half, slow)
        == quantity("6371 km") * half / slow
    )


# The inversion. Where the speed grows steadily with depth, every ray comes back, and the
# travel-time curve tells at each distance x the ray parameter p(x) = dt/dx of the ray that
# returns there. Wiechert and Herglotz read from it the depth where the ray of parameter p1,
# which returns at D, turns: z(p1) = (1/pi) integral from 0 to D of arccosh(p(x) / p1) dx
# (eq. 2.22, with c_x = dx/dt = 1/p), and the speed there is 1 / p1. So the speed at depth comes
# from the surface alone.
_INVERSION = _NMSOP + ", section 2.5.3.6, eq. 2.22; Wiechert and Geiger (1910)"


def wiechert_herglotz_depth(ray, surface_speed, gradient, pieces=4, order=12):
    """z(p1) = (1/pi) integral of arccosh(p(x) / p1) dx from 0 to D(p1), for the travel-time
    curve of a speed v = v0 + g z, read from that curve alone.

    By parts, with arccosh 0 at x = D and x = 0 at p = 1 / v0, the integral is that of D(p) dp /
    sqrt(p^2 - p1^2) from p1 to 1 / v0. With s = p v0 and D(p) = 2 sqrt(1 - s^2) / (g p) from
    `return_distance`, z = (2 v0 / (pi g)) times the integral of sqrt(1 - s^2) / (s sqrt(s^2 -
    s1^2)) ds from s1 to 1. Both ends have a square root, so each half is summed from its own end
    by `integral_from_zero`, with certain bounds.
    """
    _need(ray_parameter=ray, surface_speed=surface_speed, gradient=gradient)
    s1 = ray * surface_speed
    if not s1 < 1:
        raise ChemError(f"a ray with p v0 = {s1} never leaves the surface")
    half = (1 - s1) / 2

    def from_the_turning_ray(u):
        """sqrt(1 - s^2) / (s sqrt(s + s1)), times u^(-1/2), with s = s1 + u."""
        s = s1 + u
        return _calculus.root(1 - s * s) / (s * _calculus.root(s + s1))

    def from_the_level_ray(w):
        """sqrt(1 + s) / (s sqrt(s^2 - s1^2)), times w^(1/2), with s = 1 - w."""
        s = 1 - w
        return _calculus.root(1 + s) / (s * _calculus.root(s * s - s1 * s1))

    near = _calculus.integral_from_zero(from_the_turning_ray, exact("1/2"), half, pieces, order)
    far = _calculus.integral_from_zero(from_the_level_ray, exact("3/2"), half, pieces, order)
    return 2 * surface_speed / (pi * gradient) * (near + far)


def _prograde(depth, ray, surface_speed, gradient):
    """The speed grows evenly with depth, v = v0 + g z with g above zero, so the travel-time
    curve is single and every ray comes back; and the ray leaves the surface, 0 < p v0 < 1. Where
    the speed falls with depth, rays bend down and leave a shadow, and the inversion has no curve
    to read."""
    return (
        gradient > 0 * gradient
        and surface_speed > 0 * surface_speed
        and 0 < ray * surface_speed < 1
    )


@law(when=_prograde, source=_INVERSION)
def wiechert_herglotz_inversion(depth, ray, surface_speed, gradient):
    """The depth where the ray of parameter p turns, read from the travel-time curve by the
    Wiechert-Herglotz integral, is the true depth where the speed is 1 / p.

    Wiechert and Herglotz's integral holds for any speed that changes only with depth and grows
    with it, so that each distance has one ray. This law is stated only for a speed that grows
    evenly, v = v0 + g z: it reads the travel-time curve of that profile, from
    `return_distance`, and is not a reading of another profile's travel times. The speed read at
    a turning point belongs to the depth half way between source and station, so sideways changes
    in the Earth are taken for changes with depth.
    """
    return agrees(depth, wiechert_herglotz_depth(ray, surface_speed, gradient))


@theorem
def the_travel_times_alone_give_back_the_speed_at_depth():
    """For v = 5 km/s + 0.02 s^-1 z, the integral over the travel-time curve puts the turning
    points of p = 1/6, 1/7 and 1/8 s/km at 50, 100 and 150 km, where the speed is 6, 7 and
    8 km/s: the model, read back from the surface. The law refuses a speed that falls with depth."""
    v0, g = quantity("5 km/s"), quantity("0.02 s^-1")
    law = wiechert_herglotz_inversion
    for speed, depth in ((6, 50), (7, 100), (8, 150)):
        ray = 1 / (speed * quantity("1 km/s"))
        found = wiechert_herglotz_depth(ray, v0, g)
        if not (
            abs(found - depth * quantity("1 km")) < quantity("1 m")
            and agrees(v0 + g * found, 1 / ray)
            and law(depth * quantity("1 km"), ray, v0, g)
        ):
            return False
    ray = quantity("0.125 s/km")
    return (
        not law(quantity("100 km"), ray, v0, g)
        and law.applies(quantity("150 km"), ray, v0, g)
        and not law.applies(quantity("150 km"), ray, v0, -g)
    )


# How rock takes the energy out of a wave: the quality factor Q and the attenuation time t*.
_ATTENUATION = (
    "Wang, Chen, Hao and Tong, A novel fast sweeping method for computing the attenuation"
    " operator t* in absorbing media, arXiv:2504.12669 (2025), doi:10.48550/arXiv.2504.12669,"
    " eq. 2 and the decay e^(-omega t* / 2) of section 1; Q as 2 pi times the energy stored over"
    " the energy lost in a cycle, from Wikipedia, Q factor,"
    " https://en.wikipedia.org/wiki/Q_factor, read on 2026-12-28"
)
_PLAIN = (quantity("1 m") / quantity("1 m")).dimension


def _quality(q):
    """Refuse a Q that is not a plain number above zero."""
    plain = isinstance(q, int | type(exact(1))) or getattr(q, "dimension", None) == _PLAIN
    if isinstance(q, bool) or not plain or not q > 0:
        raise ChemError(f"a quality factor is a plain number above zero: it is {q!r}")


def attenuation_time(legs):
    """t* = sum of length / (v Q) over the legs of a ray: each a (length, speed, Q) (eq. 2).

    It is the travel time with each part divided by its own Q, so rock of low Q counts more.
    """
    if not legs:
        raise ChemError("a ray needs at least one leg")
    total = 0 * quantity("1 s")
    for length, speed, quality in legs:
        _need(length=length, speed=speed)
        _quality(quality)
        total = total + length / (speed * quality)
    return total


def amplitude_left(frequency, t_star):
    """A / A0 = exp(-pi f t*): how much of a wave of frequency f is left after t*."""
    _need(frequency=frequency, attenuation_time=t_star)
    return exp(-pi * frequency * t_star)


def _a_ray_through_rock(left, frequency, legs):
    """The frequency is above zero, the ray has at least one leg, each with a length and a speed
    above zero and a Q that is a plain number above zero, and what is left is a plain number."""
    try:
        attenuation_time(legs)
        _need(frequency=frequency)
    except ChemError, TypeError, ValueError:
        return False
    return not isinstance(left, bool) and getattr(left * 1, "dimension", _PLAIN) == _PLAIN


@law(when=_a_ray_through_rock, source=_ATTENUATION)
def seismic_attenuation(left, frequency, legs):
    """A wave keeps exp(-pi f t*) of its amplitude, with t* the sum of length / (v Q) on its path.

    The frequency is above zero, the ray has at least one leg, each with a length and a speed
    above zero and a Q that is a plain number above zero, and what is left is a plain number.
    Q is 2 pi times the energy a wave holds over what it loses in a cycle, so after t / Q of
    travel at frequency f, pi f t / Q is gone from the log of the amplitude: high frequencies
    die first. This is loss inside the rock; spreading out and scattering are left out, and Q is
    taken to be the same at every frequency.
    """
    return agrees(left, amplitude_left(frequency, attenuation_time(legs)))


# Round numbers for crust and mantle, not measured ones.
_CRUST_LEG = (quantity("100 km"), quantity("5 km/s"), 500)


@theorem
def in_one_rock_t_star_is_the_travel_time_over_q():
    """100 km at 5 km/s with Q = 500 takes 20 s, and t* = 20 s / 500 = 0.04 s, exactly.

    At 1 Hz 88% of the amplitude is left; at 10 Hz 28%, the tenth power of the 88%.
    """
    t_star = attenuation_time([_CRUST_LEG])
    one = amplitude_left(quantity("1 Hz"), t_star)
    ten = amplitude_left(quantity("10 Hz"), t_star)
    return (
        t_star == quantity("0.04 s")
        and exact("0.88") < one < exact("0.89")
        and exact("0.28") < ten < exact("0.29")
        and agrees(ten, one**10)
        and seismic_attenuation(one, quantity("1 Hz"), [_CRUST_LEG])
        and not seismic_attenuation(one, quantity("10 Hz"), [_CRUST_LEG])
    )


@theorem
def the_legs_of_a_ray_add_in_any_order():
    """Crust then a mantle leg of 300 km at 8 km/s and Q = 150 gives t* = 0.04 + 0.25 s.

    The softer mantle takes six times as much from the wave as the crust, in either order.
    """
    mantle = (quantity("300 km"), quantity("8 km/s"), 150)
    down, up = attenuation_time([_CRUST_LEG, mantle]), attenuation_time([mantle, _CRUST_LEG])
    return down == up == quantity("0.29 s") and attenuation_time([mantle]) == quantity("0.25 s")


@theorem
def a_cycle_takes_two_pi_over_q_of_the_energy():
    """Over one cycle, 1 / f, the amplitude keeps exp(-pi / Q) and the energy exp(-2 pi / Q).

    For Q = 500 the share of energy lost is within 1% of 2 pi / Q, as the definition of Q says.
    """
    f = quantity("2 Hz")
    leg = (quantity("5 km/s") / f, quantity("5 km/s"), 500)
    lost = 1 - amplitude_left(f, attenuation_time([leg])) ** 2
    return abs(lost / (2 * pi / 500) - 1) < exact("0.01")


@theorem
def rays_without_rock_or_with_senseless_q_are_outside_attenuation():
    """No legs, a Q of zero or with a unit, or a frequency of zero is refused."""
    hz = quantity("1 Hz")
    length, speed = _CRUST_LEG[0], _CRUST_LEG[1]
    return (
        not seismic_attenuation.applies(exact("0.5"), hz, [])
        and not seismic_attenuation.applies(exact("0.5"), hz, [(length, speed, 0)])
        and not seismic_attenuation.applies(exact("0.5"), hz, [(length, speed, hz)])
        and not seismic_attenuation.applies(exact("0.5"), 0 * hz, [_CRUST_LEG])
        and not seismic_attenuation.applies(exact("0.5"), hz, [(length, speed, True)])
    )
