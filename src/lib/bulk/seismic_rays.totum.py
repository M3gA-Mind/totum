"""Seismic rays in an Earth whose speed changes only with depth: the ray parameter and travel times.

Across flat layers a ray keeps p = sin i / v, with i its angle from the vertical; in a sphere it
keeps p = r sin i / v. Where the speed grows with depth a ray bends back up, and it turns where
v = 1 / p. The slope dt/dx of the travel-time curve at the distance where a ray returns is its p.
Wiechert and Herglotz wrote the distance of return as an integral over depth, and turned it
round to read the speed at depth from a measured travel-time curve. Here that integral is
checked for a speed that grows evenly with depth; the inversion itself is not computed.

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
