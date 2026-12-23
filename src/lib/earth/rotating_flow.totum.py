"""Flow on a turning planet: how pressure, rotation and heat set the wind.

Away from the equator, and for flow that is wide and slow enough that a parcel takes much longer
than a day to turn, the two largest terms in the horizontal momentum balance are the pressure
gradient and the Coriolis force. Setting them equal gives the geostrophic wind, which blows along
the isobars rather than across them, with the low pressure on its left in the northern hemisphere.
Differentiating that balance in the vertical, with the weight of the air giving the pressure at
each height, leaves the thermal wind: where it is colder to the north the westerly wind grows with
height, which is why the jet stream sits above the strongest temperature contrast.

Both relations here are exact consequences of the balance they assume, not approximations to it.
What is approximate is the balance: the terms it drops are smaller than the terms it keeps by about
the Rossby number, so `rossby_number` says when it is safe to assume and this program refuses
nothing on its behalf. Friction, curvature of the flow, the equator itself, and anything that
accelerates quickly are outside it.
"""

_VALLIS = (
    "Vallis, Atmospheric and Oceanic Fluid Dynamics, 2nd edition, Cambridge University Press "
    "(2017), sections 2.8 and 2.9"
)

use("sources")

_constants = use("constants")
_g = _constants.standard_gravity
earth_spin = _constants.earth_wgs84_angular_velocity

# Units: a speed, a length, a rate, a density, a pressure gradient, a temperature and its gradient.
_ms, _m, _per_s = quantity("1 m/s"), quantity("1 m"), quantity("1 s^-1")
_rho, _GRAD = quantity("1 kg m^-3"), quantity("1 Pa/m")
_K, _K_PER_M = quantity("1 K"), quantity("1 K/m")


def _need_above_zero(unit, **named):
    """Refuse a quantity that is zero or negative, or that is in the wrong unit."""
    for name, value in named.items():
        if not value > 0 * unit:
            raise ChemError(f"the {name.replace('_', ' ')} must be above zero: it is {value}")


def coriolis_parameter(spin, latitude):
    """Twice the planet's spin times the sine of the latitude: f = 2 Omega sin(phi).

    This is the part of the Coriolis force that acts in the horizontal plane. It is zero at the
    equator, where the balance below has nothing to balance with, and largest at the poles.
    """
    _need_above_zero(_per_s, spin=spin)
    return 2 * spin * sin(latitude)


def geostrophic_speed(pressure_gradient, density, turning):
    """The wind that balances a pressure gradient across it: the gradient over density times f.

    The wind blows along the isobars, not down the gradient: the faster it goes, the harder the
    Coriolis force pushes it sideways, and it settles where that push matches the pressure.
    """
    _need_above_zero(_GRAD, pressure_gradient=pressure_gradient)
    _need_above_zero(_rho, density=density)
    _need_above_zero(_per_s, turning=turning)
    return pressure_gradient / (density * turning)


def rossby_number(speed, turning, length):
    """How fast a parcel turns compared with the planet: the speed over f times the length.

    Small means the flow takes many turns of the planet to change direction, and geostrophy is a
    good assumption. Around a tenth for a weather system a thousand kilometres across; around one
    for a tornado, where it is no use at all.
    """
    _need_above_zero(_ms, speed=speed)
    _need_above_zero(_per_s, turning=turning)
    _need_above_zero(_m, length=length)
    return speed / (turning * length)


def thermal_wind_shear(temperature_gradient, temperature, turning, gravity=_g):
    """How fast the geostrophic wind grows with height above a horizontal temperature gradient.

    Gravity over f times the temperature, times the gradient. Colder to the north means a westerly
    wind that strengthens upwards.
    """
    _need_above_zero(_K_PER_M, temperature_gradient=temperature_gradient)
    _need_above_zero(_K, temperature=temperature)
    _need_above_zero(_per_s, turning=turning)
    _need_above_zero(quantity("1 m/s^2"), gravity=gravity)
    return gravity * temperature_gradient / (turning * temperature)


def _a_turning_place_with_a_pressure_gradient(speed, pressure_gradient, density, turning):
    """The speed, the pressure gradient, the density and f are all above zero, so the place is
    away from the equator and the pressure does change across the flow.
    """
    return (
        speed > 0 * _ms
        and pressure_gradient > 0 * _GRAD
        and density > 0 * _rho
        and turning > 0 * _per_s
    )


@law(when=_a_turning_place_with_a_pressure_gradient, source=_VALLIS)
def geostrophic_balance(speed, pressure_gradient, density, turning):
    """A balanced wind carries the Coriolis force that its pressure gradient asks for.

    Exact within the balance: f times the speed times the density is the pressure gradient, with no
    tolerance, because this is what a balanced wind means. The balance itself is the assumption, and
    `rossby_number` is how to judge it. It says nothing about how close a real wind comes.
    """
    return agrees(density * turning * speed, pressure_gradient)


def _a_turning_place_with_a_temperature_gradient(shear, temperature_gradient, temperature, turning):
    """The shear, the temperature gradient, the temperature and f are all above zero."""
    return (
        shear > 0 * _per_s
        and temperature_gradient > 0 * _K_PER_M
        and temperature > 0 * _K
        and turning > 0 * _per_s
    )


@law(when=_a_turning_place_with_a_temperature_gradient, source=_VALLIS)
def thermal_wind(shear, temperature_gradient, temperature, turning):
    """A balanced wind's growth with height is set by the temperature gradient beneath it.

    Exact within the balance: f times the temperature times the shear is gravity times the
    horizontal temperature gradient. It follows from `geostrophic_balance` at two heights together
    with the weight of the air between them, which is `fluids.hydrostatics`; it adds no assumption
    of its own beyond taking the air as an ideal gas, so that pressure, density and temperature move
    together.
    """
    return agrees(turning * temperature * shear, _g * temperature_gradient)


@theorem
def the_turning_of_the_planet_vanishes_at_the_equator_and_doubles_at_the_pole():
    """f is 0 at the equator, the spin at 30 degrees, and twice the spin at the pole, exactly.

    The sine of 30 degrees is a half, so a parcel at that latitude feels exactly the planet's own
    spin. The Earth's spin is 7.292115e-5 per second (WGS 84), giving 1.4584e-4 per second at the
    pole and 7.292115e-5 at 30 degrees. At the equator the sine is exactly zero and f vanishes with
    it; away from it the sine is computed with a bound, so those two are compared by agreement
    rather than by an exact equality that no computed sine can settle.
    """
    quarter = pi / 2
    return (
        coriolis_parameter(earth_spin, 0 * quarter) == 0 * _per_s
        and agrees(coriolis_parameter(earth_spin, quarter / 3), earth_spin)
        and agrees(coriolis_parameter(earth_spin, quarter), 2 * earth_spin)
    )


@theorem
def a_weather_system_turns_slowly_and_a_tornado_does_not():
    """At 45 degrees a 10 m/s wind over 1000 km has a Rossby number near a tenth; a tornado's is
    far above one.

    f at 45 degrees is 1.0313e-4 per second. The weather system gives 10 / (1.0313e-4 * 1e6), which
    is 0.097, so the terms geostrophy drops are about a tenth of those it keeps. A tornado, 100 m/s
    across 100 m, gives 9700: rotation of the planet does not enter it at all, and nothing in this
    program applies to one.
    """
    middling = coriolis_parameter(earth_spin, pi / 4)
    weather = rossby_number(10 * _ms, middling, exact("1e6") * _m)
    tornado = rossby_number(100 * _ms, middling, 100 * _m)
    return weather < exact("1/5") and weather > exact("1/20") and tornado > 1000


@theorem
def a_mid_latitude_temperature_contrast_forces_a_jet():
    """A gradient of 1 K per 100 km at 45 degrees grows the wind by 3.5 m/s for each kilometre.

    This is a worked consequence of the balance and not a test of it against nature: the gradient,
    30 K across 3000 km, is a round figure for the mid-latitude troposphere, and the 273 K is a
    round mean temperature. What the theorem checks is the arithmetic and the size of the answer.
    Gravity over f times the temperature is 9.80665 / (1.0313e-4 * 273), which is 348 seconds per
    metre, so the gradient of 1e-5 K/m gives a shear of 3.48e-3 per second. Across ten kilometres of
    troposphere that is 35 m/s, which is the jet stream: the balance alone, with no dynamics beyond
    it, puts a fast westerly wind above the strongest temperature contrast and says how fast.
    """
    turning = coriolis_parameter(earth_spin, pi / 4)
    warmth, gradient = 273 * _K, exact("1e-5") * _K_PER_M
    shear = thermal_wind_shear(gradient, warmth, turning)
    gained = shear * exact("1e4") * _m
    return (
        thermal_wind(shear, gradient, warmth, turning)
        and 30 * _ms < gained < 40 * _ms
        and geostrophic_balance.applies(10 * _ms, exact("1e-3") * _GRAD, _rho, turning)
        and not geostrophic_balance.applies(10 * _ms, exact("1e-3") * _GRAD, _rho, 0 * _per_s)
        and not thermal_wind.applies(shear, gradient, warmth, 0 * _per_s)
        and not thermal_wind.applies(-shear, gradient, warmth, turning)
    )


@theorem
def the_shear_scales_exactly_with_the_contrast_and_against_the_turning():
    """Twice the temperature gradient gives twice the shear, and twice f gives half of it.

    Both hold exactly, with no tolerance, because the thermal wind is a ratio: the balance is
    linear in the gradient and inverse in f. The same contrast therefore drives a shear twice as
    strong at 30 degrees as it does near the pole, which is why the jets sit where they do and not
    over the poles themselves.

    The f here is an exact 1.0313e-4 per second, the value at 45 degrees, rather than one computed
    from a sine: a computed sine carries a bound, and two bounded quantities can never be told apart
    exactly, however exact the scaling between them is.
    """
    warmth, gradient = 273 * _K, exact("1e-5") * _K_PER_M
    turning = quantity("1.0313e-4 s^-1")
    once = thermal_wind_shear(gradient, warmth, turning)
    return (
        thermal_wind_shear(2 * gradient, warmth, turning) == 2 * once
        and thermal_wind_shear(gradient, warmth, 2 * turning) == once / 2
        and thermal_wind_shear(gradient, 2 * warmth, turning) == once / 2
    )


# Waves on a turning planet: a layer of depth H, gravity g, turning f, and beta = df/dy.

_WAVES = (
    "ICTP, Physical oceanography lecture notes, chapter 5, Waves in the ocean, eqs. 5.11-5.13,"
    " 5.42 and 5.52, https://www.ictp.it/sites/default/files/%5Bteaching-materials%5D/PDO_notes_ch5.pdf;"
    " Gill, Atmosphere-Ocean Dynamics (1982), chapters 7 and 12"
)
_per_m, _per_ms = quantity("1 m^-1"), quantity("1 m^-1 s^-1")


def deformation_radius(depth, turning, gravity=_g):
    """L_d = sqrt(g H) / f: the distance over which rotation and gravity balance."""
    _need_above_zero(_m, depth=depth)
    _need_above_zero(_per_s, turning=turning)
    return sqrt(gravity * depth) / turning


def poincare_frequency(turning, depth, east, north, gravity=_g):
    """omega = sqrt(f^2 + g H (k^2 + l^2)): a gravity wave on a turning layer (eq. 5.13)."""
    _need_above_zero(_m, depth=depth)
    return sqrt(turning**2 + gravity * depth * (east**2 + north**2))


def _a_layer_with_water(frequency, turning, depth, east, north):
    """The layer has water in it: its depth is above zero."""
    return depth > 0 * _m


@law(when=_a_layer_with_water, source=_WAVES)
def poincare_waves(frequency, turning, depth, east, north):
    """A small wave on a layer of depth H turning at f has omega^2 = f^2 + g H (k^2 + l^2).

    It comes from the linear shallow-water equations with the Coriolis terms, on an f-plane, for
    waves small against the depth. No such wave is slower than f: the longest ones are inertial
    oscillations, the shortest are gravity waves at sqrt(g H) that do not feel the turning.
    """
    return agrees(frequency**2, turning**2 + _g * depth * (east**2 + north**2))


def rossby_frequency(beta, east, north, radius):
    """omega = -beta k / (k^2 + l^2 + 1 / L_d^2): a quasi-geostrophic Rossby wave (eq. 5.42)."""
    _need_above_zero(_per_ms, beta=beta)
    _need_above_zero(_m, radius=radius)
    return -beta * east / (east**2 + north**2 + 1 / radius**2)


def _a_beta_plane(frequency, beta, east, north, radius):
    """f grows northward, beta above zero, and the deformation radius is above zero."""
    return beta > 0 * _per_ms and radius > 0 * _m


@law(when=_a_beta_plane, source=_WAVES)
def rossby_waves(frequency, beta, east, north, radius):
    """A Rossby wave on a beta-plane at rest has omega = -beta k / (k^2 + l^2 + 1 / L_d^2).

    It holds for quasi-geostrophic flow, slow against f, on a plane where f changes by beta per
    unit distance north. Its crests move west. A mean flow U would add U k; that is not included.
    """
    return agrees(frequency, rossby_frequency(beta, east, north, radius))


@theorem
def no_wave_on_a_turning_layer_is_slower_than_f():
    """omega^2 - f^2 = g H K^2 is never negative, and it is zero only for the longest waves:
    inertial oscillations at f. The ocean's deformation radius with H = 4 km and f = 1e-4 per
    second is about 2000 km."""
    f, gh = unknown("turning", "s^-1"), unknown("g H", "m^2/s^2")
    east, north = unknown("k", "m^-1"), unknown("l", "m^-1")
    with given(gh > 0):
        superinertial = show(f**2 + gh * (east**2 + north**2) >= f**2)
    turning, depth = quantity("1e-4 s^-1"), quantity("4 km")
    zero = 0 * _per_m
    radius = deformation_radius(depth, turning)
    return (
        superinertial
        and agrees(poincare_frequency(turning, depth, zero, zero), turning)
        and quantity("1900 km") < radius < quantity("2100 km")
        and poincare_waves(turning, turning, depth, zero, zero)
        and not poincare_waves(turning / 2, turning, depth, zero, zero)
        and poincare_waves.applies(turning, turning, depth, zero, zero)
        # A dry bed carries no wave.
        and not poincare_waves.applies(turning, turning, 0 * depth, zero, zero)
    )


@theorem
def rossby_crests_move_west_and_no_rossby_wave_is_faster_than_beta_l_d_over_two():
    """For every eastward wavenumber k > 0, omega / k < 0: the crests move west. Along x alone,
    |omega| <= beta L_d / 2 for every k, the largest at k = 1 / L_d (eq. 5.49)."""
    beta, radius = unknown("beta", "m^-1 s^-1"), unknown("radius", "m")
    east, north = unknown("k", "m^-1"), unknown("l", "m^-1")
    with given(beta > 0, radius > 0, east > 0):
        westward = show(-beta / (east**2 + north**2 + 1 / radius**2) < 0)
        capped = show(beta * east / (east**2 + 1 / radius**2) <= beta * radius / 2)
    b, r = quantity("2e-11 m^-1 s^-1"), quantity("50 km")
    zero = 0 * _per_m
    peak = rossby_frequency(b, 1 / r, zero, r)
    return (
        westward
        and capped
        and agrees(peak, -b * r / 2)
        and rossby_waves(peak, b, 1 / r, zero, r)
        and not rossby_waves(-peak, b, 1 / r, zero, r)
        and rossby_waves.applies(peak, b, 1 / r, zero, r)
        # Where f does not change northward there is no Rossby wave.
        and not rossby_waves.applies(peak, 0 * b, 1 / r, zero, r)
    )
