"""Liquids and gases at rest, and in steady flow. Densities are taken as fixed."""

# Standard gravity, 9.80665 m/s^2, and the laws of motion, for bodies that fall.
_g = use("constants").standard_gravity
_mechanics = use("mechanics")
_euler = use("compressible_flow")


def pressure_below(density, depth, gravity=_g):
    """The extra pressure under a depth of fluid at rest."""
    return density * gravity * depth


def _a_fluid_at_rest(pressure, surface_pressure, density, depth):
    """The density is above zero and the depth is not below zero."""
    return density > 0 * density and depth >= 0 * depth


@law(
    when=_a_fluid_at_rest,
    source=(
        "OpenStax, University Physics Volume 1, §14.1 Fluids, Density, and Pressure, "
        "https://openstax.org/books/university-physics-volume-1/pages/14-1-fluids-density-and-pressure"
    ),
)
def hydrostatics(pressure, surface_pressure, density, depth):
    """Pressure in a fluid at rest grows with depth, whatever the shape of the container."""
    return agrees(pressure, surface_pressure + pressure_below(density, depth))


def pressed_force(force, area, other_area):
    """The force on a piston of a closed fluid when another one at its height is pushed (Pascal).

    The push adds the same pressure everywhere, force / area, so a wider piston gets a larger force.
    """
    return force * other_area / area


def _a_body_in_a_fluid(force, fluid_density, volume_under, gravity=_g):
    """The density of the fluid and gravity are above zero, and the volume under is not below
    zero.
    """
    return (
        fluid_density > 0 * fluid_density
        and gravity > 0 * gravity
        and volume_under >= 0 * volume_under
    )


@law(
    when=_a_body_in_a_fluid,
    source=(
        "OpenStax, University Physics Volume 1, §14.4 Archimedes' Principle and Buoyancy, "
        "https://openstax.org/books/university-physics-volume-1/pages/14-4-archimedes-principle-and-buoyancy"
    ),
)
def buoyancy(force, fluid_density, volume_under, gravity=_g):
    """A fluid pushes up with the weight of the fluid that a body displaces (Archimedes)."""
    return agrees(force, fluid_density * volume_under * gravity)


def floating_share(body_density, fluid_density):
    """The share of a floating body that lies under the surface."""
    if not body_density < fluid_density:
        raise ChemError("this body does not float, because it is as dense as the fluid or denser")
    return body_density / fluid_density


def _a_channel(area_a, speed_a, area_b, speed_b):
    """The areas are above zero, and the speeds are not below zero."""
    return (
        area_a > 0 * area_a
        and area_b > 0 * area_b
        and speed_a >= 0 * speed_a
        and speed_b >= 0 * speed_b
    )


@law(
    when=_a_channel,
    source=(
        "OpenStax, University Physics Volume 1, §14.5 Fluid Dynamics, "
        "https://openstax.org/books/university-physics-volume-1/pages/14-5-fluid-dynamics"
    ),
)
def continuity(area_a, speed_a, area_b, speed_b):
    """A fluid that keeps its density flows faster where its channel is narrower."""
    return agrees(area_a * speed_a, area_b * speed_b)


def flow_energy(pressure, density, speed, height, gravity=_g):
    """The energy per volume in a flowing fluid: pressure, motion, and height."""
    return pressure + density * speed**2 / 2 + density * gravity * height


_volume = unknown("specific_volume", "m^3/kg")
_p1, _p2 = (unknown(name, "Pa") for name in ("p1", "p2"))
_v1, _v2 = (unknown(name, "m/s") for name in ("v1", "v2"))
_z1, _z2 = (unknown(name, "m") for name in ("z1", "z2"))


def _positive_volume(specific_volume, p1, v1, z1, p2, v2, z2):
    """The constant specific volume is positive."""
    return specific_volume > 0


def _head(specific_volume, pressure, speed, height):
    return specific_volume * pressure + speed**2 / 2 + _g * height


@law(
    when=_positive_volume,
    over=(_volume, _p1, _v1, _z1, _p2, _v2, _z2),
    from_=[
        (
            _euler.bernoulli_head,
            (quantity("1 kg/s"), _head(_volume, _p1, _v1, _z1), _head(_volume, _p2, _v2, _z2)),
        ),
    ],
    example=[
        _volume == quantity("1 m^3/kg"),
        _p1 == quantity("1 Pa"),
        _p2 == quantity("1 Pa"),
        _v1 == 0,
        _v2 == 0,
        _z1 == 0,
        _z2 == 0,
    ],
    agreement=True,
)
def bernoulli_specific_volume(specific_volume, p1, v1, z1, p2, v2, z2):
    """Pressure work, kinetic energy and gravitational potential sum to a constant per unit mass.

    Use a steady inviscid streamline at fixed density. The first argument is specific volume,
    the inverse of density. Supply pressure, speed and height at each of the two stations.
    The common mass flow in the energy balance cancels, whatever its positive value.
    """
    return _head(specific_volume, p1, v1, z1), _head(specific_volume, p2, v2, z2)


def bernoulli(density, here, there):
    """Check Bernoulli at fixed density, with pressure, speed and height at each station."""
    if density <= 0 * density:
        raise ChemError("Bernoulli flow needs positive density")
    return bernoulli_specific_volume(1 / density, *here, *there)


def reynolds(density, speed, size, viscosity):
    """How strongly motion outweighs friction in a flow. It has no unit."""
    return density * speed * size / viscosity


def _a_flow_with_a_number(reynolds_number):
    """The Reynolds number is above zero."""
    return reynolds_number > 0


@law(
    when=_a_flow_with_a_number,
    source=(
        "OpenStax, University Physics Volume 1, §14.7 Viscosity and Turbulence, "
        "https://openstax.org/books/university-physics-volume-1/pages/14-7-viscosity-and-turbulence; "
        "Reynolds, Phil. Trans. R. Soc. 174, 935 (1883), doi:10.1098/rstl.1883.0029"
    ),
)
def smooth_flow(reynolds_number):
    """Flow in a round pipe stays smooth below a Reynolds number of about 2000.

    Above that it may turn turbulent. `size` in the number is the width of the pipe.
    """
    return reynolds_number < 2000


# Water at 20 degrees Celsius. The density is from OpenStax, Chemistry 2e, appendix E, and the
# viscosity from Wikipedia, "Viscosity".
water_density = quantity("998.2071 kg m^-3")
water_viscosity = quantity("1.0016 mPa s")

# The pressure of the air at sea level: one standard atmosphere.
_air = quantity("1 atm")


@theorem
def ten_metres_of_water_weigh_about_as_much_as_the_air():
    """Ten metres down, water adds between 95% and 100% of one atmosphere.

    So a diver gains about one atmosphere of pressure for every ten metres down.
    """
    extra = pressure_below(water_density, quantity("10 m"))
    return hydrostatics(_air + extra, _air, water_density, quantity("10 m")) and (
        _air * exact("0.95") < extra < _air
    )


@theorem
def about_nine_tenths_of_an_ice_cube_is_under_water():
    """Ice has 0.9167 g/cm^3, and water at freezing has 0.99984."""
    # Floating, a body sinks until it displaces its own weight,
    # so the share under is the ratio of the densities.
    share = floating_share(quantity("0.9167 g cm^-3"), quantity("0.99984 g cm^-3"))
    return abs(share - exact("0.917")) < exact("0.001")


@theorem
def a_floating_body_is_held_by_the_weight_it_displaces():
    """A floating block weighs as much as the water it pushes aside."""
    # A cubic metre of a body at 600 kg/m^3, and the part of it under water.
    body, volume = quantity("600 kg m^-3"), quantity("1 m^3")
    under = volume * floating_share(body, water_density)
    return buoyancy(body * volume * _g, water_density, under)


@theorem
def water_leaves_a_tank_as_fast_as_if_it_fell():
    """Bernoulli agrees with the falling body of `mechanics` (Torricelli)."""
    # Water falls 1 m from the still surface to a hole, both open to the air.
    depth, rest = quantity("1 m"), quantity("0 m/s")

    # The speed a body reaches after falling that 1 m freely.
    speed = _g * _mechanics.fall_time(depth, _g)
    here, there = (_air, rest, depth), (_air, speed, 0 * depth)
    return bernoulli(water_density, here, there) and not bernoulli_specific_volume.applies(
        0 / water_density, *here, *there
    )


@theorem
def a_narrow_pipe_flows_faster_at_lower_pressure():
    """Where a level pipe narrows to half its area, water flows twice as fast.

    There it presses less: this is how a Venturi meter measures a flow.
    """
    wide, narrow = quantity("2 cm^2"), quantity("1 cm^2")
    slow, fast, level = quantity("1 m/s"), quantity("2 m/s"), quantity("0 m")

    # Bernoulli: what the water gains in energy of motion, it loses in pressure.
    drop = water_density * (fast**2 - slow**2) / 2
    return continuity(wide, slow, narrow, fast) and bernoulli(
        water_density, (_air, slow, level), (_air - drop, fast, level)
    )


@theorem
def a_slow_trickle_is_smooth_and_a_tap_is_not():
    """Water in a 1 cm pipe flows smoothly at 1 cm/s, but not at 2 m/s."""
    width = quantity("1 cm")
    trickle = reynolds(water_density, quantity("1 cm/s"), width, water_viscosity)
    tap = reynolds(water_density, quantity("2 m/s"), width, water_viscosity)
    return smooth_flow(trickle) and not smooth_flow(tap)


@theorem
def a_push_on_a_closed_fluid_reaches_every_depth_in_full():
    """Pascal's law, from `pressure_below`, for any fluid, depth, gravity, and push.

    The pressure at a depth is that at the top plus the weight above, and the weight does not change
    with the push, as long as the fluid keeps its density.
    """
    top, push = unknown("P", "Pa", above=0), unknown("D", "Pa", above=0)
    density, depth = unknown("d", "kg/m^3", above=0), unknown("h", "m", above=0)
    gravity = unknown("g", "m/s^2", above=0)

    def at_depth(surface):
        return surface + pressure_below(density, depth, gravity)

    return show(at_depth(top + push) - at_depth(top) == push)


@theorem
def a_fluid_at_rest_presses_alike_in_every_direction():
    """Cut a small wedge out of the fluid, with a flat bottom, an upright side, and a slope.

    At rest, the forces on it cancel. Sideways, the push on the upright side is that of the slope.
    Upwards, the bottom also carries the weight of the wedge. So the slope is pressed just like the
    side, at any angle, and like the bottom but for half the weight of fluid as high as the wedge.
    That goes to nothing as the wedge shrinks to a point.
    """
    side, bottom, slope = (unknown(x, "Pa", above=0) for x in ("s", "b", "p"))
    wide, high, deep = (unknown(x, "m", above=0) for x in ("w", "h", "l"))
    density, gravity = unknown("d", "kg/m^3", above=0), unknown("g", "m/s^2", above=0)
    weight = density * gravity * wide * high * deep / 2

    # A pressure pushes at right angles to its face. Of the push on the slope, the sideways part
    # is as if on a face as high as the wedge, and the part down as if on one as wide.
    with given(
        side * high * deep == slope * high * deep,
        bottom * wide * deep == slope * wide * deep + weight,
    ):
        return show(side == slope) and show(
            bottom - slope == pressure_below(density, high, gravity) / 2
        )


def _far_piston(force, area, other_area, fluid, down, up, slices=100):
    """Follow a push through a bent pipe, from one piston down, across, and up to another.

    Each upright part is cut into slices. A slice at rest is pushed up from below by what pushes on
    it from above, and its own weight. Nothing is said of pressure that grows with depth.
    """
    weight = fluid * area * (down / slices) * _g
    for _ in range(slices):
        force = force + weight
    force = force / area * other_area  # The level part at the bottom joins both at one height.
    weight = fluid * other_area * (up / slices) * _g
    for _ in range(slices):
        force = force - weight
    return force


@theorem
def a_press_lifts_a_car_with_one_hand():
    """Push 100 N on 1 cm^2, and 100 cm^2 at the same height are pushed by 10 kN.

    That is the weight of a ton. It is what comes out if the push is followed through the pipe
    slice by slice. A piston that is higher by 1 m gets less, by the weight of a metre of fluid on
    it.
    """
    push, small, large = quantity("100 N"), quantity("1 cm^2"), quantity("100 cm^2")
    metre = quantity("1 m")
    lifted = pressed_force(push, small, large)
    higher = _far_piston(push, small, large, water_density, metre, 2 * metre)
    return (
        lifted == quantity("10 kN")
        and agrees(_far_piston(push, small, large, water_density, metre, metre), lifted)
        and agrees(lifted - higher, pressure_below(water_density, metre) * large)
    )


@theorem
def a_press_gives_no_energy_for_free():
    """The fluid that one piston pushes out lifts the other, so a wider one moves less far.

    For any push and any two areas, force times path is the same on both sides.
    """
    push, path = unknown("F", "N", above=0), unknown("x", "m", above=0)
    area, other = unknown("A", "m^2", above=0), unknown("B", "m^2", above=0)
    moved = path * area / other
    return show(pressed_force(push, area, other) * moved == push * path)


@theorem
def a_fluid_has_a_density_a_body_has_a_volume_and_a_channel_has_an_area():
    """No density, a negative depth or volume, no area, and no Reynolds number are refused."""
    rho, depth, volume = quantity("1000 kg/m^3"), quantity("2 m"), quantity("1 m^3")
    pressure, area, speed = quantity("1 Pa"), quantity("1 m^2"), quantity("1 m/s")
    return (
        hydrostatics.applies(pressure, pressure, rho, depth)
        and buoyancy.applies(pressure, rho, volume)
        and continuity.applies(area, speed, area, speed)
        and smooth_flow.applies(1000)
        and not any(
            (
                hydrostatics.applies(pressure, pressure, 0 * rho, depth),
                hydrostatics.applies(pressure, pressure, rho, -depth),
                buoyancy.applies(pressure, rho, -volume),
                buoyancy.applies(pressure, 0 * rho, volume),
                continuity.applies(0 * area, speed, area, speed),
                continuity.applies(area, -speed, area, speed),
                smooth_flow.applies(0),
            )
        )
    )
