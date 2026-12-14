"""Liquids and gases at rest, and in steady flow. Densities are taken as fixed."""

# Standard gravity, 9.80665 m/s^2, and the laws of motion, for bodies that fall.
_g = use("constants").standard_gravity
_mechanics = use("mechanics")


def pressure_below(density, depth, gravity=_g):
    """The extra pressure under a depth of fluid at rest."""
    return density * gravity * depth


@law
def hydrostatics(pressure, surface_pressure, density, depth):
    """Pressure in a fluid at rest grows with depth, whatever the shape of the container."""
    return agrees(pressure, surface_pressure + pressure_below(density, depth))


@law
def buoyancy(force, fluid_density, volume_under, gravity=_g):
    """A fluid pushes up with the weight of the fluid that a body displaces (Archimedes)."""
    return agrees(force, fluid_density * volume_under * gravity)


def floating_share(body_density, fluid_density):
    """The share of a floating body that lies under the surface."""
    if not body_density < fluid_density:
        raise ChemError("this body does not float, because it is as dense as the fluid or denser")
    return body_density / fluid_density


@law
def continuity(area_a, speed_a, area_b, speed_b):
    """A fluid that keeps its density flows faster where its channel is narrower."""
    return agrees(area_a * speed_a, area_b * speed_b)


def flow_energy(pressure, density, speed, height, gravity=_g):
    """The energy per volume in a flowing fluid: pressure, motion, and height."""
    return pressure + density * speed**2 / 2 + density * gravity * height


@law
def bernoulli(density, here, there):
    """Along a steady flow with no friction, the energy per volume stays the same.

    `here` and `there` each hold a pressure, a speed, and a height.
    """
    (p1, v1, h1), (p2, v2, h2) = here, there
    return agrees(flow_energy(p1, density, v1, h1), flow_energy(p2, density, v2, h2))


def reynolds(density, speed, size, viscosity):
    """How strongly motion outweighs friction in a flow. It has no unit."""
    return density * speed * size / viscosity


@law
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
    return bernoulli(water_density, (_air, rest, depth), (_air, speed, 0 * depth))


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
