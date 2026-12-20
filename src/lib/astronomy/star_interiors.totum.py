"""The inside of a star, built shell by shell, with each layer holding up what lies above it.

A star is a fight between gravity, which pulls it together, and pressure, which pushes it apart.
Give the weight of a star, its size, and how its density follows its pressure, and everything else
is settled: the squeeze and the heat at its middle, and how tightly it is bound.

Here the pressure grows as density to the power 1 + 1/n, and `index` is n. Nothing of rock or water
is far from 0, where density is the same everywhere. Gas that is stirred, and slow cold electrons,
have 1.5. A star like the Sun is close to 3, and so are electrons that move near light speed.
"""

_calculus = use("calculus")
_constants = use("constants")
_counting = use("counting")
_gravity, _boltzmann = _constants.gravitational, _constants.boltzmann
_gases = use("gases")
_orbits = use("orbits")
_simulation = use("simulation")

# The Sun, and its mass. Its pull is G times its mass.
_sun = _orbits.sun
_solar = _sun.pull / _gravity


def build(dense, centre, steps=128):
    """Build a round body from its middle out to its surface, so that every shell is held up.

    `dense(depth)` is the density at a depth, where depth means how much energy it takes to lift
    a piece from there to the surface. It is `centre` in the middle and 0 at the surface. Walking
    along the depth, and not the distance, ends exactly at the surface.

    Units are chosen so that 4 pi G = 1. Gives the radius, the mass divided by 4 pi, the energy
    it takes to pull everything apart, also divided by 4 pi, and every layer on the way as its
    depth, distance squared, and share of mass to distance cubed.
    """
    _counting.no_truth_values(steps=steps)

    def outwards(state):
        """How the four numbers of a layer change with depth.

        They are depth, distance squared, mass over distance cubed, and binding.
        """
        depth, square, packed, _ = state
        density = dense(max(depth, 0 * depth))

        # One step down in depth goes this far out, since depth falls as mass / distance^2.
        further = -2 / packed
        return (
            exact(1),
            further,
            (density - 3 * packed) / (2 * square) * further,
            -density * square * sqrt(square),
        )

    # Walk the depth from the middle down to 0, the surface, in equal steps.
    first = centre / steps

    # Around the middle the density hardly changes, which gives the first shell.
    start = (
        centre - first,
        2 * first / (dense(centre - first * exact("0.3")) / 3),
        dense(centre - first * exact("0.6")) / 3,
        exact(0),
    )

    # Take the middle of each bound, then follow the shells out to the surface.
    start = tuple(_simulation.middle(x) for x in start)
    layers = _simulation.follow(outwards, start, -start[0] / steps, steps)

    # The last layer is the surface.
    _, square, packed, bound = layers[-1]
    radius = sqrt(square)
    return thing(
        "ball", radius=radius, mass=packed * radius**3, bound=bound, layers=[x[:3] for x in layers]
    )


# Each ball is built once, and kept.
_built = {}


def ball(index):
    """The body whose pressure grows as density to the power 1 + 1 / index, with 1 in the middle.

    The index is a whole number or a half, from 0 up to 4.5. At 5 the body would have no surface.
    What cutting it into shells leaves out is not in the bounds. Compared with eight times as many
    shells, the radius and mass are good to a part in 100,000. Only the mass for 1/2 is worse, at
    one in 13,000.
    """
    index = exact(index)
    if not (0 <= index < 5 and (2 * index).denominator == 1):
        raise ChemError(f"the index must be 0, 1/2, 1, and so on up to 9/2, not {index}")
    if index not in _built:

        def dense(depth):
            """The density at a depth: the depth to the power of the index."""
            whole = depth ** int(index)
            return whole if index.denominator == 1 else whole * sqrt(depth)

        # Near 5 a star is nearly all outskirts, and takes more shells.
        _built[index] = build(dense, exact(1), 128 if index <= 4 else 512)
    return _built[index]


def central_density(index, mass_, radius):
    """The density in the middle of a star with this mass and radius."""
    # The ball has density 1 in the middle. Scale it to this mass and radius.
    shape = ball(index)
    return mass_ * shape.radius**3 / (4 * pi * radius**3 * shape.mass)


def central_pressure(index, mass_, radius):
    """The pressure in the middle of a star with this mass and radius."""
    shape = ball(index)

    # G M^2 / (4 pi R^4) has the units of pressure. The shape of the star sets
    # the number in front.
    weight = _gravity * mass_**2 / (4 * pi * radius**4)
    return weight * shape.radius**4 / (shape.mass**2 * (exact(index) + 1))


def central_temperature(index, mass_, radius, particle):
    """The heat in the middle, if it is a gas of particles with this average mass."""
    # For an ideal gas, pressure / density = k T / (the mass of a particle).
    squeeze = central_pressure(index, mass_, radius) / central_density(index, mass_, radius)
    return squeeze * particle / _boltzmann


def particle_mass(hydrogen, helium):
    """The average mass of a particle when every atom has lost all of its electrons.

    Takes the shares of the mass that are hydrogen and helium. What is left is heavier atoms, which
    give about one particle for every two nucleons.
    """
    # Particles per dalton: hydrogen gives 2 (a proton and an electron), helium
    # 3 for every 4.
    metals = 1 - hydrogen - helium
    return _constants.dalton / (2 * hydrogen + 3 * helium / 4 + metals / 2)


def share_held_by_light(mass_, particle):
    """The share of the pressure that comes from light, if it is the same throughout (Eddington).

    Such a star has index 3. Its weight alone sets the share, whatever its size.
    """
    # Light presses with a T^4 / 3, where a = 4 sigma / c.
    radiation = 4 * _constants.stefan_boltzmann / _constants.speed_of_light
    kind = (_boltzmann / particle) ** 4 * 3 / radiation

    # With b the share of the gas: (1 - b) / b^4 = this.
    wanted = (mass_ / (4 * pi * ball(3).mass)) ** 2 * (pi * _gravity) ** 3 / kind
    wanted = _simulation.middle(wanted).value

    # Halve the interval forty times to find the share held by light.
    low, high = exact(0), exact(1)
    for _ in range(40):
        light = (low + high) / 2
        low, high = (light, high) if light < wanted * (1 - light) ** 4 else (low, light)
    return (low + high) / 2


def _weak_pull(drop, density, mass_inside, distance):
    """Gravity is weak: the layer is over 1000 times further out than G M / c^2."""
    return 1000 * _gravity * mass_inside < distance * _constants.speed_of_light**2


@law(
    when=_weak_pull,
    source="OpenStax Astronomy 2e, §16.3, The Solar Interior: Theory, hydrostatic equilibrium",
)
def pressure_holds_the_weight(drop, density, mass_inside, distance):
    """Going outwards, pressure drops by the weight of each layer. Otherwise the layer would move.

    `drop` is the loss of pressure per distance. This is Newton's gravity. For neutron stars, see
    `compact_stars`.
    """
    return agrees(drop, _gravity * mass_inside * density / distance**2)


def _add_up_the_shells(index):
    """Build the star shell by shell, and add up the pull on each from all that lies inside it."""
    shape = ball(index)
    return shape.bound * shape.radius / shape.mass**2


def _has_a_surface(index):
    """The index is from 0 up to, but not including, 5."""
    return 0 <= index < 5


@reduction(
    of=_add_up_the_shells,
    when=_has_a_surface,
    tried=[(exact(n),) for n in ("0", "1", "3/2", "3", "4", "9/2")],
    within=exact("0.0001"),
)
def binding_number(index):
    """The energy that holds a star together is this number times G M^2 / R (Betti and Ritter).

    It can be proved for any index below 5. Whole and half ones are those that can be built here.
    """
    return 3 / (5 - exact(index))


def binding_energy(index, mass_, radius):
    """The energy it would take to carry a star away, piece by piece."""
    return binding_number(index) * _gravity * mass_**2 / radius


@theorem
def a_star_of_index_1_is_known_exactly():
    """Its density is sin(x) / x, which gives a radius of pi and a mass of pi."""
    made = ball(1)
    return abs(made.radius / pi - 1) < exact("1e-7") and abs(made.mass / pi - 1) < exact("1e-7")


@theorem
def a_ball_of_one_density_is_known_exactly():
    """A body of one density has a radius of sqrt(6).

    Its mass is a third of its radius cubed.

    Those follow by hand, so the shells can be checked against them.
    """
    made = ball(0)
    return abs(made.radius**2 / 6 - 1) < exact("1e-9") and (
        abs(made.mass / (made.radius**3 / 3) - 1) < exact("1e-9")
    )


@theorem
def the_formula_for_index_1_holds_itself_up():
    """Found by differentiating its pressure, at two depths in a star with the size of the Sun."""
    # A middle density of 1 g/cm^3, and a scale that puts the surface at the
    # Sun's radius. For index 1 the pressure is `stiffness` times the density
    # squared.
    middle = quantity("1 g cm^-3")
    scale = _sun.radius / pi
    stiffness = 2 * pi * _gravity * scale**2

    def density(distance):
        """The density at a distance: sin(x) / x of that in the middle."""
        x = distance / scale
        return middle * _calculus.sine(x) / x

    def holds(at):
        """Whether the pressure holds up the weight at this distance out."""
        x = at / scale

        # The mass inside, from adding up the density sin(x) / x over the ball.
        inside = 4 * pi * middle * scale**3 * (sin(x) - x * cos(x))

        # How fast the pressure, stiffness times density squared, falls with
        # distance.
        drop = -_calculus.slope(lambda r: stiffness * density(r) ** 2, at)
        return pressure_holds_the_weight(drop, middle * sin(x) / x, inside, at)

    return holds(_sun.radius / 3) and holds(_sun.radius * exact("0.8"))


@theorem
def half_the_step_leaves_about_a_sixteenth_of_the_error():
    """For index 3 the radius is 6.896849 and the mass 2.018236 (Chandrasekhar, 1939)."""
    # The mass found with 32, 64, and 128 steps. The error of a method of fourth
    # order shrinks sixteen times when the step is halved.
    rough, middling, fine = (
        build(lambda depth: depth**3, exact(1), steps).mass for steps in (32, 64, 128)
    )
    made = ball(3)
    return (
        10 < abs(rough - middling) / abs(middling - fine) < 25
        and abs(made.mass - exact("2.018236")) < exact("1e-6")
        and abs(made.radius - exact("6.896849")) < exact("2e-6")
    )


@theorem
def the_middle_of_the_earth_is_squeezed_by_more_than_170_gigapascals():
    """That is for rock of one density. The real one has an iron core, and 364 GPa."""
    earth = _orbits.earth
    least = central_pressure(0, earth.pull / _gravity, earth.radius)
    return quantity("170 GPa") < least < quantity("173 GPa") < quantity("364 GPa")


@theorem
def the_middle_of_the_sun_is_at_12_million_kelvin_or_more():
    """That is for the mix that the Sun was born with: 71% hydrogen and 27% helium.

    Detailed models, with the helium that it has made since, give 15.7 million (Bahcall and
    others, ApJ 555, 990, 2001). The simple star leaves that out, and is a quarter too cold.
    """
    # The Sun's mix when it was born: 71% hydrogen and 27% helium by mass, the
    # rest heavier atoms.
    particle = particle_mass(exact("0.71"), exact("0.27"))
    heat = central_temperature(3, _solar, _sun.radius, particle)
    density = central_density(3, _solar, _sun.radius)

    # Also check the ideal gas law, P V = n R T, on one litre at the middle.
    litre = quantity("1 L")
    per_volume = density / particle / _constants.avogadro  # Moles of particles.
    return (
        quantity("11.5 MK") < heat < quantity("12.5 MK")
        and heat < quantity("15.7 MK") < heat * exact("1.4")
        and _gases.ideal_gas(
            central_pressure(3, _solar, _sun.radius), litre, per_volume * litre, heat
        )
    )


@theorem
def light_holds_up_the_heaviest_stars():
    """Light carries less than a thousandth of the Sun, and over half of a star of 150 suns.

    Such a star is barely bound, so it loses mass easily. This is why few are heavier.
    """
    particle = particle_mass(exact("0.71"), exact("0.27"))
    small, large = (share_held_by_light(n * _solar, particle) for n in (1, 150))
    return exact("0.0003") < small < exact("0.0006") and exact("0.5") < large < exact("0.75")


@theorem
def a_star_without_fusion_would_last_24_million_years():
    """Half of the energy freed by shrinking shines away, and half heats the star.

    So this is how long the Sun could have shone by shrinking alone (Kelvin and Helmholtz).
    Rocks are far older, so something else had to keep it going.
    """
    shone = binding_energy(3, _solar, _sun.radius) / 2 / _sun.brightness
    return quantity("2.3e7 yr") < shone < quantity("2.4e7 yr")


@theorem
def a_star_of_index_5_has_no_surface():
    """At index 5 the binding number 3 / (5 - n) has no value.

    So the range leaves it out.

    Index 4.5 is still inside.
    """
    return not binding_number.applies(exact(5)) and binding_number.applies(exact("4.5"))


@theorem
def a_neutron_star_needs_more_than_newton():
    """At its surface G M / (r c^2) is about 1/6. At that of the Sun it is two in a million."""
    # Any layer will do: only how far out it is, and how much mass is inside,
    # decide the range.
    layer = quantity("1 Pa/m"), quantity("1 g/cm^3")
    law = pressure_holds_the_weight
    return law.applies(*layer, _solar, _sun.radius) and (
        not law.applies(*layer, exact("1.4") * _solar, quantity("12 km"))
    )
