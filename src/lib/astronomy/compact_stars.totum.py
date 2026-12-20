"""What is left when a star has burned out: white dwarfs, neutron stars, and nothing at all.

A dead star is cold, and no heat holds it up. But no two fermions share a state, so squeezing them
makes them move, and that pushes back. Electrons hold up a white dwarf, which is as large as the
Earth. Neutrons hold up a neutron star, which is as large as a city. Both give in above a certain
mass, as fermions near light speed push back too little.

Here each star is built shell by shell from that one push. `speed` is the momentum of the fastest
fermion in the middle, in units of its mass times the speed of light.

A star is cut into shells, and what that leaves out is not in its bounds. With 64 shells a white
dwarf is good to a part in 100,000. A neutron star is good to one in 10,000 for speeds up to 1, to
one in 200 up to 10, and to one in 70 at 20, all compared with 256 shells.
"""

use("sources")

_constants = use("constants")
_counting = use("counting")
_c, _gravity = _constants.speed_of_light, _constants.gravitational
_hbar = _constants.reduced_planck
_curved = use("curved_spacetime")
_identical = use("identical_particles")
_interiors = use("star_interiors")
_orbits = use("orbits")
_particles = use("particles")
_simulation = use("simulation")
_stars = use("stars")
_electron, _neutron = _particles.electron, _particles.neutron
_solar, _sun = _stars.solar_mass, _stars.sun
_dalton = _constants.dalton

# Where the measured stars in the theorems come from.


def crowding(speed, mass_):
    """How many fermions of spin 1/2 there are per volume, if the fastest has this momentum."""
    return (speed * mass_ * _c / _hbar) ** 3 / (3 * pi**2)


def _push_scale(mass_):
    """The scale of the pressure of cold fermions of this mass.

    It is m^4 c^5 / (8 pi^2 hbar^3).
    """
    return mass_**4 * _c**5 / (8 * pi**2 * _hbar**3)


def _push_and_energy(speed):
    """Pressure and energy of cold fermions per volume, as a share of `_push_scale`.

    These are the sums over every filled state, each with the energy of `relativity`.
    """
    # `whole` is the energy of the fastest fermion in units of m c^2. `spread`
    # is asinh(speed).
    whole = sqrt(1 + speed**2)
    spread = log(speed + whole)
    return (
        speed * whole * (2 * speed**2 / 3 - 1) + spread,
        speed * whole * (2 * speed**2 + 1) - spread,
    )


def pressure(speed, mass_):
    """How hard cold fermions push back, at any speed."""
    return _push_scale(mass_) * _push_and_energy(speed)[0]


def _speed(speed):
    """The middle of a speed, if something can be built on it."""
    if not speed > 0:
        raise ChemError(f"the speed in the middle of a dead star must be above zero, not {speed}")
    return _simulation.middle(speed)


def white_dwarf(speed, nucleons_per_electron=2, steps=64):
    """Build a star held up by cold electrons, shell by shell, with the gravity of Newton.

    `nucleons_per_electron` is as in `stars.white_dwarf_limit`.

    Approximate: electric forces are left out, and so is what heat remains.
    """
    _counting.no_truth_values(steps=steps)
    # The mass that comes with each electron. Nearly all of it is in the nuclei.
    per_electron = nucleons_per_electron * _dalton
    speed = _speed(speed)

    # The depth in the middle: what the fastest electron has beyond m c^2, in
    # units of m c^2.
    centre = _simulation.middle(sqrt(1 + speed**2) - 1)

    def dense(depth):
        """The density at a depth: the fastest momentum there, cubed."""
        # An electron that gains this energy moves with this momentum, cubed.
        square = depth * (depth + 2)
        return square * sqrt(square)

    # Build it in units where 4 pi G = 1, then scale it back by a density and a
    # length.
    made = _interiors.build(dense, centre, steps)
    density = per_electron * crowding(1, _electron.mass)
    length = sqrt(_electron.mass * _c**2 / (per_electron * 4 * pi * _gravity * density))
    return thing(
        "white dwarf",
        radius=made.radius * length,
        mass=4 * pi * density * length**3 * made.mass,
    )


def neutron_star(speed, steps=64):
    """Build a star held up by cold neutrons, shell by shell, with the gravity of Einstein.

    Pressure has weight too, and space is curved (Tolman, Oppenheimer, and Volkoff). The neutrons
    push each other in no other way here. Real ones do, and `neutron_stars` builds those.
    """
    _counting.no_truth_values(steps=steps)

    # Outwards, the logarithm of the energy of the fastest neutron falls as clocks run faster. Equal
    # steps along it suit both the steep middle of a dense star and its surface.
    def outwards(state):
        """How the three numbers of a layer change from one step to the next.

        They are the log of the energy, distance squared, and mass over distance
        cubed.
        """
        energy, square, packed = exp(state[0]), state[1], state[2]
        push, dense = _push_and_energy(sqrt(max(energy**2 - 1, exact(0))))

        # Pressure adds to the pull, and space is curved by 1 - 2 G M / (r c^2).
        further = -2 * (1 - 2 * square * packed) / (packed + push)
        return exact(1), further, (dense - 3 * packed) / (2 * square) * further

    speed = _speed(speed)

    # In the middle: the logarithm of the energy of the fastest neutron, in
    # units of m c^2.
    depth = _simulation.middle(log(1 + speed**2) / 2)
    first = depth / steps

    def around(share):
        """Pressure and energy at a share of the first step below the middle."""
        return _push_and_energy(sqrt(exp(2 * (depth - first * share)) - 1))

    # Near the middle the density hardly changes, which gives the first shell.
    push, dense = around(exact("0.3"))
    start = (depth - first, 2 * first / (dense / 3 + push), around(exact("0.6"))[1] / 3)
    start = tuple(_simulation.middle(x) for x in start)

    # Follow the shells out to the surface, and keep the last one.
    *_, (_, square, packed) = _simulation.follow(outwards, start, -start[0] / steps, steps)

    # The unit of length for neutrons, in which 4 pi G = 1 and c = 1.
    length = _c**2 / sqrt(4 * pi * _gravity * _push_scale(_neutron.mass))
    radius = sqrt(square)
    return thing(
        "neutron star",
        radius=radius * length,
        mass=packed * radius**3 * length * _c**2 / _gravity,
    )


def white_dwarf_of(mass_, nucleons_per_electron=2):
    """Find the cold white dwarf that has this mass."""
    if not mass_ > 0 * _solar:
        raise ChemError("a star needs a mass above zero")
    if not mass_ < _stars.white_dwarf_limit(nucleons_per_electron) * exact("0.99"):
        raise ChemError("cold electrons cannot hold up this much mass, or only just")

    # The search compares middle values only. The star that it returns keeps its bounds.
    # Halve the range of speeds 16 times, each time at its geometric middle,
    # until the mass fits.
    low, high, wanted = exact("1/100"), exact(40), _simulation.middle(mass_)
    for _ in range(16):
        speed = _simulation.middle(sqrt(low * high))
        found = white_dwarf(speed, nucleons_per_electron)
        heavier = _simulation.middle(found.mass) > wanted
        low, high = (low, speed) if heavier else (speed, high)
    return found


def _squeeze_a_white_dwarf(nucleons_per_electron):
    """Build a star of cold electrons that move at 0.9998 of the speed of light in its middle."""
    return white_dwarf(50, nucleons_per_electron).mass


@reduction(of=_squeeze_a_white_dwarf, tried=[(2,), (exact("56/26"),)], within=exact("0.003"))
def heaviest_white_dwarf(nucleons_per_electron):
    """No cold star that electrons hold up is heavier than the limit of Chandrasekhar."""
    return _stars.white_dwarf_limit(nucleons_per_electron)


def _build_one_of_this_mass(mass_):
    """Build cold stars of carbon, shell by shell, until one has this mass, and measure it."""
    return white_dwarf_of(mass_).radius


def _light(mass_):
    """The star weighs less than a tenth of the Sun, so its electrons are slow."""
    return 0 * _solar < mass_ and mass_ * 10 < _solar


@reduction(
    of=_build_one_of_this_mass,
    when=_light,
    tried=[(_solar / 20,), (_solar / 12,)],
    within=exact("0.02"),
)
def light_white_dwarf_radius(mass_):
    """A white dwarf gets smaller as it gains mass: its radius goes as 1 / mass^(1/3)."""
    # A star of slow electrons has index 3/2. Carbon has two nucleons for each
    # electron.
    shape = _interiors.ball(exact("3/2"))
    per_electron = 2 * _dalton

    # Slow fermions push with this times their number per volume to the power 5/3.
    stiffness = 2 * _identical.fermi_energy(quantity("1 m^-3"), _electron.mass) / 5

    # The electrons per volume in the middle are this over the radius cubed.
    stars_per = mass_ / (4 * pi * shape.mass * per_electron) * shape.radius**3
    crowd = stars_per / quantity("1 m^3") / quantity("1 m^-3")
    squeeze = stiffness * quantity("1 m^-3") * exp(5 * log(crowd) / 3)

    # The weight in the middle is this over the radius to the fourth.
    weight = _gravity * mass_**2 * shape.radius**4 / (10 * pi * shape.mass**2)

    # The push in the middle is `squeeze` over radius^5, and the weight is `weight` over radius^4.
    return squeeze * quantity("1 m^5") / weight


def _a_star_has_size(mass_, radius):
    """The mass and the radius are above zero."""
    return mass_ > quantity("0 kg") and radius > quantity("0 m")


@law(
    when=_a_star_has_size,
    source="Buchdahl, General Relativistic Fluid Spheres (1959), doi:10.1103/PhysRev.116.1027",
)
def nothing_smaller_stands(mass_, radius):
    """No star stands that is smaller than 9/8 of its Schwarzschild radius (Buchdahl, 1959).

    Whatever it is made of, the pressure in the middle would have to be endless. This takes a
    round star that is still, with density that does not grow outwards.
    """
    return 8 * radius > 9 * _curved.schwarzschild_radius(_gravity * mass_)


def _half_and_whole(build_one, speed):
    """How much the mass and radius change, as shares, with twice the shells."""
    # The doubt about the gravitational constant is the same in both, so it is left out.
    made = [build_one(speed, steps=steps) for steps in (64, 128)]
    masses, radii = (
        [_simulation.middle(getattr(x, of)) for x in made] for of in ("mass", "radius")
    )
    return [abs(one / other - 1) for one, other in (masses, radii)]


@theorem
def halving_the_shells_changes_less_than_a_ten_thousandth():
    """Twice as many shells change a star by under a part in 10,000.

    That is for a white dwarf and a neutron star, with 64 and 128 shells.

    So the number of shells used here hardly matters.
    """
    white = _half_and_whole(white_dwarf, exact(2))
    neutron = _half_and_whole(neutron_star, exact("0.8"))
    return all(gap < exact("0.0001") for gap in white + neutron)


@theorem
def slow_fermions_push_with_two_fifths_of_their_highest_energy():
    """This ties the push to `fermi_energy`, which counts states and knows no stars."""
    speed, mass_ = exact("1/100"), _electron.mass
    crowd = crowding(speed, mass_)
    expected = exact("2/5") * crowd * _identical.fermi_energy(crowd, mass_)
    return abs(pressure(speed, mass_) / expected - 1) < exact("0.0001")


@theorem
def squeezing_takes_the_energy_that_pressure_says():
    """The push is the slope of energy by volume, for neutrons at nearly any speed."""
    calculus = use("calculus")

    def holds(speed):
        """Whether the push at this speed is what squeezing costs in energy."""

        def energy(x):
            """Energy per volume at speed x, over `_push_scale`."""
            whole = calculus.root(1 + x**2)
            return x * whole * (2 * x**2 + 1) - calculus.logarithm(x + whole)

        # In a volume of 1 / x^3, which always holds the same number of fermions.
        by_speed = calculus.slope(lambda x: energy(x) / x**3, speed)
        return agrees(by_speed * speed**4 / 3, _push_and_energy(speed)[0])

    return holds(exact("1/2")) and holds(exact(3))


@theorem
def heavier_white_dwarfs_are_smaller():
    """Squeezing electrons harder makes a white dwarf heavier, and smaller."""
    light, middling, heavy = (white_dwarf(x) for x in (1, 3, 10))
    return light.mass < middling.mass < heavy.mass and (
        light.radius > middling.radius > heavy.radius
    )


@theorem
def a_nearby_white_dwarf_has_the_size_of_cold_carbon():
    """40 Eridani B: 0.573 suns, and 0.01308(20) of the Sun's radius, a little over the Earth's."""
    # Built cold from carbon, and compared with the measured radius.
    found = white_dwarf_of(exact("0.573") * _solar).radius
    seen = measured("0.01308(20)", "bond-bergeron-bedard-2017") * _sun.radius
    return agrees(found, seen) and found < exact("1.5") * _orbits.earth.radius


@theorem
def sirius_b_has_the_size_of_cold_carbon_too():
    """It has 1.018(11) suns and 0.008098(46) of the Sun's radius, which is 0.9% over this.

    That says little about what is left out. The doubt about its mass alone moves the radius by
    more. It is at 25,369 K and has outer layers that are not cold, which makes it larger, and
    electric forces make it smaller.
    """
    # The radius at the measured mass, and one standard error either side.
    low, found, high = (
        white_dwarf_of(exact(m) * _solar).radius for m in ("1.029", "1.018", "1.007")
    )
    ratio = measured("0.008098(46)", "bond-2017") * _sun.radius / found
    return agrees(ratio, 1) and (high - low) / found / 2 > exact("0.009")


@theorem
def iron_gives_in_before_carbon():
    """Iron has fewer electrons for its weight. The cores of large stars are iron, and collapse."""
    # Iron has 56 nucleons for 26 electrons. Carbon has 2 for each.
    iron, carbon = (heaviest_white_dwarf(x) / _solar for x in (exact("56/26"), 2))
    return exact("1.25") < iron < exact("1.26") and iron < carbon


@theorem
def free_neutrons_hold_what_was_found_in_1939():
    """Five cores were worked out by hand, for a parameter t from 1 to endless. Here are four.

    Their masses and radii come out again to 3% (Oppenheimer and Volkoff, Phys. Rev. 55, 374, 1939,
    table I).
    """
    # Oppenheimer and Volkoff's t, with the mass in suns and the radius.
    table = {1: ("0.30", "21.1 km"), 2: ("0.60", "13.3 km"), 3: ("0.71", "9.5 km")}
    table[4] = ("0.64", "6.8 km")

    def same(t, mass_, radius):
        """Whether the star of this t has this mass and radius, within 3%."""
        # Their t is four times the number whose hyperbolic sine is the speed.
        speed = (exp(exact(t) / 4) - exp(-exact(t) / 4)) / 2
        made = neutron_star(speed)
        return abs(made.mass / _solar / exact(mass_) - 1) < exact("0.03") and abs(
            made.radius / quantity(radius) - 1
        ) < exact("0.03")

    return all(same(t, *row) for t, row in table.items())


@theorem
def squeezing_a_neutron_star_further_makes_it_lighter():
    """So the heaviest has about 0.71 suns. Newton would have allowed over 5."""
    # Speeds just below the heaviest star, at it, and just above.
    below, top, above = (neutron_star(exact(x)).mass for x in ("0.6", "0.83", "1.1"))

    # Newton's limit for neutrons is that of electrons, with one nucleon for
    # each.
    return (
        below < top > above
        and exact("0.70") < top / _solar < exact("0.72")
        and _stars.white_dwarf_limit(1) > 5 * _solar
    )


@theorem
def real_neutrons_must_also_repel_each_other():
    """A pulsar of 2.08(7) suns exists, three times more than free neutrons can hold.

    Nature disagrees with the simple star. What is missing is the force between neutrons, which
    `neutron_stars` takes from experiments on nuclei.
    """
    seen = measured("2.08(7)", "fonseca-2021") * _solar
    return seen > exact("2.5") * neutron_star(exact("0.83")).mass


@theorem
def every_star_here_is_larger_than_the_smallest_that_stands():
    """And a star like the Sun, squeezed into 3 km, does not stand."""
    # Neutron stars below the heaviest, at it, and above it.
    made = [neutron_star(exact(x)) for x in ("0.3", "0.83", "2")]
    return all(nothing_smaller_stands(one.mass, one.radius) for one in made) and (
        not nothing_smaller_stands(_solar, quantity("3 km"))
    )


@theorem
def a_star_must_have_a_mass_and_a_size():
    """A star of no size or no mass is refused, not told that it falls short of the bound."""
    return nothing_smaller_stands.applies(_solar, quantity("3 km")) and not any(
        nothing_smaller_stands.applies(mass_, radius)
        for mass_, radius in ((_solar, quantity("0 m")), (-_solar, quantity("3 km")))
    )


@theorem
def the_smallest_radius_follows_from_the_pressure_inside():
    """In a ball of one density, the squeeze in the middle is (1 - s) / (3 s - 1) of m c^2.

    Here s is the rate of a clock on its surface (Schwarzschild, 1916). At 9/8 of the Schwarzschild
    radius s is 1/3, and no pressure is enough.
    """
    # The rate of a clock at 9/8 of the Schwarzschild radius of the Sun.
    pull = _sun.pull
    edge = _curved.schwarzschild_radius(pull)
    rate = _curved.clock_rate(pull, edge * 9 / 8)

    # The squeeze in the middle, far outside that radius and just outside 9/8 of
    # it.
    wide, tight = (
        (1 - s) / (3 * s - 1)
        for s in (_curved.clock_rate(pull, edge * exact(x)) for x in ("100", "1.126"))
    )
    return agrees(rate, exact("1/3")) and wide < exact("0.003") and tight > 100


@theorem
def a_collapse_frees_more_than_the_sun_ever_will():
    """A core that shrinks to 1.4 suns within 12 km frees over 100 times the light of a whole life.

    The energy is that of a ball of one density. Neutrinos carry off nearly all of it.
    """
    freed = _interiors.binding_energy(0, exact("1.4") * _solar, quantity("12 km"))

    # The Sun's light over ten billion years, about its whole life.
    whole_life = _sun.brightness * quantity("1e10 yr")
    return quantity("2e46 J") < freed < quantity("3e46 J") and freed > 100 * whole_life


@theorem
def a_pulsar_is_too_fast_to_be_a_white_dwarf():
    """The Crab pulsar turns 30 times a second. A star that spins faster than an orbit flies apart.

    At the edge of a very dense white dwarf an orbit takes over half a second.
    """
    # The densest white dwarf built here, and the heaviest neutron star. An
    # orbit at the surface takes as long as the fastest spin that the star can
    # have.
    densest, dense = white_dwarf(20), neutron_star(exact("0.83"))
    slow, fast = (
        _orbits.orbit_period(star.radius, _gravity * star.mass) for star in (densest, dense)
    )
    return fast < quantity("1 ms") < quantity("33 ms") < quantity("0.5 s") < slow


@theorem
def the_short_formula_is_for_light_white_dwarfs():
    """The formula for light white dwarfs holds at 1/11 of a sun.

    At half a sun it is refused.
    """
    return light_white_dwarf_radius.applies(_solar / 11) and (
        not light_white_dwarf_radius.applies(_solar / 2)
    )


@theorem
def too_much_for_electrons_is_refused():
    """Cold electrons cannot hold two suns, so that star is refused."""
    try:
        white_dwarf_of(2 * _solar)
    except ChemError:
        return True
    return False
