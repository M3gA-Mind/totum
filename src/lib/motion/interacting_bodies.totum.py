"""Bodies that push and pull on each other, followed step by step.

Nothing here knows about orbits, springs, or any other pattern. Each body feels a force from
every other one, and Newton's second law says how its speed changes. Patterns come out of that,
and the formulas of other programs are held against them. The energy gravity stores in a group,
pair by pair, is added up here from `mechanics.pair_energy`.

Time is cut into steps, so a path is an estimate. Its bounds cover only the arithmetic, and not
the size of the steps. Halving the steps makes the path about four times better.

For two light planets round one star there is also a rule that needs no following: on circles in
one plane, they can never meet if they start further apart than a gap of about 2 sqrt(3) mutual
Hill radii (Gladman, 1993).
"""

_mechanics = use("mechanics")


def body(mass_, place, velocity):
    """Something with a mass, a place, and a velocity, the last two as a number per direction.

    It keeps the numbers it is given, so a body made from exact ones is exact until it is followed.
    """
    if len(place) != len(velocity):
        raise ChemError("a place and a velocity need the same number of directions")
    return thing(
        "body",
        mass=mass_,
        place=tuple(place),
        velocity=tuple(velocity),
    )


def _rounded(bodies):
    """The same bodies, with a tiny error. Exact fractions would grow at every step."""
    one = pi / pi  # As near to one as the digits that are kept, however many those are.
    return [
        thing(
            "body",
            mass=each.mass * one,
            place=tuple(x * one for x in each.place),
            velocity=tuple(v * one for v in each.velocity),
        )
        for each in bodies
    ]


def gravity(strength):
    """The pull between two bodies, for a gravitational constant of `strength`."""

    def pull(one, other):
        """The force on `one` from `other`: towards it, and weaker as the
        distance squared.
        """
        away = [b - a for a, b in zip(one.place, other.place, strict=True)]
        distance = sqrt(sum(x**2 for x in away))

        # Over the distance cubed, since `away` is itself as long as the
        # distance.
        size = strength * one.mass * other.mass / distance**3
        return [size * x for x in away]

    return pull


def spring(stiffness, length):
    """A spring between two bodies that pulls when it is stretched beyond `length`."""

    def pull(one, other):
        """The force on `one` from `other`: stiffness times how far the spring
        is stretched.
        """
        away = [b - a for a, b in zip(one.place, other.place, strict=True)]
        distance = sqrt(sum(x**2 for x in away))

        # Stretched, it pulls the two together; squeezed, it pushes them apart.
        size = stiffness * (distance - length) / distance
        return [size * x for x in away]

    return pull


def _accelerations(bodies, push):
    """Add up the pushes on each body. Each pair is worked out once (Newton's third law)."""
    # The first of each pair gets the force, and the second the force turned
    # around.
    totals = [[None] * len(one.place) for one in bodies]
    for i, one in enumerate(bodies):
        for j in range(i + 1, len(bodies)):
            for k, force in enumerate(push(one, bodies[j])):
                totals[i][k] = force if totals[i][k] is None else totals[i][k] + force
                totals[j][k] = -force if totals[j][k] is None else totals[j][k] - force

    # Newton's second law: each speeds up by its force over its mass.
    return [
        [force / one.mass for force in total] for one, total in zip(bodies, totals, strict=True)
    ]


def _one_step(bodies, rates, push, step):
    """Change the speeds for half a step, then the places, then the speeds again."""
    # Half a step of speeding up, at the accelerations of the old places.
    halfway = [
        [v + a * step / 2 for v, a in zip(one.velocity, rate, strict=True)]
        for one, rate in zip(bodies, rates, strict=True)
    ]

    # A whole step of moving, at those halfway velocities.
    moved = [
        [x + v * step for x, v in zip(one.place, half, strict=True)]
        for one, half in zip(bodies, halfway, strict=True)
    ]
    bodies = [
        thing("body", mass=one.mass, place=tuple(place), velocity=tuple(half))
        for one, place, half in zip(bodies, moved, halfway, strict=True)
    ]

    # The pushes at the new places, then the other half step of speeding up.
    rates = _accelerations(bodies, push)
    bodies = [
        thing(
            "body",
            mass=one.mass,
            place=one.place,
            velocity=tuple(v + a * step / 2 for v, a in zip(one.velocity, rate, strict=True)),
        )
        for one, rate in zip(bodies, rates, strict=True)
    ]
    return bodies, rates


def follow(bodies, push, step):
    """Every later state of the bodies, `step` apart in time, for as long as they are asked for.

    `push(one, other)` gives the force on the first body from the second. Each step changes the
    speeds for half a step, then the places, then the speeds again, so that running it backwards
    leads back to the start (the leapfrog method).
    """
    if len(bodies) < 2:
        raise ChemError("it takes two bodies to interact")
    bodies = _rounded(bodies)
    rates = _accelerations(bodies, push)

    # The accelerations at the end of one step serve as those at the start of
    # the next.
    while True:
        bodies, rates = _one_step(bodies, rates, push, step)
        yield bodies


def follow_closely(bodies, push, pace):
    """The same, but `pace(bodies)` says how long each next step is. Gives each step and its state.

    Bodies that rush past each other need short steps there, and long ones will do elsewhere. With
    steps that change, running it backwards no longer leads back to the very start.
    """
    if len(bodies) < 2:
        raise ChemError("it takes two bodies to interact")
    bodies = _rounded(bodies)
    rates = _accelerations(bodies, push)
    while True:
        step = pace(bodies)

        # A step of no time, or less, would never get anywhere.
        if not step > 0 * step:
            raise ChemError(f"a step has to take some time, not {step}")
        bodies, rates = _one_step(bodies, rates, push, step)
        yield step, bodies


def energy_of_motion(bodies):
    """The energy of motion of all the bodies together: `mechanics.motion_energy` of each."""
    return sum(_mechanics.motion_energy(one.mass, one.velocity) for one in bodies)


def energy_of_gravity(bodies, strength):
    """The energy that gravity stores among all the bodies: `mechanics.pair_energy` of each pair.

    The distance of each pair is the root of the sum of the squares of the differences of their
    places, so no two bodies may be at the same place. A mass that is surely below zero is refused,
    even for a body with no other to pair with, as `mechanics.motion_energy` refuses it.
    """
    for one in bodies:
        if _mechanics.surely_negative(one.mass):
            raise ChemError(f"the mass of a body is not below zero, not {one.mass}")
    return sum(
        _mechanics.pair_energy(
            strength,
            a.mass,
            b.mass,
            1 / sqrt(sum((x - y) ** 2 for x, y in zip(a.place, b.place, strict=True))),
        )
        for i, a in enumerate(bodies)
        for b in bodies[i + 1 :]
    )


def _state(bodies, push, step, steps):
    """The bodies after a number of steps."""
    path = follow(bodies, push, step)
    for _ in range(steps - 1):
        next(path)
    return next(path)


# A metre, and no speed.
_metre, _still = quantity("1 m"), quantity("0 m/s")
_G = quantity("1 m^3 kg^-1 s^-2")  # Strong enough for small things to circle in seconds.

# Three bodies in a plane, each with a mass, a place (x, y), and a velocity.
_three = [
    body(quantity(m), [quantity(x), quantity(y)], [quantity(u), quantity(v)])
    for m, x, y, u, v in (
        ("3 kg", "0 m", "0 m", "0 m/s", "0.1 m/s"),
        ("2 kg", "2 m", "0 m", "0 m/s", "1 m/s"),
        ("1 kg", "0 m", "3 m", "-1 m/s", "0 m/s"),
    )
]


@theorem
def three_bodies_keep_their_momentum():
    """Nobody has a formula for their paths, so there is nothing to do but follow them."""
    after = _state(_three, gravity(_G), quantity("10 ms"), 200)

    def along(bodies, way):
        """The mass and the speed of each body along one direction."""
        return [(one.mass, one.velocity[way]) for one in bodies]

    return all(
        _mechanics.momentum_is_conserved(along(_three, way), along(after, way)) for way in (0, 1)
    )


@theorem
def the_way_back_leads_to_the_start():
    """Turn every velocity around, and the bodies retrace their steps."""
    push, step = gravity(_G), quantity("10 ms")
    after = _state(_three, push, step, 100)
    turned = [body(b.mass, b.place, [-v for v in b.velocity]) for b in after]
    back = _state(turned, push, step, 100)

    # The steps undo each other, so the bodies end where they began, but for
    # rounding.
    return all(
        abs(x - y) < quantity("1e-25 m")
        for a, b in zip(_three, back, strict=True)
        for x, y in zip(a.place, b.place, strict=True)
    )


@theorem
def smaller_steps_are_four_times_better_when_halved():
    """Energy of motion plus the stored energy should not change, and its drift shows the error."""
    push = gravity(_G)

    def energy(bodies):
        """All the energy: of motion, and what gravity stores, -G m m / r for each pair."""
        return energy_of_motion(bodies) + energy_of_gravity(bodies, _G)

    start = energy(_three)

    # Follow them for one second, in 50 steps and in 100, and see how far the
    # energy drifts.
    coarse, fine = (
        abs(energy(_state(_three, push, quantity("1 s") / n, n)) - start) for n in (50, 100)
    )
    return 3 < coarse / fine < 5


@theorem
def two_bodies_on_a_circle_store_minus_twice_their_energy_of_motion():
    """Two equal bodies that circle their centre store -2 times their energy of motion (the virial).

    For a pull that falls as the distance squared, a circular orbit has 2 K + U = 0. Here two bodies
    of 1 kg, 1 m apart, each go round at the speed that their pull alone keeps on the circle, with
    G of 1 m^3 kg^-1 s^-2: each needs m v^2 / (d / 2) = G m^2 / d^2, so v^2 = G m / (2 d).
    """
    mass_, speed = quantity("1 kg"), sqrt(_G * quantity("1 kg") / (2 * _metre))
    pair = [
        body(mass_, [0 * _metre, -_metre / 2], [speed, 0 * speed]),
        body(mass_, [0 * _metre, _metre / 2], [-speed, 0 * speed]),
    ]
    motion_, stored = energy_of_motion(pair), energy_of_gravity(pair, _G)
    return agrees(2 * motion_ + stored, 0 * stored) and agrees(
        stored, _mechanics.pair_energy(_G, mass_, mass_, 1 / _metre)
    )


@theorem
def it_takes_two():
    """One body alone has nothing to push on it, so following it is refused."""
    try:
        next(follow(_three[:1], gravity(_G), quantity("1 s")))
    except ChemError:
        return True
    return False


# Two planets close together round one star. A planet's Hill radius, a (m / 3M)^(1/3), is about
# how far its own pull wins over the star's tides. Marchal and Bozis (1982) found when three
# bodies can never change which pair is closest, and Gladman (1993) applied it to two planets on
# circles in one plane: to the lowest order in their masses, the outer one can never come near
# the inner one if a2 > a1 (1 + 2 3^(1/6) (mu1 + mu2)^(1/3)), with mu each mass over the star's.
# In his simulations, pairs started inside that gap met within about a hundred conjunctions.
_GLADMAN = (
    "Gladman, Dynamics of systems of two close planets, Icarus 106, 247 (1993), "
    "doi:10.1006/icar.1993.1169, as restated by Obertas, Van Laerhoven and Tamayo, "
    "Icarus 293, 52 (2017), arXiv:1703.08426, section 2.1"
)
_ONE = (quantity("1 m") / quantity("1 m")).dimension
_LENGTH = quantity("1 m").dimension


def _cube_root(x):
    """The cube root of a number above zero."""
    return exp(log(x) / 3)


def _distance(name, x):
    """Refuse a distance that is not a length above zero."""
    if not (isinstance(x, Quantity) and x.dimension == _LENGTH):
        raise ChemError(f'the {name} must be a length, such as quantity("1 au")')
    if not x > 0 * x:
        raise ChemError(f"the {name} must be above zero")


def _share(star, *masses):
    """The masses over the star's, added up. Each may be a mass or a pull G m, all of one kind."""
    for x in (star, *masses):
        if not (isinstance(x, Quantity) and x.dimension == star.dimension) or not x > 0 * x:
            raise ChemError("the masses must be quantities of one kind, mass or pull, above zero")
    return sum(masses) / star


def hill_radius(distance, mass_, star):
    """How far out a planet's own pull wins over the star's tides: a (m / 3M)^(1/3)."""
    _distance("distance", distance)
    return distance * _cube_root(_share(star, mass_) / 3)


def mutual_hill_radius(inner, outer, planet, other, star):
    """The Hill radius of a pair: ((m1 + m2) / 3M)^(1/3) (a1 + a2) / 2 (Obertas et al.,
    eq. 3)."""
    _distance("inner distance", inner)
    _distance("outer distance", outer)
    return _cube_root(_share(star, planet, other) / 3) * (inner + outer) / 2


def hill_gap(inner, planet, other, star):
    """How much further out than the inner planet the outer one must start, at least, for the
    two never to meet: a1 2 3^(1/6) (mu1 + mu2)^(1/3) (Gladman 1993)."""
    _distance("inner distance", inner)
    return inner * 2 * _cube_root(sqrt(3) * _share(star, planet, other))


def _two_light_planets(stable, inner, outer, planet, other, star):
    """The distances are lengths, the outer above the inner above zero, and the three masses are
    of one kind and above zero, the two planets together at most a hundredth of the star; the
    orbits are taken to be circles in one plane."""
    lengths = all(isinstance(x, Quantity) and x.dimension == _LENGTH for x in (inner, outer))
    masses = all(
        isinstance(x, Quantity) and x.dimension == star.dimension and x > 0 * x
        for x in (planet, other)
    ) and isinstance(star, Quantity)
    return (
        lengths
        and masses
        and 0 * inner < inner < outer
        and star > 0 * star
        and 100 * (planet + other) <= star
    )


@law(when=_two_light_planets, source=_GLADMAN + ", eq. 1")
def two_planets_never_meet(stable: bool, inner, outer, planet, other, star):
    """Two planets on circles round one star are Hill stable, and can never meet, if and only if
    the outer one starts further out than the inner one by more than Gladman's gap.

    Approximate: the gap is the lowest order in the planets' masses, for circles in one plane. Just
    outside the gap the order of the pair is kept forever; just inside it, meeting is allowed, and
    in Gladman's simulations it came within about a hundred conjunctions.
    """
    return stable == (outer - inner > hill_gap(inner, planet, other, star))


# Masses as pulls G m, from the JPL tables, and the orbits from the same table as `orbits`. The
# orbits are nearly round, which is what the rule asks.
_AU = quantity("1 au")
_PULL = {
    name: quantity(f"{value} m^3 s^-2")
    for name, value in (
        ("sun", "1.32712440018e20"),
        ("venus", "3.24858592e14"),
        ("earth", "3.98600436e14"),
        ("jupiter", "1.26686534e17"),
        ("saturn", "3.7931187e16"),
    )
}
_OUT = {
    name: quantity(f"{value} au")
    for name, value in (
        ("venus", "0.72333566"),
        ("earth", "1.00000261"),
        ("jupiter", "5.20288700"),
        ("saturn", "9.53667594"),
    )
}


@theorem
def the_earths_hill_radius_is_a_hundredth_of_an_au():
    """Its own pull wins out to about 1.5 million km, four times as far as the Moon."""
    reach = hill_radius(_OUT["earth"], _PULL["earth"], _PULL["sun"])
    return exact("0.0100") < reach / _AU < exact("0.0101")


@theorem
def venus_and_earth_and_jupiter_and_saturn_can_never_meet():
    """Venus and Earth are nine gaps apart, and Jupiter and Saturn three."""
    sun = _PULL["sun"]

    def apart(a, b):
        """How many of Gladman's gaps lie between two planets."""
        gap = hill_gap(_OUT[a], _PULL[a], _PULL[b], sun)
        return (_OUT[b] - _OUT[a]) / gap

    return (
        two_planets_never_meet(
            True, _OUT["venus"], _OUT["earth"], _PULL["venus"], _PULL["earth"], sun
        )
        and two_planets_never_meet(
            True, _OUT["jupiter"], _OUT["saturn"], _PULL["jupiter"], _PULL["saturn"], sun
        )
        and 9 < apart("venus", "earth") < 10
        and 3 < apart("jupiter", "saturn") < 4
    )


@theorem
def two_earths_a_hair_inside_the_gap_may_meet():
    """Two Earths at 1 au and at a gap one percent wider are stable; at one percent narrower,
    not."""
    earth, sun, one = _PULL["earth"], _PULL["sun"], _OUT["earth"]
    gap = hill_gap(one, earth, earth, sun)
    wide, narrow = one + gap * exact("1.01"), one + gap * exact("0.99")
    return (
        two_planets_never_meet(True, one, wide, earth, earth, sun)
        and two_planets_never_meet(False, one, narrow, earth, earth, sun)
        and not two_planets_never_meet(True, one, narrow, earth, earth, sun)
    )


@theorem
def the_gap_is_2_sqrt_3_mutual_hill_radii_for_light_planets():
    """In mutual Hill radii the gap is 2 sqrt(3) / (1 + 2 sqrt(3) X), with X half the cube root of
    (mu1 + mu2) / 3 (Obertas et al., eq. 5): for two Earths, within 3 percent of 2 sqrt(3)."""
    earth, sun, one = _PULL["earth"], _PULL["sun"], _OUT["earth"]
    gap = hill_gap(one, earth, earth, sun)
    x = _cube_root(_share(sun, earth, earth) / 3) / 2
    crit = 2 * sqrt(3) / (1 + 2 * sqrt(3) * x)
    in_hill = gap / mutual_hill_radius(one, one + gap, earth, earth, sun)
    return agrees(in_hill, crit) and abs(in_hill / (2 * sqrt(3)) - 1) < exact("0.03")


@theorem
def the_gap_holds_only_for_light_planets_in_order():
    """Two Suns, or an outer planet inside the inner one, are not what the rule is for."""
    earth, sun, one = _PULL["earth"], _PULL["sun"], _OUT["earth"]
    law = two_planets_never_meet
    return (
        law.applies(True, one, 2 * one, earth, earth, sun)
        and not law.applies(True, one, 2 * one, sun, sun, sun)
        and not law.applies(True, 2 * one, one, earth, earth, sun)
        and not law.applies(True, one, 2 * one, earth, quantity("1 kg"), sun)
    )
