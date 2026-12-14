"""Bodies in a world with a clock: where they are at any time, forwards or backwards.

Each rule here adds one push. Put bodies into a `world`, choose the rules that act, and ask for a
time. Newton's second law turns each push into a change of speed, and the pushes add up.

A world moves in ticks, so a place is an estimate. Its error is not bounded, but half the tick
leaves about a sixteenth of it, as a theorem below shows. A body that bounces or turns within a few
ticks needs a finer tick.
"""

_g = use("constants").standard_gravity
_mechanics = use("mechanics")
_bodies = use("interacting_bodies")


def body(mass_, place, velocity):
    """Something with a mass, a place, and a velocity, the last two as a number per direction.

    The last direction is up, for the rules that know one.
    """
    if len(place) != len(velocity):
        raise ChemError("a place and a velocity need the same number of directions")
    return thing("body", mass=mass_, place=tuple(place), velocity=tuple(velocity))


def _all(world_):
    """Every body in a world, by name. Other things may be there too."""
    return {name: one for name, one in world_.things.items() if one.name == "body"}


@rule(reverses=True)
def moves(world_):
    """The place of each body changes as fast as its velocity says."""
    return {name: {"place": one.velocity} for name, one in _all(world_).items()}


@rule(reverses=True)
def falls(world_):
    """Near the ground, every body speeds up downwards alike, whatever its mass (Galileo).

    Approximate: it must stay within a few kilometres of the ground, and air is left out.
    """
    # Gravity pulls straight down: it adds nothing along the other directions.
    still = 0 * _g
    return {
        name: {"velocity": (*[still] * (len(one.place) - 1), -_g)}
        for name, one in _all(world_).items()
    }


def pushes(push, *names):
    """A rule by which each pair of bodies pushes on each other, or only those that are named.

    `push(one, other)` gives the force on the first from the second, such as `gravity` and `spring`
    of `interacting_bodies`.
    """

    @rule(reverses=True)
    def pushes_in_pairs(world_):
        """Two bodies push on each other with equal and opposite forces (Newton)."""
        held = _all(world_)

        # Only the named bodies take part, if any are named.
        if names:
            held = {name: held[name] for name in names}
        if len(held) < 2:
            raise ChemError("it takes two bodies to interact")

        # The change of velocity of each body, added up over every other body it
        # meets.
        rates = {name: None for name in held}
        for i, one in enumerate(held):
            for other in list(held)[i + 1 :]:
                force = push(held[one], held[other])

                # Equal and opposite forces, each divided by the mass of the
                # body it acts on.
                for name, sign in ((one, 1), (other, -1)):
                    gained = [sign * f / held[name].mass for f in force]
                    before = rates[name]
                    rates[name] = (
                        gained
                        if before is None
                        else [a + b for a, b in zip(before, gained, strict=True)]
                    )
        return {name: {"velocity": rate} for name, rate in rates.items()}

    return pushes_in_pairs


def drags(strength, stream=None):
    """A rule by which air or water holds bodies back. `strength` is force per speed.

    For a small ball that creeps, it is 6 pi times the viscosity and the radius (Stokes). What
    surrounds the bodies is still, unless `stream(world, place)` gives its velocity at a place.
    """

    @rule
    def drag_slows(world_):
        """A slow body is held back by a force that grows with its speed through what is around it.

        The motion turns into heat and cannot be followed back.
        """

        def through(one):
            """The velocity of a body through what surrounds it."""
            if stream is None:
                return one.velocity
            around = stream(world_, one.place)
            return [v - w for v, w in zip(one.velocity, around, strict=True)]

        return {
            name: {"velocity": [-strength * v / one.mass for v in through(one)]}
            for name, one in _all(world_).items()
        }

    return drag_slows


# A metre, and no speed, to start bodies from.
_metre, _rest = quantity("1 m"), quantity("0 m/s")


@theorem
def a_dropped_ball_lands_when_mechanics_says():
    """It falls for two seconds, and the formula gives two seconds for that height."""
    # A ball let go from rest at height zero, followed in ticks of 10
    # milliseconds.
    dropped = world(quantity("10 ms")).add("ball", body(quantity("1 kg"), (0 * _metre,), (_rest,)))
    later = dropped.let(moves, falls).after(quantity("2 s"))

    # It is now below where it started, so it fell by minus its place.
    height = -later.ball.place[0]
    return abs(_mechanics.fall_time(height, _g) - quantity("2 s")) < quantity("1e-15 s")


@theorem
def a_thrown_ball_was_on_its_way_before():
    """Seen at the top, it must have come up from the ground a second ago, at 9.8 m/s."""
    # At the top it moves only sideways, at 3 m/s, at the height g (1 s)^2 / 2
    # that a second of falling takes away.
    top = body(quantity("1 kg"), (0 * _metre, _g * quantity("0.5 s^2")), (quantity("3 m/s"), _rest))
    seen = world(quantity("10 ms")).add("ball", top).let(moves, falls)
    thrown = seen.before(quantity("1 s")).ball
    return (
        abs(thrown.place[1]) < quantity("1e-15 m")
        and abs(thrown.velocity[1] - _g * quantity("1 s")) < quantity("1e-15 m/s")
        and abs(thrown.place[0] + 3 * _metre) < quantity("1e-15 m")
    )


_G = quantity("1 m^3 kg^-1 s^-2")  # Strong enough for small things to circle in seconds.
_pull = _bodies.gravity(_G)

# Three bodies in a plane, each with a mass, a place (x, y), and a velocity.
_start = {
    name: (quantity(m), (quantity(x), quantity(y)), (quantity(u), quantity(v)))
    for name, m, x, y, u, v in (
        ("sun", "3 kg", "0 m", "0 m", "0 m/s", "0.1 m/s"),
        ("planet", "2 kg", "2 m", "0 m", "0 m/s", "1 m/s"),
        ("moon", "1 kg", "0 m", "3 m", "-1 m/s", "0 m/s"),
    )
}


def _three(tick):
    """A world of the three bodies, pulling on each other by gravity, with this
    tick.
    """
    made = world(tick).let(moves, pushes(_pull))
    for name, state in _start.items():
        made = made.add(name, body(*state))
    return made


def _apart(some, others):
    """The largest distance, along any direction, between two lists of bodies."""
    gaps = [
        abs(x - y)
        for a, b in zip(some, others, strict=True)
        for x, y in zip(a.place, b.place, strict=True)
    ]
    return max(gaps, key=lambda gap: gap.value)


# The same three bodies, with ticks of 40, 20, and 10 milliseconds.
_coarse = _three(quantity("40 ms"))
_fine = _coarse.finer(2)
_finest = _coarse.finer(4)
_second = quantity("1 s")


@theorem
def three_bodies_keep_their_momentum():
    """Gravity changes each velocity, but the total momentum stays what it was
    at the start.
    """
    after = _fine.after(_second).things.values()

    def along(bodies, way):
        """The mass and the speed of each body along one direction."""
        return [(one.mass, one.velocity[way]) for one in bodies]

    # At the start: along x, 1 kg at -1 m/s; along y, 3 kg at 0.1 m/s and 2 kg
    # at 1 m/s.
    return all(
        abs(sum(m * v for m, v in along(after, way)) - total) < quantity("1e-15 kg m/s")
        for way, total in ((0, quantity("-1 kg m/s")), (1, quantity("2.3 kg m/s")))
    )


@theorem
def half_the_tick_leaves_about_a_sixteenth_of_the_error():
    """So the gap between two ticks shrinks that much as well."""
    last = [w.after(_second).things.values() for w in (_coarse, _fine, _finest)]
    return 10 < _apart(last[0], last[1]) / _apart(last[1], last[2]) < 25


@theorem
def the_other_way_to_step_leads_to_the_same_place():
    """`interacting_bodies` steps differently, and with half its step comes four times closer."""
    here = _finest.after(_second).things.values()

    def gap(steps):
        """How far apart the two ways end, when `interacting_bodies` takes this
        many steps.
        """
        path = _bodies.follow(
            [_bodies.body(*state) for state in _start.values()], _pull, _second / steps
        )
        for _ in range(steps - 1):
            next(path)
        return _apart(here, next(path))

    return 3 < gap(50) / gap(100) < 5


@theorem
def the_past_leads_to_the_present():
    """Work out where three bodies came from, start anew from there, and arrive where they were."""
    past = _fine.before(_second)

    # A new world, with the same tick and rules, that starts from that past.
    anew = world(_fine.tick).let(*_fine.rules)
    for name, one in past.things.items():
        anew = anew.add(name, one)
    back = anew.after(_second).things.values()
    moved = _apart(past.things.values(), _fine.things.values())
    return _apart(back, _fine.things.values()) < moved / 1_000_000


@theorem
def a_spring_swings_with_the_period_of_the_formula():
    """Two equal bodies on a spring swing like one of half the mass. Let go, and it is back."""
    # This stiffness gives two bodies of 1 kg a period of exactly one second.
    stiffness, length = 2 * pi**2 * quantity("1 N/m"), quantity("1 m")

    # The spring is stretched by a tenth and let go.
    pair = (
        world()
        .add("left", body(quantity("1 kg"), (0 * length,), (_rest,)))
        .add("right", body(quantity("1 kg"), (length * exact("1.1"),), (_rest,)))
        .let(moves, pushes(_bodies.spring(stiffness, length), "left", "right"))
    )
    period = use("oscillations").vibration_period(quantity("1 kg"), quantity("1 kg"), stiffness)
    back = pair.after(_second)

    # After a whole period the right body is back at 1.1 m. After half of one,
    # the spring is squeezed as much as it was stretched, and the right body is
    # at 1 m.
    return (
        agrees(period, _second)
        and abs(back.right.place[0] - length * exact("1.1")) < quantity("1 nm")
        and abs(pair.after(_second / 2).right.place[0] - length) < quantity("1 nm")
    )


@theorem
def drag_sets_a_speed_that_falling_never_passes():
    """Speed then grows as 1 - e^(-t / T), where T is the mass over the strength of the drag."""
    strength, mass_ = quantity("2 kg/s"), quantity("1 kg")
    falling = (
        world(quantity("5 ms"))
        .add("drop", body(mass_, (0 * _metre,), (_rest,)))
        .let(moves, falls, drags(strength))
    )

    # The speed at which drag holds back as hard as gravity pulls: m g over the
    # strength.
    limit = mass_ * _g / strength
    speed = -falling.after(_second).drop.velocity[0]

    # Here T is half a second, so after one second the speed is 1 - e^-2 of that
    # limit.
    return abs(speed / limit - (1 - exp(-2))) < exact("1e-9")


@theorem
def what_drag_has_slowed_cannot_be_followed_back():
    """Drag turns motion into heat, so a world with drag refuses to run
    backwards.
    """
    sliding = (world().add("ball", body(quantity("1 kg"), (0 * _metre,), (_rest,))).let(moves)).let(
        drags(quantity("1 kg/s"))
    )
    try:
        sliding.before(quantity("1 ms"))
    except ChemError:
        return True
    return False


@theorem
def a_stream_takes_a_body_along():
    """In wind, drag ends at the speed of the wind and not at rest."""
    wind = quantity("3 m/s")
    blown = (
        world(quantity("5 ms"))
        .add("leaf", body(quantity("1 g"), (0 * _metre,), (_rest,)))
        .let(moves, drags(quantity("10 g/s"), lambda world_, place: (wind,)))
    )

    # T is a tenth of a second here, so after a second the leaf has 1 - e^-10 of
    # the wind's speed.
    speed = blown.after(_second).leaf.velocity[0]
    return abs(speed / wind - (1 - exp(-10))) < exact("1e-9")
