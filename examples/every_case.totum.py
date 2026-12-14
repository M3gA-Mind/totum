"""Facts about motion that hold for every mass, distance, and speed.

The numbers below are unknown, so each theorem is a proof and not a test of some cases. The gravity
is that of the library, which knows nothing about energy or about escape.
"""

# Bodies and their gravity, from the library.
_raw = use("interacting_bodies")

# The strength of gravity G, a distance R, and a speed v. They are unknown, so
# every value counts.
_strength = unknown("G", "m^3 kg^-1 s^-2", above=0)
_far, _speed = unknown("R", "m"), unknown("v", "m/s")


def _body(name):
    """Something with any mass, at any place in space, with any speed."""
    return _raw.body(
        unknown(f"m{name}", "kg", above=0),
        [unknown(f"{way}{name}", "m") for way in "xyz"],
        [unknown(f"{way}{name}'", "m/s") for way in "xyz"],
    )


def _apart(one, other):
    """The distance between two bodies, by Pythagoras in three directions."""
    return sqrt(sum((a - b) ** 2 for a, b in zip(one.place, other.place, strict=True)))


@theorem
def three_bodies_keep_their_energy():
    """While no two meet, the energies of motion and of gravity always add up the same."""
    a, b, c = bodies = [_body(name) for name in "abc"]
    pairs = [(a, b), (a, c), (b, c)]
    pull = _raw.gravity(_strength)

    # No two bodies are in one place, so no distance is 0.
    with given(*(_apart(one, other) > 0 for one, other in pairs)):
        # How each place and speed changes: a place by its speed, and a speed by
        # the forces on the body over its mass.
        rates = []
        for one in bodies:
            pulls = [pull(one, other) for other in bodies if other is not one]
            for place, speed, *forces in zip(one.place, one.velocity, *pulls, strict=True):
                rates += [(place, speed), (speed, sum(forces) / one.mass)]

        # Gravity stores -G m m / r for each pair. The total, motion plus
        # gravity, does not change.
        stored = sum(_strength * x.mass * y.mass / _apart(x, y) for x, y in pairs)
        return show(change(_raw.energy_of_motion(bodies) - stored, rates) == 0)


# One body goes straight up from a planet of any mass, fixed in its place.
_planet = unknown("M", "kg", above=0)

# Where it starts, a speed w, what v^2 has to spare, c, and a height L.
_start, _slowest = unknown("start", "m", above=0), unknown("w", "m/s", above=0)
_spare, _goal = unknown("c", "m^2 s^-2"), unknown("L", "m")


def _straight_up():
    """How the distance and speed change: it rises, and the planet slows it."""
    return [(_far, _speed), (_speed, -_strength * _planet / _far**2)]


def _speed_to_spare():
    """The square of the speed, less that of the escape speed here."""
    return _speed**2 - 2 * _strength * _planet / _far


@theorem
def faster_than_escape_speed_is_for_ever():
    """It starts at any distance, with v^2 above 2 G M / R.

    What v^2 has to spare is at least c, so the speed never falls to any w with w^2 below c.
    """
    with given(_spare > _slowest**2, _far > 0):
        # The speed stays above w, as the distance and the spare never fall.
        return lasts(
            _straight_up(),
            always=[_speed > _slowest, _far > _start / 2],
            never_falls=[_far >= _start, _speed_to_spare() >= _spare],
        )


@theorem
def a_steady_climb_gets_to_any_height():
    """If it always goes up faster than w, it gets to any height L in the end."""
    with given(_far > 0):
        # What is left to climb, L - R, falls by at least w each second.
        return happens(
            _far >= _goal,
            _straight_up(),
            counts_down=_goal - _far,
            by=_slowest,
            throughout=[_speed > _slowest],
        )


@theorem
def faster_than_escape_speed_gets_to_any_height():
    """The two theorems above, put together. What the second assumes is what the first showed."""
    with given(_spare > _slowest**2, _far > 0):
        # The first keeps the speed above w, which is all the second needs.
        return joined(
            [faster_than_escape_speed_is_for_ever, a_steady_climb_gets_to_any_height],
            _straight_up(),
            once=[_far >= _goal],
            always=[_speed > _slowest],
            start=[_speed > _slowest, _far >= _start, _speed_to_spare() >= _spare],
        )


# Prints:
#
#     If x = 0, then x^2 > 0 fails:
#     'x^2 > 0' does not hold in every case: it fails for x = 0
@main
def say_where_a_claim_fails():
    """Show a claim that fails for one x, and print where it fails."""
    x = unknown("x")
    print("If x = 0, then x^2 > 0 fails:")
    try:
        # `show` finds a case that breaks the claim, and names it in its error.
        show(x**2 > 0)
    except ChemError as error:
        print(error)
