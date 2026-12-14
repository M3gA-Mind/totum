"""Facts about motion that hold for every mass, distance, and speed.

The numbers below are unknown, so each theorem is a proof and not a test of some cases. The gravity
is that of the library, which knows nothing about energy or about escape.
"""

from totum import *

_raw = use("interacting_bodies")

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
    return sqrt(sum((a - b) ** 2 for a, b in zip(one.place, other.place, strict=True)))


@theorem
def three_bodies_keep_their_energy():
    """While no two meet, the energies of motion and of gravity always add up the same."""
    a, b, c = bodies = [_body(name) for name in "abc"]
    pairs = [(a, b), (a, c), (b, c)]
    pull = _raw.gravity(_strength)
    with given(*(_apart(one, other) > 0 for one, other in pairs)):
        rates = []
        for one in bodies:
            pulls = [pull(one, other) for other in bodies if other is not one]
            for place, speed, *forces in zip(one.place, one.velocity, *pulls, strict=True):
                rates += [(place, speed), (speed, sum(forces) / one.mass)]
        stored = sum(_strength * x.mass * y.mass / _apart(x, y) for x, y in pairs)
        return show(change(_raw.energy_of_motion(bodies) - stored, rates) == 0)


# One body goes straight up from a planet of any mass, fixed in its place.
_planet = unknown("M", "kg", above=0)
_start, _slowest = unknown("start", "m", above=0), unknown("w", "m/s", above=0)
_spare, _goal = unknown("c", "m^2 s^-2"), unknown("L", "m")


def _straight_up():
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
        return lasts(
            _straight_up(),
            always=[_speed > _slowest, _far > _start / 2],
            never_falls=[_far >= _start, _speed_to_spare() >= _spare],
        )


@theorem
def a_steady_climb_gets_to_any_height():
    """If it always goes up faster than w, it gets to any height L in the end."""
    with given(_far > 0):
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
    x = unknown("x")
    print("If x = 0, then x^2 > 0 fails:")
    try:
        show(x**2 > 0)
    except ChemError as error:
        print(error)
