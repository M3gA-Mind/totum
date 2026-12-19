"""Lightning strikes both ends of a platform at once, but not at once for a passing train.

Einstein's train and lightning: two strikes a distance L apart happen at the same time for someone
on the platform. Seen from a train moving towards the second strike, the Lorentz transformation of
`spacetime` puts that strike first. This holds for every speed of the train and every L, and so
"at the same time" depends on who is looking. What all agree on is the interval, c^2 t^2 - x^2,
which is shown here for every two events and every speed.
"""

_spacetime = use("spacetime")
_c = use("constants").speed_of_light


@theorem
def strikes_at_once_on_the_platform_are_not_at_once_on_the_train():
    """For a train moving towards it at any speed, the strike ahead comes first."""
    # The speed of the train, and the length of the platform.
    train, length = unknown("v", "m/s"), unknown("L", "m", above=0)
    with given(
        train > 0,
        train < _c,
        example=[train == _c * exact("3/5"), length == quantity("1 km")],
    ):
        # The second strike, at the same moment as the first and a platform away.
        time, _ = _spacetime.seen_from((quantity("0 s"), length), train)
        return show(time < quantity("0 s"))


@theorem
def everyone_agrees_on_the_interval():
    """For any two events and any speed below c, the interval is the same seen from the train."""
    # The time and the distance between the events, and the speed of the train.
    time, distance = unknown("t", "s"), unknown("x", "m")
    train = unknown("v", "m/s")
    with given(
        train < _c,
        train > -_c,
        example=[train == _c * exact("3/5"), time == quantity("1 s"), distance == quantity("1 m")],
    ):
        separation = (time, distance)
        moved = _spacetime.seen_from(separation, train)
        return show(_spacetime.interval(moved) == _spacetime.interval(separation))


# Prints:
#
#     platform 1 km, train at 0.6 c: the far strike comes 2.502 microseconds earlier
@main
def watch_the_strikes():
    """Print how much earlier the far strike comes for a train at 3/5 of c."""
    time, _ = _spacetime.seen_from((quantity("0 s"), quantity("1 km")), _c * exact("3/5"))
    earlier = float(-time.value * 10**6)
    print(f"platform 1 km, train at 0.6 c: the far strike comes {earlier:.3f} microseconds earlier")
