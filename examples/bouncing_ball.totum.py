"""A ball that bounces: what stays true through every flight and every bounce.

Nobody has one formula for where the ball is after any number of bounces. Its motion is a row of
flights, and a bounce joins each flight to the next. The theorems hold for every height, every
strength of gravity, and every floor that gives back no more speed than it got.
"""

# Any height and speed, any pull of gravity above zero, and the top of the fall.
_height, _speed = unknown("x", "m"), unknown("v", "m/s")
_pull = unknown("g", "m/s^2", above=0)
_top = unknown("top", "m")
_share = unknown("e")  # The share of its speed that the floor gives back.

# In flight, the height changes at the speed, and the speed falls at `g`.
_flight = [(_height, _speed), (_speed, -_pull)]

# The ball is never below the floor.
_floor = [_height >= 0]

# At the floor the speed turns round, and only the share `e` of it is kept.
_bounce = event([(_speed, -_share * _speed)], when=[_height == 0])

# Twice the energy of each kilogram, which is that of a ball at rest at the top, or less.
_no_more_energy = _speed**2 + 2 * _pull * _height <= 2 * _pull * _top


@theorem
def a_ball_never_rises_above_where_it_was_dropped():
    """Dropped from rest at `top`, the ball is never above it, after any number of bounces.

    At the start `v` is 0 and `x` is `top`, so `v^2 + 2 g x` is `2 g top`. A flight keeps that sum
    the same. A bounce turns the speed round and keeps a share `e` of it, between 0 and 1, so the
    sum does not grow. And where the sum is at most `2 g top`, the height is at most `top`.

    That the ball is never below the floor is assumed, and not shown.
    """
    with given(_share >= 0, _share <= 1):
        return lasts(
            _flight,
            always=[],
            never_falls=[_no_more_energy],
            throughout=_floor,
            events=[_bounce],
            so=[_height <= _top],
        )


@theorem
def a_ball_on_a_perfect_floor_keeps_its_energy():
    """If the floor gives back all of the speed, `v^2 + 2 g x` is the same after every bounce."""
    same = _speed**2 + 2 * _pull * _height
    turn = event([(_speed, -_speed)], when=[_height == 0])
    return lasts(
        _flight,
        always=[],
        never_falls=[same >= 2 * _pull * _top, same <= 2 * _pull * _top],
        throughout=_floor,
        events=[turn],
    )


# Prints:
#
#     A ball dropped from 16 m, on a floor that gives back half of its speed:
#     after bounce 1 it rises to 4 m
#     after bounce 2 it rises to 1 m
#     after bounce 3 it rises to 0.25 m
@main
def follow_one_ball():
    """Three bounces of one ball, in a gravity weaker than the Earth's."""
    pull, top, share = quantity("2 m/s^2"), quantity("16 m"), exact("1/2")
    print(f"A ball dropped from {top}, on a floor that gives back half of its speed:")
    peak = top
    for bounce in range(1, 4):
        speed_squared = 2 * pull * peak  # What it has on the floor, from the height it fell.

        # It leaves the floor with the share `e` of that speed, so with `e^2` of
        # the energy, and climbs until that is used up.
        peak = share**2 * speed_squared / (2 * pull)
        print(f"after bounce {bounce} it rises to {peak}")
