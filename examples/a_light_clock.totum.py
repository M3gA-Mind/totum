"""A clock of light on a moving train ticks slower, by exactly gamma, for every speed.

Einstein's light clock: light bounces between two mirrors a height H apart, so one tick takes
2 H / c on the train. Seen from the platform the train moves on while the light goes up, so the
light runs the long side of a right triangle. Light has the same speed c on the platform too, and
Pythagoras then fixes the tick there. That tick is gamma times longer, with gamma from `spacetime`,
for every speed and every height: time dilation follows from the constant speed of light.
"""

_spacetime = use("spacetime")
_c = use("constants").speed_of_light


@theorem
def a_light_clock_on_a_train_ticks_slower():
    """One tick takes gamma times 2 H / c, seen from the platform."""
    # The speed of the train, the height of the clock, and one tick seen from the platform.
    train = unknown("v", "m/s")
    height, tick = unknown("H", "m", above=0), unknown("T", "s", above=0)
    with given(
        train < _c,
        train > -_c,
        # Half a tick: light goes c T / 2 along the slant, which is the height up and v T / 2 along.
        (_c * tick / 2) ** 2 == height**2 + (train * tick / 2) ** 2,
        example=[
            train == _c * exact("3/5"),
            height == quantity("2 m"),
            tick == quantity("5 m") / _c,
        ],
    ):
        return show(tick == _spacetime.gamma(train) * (2 * height / _c))


# Prints:
#
#     a clock that ticks 4 times on a train at 0.6 c ticks 5 times on the platform's time
@main
def count_the_ticks():
    """Print how many platform ticks pass while the clock ticks 4 times at 3/5 of c."""
    print(
        f"a clock that ticks 4 times on a train at 0.6 c ticks "
        f"{4 * _spacetime.gamma(_c * exact('3/5'))} times on the platform's time"
    )
