"""Space and time without gravity (Einstein's special relativity).

A separation between two events is a pair: the time between them, and the distance along one
line. Everything here is as seen from frames that move steadily along that line.
"""

from totum import *

_c = use("constants").speed_of_light


def gamma(speed):
    """How strongly motion stretches time: 1 at rest, and without limit near light speed."""
    if not abs(speed) < _c:
        raise ChemError(f"nothing with mass moves at {speed}: that is not below light speed")
    return 1 / sqrt(1 - (speed / _c) ** 2)


def seen_from(separation, speed):
    """The same two events, seen from a frame moving at `speed` (the Lorentz transformation)."""
    time, distance = separation
    stretch = gamma(speed)
    return (
        stretch * (time - speed * distance / _c**2),
        stretch * (distance - speed * time),
    )


def interval(separation):
    """The squared interval: positive if light could get from one event to the other in time."""
    time, distance = separation
    return (_c * time) ** 2 - distance**2


def add_speeds(first, second):
    """The speed of something moving at `first` inside a frame that moves at `second`."""
    return (first + second) / (1 + first * second / _c**2)


@law
def interval_is_the_same_in_every_frame(separation, speed):
    """Moving observers disagree about time and distance, but not about the interval."""
    return agrees(interval(separation), interval(seen_from(separation, speed)))


@law
def time_dilation(elsewhere, own, speed):
    """A clock moving past at `speed` shows less time (`own`) than the clocks it passes."""
    return agrees(elsewhere, gamma(speed) * own)


@law
def length_contraction(moving, at_rest, speed):
    """An object moving at `speed` is shorter along its motion than when it is at rest."""
    return agrees(moving, at_rest / gamma(speed))


_three_fifths = _c * exact("3/5")


@theorem
def at_three_fifths_of_light_speed_time_stretches_by_a_quarter():
    return gamma(_three_fifths) == exact("5/4") and time_dilation(
        quantity("5 s"), quantity("4 s"), _three_fifths
    )


@theorem
def the_interval_survives_a_change_of_frame():
    separation = (quantity("1 us"), quantity("100 m"))
    return interval_is_the_same_in_every_frame(separation, quantity("2e8 m/s"))


@theorem
def simultaneous_events_need_not_be_simultaneous_for_others():
    time, _ = seen_from((quantity("0 s"), quantity("1 km")), _three_fifths)
    return time < quantity("0 s")


@theorem
def light_has_the_same_speed_in_every_frame():
    return add_speeds(_c, _three_fifths) == _c


@theorem
def speeds_never_add_up_to_more_than_light():
    return add_speeds(_c / 2, _c / 2) == _c * exact("4/5")


@theorem
def a_moving_metre_is_shorter():
    return length_contraction(quantity("0.8 m"), quantity("1 m"), _three_fifths)
