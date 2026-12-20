"""Space and time without gravity (Einstein's special relativity).

A separation between two events is a pair: the time between them, and the distance along one
line. Everything here is as seen from frames that move steadily along that line.
"""

# The speed of light, c.
_c = use("constants").speed_of_light


def gamma(speed):
    """How strongly motion stretches time: 1 at rest, and without limit near light speed."""
    if not abs(speed) < _c:
        raise ChemError(f"nothing with mass moves at {speed}: that is not below light speed")
    return 1 / sqrt(1 - (speed / _c) ** 2)


def boost_range(beta, stretch):
    """The boost is subluminal, with its positive Lorentz factor."""
    return beta > -1, beta < 1, stretch > 0, stretch**2 * (1 - beta**2) == 1


def _boost_component(beta, stretch, time, along):
    """Transform the component along the boost, with time in units of length."""
    return stretch * (along - beta * time)


_boost = tuple(unknown(name) for name in ("beta", "stretch", "ct", "along", "seen_along"))


def _boost_range(beta, stretch, time, along, seen_along):
    """The boost is subluminal, with its positive Lorentz factor."""
    return boost_range(beta, stretch)


# https://www.fourmilab.ch/etexts/einstein/specrel/www/
@law(
    when=_boost_range,
    over=_boost,
    source="Einstein, On the Electrodynamics of Moving Bodies (1905), §3",
)
def lorentz_boost_component(beta, stretch, time, along, seen_along):
    """The component along an axial Lorentz boost changes by stretch * (along - beta * ct).

    The coordinates are expressed in a common length unit. The same rule transforms ct
    when the two input coordinates are interchanged. Transverse coordinates stay fixed.
    """
    return seen_along == _boost_component(beta, stretch, time, along)


def seen_from(separation, speed):
    """The same two events, seen from a frame moving at `speed` (the Lorentz transformation)."""
    time, distance = separation
    stretch = gamma(speed)
    beta = speed / _c
    return (
        _boost_component(beta, stretch, distance / _c, time),
        _boost_component(beta, stretch, _c * time, distance),
    )


def interval(separation):
    """The squared interval: positive if light could get from one event to the other in time."""
    time, distance = separation
    return (_c * time) ** 2 - distance**2


def add_speeds(first, second):
    """The speed of something moving at `first` inside a frame that moves at `second`."""
    return (first + second) / (1 + first * second / _c**2)


def _sublight(*case):
    """The frame speed is below light speed."""
    return abs(case[-1]) < _c


@law(
    always="Lorentz transformations preserve the interval for every permitted speed.",
    source=(
        "OpenStax University Physics Volume 3, §5.5, The Lorentz Transformation, the "
        "space-time interval"
    ),
)
def interval_is_the_same_in_every_frame(separation, speed):
    """Moving observers disagree about time and distance, but not about the interval."""
    return agrees(interval(separation), interval(seen_from(separation, speed)))


@law(when=_sublight, source="OpenStax University Physics Volume 3, §5.3, Time Dilation")
def time_dilation(elsewhere, own, speed):
    """A clock moving past at `speed` shows less time (`own`) than the clocks it passes."""
    return agrees(elsewhere, gamma(speed) * own)


@law(when=_sublight, source="OpenStax University Physics Volume 3, §5.4, Length Contraction")
def length_contraction(moving, at_rest, speed):
    """An object moving at `speed` is shorter along its motion than when it is at rest."""
    return agrees(moving, at_rest / gamma(speed))


# Three fifths of light speed, at which gamma is exactly 5/4.
_three_fifths = _c * exact("3/5")


@theorem
def the_axial_boost_changes_both_coordinates():
    """A unit displacement simultaneous in the first frame need not stay simultaneous."""
    beta, stretch = 3 / 5, 5 / 4
    return (
        lorentz_boost_component(beta, stretch, 0, 1, 5 / 4)
        and lorentz_boost_component(beta, stretch, 1, 0, -3 / 4)
        and not lorentz_boost_component.applies(1, stretch, 0, 1, 5 / 4)
    )


@theorem
def at_three_fifths_of_light_speed_time_stretches_by_a_quarter():
    """At 3/5 of light speed, gamma is exactly 5/4:
    a clock moving that fast shows 4 s in 5 s.
    """
    return gamma(_three_fifths) == exact("5/4") and time_dilation(
        quantity("5 s"), quantity("4 s"), _three_fifths
    )


@theorem
def the_interval_survives_a_change_of_frame():
    """Events 1 us and 100 m apart have the same
    interval for an observer moving at 2e8 m/s.
    """
    separation = (quantity("1 us"), quantity("100 m"))
    return interval_is_the_same_in_every_frame(separation, quantity("2e8 m/s"))


@theorem
def simultaneous_events_need_not_be_simultaneous_for_others():
    """Two events at once, 1 km apart, are not at
    once for an observer moving towards the second.

    For that observer the second event, the one ahead, happens first.
    """
    time, _ = seen_from((quantity("0 s"), quantity("1 km")), _three_fifths)
    return time < quantity("0 s")


@theorem
def light_has_the_same_speed_in_every_frame():
    """Light, seen from a frame moving at 3/5
    of its speed, still moves at exactly c.
    """
    return add_speeds(_c, _three_fifths) == _c


@theorem
def speeds_never_add_up_to_more_than_light():
    """Two speeds of half that of light add up to 4/5 of it, not to all."""
    return add_speeds(_c / 2, _c / 2) == _c * exact("4/5")


@theorem
def a_moving_metre_is_shorter():
    """A metre stick moving at 3/5 of light
    speed is 0.8 m long along its motion.
    """
    return length_contraction(quantity("0.8 m"), quantity("1 m"), _three_fifths)


@theorem
def time_dilation_and_length_contraction_stop_at_light_speed():
    """A frame at light speed is outside both clock and length laws."""
    return not time_dilation.applies(
        quantity("1 s"), quantity("1 s"), _c
    ) and not length_contraction.applies(quantity("1 m"), quantity("1 m"), _c)
