"""A puck slides on ice that nobody has measured. Its speed settles, whatever the ice is like.

Ice slows a puck down at `d v`, where the drag `d` may be another number at each place, and is never
below zero. So there is no formula for the speed, and none is needed: the speed never rises and
never goes below zero, so there is one number `w` that it comes as near to as you like. Whether `w`
is zero is up to the ice. If it is not, the puck gets past every mark, however far.
"""

# Where the puck is and how fast it goes. The drag `d` of the ice changes along
# the way at `d'`, which may be anything.
_place, _speed = unknown("x", "m"), unknown("v", "m/s")
_drag, _roughening = unknown("d", "s^-1"), unknown("d'", "s^-2")

# The place grows at the speed, and the speed falls at `d v`.
_slide = [(_place, _speed), (_speed, -_drag * _speed), (_drag, _roughening)]

# The speed `w` where it settles, a margin `e` around it, a mark on the ice, and
# a speed of zero.
_last, _margin = unknown("w", "m/s"), unknown("e", "m/s", above=0)
_mark = unknown("mark", "m")
_still = quantity("0 m/s")


@theorem
def it_never_turns_back():
    """The speed shrinks in proportion to itself, so it never reaches zero."""
    return lasts(_slide, always=[_speed > _still], throughout=[_drag >= 0 * _drag])


@theorem
def a_speed_that_only_falls_settles():
    """`settles` shows that the speed never rises and has a floor. So it settles at some `w`."""
    return settles(
        _speed,
        _slide,
        at=_last,
        within=_margin,
        never_below=_still,
        throughout=[_speed >= _still, _drag >= 0 * _drag],
    )


@theorem
def the_speed_of_a_puck_settles():
    """For each margin `e` there is a moment from which on the speed is from `w` to `w + e`.

    Nothing says when that is, as it depends on the ice, and nothing says that `w` is above zero.
    """
    return joined(
        [it_never_turns_back, a_speed_that_only_falls_settles],
        _slide,
        start=[_speed > _still],
        throughout=[_drag >= 0 * _drag],
        always=[_speed >= _last, _speed < _last + _margin, _last >= _still],
    )


@theorem
def a_fast_one_passes_the_mark():
    """What goes at `w` or faster, with `w` above zero, passes any mark."""
    with given(_last > _still):
        return happens(
            _place >= _mark,
            _slide,
            counts_down=_mark - _place,
            by=_last,
            throughout=[_speed >= _last],
        )


@theorem
def if_its_speed_does_not_settle_at_zero_it_passes_every_mark():
    """Here `w` is not any number: it is where the speed of this puck settles."""
    with given(_last > _still):
        return joined(
            [the_speed_of_a_puck_settles, a_fast_one_passes_the_mark],
            _slide,
            start=[_speed > _still],
            throughout=[_drag >= 0 * _drag],
            once=[_place >= _mark],
        )


# Time in seconds, for the example of such ice below.
_time = unknown("t", above=0)


def _smoother_ice(t):
    """The drag after `t` seconds, per second, on ice that gets smoother along the way."""
    return 1 / ((1 + t) * (2 + t))


def _speed_there(t):
    """The speed after `t` seconds, in m/s, of a puck that starts at 2 m/s."""
    return 1 + 1 / (1 + t)


@theorem
def that_is_how_a_puck_moves_there():
    """In the example below, the speed falls at the drag times the speed."""
    return change(_speed_there(_time), [(_time, 1)]) == -_smoother_ice(_time) * _speed_there(_time)


# Prints:
#
#     on ice that gets smoother, from 2 m/s, the speed settles at 1 m/s:
#     within 1/10 m/s of it after 9 s
#     within 1/100 m/s of it after 99 s
#     within 1/1000 m/s of it after 999 s
@main
def come_near_the_last_speed():
    """The smaller the margin, the later the moment. The speed is never 1 m/s itself."""
    print("on ice that gets smoother, from 2 m/s, the speed settles at 1 m/s:")
    for margin in [1 / 10, 1 / 100, 1 / 1000]:
        # Count whole seconds until the speed is within the margin of 1 m/s.
        seconds = 0
        while _speed_there(seconds) > 1 + margin:
            seconds += 1
        print(f"within {margin} m/s of it after {seconds} s")
