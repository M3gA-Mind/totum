"""A stiff spring goes round for ever, and each turn takes the same time.

A spring that pulls back with the cube of how far it is drawn out has no formula for where it is.
A simulation shows it swinging, and says nothing of the thousandth swing: each step has a small
error, and they add up. Here nothing is followed for long. One swing is followed with a bound on
each error, what the spring keeps says that it is then exactly where it began, and from there the
same swing comes again.
"""

# How far the spring is drawn out, how fast it moves, and a clock.
_place, _speed, _time = unknown("x"), unknown("v"), unknown("t")

# Where it is let go. It never changes.
_first = unknown("x0")

# The spring pulls back with twice the cube of how far it is drawn out. The clock runs at 1.
_stiff = [(_place, _speed), (_speed, -2 * _place**3), (_time, 1)]

# It is let go at rest, drawn out by 1 to 1.01, with the clock at 0.
_let_go = [_place == _first, _speed == 0, _time == 0]
_drawn_out = [_first >= 1, _first <= exact("1.01")]


@theorem
def a_stiff_spring_keeps_its_energy():
    """v^2 + x^4 stays what it was when the spring was let go."""
    energy = _speed**2 + _place**4
    return lasts(
        _stiff,
        always=[],
        never_falls=[energy >= _first**4, _first**4 >= energy],
        example=[_place == 1, _speed == 0, _first == 1, _time == 0],
    )


@theorem
def it_is_at_rest_on_the_same_side_again():
    """It is at rest again, drawn out to the side it began on, after 5.19 to 5.25 units of time."""
    # `reaches` follows every motion of the box until its speed is zero on that side again. It
    # does not say that the spring is then where it began: only that it is near.
    with given(*_drawn_out):
        return reaches(
            _stiff,
            start=_let_go,
            goal=[_speed == 0, _place > 0, _time > exact("5.19"), _time < exact("5.25")],
            within=6,
        )


@theorem
def it_is_back_where_it_began():
    """At that moment it is exactly where it was let go."""
    # At rest, the energy is x^4. It is x0^4 still, and x is above zero, so x is x0.
    with given(*_drawn_out):
        return joined(
            [a_stiff_spring_keeps_its_energy, it_is_at_rest_on_the_same_side_again],
            _stiff,
            once=[_place == _first, _speed == 0, _time > 0],
            start=_let_go,
        )


@theorem
def a_stiff_spring_goes_round_for_ever():
    """From then on it is at each moment where it was one turn before, and it never stops."""
    return comes_back(it_is_back_where_it_began, _stiff, clock=_time)


# Prints:
#
#     Let go at 1, the spring is first at rest again, on the other side, where:
#       - 2622057554277/1000000000000 + t >= 0
#       655514388577/250000000000 - t >= 0
#       5000000000027/5000000000000 + x >= 0
#       - 1999999999989/2000000000000 - x >= 0
@main
def half_a_turn():
    """Print when the spring is first at rest again, and where, for a start at 1."""
    print("Let go at 1, the spring is first at rest again, on the other side, where:")
    start = [_place == 1, _speed == 0, _time == 0]
    for claim in arrival(_stiff, start=start, goal=_speed == 0, within=3, of=[_time, _place]):
        print(f"  {claim}")
