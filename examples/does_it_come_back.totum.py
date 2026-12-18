"""Throw a body straight up from a planet. Does it come back?

There is one method that says so for every start, and it needs no time: it compares two numbers.
This shows that the method always stops, and that what it says is true.

The distance from the centre is `r`, and the speed outwards is `v`. The planet pulls with
`g / r^2`, where `g` is its mass times the constant of gravity. The body starts at `r = a` with the
speed `u`. Any units that fit together will do.
"""

from fractions import Fraction

r, v = unknown("r"), unknown("v")
g, a, u = unknown("g"), unknown("a"), unknown("u")
# A mark that it may get past, and a place above both the mark and zero.
mark, far = unknown("N"), unknown("m")

turns = ending("it turns back", says(once=[v < 0]))
leaves = ending("it leaves for good", says(once=[r > mark], always=[r > mark], for_each=[mark]))


def planet():
    """How the distance and the speed change."""
    return [(r, v), (v, -g / r**2)]


def energy():
    """Twice the energy of each kilogram, now and at the start."""
    return v**2 - 2 * g / r, u**2 - 2 * g / a


@theorem
def it_stays_away_from_the_centre():
    """The pull has no value at the centre, so the motion ends before it gets there."""
    with given(r > 0):
        return lasts(planet(), always=[r > 0], using=[r != 0])


@theorem
def its_energy_is_kept():
    """Twice the energy of each kilogram never changes."""
    with given(r > 0, a > 0, g > 0):
        now, first = energy()
        return lasts(
            planet(), always=[], never_falls=[now >= first, now <= first], throughout=[r > 0]
        )


@theorem
def a_slow_one_turns_back():
    """Below the speed to escape it never gets above 2 g a / (2 g - a u^2), so it is pulled back."""
    with given(r > 0, a > 0, g > 0, a * u**2 < 2 * g):
        now, first = energy()
        top = 2 * g * a / (2 * g - a * u**2)
        return happens(
            v < 0, planet(), counts_down=v, by=g / top**2, throughout=[r > 0, now == first]
        )


@theorem
def a_fast_one_keeps_going_up():
    """At the speed to escape or above, its speed never gets to zero."""
    with given(r > 0, a > 0, g > 0, a * u**2 >= 2 * g):
        now, first = energy()
        return lasts(planet(), always=[v > 0], never_falls=[now >= first], throughout=[r > 0])


@theorem
def a_fast_one_gets_past_every_mark():
    """Up to a place m its speed is at least sqrt(2 g / m), so it gets past a mark below that."""
    with given(r > 0, a > 0, g > 0, a * u**2 >= 2 * g, far > mark, far > 0):
        now, first = energy()
        return happens(
            r > mark,
            planet(),
            counts_down=far - r,
            by=sqrt(2 * g / far),
            throughout=[r > 0, v > 0, now >= first],
            example=[r == 1, v == 2, g == 1, a == 1, u == 2, mark == 2, far == 3],
        )


@theorem
def it_never_falls_back_below_a_mark():
    """Going outwards, it stays past each mark that it is past."""
    with given(r > 0):
        return lasts(planet(), always=[r > mark], throughout=[r > 0, v > 0])


@theorem
def one_method_tells_whether_it_comes_back():
    """Compare the square of the speed with that of the speed to escape."""
    above = mark**2 + a + 1
    up = [
        it_stays_away_from_the_centre,
        a_fast_one_keeps_going_up,
        a_fast_one_gets_past_every_mark.where([(far, above)]),
        it_never_falls_back_below_a_mark,
    ]
    with given(r > 0, g > 0, a > 0):
        return tells(
            planet(),
            start=[r == a, v == u],
            endings=[turns, leaves],
            method=asks(
                u < 0,
                answers(turns),
                asks(
                    a * u**2 < 2 * g,
                    answers(
                        turns,
                        [it_stays_away_from_the_centre, its_energy_is_kept, a_slow_one_turns_back],
                    ),
                    answers(leaves, up),
                ),
            ),
            example=[r == 1, v == 2, g == 1, a == 1, u == 2],
        )


def it_says(g, a, u):
    """What the method says for one start, worked out with exact numbers."""
    if u < 0 or a * u**2 < 2 * g:
        return "it turns back"
    return "it leaves for good"


# Prints:
#
#     From a = 1 with g = 1:
#       thrown up at 1: it turns back
#       thrown up at 7/5: it turns back
#       thrown up at 17/12: it leaves for good
#     From a = 2 with g = 1, at just the speed to escape, 1: it leaves for good
@main
def ask_the_method():
    """Ask the method about four starts."""
    print("From a = 1 with g = 1:")
    for up in (1, Fraction(7, 5), Fraction(17, 12)):
        print(f"  thrown up at {up}: {it_says(1, 1, up)}")
    print(f"From a = 2 with g = 1, at just the speed to escape, 1: {it_says(1, 2, 1)}")
