"""Follow every orbit that starts in a box, with a bound on all that is rounded.

Most motions have no formula. That of three bodies has none, as a rule. They can be followed in
steps, but a simulation only says what is nearly true of one motion. Here each step has a bound on
its error, so what comes out is a theorem, for each of the starts that were named.
"""

from totum import *

# One body around a sun at 0, with G M = 1.
_x, _y, _across, _up = (unknown(name) for name in ("x", "y", "x'", "y'"))
_start = [_x == 1, _y == 0, _across == 0, _up >= exact("1.1"), _up <= exact("1.11")]


def _orbit():
    apart = sqrt(_x**2 + _y**2)
    return [(_x, _across), (_y, _up), (_across, -_x / apart**3), (_up, -_y / apart**3)]


# A spring that pulls with the cube of how far it is drawn out. By energy, x'^2 = 1 - x^4.
_place, _speed, _time = unknown("x"), unknown("v"), unknown("t")
_stiff = [(_place, _speed), (_speed, -2 * _place**3), (_time, 1)]
_drawn = [_place == 1, _speed == 0, _time == 0]

# Three equal bodies in a plane, on the figure of eight that Chris Moore found in 1993. The numbers
# for its start are from Chenciner and Montgomery (2000), after Simo. Body 2 starts in the middle.
_places = [(unknown(f"x{n}"), unknown(f"y{n}")) for n in range(3)]
_speeds = [(unknown(f"x{n}'"), unknown(f"y{n}'")) for n in range(3)]
_FAR = (exact("0.97000436"), exact("-0.24308753"))
_FAST = (exact("-0.93240737"), exact("-0.86473146"))


def _squared(i, j):
    return sum((a - b) ** 2 for a, b in zip(_places[i], _places[j], strict=True))


def _three_bodies():
    rates = []
    for i in range(3):
        for k in range(2):
            pulls = [
                (_places[j][k] - _places[i][k]) / sqrt(_squared(min(i, j), max(i, j))) ** 3
                for j in range(3)
                if j != i
            ]
            rates += [(_places[i][k], _speeds[i][k]), (_speeds[i][k], sum(pulls))]
    return rates


def _in_a_row():
    claims = []
    for k in range(2):
        claims += [_places[0][k] == _FAR[k], _places[1][k] == -_FAR[k], _places[2][k] == 0]
        claims += [_speeds[0][k] == -_FAST[k] / 2, _speeds[1][k] == -_FAST[k] / 2]
        claims += [_speeds[2][k] == _FAST[k]]
    return claims


@theorem
def each_orbit_gets_to_its_far_end():
    """By energy and spin, it is at v^2 / (2 - v^2) from the sun: from 1.5316 to 1.6047."""
    with given(_x**2 + _y**2 > 0):
        return reaches(
            _orbit(),
            start=_start,
            goal=[_y == 0, _x < -exact("1.53"), _x > -exact("1.61"), _up < 0],
            within=6,
            bends=4,
        )


@theorem
def three_bodies_in_a_row_become_a_triangle_with_two_equal_sides():
    """At first body 2 is in the middle of the others. Then 0 is as far from 1 as from 2."""
    one_side, other, short = _squared(0, 1), _squared(0, 2), _squared(1, 2)
    with given(one_side > 0, other > 0, short > 0):
        return reaches(
            _three_bodies(),
            start=_in_a_row(),
            goal=[one_side == other, one_side > exact("2.74"), short < exact("0.48")],
            within=1,
            digits=5,
            bends=1,
        )


# Prints:
#
#     It is let go at 1, and comes to 0 when:
#       - 6555143885709/5000000000000 + t >= 0
#       819392985719/625000000000 - t >= 0
#       10000000000013/10000000000000 + v >= 0
#       - 9999999999987/10000000000000 - v >= 0
@main
def a_stiff_spring():
    print("It is let go at 1, and comes to 0 when:")
    for claim in arrival(_stiff, start=_drawn, goal=_place == 0, within=2, of=[_time, _speed]):
        print(f"  {claim}")
