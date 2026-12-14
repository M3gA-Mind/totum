"""Find what never changes in a motion, and why something lasts, from the law alone.

The energy, the spin, and the direction of the long axis of an orbit took from Newton to Laplace to
be found. Each is a sum of products of a few parts, whose rate is zero. That is a question about
linear equations, so a program can answer it. What it finds is then proved like anything else.
"""

# The pull of the sun: the constant of gravity G times its mass M. Any value
# above zero will do.
_pull = unknown("G M", "m^3 s^-2", above=0)

# A planet in the plane of its orbit. The sun is at 0, and the x axis goes to this side of it.
_x, _y = unknown("x", "m", above=0), unknown("y", "m")
_across, _up = unknown("x'", "m/s"), unknown("y'", "m/s")
_apart = sqrt(_x**2 + _y**2)

# How fast each of x, y, x', y' changes. Gravity pulls towards the sun, and
# falls off as one over the distance squared (Newton).
_orbit = [
    (_x, _across),
    (_y, _up),
    (_across, -_pull * _x / _apart**3),
    (_up, -_pull * _y / _apart**3),
]

# What the formulas that are searched for may be made of, multiplied together.
_parts = [_x, _y, _across, _up, _pull, 1 / _apart]

# Something thrown straight up, from how far it is at first and how fast.
_far, _speed = unknown("R", "m", above=0), unknown("v", "m/s")
_far0, _speed0 = unknown("R0", "m", above=0), unknown("v0", "m/s")

# It moves out at v, and gravity slows it down.
_flight = [(_far, _speed), (_speed, -_pull / _far**2)]

# R0 and v0 are the names for what R and v are at the start.
_start = [(_far, _far0), (_speed, _speed0)]

# A speed that it should always stay above.
_least = unknown("w", "m/s", above=0)


@theorem
def four_things_never_change_on_an_orbit():
    """The spin, the energy, and both parts of what points along the long axis."""
    # `kept` searches for them, and `show` proves that the rate of each is zero.
    found = kept(_orbit, made_of=_parts)
    return len(found) == 4 and all(show(change(one, _orbit) == 0) for one in found)


@theorem
def fast_enough_is_for_ever():
    """With v0 > w and v0^2 - 2 G M / R0 > w^2 at the start, it always moves out at over w."""
    with given(_speed0 > _least, _speed0**2 - 2 * _pull / _far0 > _least**2):
        # `reasons` finds the claims that keep it true, and `lasts` proves that
        # it lasts with them.
        why = reasons(_flight, always=[_speed > _least], start=_start)
        return lasts(_flight, always=[_speed > _least], never_falls=why)


# Prints:
#
#     On an orbit, these never change:
#       x y' - y x'
#       (2 G M - x'^2 sqrt(x^2 + y^2) - y'^2 sqrt(x^2 + y^2)) / (sqrt(x^2 + y^2))
#       (G M x - x y'^2 sqrt(x^2 + y^2) + y x' y' sqrt(x^2 + y^2)) / (sqrt(x^2 + y^2))
#       (G M y + x x' y' sqrt(x^2 + y^2) - y x'^2 sqrt(x^2 + y^2)) / (sqrt(x^2 + y^2))
#     Straight up, this never changes:
#       (2 G M - R v^2) / (R)
#     and while it goes up, this never falls:
#       R
@main
def what_lasts():
    """Print what the search finds, on an orbit and thrown straight up."""
    print("On an orbit, these never change:")
    for one in kept(_orbit, made_of=_parts):
        print(f"  {one}")
    print("Straight up, this never changes:")
    for one in kept(_flight):
        print(f"  {one}")
    print("and while it goes up, this never falls:")
    for one in rising(_flight, during=[_speed > 0 * _speed]):
        print(f"  {one}")
