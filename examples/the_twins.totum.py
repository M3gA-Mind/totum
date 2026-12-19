"""Of two twins, the one who travels out and back comes home younger, for every speed.

Einstein's twins: one stays home, the other travels at a speed v to a star and back. For the one at
home the trip takes some time. The clock of the traveller shows that time divided by gamma, from
`spacetime`, and gamma is above 1 for every speed that is not zero. The turn at the star is what
makes the two different: only the traveller changes frame, so the case is not symmetric.
"""

_spacetime = use("spacetime")
_c = use("constants").speed_of_light


@theorem
def the_twin_who_travels_comes_back_younger():
    """For any speed between 0 and c and any trip, the traveller ages less than the one at home."""
    # The speed of the traveller, and how long the trip takes at home.
    speed, at_home = unknown("v", "m/s"), unknown("T", "s", above=0)
    with given(
        speed > 0,
        speed < _c,
        example=[speed == _c * exact("3/5"), at_home == quantity("10 s")],
    ):
        return show(at_home / _spacetime.gamma(speed) < at_home)


# Prints:
#
#     10 years at home, at 0.6 c: the traveller ages 8 years
@main
def bring_the_twin_home():
    """Print how much the traveller ages in ten years at home, at 3/5 of c."""
    years = 10 / _spacetime.gamma(_c * exact("3/5"))
    print(f"10 years at home, at 0.6 c: the traveller ages {years} years")
