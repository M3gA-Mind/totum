"""A ball that bounces for ever travels a finite way: a claim about every bounce, not some.

Dropped from `top`, the ball rises after each bounce to a share `r` of the height before, with `r`
between 0 and 1. For a ball whose floor gives back a share `e` of its speed, `r` is `e^2`. It
bounces without end, and yet the way it goes, down and up, is never more than
`top (1 + r) / (1 - r)`. This is the sum of a geometric series, shown here by induction for every
number of bounces, and checked by the second checker. Nothing is assumed at any step.

The proof is in three inductions. The first shows that the next rise is never below the floor. The
second keeps a budget: the way so far and what is left to go add up to the sum. The third, the
claim itself, would not hold up one bounce by itself, and rests on the two others.
"""

# Unknown numbers, so each theorem holds for every one of them. The ball is
# dropped from `top`, which is above 0.
_top = unknown("top", "m", above=0)
_r = unknown("r")  # The share of its height that the ball rises to after a bounce.
_rise = unknown("h", "m")  # How high the ball rises after the next bounce.
_way = unknown("way", "m")  # How far it went so far, down and up.

# One bounce: the way grows by the rise, up and down, and the next rise is r
# times this one. After the drop, it went `top` and will rise to r top.
_bounce = [(_rise, _r * _rise), (_way, _way + 2 * _rise)]
_dropped = [(_rise, _r * _top), (_way, _top)]


@theorem
def the_next_rise_is_never_below_the_floor():
    """After any number of bounces the next rise is at least 0, as a share of a height is."""
    # r is a share: from 0 up to, but not including, 1.
    with given(_r >= 0, _r < 1):
        return repeats(_bounce, start=_dropped, keeps=[_rise >= 0])


@theorem
def the_way_and_what_is_left_add_up_to_the_sum():
    """After any number of bounces, the way so far and what is left to go add up to the sum.

    What is left is `2 h / (1 - r)`: the next rise, down and up, and all after it. Times `1 - r`,
    the sum is `(1 - r) way + 2 h`. It is `top (1 + r)` at the drop, and a bounce adds `2 h (1 - r)`
    to the first part and takes as much from the second.
    """
    with given(_r >= 0, _r < 1):
        return repeats(
            _bounce, start=_dropped, keeps=[(1 - _r) * _way + 2 * _rise == _top * (1 + _r)]
        )


@theorem
def the_way_never_goes_past_the_sum_of_the_series():
    """After any number of bounces the way so far is at most `top (1 + r) / (1 - r)`.

    It is that sum less what is left to go, by the theorem before, and what is left is never below
    0, by the first. The claim is written times `1 - r`, which is above 0. It does not hold up the
    next bounce by itself, so it rests on the two invariants, at the bounce before and after.
    """
    with given(_r >= 0, _r < 1):
        return repeats(
            _bounce,
            start=_dropped,
            keeps=[(1 - _r) * _way <= _top * (1 + _r)],
            using=[
                the_next_rise_is_never_below_the_floor,
                the_way_and_what_is_left_add_up_to_the_sum,
            ],
        )


# Prints:
#
#     Dropped from 16 m, rising to 1/4 of each height:
#     after 1 bounce it went 24 m
#     after 2 bounces it went 26 m
#     after 3 bounces it went 53/2 m
#     after 4 bounces it went 213/8 m
#     never more than 80/3 m
@main
def add_up_the_bounces():
    """Follow a ball for four bounces, and print the bound it never passes."""
    top, share = exact("16"), exact("1/4")
    print(f"Dropped from {top} m, rising to {share} of each height:")

    # After the drop: the ball went `top`, and will rise to a quarter of it.
    rise, way = share * top, top
    for bounce in range(1, 5):
        way, rise = way + 2 * rise, share * rise
        print(f"after {bounce} bounce{'s' if bounce > 1 else ''} it went {way} m")

    # The sum that the theorems prove: top (1 + r) / (1 - r).
    print(f"never more than {top * (1 + share) / (1 - share)} m")
