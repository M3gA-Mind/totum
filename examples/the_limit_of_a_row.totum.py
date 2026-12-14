"""What is within `first / 2^n` of a number for each n is that number: a claim about every n.

A way to find what a motion does, such as `x' = x`, is to follow it in steps of `1 / 2^n` (Euler's
polygons) and to take n larger and larger. Two numbers that are always within `first / 2^n` of
each other, for each n, are the same number. That is true as `2^n` passes every number. Here that
last step is not left to the reader. `for_each_n` shows a claim from what is true for each n and
from one n that is large enough, and the second checker checks that step again.

The first theorem is the plainest case, and the second is the step that a limit needs: if `one` is
within `2 p` of `other` for each n, and `p` is `first / 2^n`, then `one` is at most `other`. Here
`p` is another number for each n, so it is named in `varying`. Nothing is assumed of `first`
other than that it is above 0.
"""

_gap = unknown("G")  # A number that is at most c / 2^n, for each n.

# The bound `c` that `G 2^n` stays under, the same for each n.
_cap = unknown("c")
_count = unknown("2^n", above=0)  # `2^n`, for n = 0, 1, 2, ...

# Two numbers that may be the same, and the first margin, at n = 0.
_one, _other = unknown("one"), unknown("other")
_first = unknown("first", above=0)
_room = unknown("p")  # `first / 2^n`, for each n.


@theorem
def what_is_below_each_margin_is_not_above_zero():
    """If G 2^n <= c for each n, then G <= 0.

    If G were above 0, take an n with `2^n G >= 2 c`. Then `2 c <= G 2^n <= c`, so c is at most 0,
    and `G 2^n` is at most 0 with G and `2^n` above 0. That is not so, and it is the only case
    that needs an n. Otherwise G is at most 0, as the claim says.
    """
    if _gap > 0:
        return for_each_n(
            _count,
            _gap <= 0,
            each=[_gap * _count <= _cap],
            large=[_gap * _count - 2 * _cap >= 0],
        )
    return show(_gap <= 0)


@theorem
def a_number_within_each_step_of_another_is_not_above_it():
    """If `one - other <= 2 p` and `p 2^n = first` for each n, then `one <= other`.

    If `one - other` were above 0, take an n with `2^n (one - other) >= 4 first`. But
    `2^n (one - other) <= 2 p 2^n = 2 first`, and `first` is above 0. So it is not above 0.
    """
    gap = _one - _other
    if gap > 0:
        return for_each_n(
            _count,
            gap <= 0,
            each=[gap <= 2 * _room, _room * _count == _first],
            large=[gap * _count - 4 * _first >= 0],
            varying=[_room],
            using=[(2 * _room - gap) * _count >= 0],
        )
    return show(gap <= 0)


# Prints:
#
#     The polygons of x' = x from x = 1, in steps of 1 / 2^n, at time 1:
#     n = 0: 2, and the next is 1/4 above it, within 1
#     n = 1: 9/4, and the next is 49/256 above it, within 1/2
#     n = 2: 625/256, and the next is 2086721/16777216 above it, within 1/4
@main
def follow_the_polygons():
    """Follow `x' = x` to time 1 in finer and finer steps. Each polygon is near
    the next."""
    print("The polygons of x' = x from x = 1, in steps of 1 / 2^n, at time 1:")

    # With 2^n steps of 1 / 2^n each, every step multiplies x by `1 + 1 / 2^n`.
    polygon = [(1 + exact("1") / 2**n) ** (2**n) for n in range(4)]

    # How far each is from the next, beside the margin `1 / 2^n`. They close in
    # on one number, e.
    for n in range(3):
        gap, room = polygon[n + 1] - polygon[n], exact("1") / 2**n
        print(f"n = {n}: {polygon[n]}, and the next is {gap} above it, within {room}")
