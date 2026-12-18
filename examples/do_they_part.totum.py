"""Two bodies pull on each other. Do they stay together, or do they part for good?

There is one method that says so for every exact start. It compares two numbers, and follows
nothing. This shows that it always stops, and that what it says is true.

Two bodies move in one plane. There the way from one to the other is `(x, y)`, and it changes at
`(p, q)`. With `m` the constant of gravity times both masses together, it is pulled back with
`m / r^2`, where `r` is the distance. If they run into each other, the motion ends there. Bodies
that start along one line may do so. Of those, "they part for good" says only what holds until then.

All that is hard is shown first for three numbers: the distance, how fast it grows, and the speed.
Then formulas of `(x, y)` and `(p, q)` are put in for them. Takes about 20 seconds.
"""

from fractions import Fraction

# --- Three numbers that say how far they are, and how that changes. ---

# The distance r, r times how fast that grows, w, and the square of the speed, k.
r, w, k = unknown("r"), unknown("w"), unknown("k")
m = unknown("m")
# Twice the energy at the start, a mark, and two numbers above it.
e, mark, big, much = unknown("e"), unknown("N"), unknown("M"), unknown("K")


def how_they_change():
    """The same for every plane and every direction."""
    return [(r, w / r), (w, k - m / r), (k, -2 * m * w / r**3)]


@theorem
def their_energy_is_kept():
    """Twice the energy is k - 2 m / r. Times r it has no division."""
    with given(r > 0):
        now = k - 2 * m / r
        return lasts(
            how_they_change(), always=[], never_falls=[now >= e, now <= e], throughout=[r > 0]
        )


@theorem
def they_go_out_faster_and_faster():
    """r w grows by at least m in each unit of time, so it gets past any number."""
    with given(r > 0, m > 0, e >= 0):
        return happens(
            r * w > much,
            how_they_change(),
            counts_down=much - r * w,
            by=m,
            throughout=[r > 0, k - 2 * m / r == e],
            example=[r == 1, w == 1, k == 2, m == 1, e == 0, much == 2],
        )


@theorem
def and_they_never_go_slower_than_that():
    """What only grows stays above a number."""
    with given(r > 0, m > 0, e >= 0):
        return lasts(
            how_they_change(),
            always=[r * w > much],
            throughout=[r > 0, k - 2 * m / r == e],
            example=[r == 1, w == 3, k == 2, m == 1, e == 0, much == 2],
        )


@theorem
def once_outwards_always_outwards():
    with given(r > 0, m > 0, e >= 0):
        return lasts(
            how_they_change(),
            always=[w > 0],
            throughout=[r > 0, k - 2 * m / r == e],
            example=[r == 1, w == 1, k == 2, m == 1, e == 0],
        )


@theorem
def and_past_a_mark_they_stay_past_it():
    with given(r > 0):
        return lasts(how_they_change(), always=[r > mark], throughout=[r > 0, w > 0])


# --- What follows for the numbers themselves. ---


@theorem
def the_energy_without_a_division():
    with (
        given(r > 0),
        given(k - 2 * m / r >= e, k - 2 * m / r <= e, example=[r == 1, k == 2, m == 1, e == 0]),
    ):
        return show(e * r >= k * r - 2 * m) and show(e * r <= k * r - 2 * m)


@theorem
def with_too_little_energy_they_stay_near():
    """k is not below 0, so 2 m / r is at least -e, and r at most 2 m over that."""
    with given(
        r > 0, k >= 0, e < 0, e * r >= k * r - 2 * m, example=[r == 1, m == 1, k == 1, e == -1]
    ):
        return show(r <= 2 * m / (-e), using=[r * k >= 0])


@theorem
def a_larger_one_is_farther():
    grows = e * r**4 + 2 * m * r**3 > e * big**4 + 2 * m * big**3
    with given(r > 0, big > 0, m > 0, e >= 0, grows):
        return show(r > big)


@theorem
def going_out_that_fast_they_are_far():
    """(r w)^2 is at most r^4 k, which is e r^4 + 2 m r^3."""
    case = [r == 4, m == 1, k == 3 / 2, e == 1, big == 1, w == 4, much == 4]
    with given(
        r > 0,
        m > 0,
        e >= 0,
        big > 0,
        w**2 <= r**2 * k,
        r * w > much,
        e * r >= k * r - 2 * m,
        much >= 1 + e * big**4 + 2 * m * big**3,
        example=case,
    ):
        return show(
            e * r**4 + 2 * m * r**3 > e * big**4 + 2 * m * big**3,
            using=[
                (r * w) ** 2 <= r**4 * k,
                r**4 * k <= e * r**4 + 2 * m * r**3,
                much >= 1,
                (r * w) ** 2 > much,
            ],
        )


@theorem
def and_outwards():
    with given(r > 0, much >= 0, r * w > much):
        return show(w > 0)


@theorem
def the_test_finds_energy_below_zero():
    """k < 2 m / r says the same as k^2 r^2 < 4 m^2, as both sides are above zero."""
    with given(r > 0, m > 0, k >= 0, k**2 * r**2 < 4 * m**2):
        return show(k - 2 * m / r < 0, using=[k * r < 2 * m])


@theorem
def and_energy_that_is_not():
    with given(r > 0, m > 0, k >= 0, k**2 * r**2 >= 4 * m**2):
        return show(k - 2 * m / r >= 0, using=[k * r >= 2 * m])


# --- The two ways it can go, for any three such numbers. ---


@theorem
def their_distance_never_gets_to_zero():
    """The rates have no value there, so the motion ends before."""
    with given(r > 0):
        return lasts(how_they_change(), always=[r > 0], using=[r != 0])


@theorem
def bound_they_stay_within_a_size():
    with given(r > 0, e < 0, m > 0):
        return joined(
            [
                their_distance_never_gets_to_zero,
                their_energy_is_kept,
                the_energy_without_a_division,
                with_too_little_energy_they_stay_near,
            ],
            how_they_change(),
            start=[r > 0, k - 2 * m / r == e],
            throughout=[k >= 0],
            always=[r <= 2 * m / (-e)],
            example=[r == 1, w == 0, k == 1, m == 1, e == -1],
        )


@theorem
def free_they_part_for_good():
    """For a mark N below M it waits until r w is above K, and K is above e M^4 + 2 m M^3."""
    case = [r == 1, w == 1, k == 2, m == 1, e == 0, mark == 1, big == 2, much == 20]
    with given(
        r > 0,
        e >= 0,
        m > 0,
        big > 0,
        big >= mark,
        much >= 1 + e * big**4 + 2 * m * big**3,
        much >= 0,
        example=case,
    ):
        return joined(
            [
                their_distance_never_gets_to_zero,
                their_energy_is_kept,
                the_energy_without_a_division,
                they_go_out_faster_and_faster,
                and_they_never_go_slower_than_that,
                going_out_that_fast_they_are_far,
                a_larger_one_is_farther,
                and_outwards,
                once_outwards_always_outwards,
                and_past_a_mark_they_stay_past_it,
            ],
            how_they_change(),
            start=[r > 0, k - 2 * m / r == e],
            throughout=[w**2 <= r**2 * k],
            once=[r > mark],
            always=[r > mark],
            example=case,
        )


# --- In the plane in which they move. ---

# The way from one to the other, (x, y), and how fast it changes, (p, q).
x, y, p, q = unknown("x"), unknown("y"), unknown("p"), unknown("q")
x0, y0, p0, q0 = unknown("x0"), unknown("y0"), unknown("p0"), unknown("q0")
# What the method keeps in mind: the squares of the distance and of the speed at the start.
far0, fast0 = unknown("D"), unknown("V")
size = unknown("R")

START = [x == x0, y == y0, p == p0, q == q0]
KEEPS = [far0 == x0**2 + y0**2, fast0 == p0**2 + q0**2, far0 > 0, fast0 >= 0]
CASE = [x == 1, y == 0, p == 0, q == 1, x0 == 1, y0 == 0, p0 == 0, q0 == 1, far0 == 1]

stay = ending(
    "they stay within some distance", says(always=[sqrt(x**2 + y**2) <= size]), some=[size]
)
part = ending(
    "they part for good",
    says(once=[sqrt(x**2 + y**2) > mark], always=[sqrt(x**2 + y**2) > mark], for_each=[mark]),
)


def fall():
    """Each is pulled to the other with m / r^2."""
    far = sqrt(x**2 + y**2)
    return [(x, p), (y, q), (p, -m * x / far**3), (q, -m * y / far**3)]


@theorem
def they_are_never_in_one_place():
    """The pull has no value there, so the motion ends before."""
    with given(x**2 + y**2 > 0):
        far = sqrt(x**2 + y**2)
        return lasts(fall(), always=[far > 0], using=[far != 0])


@theorem
def outwards_is_at_most_all_of_the_speed():
    """(x p + y q)^2 and (x q - y p)^2 together are the product of the two squares."""
    return show(
        (x * p + y * q) ** 2 <= (x**2 + y**2) * (p**2 + q**2), using=[(x * q - y * p) ** 2 >= 0]
    )


@theorem
def they_begin_at_their_start():
    """Two roots of one number are one root: their difference times their sum is zero."""
    with given(*START, *KEEPS, example=[*CASE, fast0 == 1]):
        now, first = sqrt(x**2 + y**2), sqrt(far0)
        product = (now - first) * (now + first)
        return (
            show(x**2 + y**2 == far0)
            and show(now == first, using=[first > 0, now >= 0, x**2 + y**2 == far0, product == 0])
            and show(p**2 + q**2 == fast0)
        )


@theorem
def one_method_tells_whether_they_part():
    """Compare the square of the speed with that of the speed to escape, both squared once more."""
    with given(x**2 + y**2 > 0, x0**2 + y0**2 > 0, far0 > 0, m > 0):
        begin = fast0 - 2 * m / sqrt(far0)
        with given(begin < 0):
            farthest = 2 * m / (-begin)  # Only for a start of which this is true.
        now = [(r, sqrt(x**2 + y**2)), (w, x * p + y * q), (k, p**2 + q**2), (e, begin)]
        sign = [(r, sqrt(far0)), (k, fast0)]
        place = mark**2 + 1
        high = 1 + begin * place**4 + 2 * m * place**3
        first = [they_begin_at_their_start, they_are_never_in_one_place]
        away = free_they_part_for_good.where([*now, (big, place), (much, high)])
        return tells(
            fall(),
            start=START,
            endings=[stay, part],
            begins=[(far0, x0**2 + y0**2), (fast0, p0**2 + q0**2)],
            keeps=KEEPS,
            method=asks(
                fast0**2 * far0 < 4 * m**2,
                answers(
                    stay,
                    [*first, bound_they_stay_within_a_size.where(now)],
                    some=[(size, farthest)],
                    using=[the_test_finds_energy_below_zero.where(sign)],
                ),
                answers(
                    part,
                    [*first, outwards_is_at_most_all_of_the_speed, away],
                    using=[and_energy_that_is_not.where(sign)],
                ),
            ),
            example=[*CASE, m == 1],
        )


def it_says(m, x0, y0, p0, q0):
    """What the method says for one start, worked out with exact numbers."""
    far0, fast0 = x0**2 + y0**2, p0**2 + q0**2
    return stay.name if fast0**2 * far0 < 4 * m**2 else part.name


# Prints:
#
#     From (1, 0) with m = 1, thrown across:
#       at 7/5: they stay within some distance
#       at 17/12: they part for good
@main
def ask_the_method():
    """Ask the method about two starts, just below and just above the speed to escape."""
    print("From (1, 0) with m = 1, thrown across:")
    for across in (Fraction(7, 5), Fraction(17, 12)):
        print(f"  at {across}: {it_says(1, 1, 0, 0, across)}")
