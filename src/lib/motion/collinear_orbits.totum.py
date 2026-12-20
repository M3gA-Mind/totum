"""Three masses on a line that turn together and keep their shape: Euler's collinear solution.

Put three masses on a line in the order 1, 2, 3, with the gap from 1 to 2 at 1 and the gap from
2 to 3 at `ratio`. Under Newton's gravity, with G at 1, they keep that shape while they all turn
about their centre with one rate, if each is pulled just as hard as that turning needs. Euler
found in 1767 that this happens for exactly one `ratio` above zero, whatever the masses, and
that it is the root of a quintic.

This program shows that, and not only for one case:

1. `balance_is_the_quintic`: for every `ratio` above zero, the pulls on the three masses fit a
   common turning exactly where Euler's quintic is zero (an identity of numbers, shown for every
   mass and every `ratio`).
2. `the_turning_is_real`: where the quintic is zero, the turning has a rate squared above zero, so
   it is a turning and not a push away. (The rate squared times ratio^2 (1 + ratio)^2 is a
   polynomial, by the theorem that comes before it, and that polynomial is above zero.)
3. `the_rising_formula_rises_by_at_least_3_m1_plus_m2`: the quintic over `ratio` squared rises by
   at least 3 m1 + m2 for each unit of `ratio`.
4. `there_is_one_balance_for_every_masses`: with that, `root_between` shows that there is one
   `ratio` between the two ends and no other, for every three masses above zero. It rests on the
   intermediate value theorem for the existence and on the rise for the uniqueness, and
   `certificates.py` checks both. The ends are `0 < low < high`, and `low`, `high` are given by
   a formula of the masses, so each three masses have such ends.

The quintic, with the masses in the order of the line, is

    (m1 + m2) x^5 + (3 m1 + 2 m2) x^4 + (3 m1 + m2) x^3 - (m2 + 3 m3) x^2 - (2 m2 + 3 m3) x
        - (m2 + m3) = 0

where x is `ratio`. For equal masses the root is 1: the middle mass sits halfway, as it must.

**What it does not say.** Only the line: the two Lagrange solutions with a triangle are another
problem, and so are the other two orders of the masses (they have a quintic of their own, with the
masses renamed). The masses are points, and gravity is Newton's, with no other body and no
relativity. Euler's solutions are unstable, as small pushes grow. A `ratio` that is a root
balances the pulls at one moment. That the shape then keeps for ever, as the three turn like one
rigid body, is not shown here.

Source: Euler, "De motu rectilineo trium corporum se mutuo attrahentium" (1767); Moulton, "The
straight line solutions of the problem of n bodies", Annals of Mathematics 12 (1910).
"""

from fractions import Fraction

_counting = use("counting")

m1, m2, m3 = (unknown(name, above=0) for name in ("m1", "m2", "m3"))
x = unknown("x", above=0)
runs, balance = unknown("u"), unknown("balance")
low, high = unknown("low", above=0), unknown("high", above=0)


def quintic(a, b, c, y):
    """Euler's quintic for the masses a, b, c in order, at the ratio y."""
    _counting.no_truth_values(a=a, b=b, c=c, y=y)
    return (
        (a + b) * y**5
        + (3 * a + 2 * b) * y**4
        + (3 * a + b) * y**3
        - (b + 3 * c) * y**2
        - (2 * b + 3 * c) * y
        - (b + c)
    )


def raw_gap(a, b, c, y):
    """What the pulls on three masses on a line leave of fitting one turning, from the raw law.

    Masses a, b, c sit at 0, 1, 1 + y. The pull on each, per unit of its mass, is the sum of
    m / d^2 over the others, signed toward the other. One turning with rate squared w and centre q
    gives each the pull -w (place - q), so the pull is a straight line of the place. This is how far
    the three points (place, pull) are from one line: the slope of the second step less the slope
    of the first, times the first gap, that is, `y (p2 - p1) - (p3 - p2)`.
    """
    _counting.no_truth_values(a=a, b=b, c=c, y=y)
    p1 = b + c / (1 + y) ** 2
    p2 = -a + c / y**2
    p3 = -a / (1 + y) ** 2 - b / y**2
    return y * (p2 - p1) - (p3 - p2)


def _slope(a, b, c, y):
    """The rate squared of the turning, as minus the slope of the pull against the place."""
    return (b + c / (1 + y) ** 2) - (-a + c / y**2)


def _is_a_line(m_1, m_2, m_3, ratio):
    """The three masses and the ratio are all above zero."""
    return m_1 > 0 and m_2 > 0 and m_3 > 0 and ratio > 0


def rising(a, b, c, y):
    """Euler's quintic divided by the ratio squared. It rises, where the quintic does not."""
    return (
        (a + b) * y**3
        + (3 * a + 2 * b) * y**2
        + (3 * a + b) * y
        - (b + 3 * c)
        - (2 * b + 3 * c) / y
        - (b + c) / y**2
    )


@theorem
def balance_is_the_quintic():
    """For every masses and every ratio above zero, the gap of the raw pulls is minus the quintic
    over ratio^2 (1 + ratio)^2: they are zero together."""
    gap = raw_gap(m1, m2, m3, x)
    return show(gap * x**2 * (1 + x) ** 2 == -quintic(m1, m2, m3, x))


def turning_part(a, b, c, y):
    """The rate squared of the turning, times ratio^2 (1 + ratio)^2, which is a polynomial."""
    return (a + b) * y**2 * (1 + y) ** 2 - c * (1 + 2 * y)


@theorem
def the_turning_rate_squared_is_a_polynomial_over_ratio_squared_times_one_plus_ratio_squared():
    """The rate squared of the turning, times ratio^2 (1 + ratio)^2, is `turning_part`."""
    return show(_slope(m1, m2, m3, x) * x**2 * (1 + x) ** 2 == turning_part(m1, m2, m3, x))


@theorem
def the_turning_is_real():
    """Where the quintic is zero, `turning_part` is above zero, so the rate squared is.

    The quintic gives m3 (3 r^2 + 3 r + 1) as a sum of parts of the other two masses. Then
    (3 r^2 + 3 r + 1) times `turning_part` is a sum of two terms that are each above zero, so
    `turning_part` is above zero, and a turning that pulls inward has a rate squared above zero.
    """
    q = x**4 + 2 * x**3 + x**2 + 2 * x + 1
    with given(quintic(m1, m2, m3, x) == 0):
        key = show(
            (3 * x**2 + 3 * x + 1) * turning_part(m1, m2, m3, x)
            == m1 * x**2 * q + m2 * (1 + x) ** 2 * q
        )
        return show(turning_part(m1, m2, m3, x) > 0, using=[key])


@theorem
def the_quintic_over_ratio_squared_is_the_quintic_without_its_root_at_zero():
    """For a ratio above zero, the rising formula times ratio^2 is the quintic."""
    return show(rising(m1, m2, m3, x) * x**2 == quintic(m1, m2, m3, x))


@theorem
def the_rising_formula_rises_by_at_least_3_m1_plus_m2():
    """From a to b above zero, it rises by at least (3 m1 + m2) (b - a)."""
    a, b = unknown("a", above=0), unknown("b")
    with given(b >= a):
        with given(runs >= a, runs <= b):
            formula = rising(m1, m2, m3, runs)
        return all(
            mean_value(formula, by=runs, start=a, end=b, lower=3 * m1 + m2),
        )


@theorem
def the_rising_formula_is_below_zero_at_the_low_end():
    """At low = (m2 + m3) / (7 m1 + 5 m2 + m3), the formula is not above zero."""
    with given(low * (7 * m1 + 5 * m2 + m3) == m2 + m3):
        return show(rising(m1, m2, m3, low) <= 0)


@theorem
def the_rising_formula_is_above_zero_at_the_high_end():
    """At high = 1 + (4 m2 + 7 m3) / (7 m1 + 4 m2), the formula is not below zero."""
    with given(high * (7 * m1 + 4 * m2) == 7 * m1 + 8 * m2 + 7 * m3):
        return show(rising(m1, m2, m3, high) >= 0)


@theorem
def there_is_one_balance_for_every_masses():
    """For any three masses above zero there is one ratio, between low and high, at which the
    formula is zero, and so Euler's quintic is, and no other ratio between them is."""
    with given(
        low * (7 * m1 + 5 * m2 + m3) == m2 + m3,
        high * (7 * m1 + 4 * m2) == 7 * m1 + 8 * m2 + 7 * m3,
    ):
        with given(runs >= low, runs <= high):
            formula = rising(m1, m2, m3, runs)
        return root_between(
            formula, by=runs, start=low, end=high, rising_by=3 * m1 + m2, at=balance
        )


def _ratio_for(a, b, c, y):
    """Whether y is the ratio at which three masses keep their shape: the quintic is zero."""
    return quintic(a, b, c, y) == 0


@law(
    when=_is_a_line,
    source=(
        "Moulton, The Straight Line Solutions of the Problem of N Bodies (1910), "
        "doi:10.2307/2007159"
    ),
)
def collinear_balance(a, b, c, ratio):
    """Three masses a, b, c in this order on a line, with the gap from b to c `ratio` times the gap
    from a to b, keep their shape under gravity exactly when the pulls on them fit one turning:
    the raw gap of the pulls is zero, and Euler's quintic is zero with it."""
    _counting.no_truth_values(a=a, b=b, c=c, ratio=ratio)
    return raw_gap(a, b, c, ratio) == 0 and _ratio_for(a, b, c, ratio)


@theorem
def three_equal_masses_keep_their_shape_with_the_middle_one_halfway():
    """Three equal masses balance at the ratio 1, and at no other ratio such as 2."""
    return collinear_balance(1, 1, 1, 1) and not collinear_balance(1, 1, 1, 2)


@theorem
def a_whole_ratio_of_two_for_masses_one_one_and_167_over_19():
    """The quintic for the masses 1, 1, 167/19 is 167 - 19 m3 = 0 at the ratio 2 (worked out by
    hand from the coefficients), and the raw pulls fit one turning there."""
    return collinear_balance(1, 1, Fraction(167, 19), 2)


@theorem
def a_ratio_of_zero_or_a_mass_below_zero_is_outside_the_range():
    """The law says nothing where two masses sit on top of each other, or a mass is not one."""
    return not collinear_balance.applies(1, 1, 1, 0) and not collinear_balance.applies(1, -1, 1, 1)
