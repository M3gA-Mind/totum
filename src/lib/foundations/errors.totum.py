"""How far off a result is likely to be, when the readings behind it are off.

A reading is the truth, plus an offset that all readings share, plus a scatter of its own. The
scatter differs each time, so it shrinks when readings are averaged. The offset does not, however
often one repeats: a ruler that is too short stays too short.

Each error is told by its spread, the standard deviation. This is not the bound of a `Quantity`. A
bound says how far off a number can be at worst, and never shrinks. A spread says how far off it
usually is, and follows from chance. So a spread is written here as a number of its own, beside the
value. `bound` turns the one into the other, at the price of an assumption.
"""

use("sources")

# Series, for slopes; chance, for means and
# spreads; and dice, for the raw physics.
_calculus = use("calculus")
_probability = use("probability")
_simulation = use("simulation")
_middle = _simulation.middle

_DRAWS = 4000
"""How often the raw physics repeats a measurement. Chance then moves a spread by about 1.1%."""

_any_sign = Quantity(exact(0), (0,) * 7, exact(1), measured=True)
"""Any number from -1 to 1. It counts as measured, since what it stands for was."""


def together(*spreads):
    """The spread of a sum of errors that know nothing of each other."""
    return sqrt(sum(spread**2 for spread in spreads))


@law(
    always=(
        "For independent errors with finite variances, the variance of their sum is the sum of "
        "their variances."
    ),
    source=(
        "PDG 2025, Probability, §39, V[x + y] = V[x] + V[y] for independent x and y, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-probability.pdf"
    ),
)
def independent_errors_add_as_squares(total, *spreads):
    """The square of the whole spread is the sum of the squares, as some errors cancel."""
    return agrees(total, together(*spreads))


def _spread_about(middle, numbers):
    """The typical distance of some numbers from where they should be."""
    return sqrt(sum((x - middle) ** 2 for x in numbers) / len(numbers))


def _average_again_and_again(own, shared, count):
    """Draw 4000 sets of readings, average each set, and see how far the averages scatter."""
    dice = _simulation.Dice(1)

    def one_set():
        """One set of readings: a shared offset drawn
        once, plus the mean of their own scatters.
        """
        scatters = sum(dice.scatter() for _ in range(count))
        return dice.scatter() * shared + scatters * own / count

    return _spread_about(0 * own, [one_set() for _ in range(_DRAWS)])


@reduction(
    of=_average_again_and_again,
    tried=[(1, 0, 1), (3, 1, 4), (3, 1, 25)],
    within=exact("0.05"),
)
def spread_of_mean(own, shared, count):
    """The mean of readings keeps the whole shared offset, and 1 / sqrt(count) of the scatter."""
    return together(shared, own / sqrt(count))


_anywhere_near = Quantity.bounded(exact(0), (0,) * 7, exact(1))
"""Any number from -1 to 1, as a bound and not as a measurement."""


def _plain(x):
    """The number in SI base units, whether `x` is a `Quantity` or a plain number."""
    return x.value if isinstance(x, Quantity) else x


def _largest(x):
    """The most that the true value can be away from 0, for a number that has a bound."""
    return max(abs(x.least), abs(x.most)) if isinstance(x, Quantity) else abs(x)


def _slopes_hold(formula, values, spreads):
    """Each slope changes by less than a tenth, wherever the readings lie within one spread.

    The slope is taken at the values. How far it can change is bounded by the second derivatives
    over the whole box from one spread below each value to one above. The series is read at a
    bounded point there, so what comes out holds for every point of the box, and not for its
    middle alone. A formula that is straight at the middle and bends beside it, such as
    `x + x**3` at 0, is found out.
    """
    count = len(values)

    # The slopes at the values themselves.
    found = formula(*_calculus.variables(*values, order=1))

    # The series over the whole box, from one
    # spread below each value to one above.
    boxed = _calculus.variables(
        *(v + s * _anywhere_near for v, s in zip(values, spreads, strict=True)), order=2
    )
    curved = formula(*boxed)
    for i in range(count):
        # How far slope i can change across the box:
        # each second derivative times its spread.
        slope = abs(_plain(_calculus.derivative(found, i).value))
        change = sum(
            _largest(_calculus.derivative(curved, i, j).value) * abs(_plain(spreads[j]))
            for j in range(count)
        )
        if change and not 10 * change < slope:
            return False
    return True


def _nearly_straight(formula, value, spread):
    """The slope changes by less than a tenth anywhere within one spread of the value."""
    return _slopes_hold(formula, (value,), (spread,))


def _put_readings_through(formula, value, spread):
    """Draw 4000 readings, put each into the formula, and see how far the results scatter."""
    dice = _simulation.Dice(2)

    # Sums of thousands of fractions would grow without end, so each result is rounded first.
    found = [_middle(formula(value + spread * dice.scatter())) for _ in range(_DRAWS)]
    return _spread_about(_middle(sum(found) / _DRAWS), found)


@reduction(
    of=_put_readings_through,
    tried=[
        (lambda x: x**2, exact(10), exact("0.3")),
        (lambda x: 1 / x, exact(5), exact("0.2")),
        (_calculus.root, exact(4), exact("0.2")),
    ],
    within=exact("0.05"),
    when=_nearly_straight,
)
def spread_after(formula, value, spread):
    """A formula stretches a small error by its slope.

    This holds where the slope changes by less than a tenth within one spread of the value. That
    is bounded over the whole stretch from one spread below to one above, with a series read at a
    bounded point, and not judged from the value alone. Where it cannot be shown, the reduction
    refuses the case and the raw readings must be put through the formula instead. Readings
    further than one spread out, at the far tails of the scatter, are not covered.
    """
    return abs(_calculus.slope(formula, value)) * spread


def shift_after(formula, value, spread):
    """How far chance alone moves the average result of a formula that bends.

    Errors up and down then no longer cancel. For a formula with nothing beyond squares this is
    exact. Otherwise it is the first term only, for a small spread.
    """
    return _calculus.slope(formula, value, 2) * spread**2 / 2


def spread_through(formula, values, spreads, alike=None):
    """The spread of a result worked out from several readings, for small errors.

    `alike` says how much two errors move together, from -1 to 1, by the places of the two
    readings, such as `{(0, 1): 1}`. Pairs that it leaves out are independent.

    It holds where every slope of the formula changes by less than a tenth within one spread of
    the readings, as `spread_after` does for one. That is checked over the whole box of readings,
    not only at its middle. Otherwise it raises `ChemError`. There must be one spread for each
    value.
    """
    if len(spreads) != len(values):
        raise ChemError(
            f"`spread_through` needs one spread for each value: {len(values)} values but "
            f"{len(spreads)} spreads"
        )
    if not _slopes_hold(formula, values, spreads):
        raise ChemError(
            "this formula bends too much for errors this large: its slope changes by more than "
            "a tenth within one spread of a reading, so the slope alone would not tell how far "
            "the result is off. Use smaller spreads, or put readings through the raw physics"
        )

    # Each pair in `alike` must name two readings
    # in order, and how much they move together.
    alike = alike or {}
    for (i, j), link in alike.items():
        if not 0 <= i < j < len(values) or not -1 <= link <= 1:
            raise ChemError(
                f"`alike` needs two places in order and a number from -1 to 1, such as "
                f"{{(0, 1): 1}}, not {{({i}, {j}): {link}}}"
            )

    # Each reading's part of the error is its slope times its spread.
    found = formula(*_calculus.variables(*values, order=1))
    parts = [_calculus.derivative(found, i).value * spread for i, spread in enumerate(spreads)]

    # Errors that move together add twice their
    # product, as (a + b)^2 = a^2 + b^2 + 2ab.
    crossed = [2 * link * parts[i] * parts[j] for (i, j), link in alike.items()]
    return sqrt(sum([part**2 for part in parts] + crossed))


def best_mean(readings):
    """The mean with the smallest spread, and that spread, for independent readings.

    Each reading is a value and its spread. It counts by one over the square of the spread.
    """
    if any(not spread > 0 for _, spread in readings):
        raise ChemError("a spread must be above 0, or the reading would count for everything")
    weights = [1 / spread**2 for _, spread in readings]
    total = sum(weights)
    mean = sum(w * value for w, (value, _) in zip(weights, readings, strict=True)) / total

    # The spread of that mean is one over the root of the total weight.
    return mean, 1 / sqrt(total)


def misfit(readings):
    """The squared distances of readings from their best mean, each in units of its spread.

    For honest spreads this is about one less than the number of readings (chi-square).
    """
    mean, _ = best_mean(readings)
    return sum(((value - mean) / spread) ** 2 for value, spread in readings)


@law(
    always=(
        "The three-sigma chi-square cutoff defines this test of consistency for readings with "
        "stated spreads."
    ),
    source=(
        "PDG 2025, Statistics, §40.3.3.1, Goodness-of-fit with chi-square, "
        "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-statistics.pdf"
    ),
)
def readings_are_consistent(readings):
    """Readings of one thing scatter about as much as their spreads say.

    The misfit may be three of its own spreads too large. Chance alone goes beyond that in 2.3% of
    cases for two readings, and in 0.9% for eleven. Otherwise some spread is too small, or each
    reading has an offset that its spread leaves out.
    """
    if len(readings) < 2:
        raise ChemError("one reading has nothing to be consistent with; give two or more")

    # For honest readings the misfit averages free = n - 1,
    # with a spread of root(2 free).
    free = len(readings) - 1
    return misfit(readings) < free + 3 * sqrt(2 * free)


def bound(value, spread):
    """A value as a `Quantity` whose bound is three spreads, as `measured` would make it.

    That the truth is no further off is an assumption and not a guarantee. So what is worked
    out from this says that it rests on a measurement.
    """
    return value + 3 * spread * _any_sign


@theorem
def errors_of_three_and_four_make_five():
    """Not seven, which is the worst case. That needs both to point the same way."""
    return independent_errors_add_as_squares(5, 3, 4) and not independent_errors_add_as_squares(
        7, 3, 4
    )


@theorem
def squares_add_because_chances_multiply():
    """Two coins that each move a result by 3 or by 4, counted out by the rules of chance."""
    half = exact("1/2")
    one, other = {-3: half, 3: half}, {-4: half, 4: half}

    # Every way the two coins can fall, with its chance.
    both = {a + b: p * q for a, p in one.items() for b, q in other.items()}
    return _probability.chances_add_to_one(both) and (
        _probability.variance(both) == _probability.variance(one) + _probability.variance(other)
    )


@theorem
def a_hundred_readings_are_ten_times_better_than_one():
    """The mean of a hundred readings with no
    shared offset has a tenth of the spread of one.
    """
    return agrees(spread_of_mean(3, 0, 100), spread_of_mean(3, 0, 1) / 10)


@theorem
def no_number_of_readings_removes_a_shared_offset():
    """A million readings with a ruler that may be off by 1 are still off by about 1."""
    many = spread_of_mean(3, 1, 10**6)
    return 1 < many < exact("1.00001")


@theorem
def a_bound_does_not_shrink_where_a_spread_does():
    """The mean of ten readings of 1.000(1) m. The bound allows for all ten being off alike."""
    readings = [measured("1.000(1) m", "illustrative-errors") for _ in range(10)]

    # The bound of the mean, in metres, beside three times its likely spread.
    cautious = (sum(readings) / 10).error * quantity("1 m")
    likely = 3 * spread_of_mean(quantity("1 mm"), quantity("0 mm"), 10)
    return cautious >= quantity("3 mm") and likely < quantity("1 mm")


@theorem
def a_square_doubles_the_share_that_a_reading_is_off():
    """A side known to 1% gives an area known to 2%."""
    return agrees(
        spread_after(lambda x: x**2, quantity("5 m"), quantity("5 cm")), quantity("0.5 m^2")
    )


@theorem
def slopes_do_not_tell_the_error_of_a_formula_that_bends():
    """At the bottom of x^2 the slope is zero, and the results still scatter."""
    square, spread = (lambda x: x**2), exact(1)
    return not spread_after.applies(square, exact(0), spread) and (
        _put_readings_through(square, exact(0), spread) > 1
    )


@theorem
def a_flat_slope_in_the_middle_does_not_make_a_formula_straight():
    """x + x^3 has slope 1 at 0, and one spread away it is 4. Raw readings scatter by about 4.4."""
    formula, spread = (lambda x: x + x**3), exact(1)
    return (
        not spread_after.applies(formula, exact(0), spread)
        and _put_readings_through(formula, exact(0), spread) > 4
        and spread_after.applies(formula, exact(0), exact("0.1"))
    )


@theorem
def errors_that_cancel_can_still_move_the_average():
    """Readings of 9 and 11 average to 10, and their squares to 101."""
    half = exact("1/2")
    readings = {9: half, 11: half}
    squares = {x**2: chance for x, chance in readings.items()}
    middle, spread = _probability.mean(readings), _probability.spread(readings)

    # Half the second slope of x^2, which is
    # 2, times the square of the spread, 1.
    shift = shift_after(lambda x: x**2, middle, spread)
    return agrees(_probability.mean(squares), middle**2 + shift) and agrees(shift, 1)


@theorem
def a_shared_offset_cancels_in_a_difference():
    """Two marks read off one badly placed ruler are the right distance apart."""

    def apart(x, y):
        """The distance from one mark to the other."""
        return y - x

    # Two marks, each read to within 1 mm.
    places, off = (quantity("10 cm"), quantity("14 cm")), [quantity("1 mm")] * 2

    # With one shared offset the distance is exact;
    # with two of their own, it is off by root 2 mm.
    return spread_through(apart, places, off, {(0, 1): 1}) == quantity("0 mm") and agrees(
        spread_through(apart, places, off), sqrt(2) * quantity("1 mm")
    )


@theorem
def a_shared_offset_counts_twice_in_a_sum():
    """With one offset shared by both readings, a
    sum is off by twice it: 2 mm, not root 2 mm.
    """
    places, off = (quantity("10 cm"), quantity("14 cm")), [quantity("1 mm")] * 2
    return agrees(spread_through(lambda x, y: x + y, places, off, {(0, 1): 1}), quantity("2 mm"))


@theorem
def several_readings_and_one_follow_the_same_rule():
    """The share that a product is off is the sum of squares of the shares of its parts."""
    # Sides of 20 and 50, off by 3% and by
    # 4%. The area, 1000, is then off by 5%.
    sides, off = (exact(20), exact(50)), (exact("0.6"), exact(2))
    area = spread_through(lambda x, y: x * y, sides, off)
    alone = spread_through(_calculus.root, (exact(4),), (exact("0.2"),))
    return agrees(area / 1000, together(exact("0.03"), exact("0.04"))) and agrees(
        alone, spread_after(_calculus.root, exact(4), exact("0.2"))
    )


@theorem
def no_other_weights_beat_the_best_mean():
    """Readings with spreads 1 and 2. Weights of 4 to 1 are best, and shifting them is worse."""
    mean, spread = best_mean([(exact(10), exact(1)), (exact(15), exact(2))])

    def with_weight(share):
        """The spread of a mean that gives the first
        reading this share, and the second the rest.
        """
        return together(share * 1, (1 - share) * 2)

    others = (with_weight(exact(share)) for share in ("0.5", "0.7", "0.79", "0.81", "0.9", "1"))
    return (
        mean == 11
        and agrees(spread, with_weight(exact("0.8")))
        and all(spread < other for other in others)
    )


@theorem
def equal_readings_have_the_plain_mean():
    """Readings with equal spreads count equally:
    their best mean is the plain mean, 6.

    Its spread is that of a plain mean of three readings.
    """
    readings = [(exact(x), exact(3)) for x in (4, 5, 9)]
    mean, spread = best_mean(readings)
    return mean == 6 and agrees(spread, spread_of_mean(3, 0, 3))


@theorem
def readings_that_claim_too_much_are_found_out():
    """The same four values, with spreads that fit them and with spreads ten times smaller."""
    values = [exact(x) for x in ("9.8", "10.1", "10.3", "9.9")]
    return readings_are_consistent(
        [(x, exact("0.2")) for x in values]
    ) and not readings_are_consistent([(x, exact("0.02")) for x in values])


@theorem
def three_spreads_are_what_measured_allows():
    """With a 1 mm spread, `bound` gives what `measured` makes of 1.000(1) m."""
    ours = bound(quantity("1 m"), quantity("1 mm"))
    theirs = measured("1.000(1) m", "illustrative-errors")
    return (
        ours.measured
        and ours.value == theirs.value
        and (abs(ours.error - theirs.error) < exact("1e-30"))
    )
