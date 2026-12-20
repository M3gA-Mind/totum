"""Exact inference for finite data and models.

This program fits a straight line to exact observations, updates a finite set of hypotheses by
Bayes' rule, and computes finite binomial and Poisson tail probabilities. These answers describe
the stated models only. They do not account for measurement error, selection, or a model chosen
after seeing the data.
"""

from fractions import Fraction as _Fraction

_counting = use("counting")
_probability = use("probability")


def _no_floats(**numbers):
    """Keep these exact statistical calculations out of binary floating-point arithmetic."""
    for name, number in numbers.items():
        if isinstance(number, float):
            raise ChemError(f"`{name}` must be exact; use `exact(...)` instead of a float")


def _line_from_moments(count, sum_x, sum_y, sum_xx, sum_xy, determinant):
    """The exact least-squares coefficients from the five aggregate moments."""
    intercept = (sum_y * sum_xx - sum_x * sum_xy) / determinant
    slope = (count * sum_xy - sum_x * sum_y) / determinant
    return intercept, slope


def least_squares_line(points):
    """Return the exact intercept and slope minimizing squared vertical residuals.

    `points` is a nonempty sequence of exact `(x, y)` pairs with at least two distinct x values.
    The result is checked against both normal equations before it is returned.
    """
    points = tuple(points)
    for x, y in points:
        _no_floats(x=x, y=y)
    if len(points) < 2:
        raise ChemError("a line fit needs at least two points with different x values")
    xs = [x for x, _ in points]
    n = len(points)
    sum_x = sum(xs)
    sum_y = sum(y for _, y in points)
    sum_xx = sum(x * x for x in xs)
    sum_xy = sum(x * y for x, y in points)
    determinant = n * sum_xx - sum_x * sum_x
    if determinant == 0:
        raise ChemError("a line fit needs at least two different x values")
    intercept, slope = _line_from_moments(n, sum_x, sum_y, sum_xx, sum_xy, determinant)
    if not _normal_equations_hold(points, intercept, slope):
        raise ChemError("the computed line does not satisfy its normal equations")
    return intercept, slope


def _normal_equations_hold(points, intercept, slope):
    """Whether residuals sum to zero and have zero product with x."""
    return (
        sum(y - intercept - slope * x for x, y in points) == 0
        and sum(x * (y - intercept - slope * x) for x, y in points) == 0
    )


def _line_range(points, intercept, slope):
    """At least two points have different x values, so the least-squares line is unique."""
    return len(points) >= 2 and len({x for x, _ in points}) >= 2


@law(
    when=_line_range,
    source=(
        "MIT OpenCourseWare 18.650 Statistics for Applications (Fall 2016), Lecture 7 "
        "Regression, slides 12 and 15-16: the least-squares line and, with a leading column of "
        "ones in the design, the fit as the orthogonal projection of Y onto the columns of X"
    ),
)
def line_satisfies_normal_equations(points, intercept, slope):
    """A least-squares line has residuals summing to zero and residuals times x summing to zero."""
    return _normal_equations_hold(points, intercept, slope)


@theorem
def aggregate_moments_give_exact_normal_equations():
    """The aggregate moments give both normal equations when count and determinant are positive."""
    count = unknown("count", description="number of observations")
    sum_x = unknown("sum_x", description="sum of the input coordinates")
    sum_y = unknown("sum_y", description="sum of the observed outputs")
    sum_xx = unknown("sum_xx", description="sum of squared input coordinates")
    sum_xy = unknown("sum_xy", description="sum of input and output products")
    determinant = count * sum_xx - sum_x * sum_x
    with given(count > 0, determinant > 0):
        intercept, slope = _line_from_moments(count, sum_x, sum_y, sum_xx, sum_xy, determinant)
        residuals_sum_to_zero = show(count * intercept + sum_x * slope == sum_y)
        residuals_times_x_sum_to_zero = show(sum_x * intercept + sum_xx * slope == sum_xy)
        return residuals_sum_to_zero and residuals_times_x_sum_to_zero


def bayes(prior, likelihood):
    """Update a finite prior by likelihoods, returning normalized posterior chances.

    Both mappings use the same hypotheses. Prior values must be nonnegative and sum to one;
    likelihoods must lie from zero to one. A zero probability for the observation is refused.
    """
    if set(prior) != set(likelihood):
        raise ChemError("prior and likelihood must name the same finite hypotheses")
    for chance in (*prior.values(), *likelihood.values()):
        _counting.no_truth_values(chance=chance)
        _no_floats(chance=chance)
    if not prior or any(chance < 0 for chance in prior.values()) or sum(prior.values()) != 1:
        raise ChemError("prior chances must be nonnegative and add to one")
    if any(not 0 <= chance <= 1 for chance in likelihood.values()):
        raise ChemError("likelihoods must be between zero and one")
    weighted = {hypothesis: prior[hypothesis] * likelihood[hypothesis] for hypothesis in prior}
    evidence = sum(weighted.values())
    if evidence == 0:
        raise ChemError("the observation has zero chance under every hypothesis")
    return {hypothesis: chance / evidence for hypothesis, chance in weighted.items()}


def binomial_tail(successes, tries, chance, *, upper=True):
    """Return the exact binomial chance of at least `successes`, or at most when `upper` is false.

    Trials are independent, have the same exact chance of success, and `tries` is a nonnegative
    whole number. The finite sum is exact for rational chances.
    """
    _counting.no_truth_values(successes=successes, tries=tries)
    if not isinstance(successes, int) or not isinstance(tries, int):
        raise ChemError("successes and tries must be whole numbers")
    if tries < 0 or not 0 <= successes <= tries:
        raise ChemError("successes must be from zero through the nonnegative number of tries")
    _counting.no_truth_values(chance=chance)
    _no_floats(chance=chance)
    if not 0 <= chance <= 1:
        raise ChemError("the chance of success must be between zero and one")
    outcomes = range(successes, tries + 1) if upper else range(successes + 1)
    return sum(_probability.binomial(k, tries, chance) for k in outcomes)


def binomial_test(successes, tries, chance, *, alternative="two-sided"):
    """Return an exact binomial-test p-value for a fixed success chance under the null.

    `alternative` is `greater` or `less` for a one-sided tail. The two-sided test sums outcomes
    whose probability under the null is no greater than the observed outcome's probability,
    including ties. This is the probability-ordering (minlike) convention documented in the
    [exactci reference](https://cran.r-project.org/web/packages/exactci/refman/exactci.html#binom.exact).
    Give the null chance as an exact rational number.
    """
    _counting.no_truth_values(successes=successes, tries=tries)
    if not isinstance(successes, int) or not isinstance(tries, int):
        raise ChemError("successes and tries must be whole numbers")
    if tries < 0 or not 0 <= successes <= tries:
        raise ChemError("successes must be from zero through the nonnegative number of tries")
    _counting.no_truth_values(chance=chance)
    if type(chance) not in (int, _Fraction):
        raise ChemError("the null chance must be an exact rational number")
    if not 0 <= chance <= 1:
        raise ChemError("the chance of success must be between zero and one")
    if alternative not in ("less", "greater", "two-sided"):
        raise ChemError("alternative must be 'less', 'greater', or 'two-sided'")
    if alternative == "less":
        return binomial_tail(successes, tries, chance, upper=False)
    if alternative == "greater":
        return binomial_tail(successes, tries, chance)
    observed = _probability.binomial(successes, tries, chance)
    return sum(
        probability
        for outcome in range(tries + 1)
        if (probability := _probability.binomial(outcome, tries, chance)) <= observed
    )


def _binomial_test_range(successes, tries, chance, alternative):
    """The observed and total counts are whole numbers with 0 ≤ observed ≤ total, the exact null
    chance is from 0 to 1, and the alternative is `less`, `greater`, or `two-sided`. The two-sided
    p-value sums outcomes no more likely than the observation, including ties.
    """
    return (
        isinstance(successes, int)
        and not isinstance(successes, bool)
        and isinstance(tries, int)
        and not isinstance(tries, bool)
        and tries >= 0
        and 0 <= successes <= tries
        and type(chance) in (int, _Fraction)
        and 0 <= chance <= 1
        and alternative in ("less", "greater", "two-sided")
    )


@law(
    when=_binomial_test_range,
    source=(
        "Kolmogorov, Foundations of the Theory of Probability (Grundbegriffe der "
        "Wahrscheinlichkeitsrechnung, 1933; 2nd English ed., Chelsea, 1956), Chapter I, "
        "section 1, Axioms III to V, and section 4, formulas (1) and (2): "
        "P(A) + P(not A) = 1"
    ),
)
def binomial_test_is_a_chance(successes, tries, chance, alternative):
    """An exact binomial-test p-value is a chance, between zero and one.

    The test sums a subset of the binomial distribution: one tail, or the outcomes no more likely
    than the observation. Every summand is nonnegative, and the full distribution sums to one.
    """
    p_value = binomial_test(successes, tries, chance, alternative=alternative)
    return 0 <= p_value <= 1


def poisson_tail(events, expected, *, upper=True):
    """Return the Poisson chance of at least `events`, or at most when `upper` is false.

    The mean `expected` is nonnegative. The upper tail is the complement of the finite sum below
    `events`; `exp` carries Totum's bound on its numerical error.
    """
    _counting.no_truth_values(events=events)
    if not isinstance(events, int) or events < 0:
        raise ChemError("events must be a nonnegative whole number")
    _counting.no_truth_values(expected=expected)
    _no_floats(expected=expected)
    if not expected >= 0:
        raise ChemError("the expected count cannot be below zero")
    if upper:
        return 1 - sum(_probability.poisson(k, expected) for k in range(events))
    return sum(_probability.poisson(k, expected) for k in range(events + 1))


@theorem
def points_on_a_line_fit_themselves():
    """The exact fit to three points on y = 2 + 3x recovers its intercept and slope."""
    points = ((-1, -1), (0, 2), (2, 8))
    intercept, slope = least_squares_line(points)
    return (
        (intercept, slope) == (2, 3)
        and line_satisfies_normal_equations(points, intercept, slope)
        and not line_satisfies_normal_equations.applies(((2, 0), (2, 1)), 0, 0)
    )


@theorem
def finite_bayes_updates_and_normalizes():
    """Bayes' rule updates two exact prior chances and the posterior still sums to one."""
    posterior = bayes(
        {"a": exact("1/2"), "b": exact("1/2")}, {"a": exact("3/4"), "b": exact("1/4")}
    )
    return posterior == {"a": exact("3/4"), "b": exact("1/4")} and sum(posterior.values()) == 1


@theorem
def exact_binomial_and_bounded_poisson_tails():
    """Three heads in four fair flips is 5/16; Poisson tails on either side of two sum to one."""
    binomial_answer = binomial_tail(3, 4, exact("1/2"))
    poisson_lower = poisson_tail(2, 3, upper=False)
    poisson_upper = poisson_tail(3, 3)
    return (
        binomial_answer == exact("5/16")
        and binomial_test(3, 4, exact("1/2")) == exact("5/8")
        and binomial_test(3, 4, exact("1/2"), alternative="greater") == exact("5/16")
        and binomial_test(3, 4, exact("1/2"), alternative="less") == exact("15/16")
        and binomial_test_is_a_chance(3, 4, exact("1/2"), "two-sided")
        and not binomial_test_is_a_chance.applies(-1, 4, exact("1/2"), "two-sided")
        and poisson_lower >= 0
        and poisson_upper >= 0
        and agrees(poisson_lower + poisson_upper, 1)
    )
