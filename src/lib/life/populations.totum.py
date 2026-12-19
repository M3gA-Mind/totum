"""Exact population models with no fitted data or claims about particular species.

For positive capacity K and growth coefficient a, logistic growth is the polynomial law
x' = a x (K - x). The theorem below proves that the open interval between zero and K stays open
for every positive a, every positive K, and every start in that interval.
"""

_counting = use("counting")


def logistic_rate(population, capacity, growth):
    """The exact logistic rate, polynomial in the population and capacity."""
    _counting.no_truth_values(population=population, capacity=capacity, growth=growth)
    return growth * population * (capacity - population)


def _can_grow(rate, population, capacity, growth):
    """Population is nonnegative, and capacity and the growth coefficient are positive numbers."""
    _counting.no_truth_values(rate=rate, population=population, capacity=capacity, growth=growth)
    return population >= 0 * population and capacity > 0 * capacity and growth > 0 * growth


@law(when=_can_grow)
def logistic_growth_rate(rate, population, capacity, growth):
    """The rate in the logistic model equals the growth coefficient times x times K - x."""
    return rate == logistic_rate(population, capacity, growth)


@theorem
def the_logistic_law_takes_only_nonnegative_populations():
    """Check a model rate and a state outside the model's population range."""
    one = quantity("1 s^-1")
    checked = logistic_growth_rate(one, 1, 2, one)
    return checked and not logistic_growth_rate.applies(one, -1, 2, one)


_population = unknown("population")
_capacity = unknown("capacity", above=0)
_growth = unknown("growth", "s^-1", above=0)


@theorem
def logistic_growth_stays_between_zero_and_capacity():
    """An abstract population starting inside its positive capacity stays there as it evolves.

    The rate is polynomial and exact. This proves an invariant of the logistic equation; it does
    not fit rates to population data or predict a particular population.
    """
    return lasts(
        [(_population, logistic_rate(_population, _capacity, _growth))],
        always=[_population > 0, _capacity - _population > 0],
        example=[
            _population == 1,
            _capacity == 2,
            _growth == quantity("1 s^-1"),
        ],
    )
