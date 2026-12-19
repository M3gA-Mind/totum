"""Exact population models with no fitted data or claims about particular species.

Logistic growth x' = a x (K - x) stays in the open interval between zero and capacity K,
and approaches K if the motion continues. In the Lotka-Volterra model, x and y are
dimensionless prey and predator counts and a, b, c, and d are constant inverse-time
coefficients. The motion keeps d x - c log x + b y - a log y from any positive start.
Hardy-Weinberg uses independent draws from a shared pool of two alleles, with Mendelian
segregation and no changes to the pool between the draws.

For the predator-prey model see Volterra (1926), doi:10.1038/118558a0.
For genotype proportions see Hardy (1908), doi:10.1126/science.28.706.49.
"""


def logistic_rate(population, capacity, growth):
    """The exact logistic rate, polynomial in the population and capacity."""
    return growth * population * (capacity - population)


def _can_grow(rate, population, capacity, growth):
    """Population is nonnegative, and capacity and the growth coefficient are positive."""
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
_logistic_motion = motion([(_population, logistic_rate(_population, _capacity, _growth))])


@theorem
def logistic_growth_stays_between_zero_and_capacity():
    """An abstract population starting inside its positive capacity stays there as it evolves.

    The rate is polynomial and exact. This proves an invariant of the logistic equation; it does
    not fit rates to population data or predict a particular population.
    """
    return lasts(
        _logistic_motion,
        always=[_population > 0, _capacity - _population > 0],
        example=[
            _population == 1,
            _capacity == 2,
            _growth == quantity("1 s^-1"),
        ],
    )


_floor = unknown("initial population", above=0)
_margin = unknown("margin", above=0)
_logistic_example = [
    _population == 1,
    _floor == 1,
    _capacity == 2,
    _margin == 1 / 2,
    _growth == quantity("1 s^-1"),
]


@theorem
def _logistic_population_keeps_its_floor():
    """A positive population below capacity stays at or above its initial lower bound."""
    return lasts(
        _logistic_motion,
        always=[_population > 0, _capacity - _population > 0],
        never_falls=[_population - _floor >= 0],
        using=[_growth * _population >= 0],
        example=_logistic_example,
    )


@theorem
def _logistic_reaches_its_target():
    """Below K - margin the growth rate is at least growth times the floor times the margin."""
    with given(_floor + _margin < _capacity, example=_logistic_example):
        return happens(
            _population >= _capacity - _margin,
            _logistic_motion,
            counts_down=_capacity - _margin - _population,
            by=_growth * _floor * _margin,
            throughout=[_population >= _floor, _population < _capacity],
            using=[
                _growth * (_population - _floor) * (_capacity - _population) >= 0,
                _growth * _floor * (_capacity - _population - _margin) >= 0,
            ],
            example=_logistic_example,
        )


@theorem
def _logistic_stays_near_capacity():
    """Once inside the target interval the population cannot leave it."""
    return lasts(
        _logistic_motion,
        always=[_population > 0, _capacity - _population > 0],
        never_falls=[_population - (_capacity - _margin) >= 0],
        using=[_growth * _population >= 0],
        example=[
            _population == 3 / 2,
            _capacity == 2,
            _margin == 1 / 2,
            _growth == quantity("1 s^-1"),
        ],
    )


@theorem
def logistic_growth_approaches_capacity():
    """A continuing logistic motion approaches K from below for any start between zero and K.

    The positive floor can be chosen at or below the starting population. For any margin
    smaller than the gap from that floor to K, the motion eventually stays within the margin.
    This also implies every larger margin, by choosing a smaller one.
    """
    with given(_floor + _margin < _capacity, example=_logistic_example):
        return joined(
            [
                _logistic_population_keeps_its_floor,
                _logistic_reaches_its_target,
                _logistic_stays_near_capacity,
            ],
            _logistic_motion,
            start=[_population >= _floor, _population < _capacity],
            always=[_population >= _capacity - _margin, _population < _capacity],
            once=[_population >= _capacity - _margin],
            example=_logistic_example,
        )


def lotka_volterra_rates(prey, predator, a, b, c, d):
    """Return prey growth x(a - b y) and predator growth y(d x - c), in that order."""
    return prey * (a - b * predator), predator * (d * prey - c)


def _lotka_volterra_range(rate, prey, predator, a, b, c, d):
    """Both populations are nonnegative and all four coefficients are positive."""
    return prey >= 0 and predator >= 0 and a > 0 * a and b > 0 * b and c > 0 * c and d > 0 * d


@law(when=_lotka_volterra_range)
def lotka_volterra_prey_rate(rate, prey, predator, a, b, c, d):
    """Prey grow at a per capita and are lost at b times the predator count per capita."""
    return rate == lotka_volterra_rates(prey, predator, a, b, c, d)[0]


@law(when=_lotka_volterra_range)
def lotka_volterra_predator_rate(rate, prey, predator, a, b, c, d):
    """Predators gain at d times the prey count per capita and die at c per capita."""
    return rate == lotka_volterra_rates(prey, predator, a, b, c, d)[1]


@theorem
def lotka_volterra_rate_laws_check_the_model_range():
    """Check prey and predator rates at one state and rule out a negative predator count."""
    one = quantity("1 s^-1")
    case = (2, 1, 2 * one, one, one, one)
    outside = (2, -1, 2 * one, one, one, one)
    return (
        lotka_volterra_prey_rate(2 * one, *case)
        and lotka_volterra_predator_rate(one, *case)
        and not lotka_volterra_prey_rate.applies(2 * one, *outside)
        and not lotka_volterra_predator_rate.applies(one, *outside)
    )


@theorem
def lotka_volterra_keeps_its_logarithmic_quantity():
    """For positive prey x and predators y, d x - c log x + b y - a log y stays constant."""
    x, y = unknown("prey"), unknown("predator")
    a = unknown("a", "s^-1", above=0)
    b = unknown("b", "s^-1", above=0)
    c = unknown("c", "s^-1", above=0)
    d = unknown("d", "s^-1", above=0)
    initial = unknown("initial H", "s^-1")
    x_rate, y_rate = lotka_volterra_rates(x, y, a, b, c, d)
    with given(x > 0, y > 0):
        conserved = d * x - c * log(x) + b * y - a * log(y)
    one = quantity("1 s^-1")
    return lasts(
        motion([(x, x_rate), (y, y_rate)]),
        always=[x > 0, y > 0],
        never_falls=[conserved >= initial, conserved <= initial],
        example=[x == 1, y == 1, a == one, b == one, c == one, d == one, initial == 2 * one],
    )


def _allele_frequency_range(frequency, p):
    """The frequency of the allele in the shared gamete pool is between zero and one inclusive."""
    return p >= 0 and p <= 1


@law(when=_allele_frequency_range)
def hardy_weinberg_homozygote_frequency(frequency, p):
    """Two independent draws of the same allele with frequency p have frequency p squared."""
    return frequency == p * p


@law(when=_allele_frequency_range)
def hardy_weinberg_heterozygote_frequency(frequency, p):
    """Either order of two distinct alleles gives total frequency 2 p (1 - p)."""
    return frequency == p * (1 - p) + (1 - p) * p


@theorem
def hardy_weinberg_laws_check_the_model_range():
    """At p = 1/4 the two-copy and one-copy shares are 1/16 and 3/8."""
    return (
        hardy_weinberg_homozygote_frequency(1 / 16, 1 / 4)
        and hardy_weinberg_heterozygote_frequency(3 / 8, 1 / 4)
        and not hardy_weinberg_homozygote_frequency.applies(1 / 16, -1 / 4)
        and not hardy_weinberg_heterozygote_frequency.applies(3 / 8, 5 / 4)
    )


@theorem
def hardy_weinberg_after_one_generation():
    """Random union from one two-allele gamete pool gives Hardy-Weinberg in one generation.

    The initial genotype frequencies can be anything that sums to one. Mendelian segregation
    makes the gamete allele frequency p equal to AA plus half of Aa. Pairing independent
    draws gives the three genotype frequencies below and leaves the allele frequency unchanged.
    """
    parent_first = unknown("parent AA")
    parent_mixed = unknown("parent Aa")
    parent_second = unknown("parent aa")
    parents = [parent_first >= 0, parent_mixed >= 0, parent_second >= 0]
    with given(*parents, parent_first + parent_mixed + parent_second == 1):
        p = parent_first + parent_mixed / 2
        q = parent_second + parent_mixed / 2
        child_first = p * p
        child_mixed = p * q + q * p
        child_second = q * q
        return (
            show(hardy_weinberg_homozygote_frequency(child_first, p))
            and show(hardy_weinberg_heterozygote_frequency(child_mixed, p))
            and show(hardy_weinberg_homozygote_frequency(child_second, 1 - p))
            and show(child_first + child_mixed + child_second == 1)
            and show(child_first + child_mixed / 2 == p)
        )
