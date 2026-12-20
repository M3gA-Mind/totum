"""Chance. A distribution is a dictionary from each outcome to how likely it is."""

from math import comb as _comb
from math import factorial as _factorial

_counting = use("counting")


def _possible(chance):
    """Whether a chance lies between 0 and 1, or
    agrees with one of them, given its error.
    """
    return (agrees(chance, 0) or chance > 0) and (agrees(chance, 1) or chance < 1)


@law(
    always=(
        "A probability distribution assigns shares between 0 and 1 that sum to one by definition."
    ),
    source=(
        "OpenStax Introductory Statistics 2e, §4.1, Probability Distribution Function for"
        " a Discrete Random Variable"
    ),
)
def chances_add_to_one(distribution):
    """Every chance is between 0 and 1, and together they make 1."""
    chances = distribution.values()
    return all(_possible(chance) for chance in chances) and agrees(sum(chances), 1)


@law(
    always="Independence is defined by the product rule for joint probability.",
    source=(
        "OpenStax Introductory Statistics 2e, §3.3, Two Basic Rules of Probability, the "
        "multiplication rule"
    ),
)
def independent(both, first, second):
    """If neither event affects the other, the chance of both is the product of their chances."""
    return agrees(both, first * second)


@law(
    always="The probability of a union is the sum of both chances less their intersection.",
    source=(
        "OpenStax Introductory Statistics 2e, §3.3, Two Basic Rules of Probability, the "
        "addition rule"
    ),
)
def either(one_or_other, first, second, both):
    """The chance of either event is the sum of their chances, without counting both twice."""
    return agrees(one_or_other, first + second - both)


def mean(distribution):
    """The average of a distribution over numbers or quantities."""
    return sum(outcome * chance for outcome, chance in distribution.items())


def variance(distribution):
    """The average squared distance from the mean."""
    middle = mean(distribution)
    return sum((outcome - middle) ** 2 * chance for outcome, chance in distribution.items())


def spread(distribution):
    """The standard deviation: the typical distance from the mean."""
    return sqrt(variance(distribution))


def binomial(successes, tries, chance):
    """The chance of exactly this many successes in independent tries."""
    _counting.no_truth_values(successes=successes, tries=tries)
    # How many ways there are to choose which
    # tries succeed; each way has the same chance.
    ways = _comb(tries, successes)
    return ways * chance**successes * (1 - chance) ** (tries - successes)


def poisson(events, expected):
    """The chance of this many independent rare events, when `expected` happen on average."""
    _counting.no_truth_values(events=events)
    return exp(-expected) * expected**events / _factorial(events)


# A fair die, and the number of heads in five flips of a fair coin.
_die = {face: exact("1/6") for face in range(1, 7)}
_five_flips = {heads: binomial(heads, 5, exact("1/2")) for heads in range(6)}


@theorem
def a_fair_die_adds_up():
    """The chances of a fair die, and of each
    number of heads in five flips, add up to 1.
    """
    return chances_add_to_one(_die) and chances_add_to_one(_five_flips)


@theorem
def a_loaded_die_must_still_add_up():
    """A die cannot show six half the time while
    its other faces keep 1/6: that adds to 4/3.
    """
    return not chances_add_to_one(_die | {6: exact("1/2")})


@theorem
def a_die_averages_three_and_a_half():
    """A fair die averages exactly 7/2, and its
    squared distance from that averages 35/12.
    """
    return mean(_die) == exact("7/2") and variance(_die) == exact("35/12")


@theorem
def two_dice_rarely_both_show_six():
    """Two dice both show six with chance 1/36, the product of their chances.

    That is because neither die affects the other.
    """
    return independent(exact("1/36"), _die[6], _die[6])


@theorem
def at_least_one_six_in_two_rolls():
    """At least one six in two rolls has chance 1/6 + 1/6 - 1/36 = 11/36."""
    return either(exact("11/36"), _die[6], _die[6], exact("1/36"))


@theorem
def rare_events_follow_poisson():
    """With many tries and a small chance, counting successes one by one gives the same answer."""
    # 100,000 tries, each with a chance of 3
    # in 100,000, so 3 successes are expected.
    counted = binomial(2, 100_000, exact("3/100000"))
    return abs(counted - poisson(2, 3)) < exact("0.00001")
