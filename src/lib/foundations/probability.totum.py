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


_DURRETT = "Durrett, Probability: Theory and Examples, 5th ed. (Cambridge University Press, 2019), "


def _chances(any_of_them, chances):
    """There is at least one event, and every chance given lies between 0 and 1."""
    chances = tuple(chances)
    return len(chances) > 0 and all(_possible(chance) for chance in (any_of_them, *chances))


@law(when=_chances, source=_DURRETT + "theorem 1.1.1 (ii), subadditivity")
def at_most_the_sum(any_of_them, chances):
    """The chance that at least one of several events happens is at most the sum of their chances.

    It holds for any finite list of events, overlapping or not, with no independence assumed; it
    is an equality when no two of them can happen together. Boole's inequality, or the union bound.
    """
    return any_of_them <= sum(chances)


def _a_chance_and_a_mean(any_at_all, expected_count):
    """The chance lies between 0 and 1, and the expected count is not negative."""
    return _possible(any_at_all) and expected_count >= 0


@law(
    when=_a_chance_and_a_mean,
    source=_DURRETT + "theorem 1.6.4, Chebyshev's (Markov's) inequality with phi(x) = max(x, 0)",
)
def at_most_the_expected_count(any_at_all, expected_count):
    """The chance that a count is 1 or more is at most its mean: P(N >= 1) <= E[N].

    It holds for a count that is never negative and takes whole values, so that N >= 1 means that
    at least one thing was counted; nothing about how the things depend on each other is assumed.
    It is the union bound applied to the events N >= k, since E[N] is the sum over k >= 1 of
    P(N >= k). It is the first-moment step of a counting argument: if fewer than one is expected,
    there may be none.
    """
    return any_at_all <= expected_count


def _at_least(count, distribution):
    """The chance that a count is at least this."""
    return sum(chance for outcome, chance in distribution.items() if outcome >= count)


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


def _chance_of(event):
    """The chance that a fair die shows one of these faces."""
    return sum(_die[face] for face in event)


@theorem
def three_overlapping_events_on_a_die_have_at_most_their_summed_chance():
    """Low (1, 2, 3), even and below five (2, 4), and a multiple of three (3, 6): at least one
    happens with chance 5/6, below the sum 7/6. Disjoint faces 1, 2 and 3 meet the sum, 1/2. A
    chance of 1 for one of two single faces is refused, and a chance of 3/2 is outside the range.
    """
    events = ({1, 2, 3}, {2, 4}, {3, 6})
    sixth = exact("1/6")
    return (
        at_most_the_sum(_chance_of(set().union(*events)), [_chance_of(e) for e in events])
        and _chance_of(set().union(*events)) == exact("5/6")
        and at_most_the_sum(_chance_of({1, 2, 3}), [sixth, sixth, sixth])
        and _chance_of({1, 2, 3}) == sixth + sixth + sixth
        and not at_most_the_sum(1, [sixth, sixth])
        and not at_most_the_sum.applies(exact("3/2"), [sixth])
        and not at_most_the_sum.applies(0, [])
    )


@theorem
def at_least_one_head_is_no_likelier_than_the_mean_number_of_heads():
    """Five flips of a fair coin: at least one head has chance 31/32, below the mean 5/2, and the
    mean is the sum of the chances of at least 1, 2, 3, 4 and 5 heads. A count that is 0 or 1 meets
    the bound: one six in a roll has chance 1/6 and mean 1/6. A negative mean is outside the range.
    """
    one_six = {0: exact("5/6"), 1: exact("1/6")}
    tails = [_at_least(k, _five_flips) for k in range(1, 6)]
    return (
        at_most_the_expected_count(_at_least(1, _five_flips), mean(_five_flips))
        and _at_least(1, _five_flips) == exact("31/32")
        and mean(_five_flips) == exact("5/2") == sum(tails)
        and at_most_the_sum(_at_least(1, _five_flips), tails)
        and at_most_the_expected_count(_at_least(1, one_six), mean(one_six))
        and _at_least(1, one_six) == mean(one_six)
        and not at_most_the_expected_count(exact("1/2"), exact("1/3"))
        and not at_most_the_expected_count.applies(0, -1)
    )
