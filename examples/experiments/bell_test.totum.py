"""A Bell test: entangled spins share more than any plan agreed in advance could explain.

Two spins leave a source in opposite directions. Far apart, each is measured along one of two
axes. If every answer were settled before the spins parted, and nothing travelled between
them, a certain sum could not go beyond 2. Experiments without known loopholes broke that limit
in 2015 (Hensen et al., Nature 526, 682).
"""

from itertools import product

# The library's laws of errors, of chances, and of spin.
errors = use("errors")
probability = use("probability")
spin = use("spin")

# The two axes, in radians, that each side may measure along, a quarter turn
# apart. The second side's are turned by an eighth of a turn from the first's:
# these give the largest quantum sum. Each pair of axes is measured on 2000
# pairs of spins.
first_axes, second_axes = (0, pi / 2), (pi / 4, 3 * pi / 4)
PAIRS = 2000


def measured_correlation(a, b, seed):
    """Measure many pairs along two axes. The average is 1 if they always match."""
    # The results are drawn at random from the chances that quantum mechanics
    # gives the singlet, two spins that are always found opposite along the same
    # axis. No lab is involved.
    results = sample(spin.measure_pair(spin.singlet, a, b), PAIRS, seed)

    # A match counts +1 and a mismatch -1.
    return exact(sum(1 if one == other else -1 for one, other in results)) / PAIRS


# The measured sum: the CHSH sum (Clauser, Horne, Shimony, and Holt) of the four
# averages, each from pairs drawn with a seed of its own.
seeds = iter(range(1, 5))
quantum = abs(
    spin.chsh(lambda a, b: measured_correlation(a, b, next(seeds)), first_axes, second_axes)
)

# The other side of the bet: pairs that carry a plan with an answer for every axis.
plans = [((a, a2), (b, b2)) for a, a2, b, b2 in product((1, -1), repeat=4)]


def planned(plan):
    """The sum that a plan gives, whatever is measured."""
    # A plan says, for each side, the answer it gives along its first axis and
    # along its second.
    first, second = plan
    return abs(spin.chsh(lambda a, b: exact(first[a] * second[b]), (0, 1), (0, 1)))


# Each of the four averages is off by chance alone, by a spread of at most 1 / sqrt(PAIRS).
spread = errors.together(*[1 / sqrt(PAIRS)] * 4)


@theorem
def no_plan_goes_beyond_two():
    """A mixture of plans cannot beat the best of them."""
    return all(spin.local_limit(planned(plan)) for plan in plans)


@theorem
def the_measured_sum_breaks_the_limit_by_many_spreads():
    """The sum is above 2, Bell's limit for plans made in advance, by more than
    ten spreads.

    So no bad luck in the draws could explain it.
    """
    return not spin.local_limit(quantum) and quantum - 2 > 10 * spread


@theorem
def it_matches_what_quantum_mechanics_predicts():
    """Quantum mechanics predicts 2 sqrt(2), about 2.83, and the sum is within
    four spreads of it.

    The draws come from the chances of quantum mechanics, so this checks the
    sampling and the sum, and not nature. That nature breaks the limit too is
    what the experiments of 2015 found.
    """
    return abs(quantum - 2 * sqrt(2)) < 4 * spread


@theorem
def neither_side_can_send_a_message():
    """What one side sees on its own does not depend on the axis chosen by the other."""

    def first_up(b):
        """The chance that the first spin is up, along axis 0, whatever the
        second one shows.
        """
        chances = spin.measure_pair(spin.singlet, 0, b)
        return chances["up", "up"] + chances["up", "down"]

    return all(agrees(first_up(b), exact("1/2")) for b in second_axes) and all(
        probability.chances_add_to_one(spin.measure_pair(spin.singlet, 0, b)) for b in second_axes
    )


# Prints:
#
#     best plan made in advance: 2
#     8000 entangled pairs:    2.866
#
@main
def measure_entangled_pairs():
    """Prints the best sum a plan can give, and the sum that the entangled pairs
    gave.
    """
    print(f"best plan made in advance: {max(planned(plan) for plan in plans)}")
    print(f"{4 * PAIRS} entangled pairs:    {float(quantum):.3f}")
