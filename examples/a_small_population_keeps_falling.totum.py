"""An abstract population below its growth threshold falls below any positive margin.

Based on the Problems of Life catalog [growth threshold problem](https://api.problemsoflife.xyz/api/catalog/too-few-to-recover/problem.totum.py).
"""

kinetics = use("kinetics")
amount = unknown("amount", role="state", description="normalized population size")
initial = unknown("initial", role="parameter", description="initial population size")
threshold = unknown(
    "threshold", role="parameter", description="population at which net growth changes sign"
)
capacity = unknown("capacity", role="parameter", description="carrying capacity of the model")
coefficient = unknown("coefficient", role="parameter", description="positive rate coefficient")
margin = unknown("margin", role="tolerance", description="positive target bound on population size")

decay = kinetics.rate(coefficient, [amount, threshold - amount, capacity - amount], [1, 1, 1])
rates = [(amount, -decay)]
cutoff = unknown(
    "cutoff",
    role="derived",
    definition=margin / 2,
    description="working bound below the requested margin",
)
minimum_decay = kinetics.rate(
    coefficient, [cutoff, threshold - initial, capacity - initial], [1, 1, 1]
)
sample_parameters = [
    initial == 1,
    threshold == 2,
    capacity == 3,
    coefficient == 1,
    margin == exact("99/100"),
]
example = [amount == 1, *sample_parameters]
settled_example = [amount == exact("1/4"), *sample_parameters]


@theorem
def the_population_stays_positive_and_below_its_start():
    """Every positive start below the threshold stays positive and cannot grow."""
    with given(
        initial > 0, initial < threshold, threshold < capacity, coefficient > 0, example=example
    ):
        return lasts(
            rates,
            always=[amount > 0, amount < threshold],
            never_falls=[amount <= initial],
            example=example,
        )


@theorem
def the_population_reaches_the_working_bound():
    """While above the working bound it loses population at a fixed minimum rate."""
    with given(
        initial > 0,
        initial < threshold,
        threshold < capacity,
        coefficient > 0,
        margin > 0,
        example=example,
    ):
        return eventually(
            amount <= cutoff,
            rates,
            by=minimum_decay,
            throughout=[amount <= initial],
            example=example,
        )


@theorem
def the_population_stays_below_the_working_bound():
    """The working bound holds once reached, while below the initial size."""
    with given(initial > 0, initial < threshold, threshold < capacity, coefficient > 0):
        return lasts(
            rates,
            always=[],
            never_falls=[amount <= cutoff],
            throughout=[amount > 0, amount <= initial],
            example=settled_example,
        )


@theorem
def the_working_bound_is_below_the_margin():
    """The positive margin is larger than the bound used in the proof."""
    with given(margin > 0, amount <= cutoff):
        return show(amount < margin)


@theorem
def a_small_population_does_not_recover_in_this_model():
    """Combine the declining trajectory and the positive margin without assuming it at the start."""
    with given(
        initial > 0,
        initial < threshold,
        threshold < capacity,
        coefficient > 0,
        margin > 0,
        example=example,
    ):
        return joined(
            [
                the_population_stays_positive_and_below_its_start,
                the_population_reaches_the_working_bound,
                the_population_stays_below_the_working_bound,
                the_working_bound_is_below_the_margin,
            ],
            rates,
            start=[amount == initial],
            always=[amount < margin],
            example=example,
        )


@theorem(example=example)
def the_sample_falls_below_its_margin():
    """Check a bounded trajectory from one exact start."""
    return encloses(
        rates, start=example, time=exact("1/40"), always=[amount > 0], goal=[amount < margin]
    )


# Prints:
#
#     The checked sample falls below its population margin.
@main
def show_population_check():
    """Report the checked sample trajectory."""
    print("The checked sample falls below its population margin.")
