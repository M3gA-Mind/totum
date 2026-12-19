"""Three abstract reservoirs exchange material in a closed cycle.

The transfers depend on the amounts in the reservoirs. For every positive choice of initial
amounts and transfer rates, all three amounts stay positive and their total stays fixed.

Based on the Problems of Life [closed-reservoir problem](https://api.problemsoflife.xyz/api/catalog/sealed-jar-keeps-its-nutrient/problem.totum.py).
"""

kinetics = use("kinetics")

# These three pools are generic quantities of material, in a fixed one-litre volume.
one = unknown("reservoir one", "mol", role="state", description="amount in the first pool")
two = unknown("reservoir two", "mol", role="state", description="amount in the second pool")
three = unknown("reservoir three", "mol", role="state", description="amount in the third pool")

# The total is a formula of the changing amounts, not another free value.
total = unknown(
    "total amount",
    "mol",
    role="derived",
    description="sum of the three pool amounts",
    definition=one + two + three,
)
initial_total = unknown(
    "starting total", "mol", role="parameter", description="the total amount at the start"
)

# Each transfer coefficient stays fixed while the pools change.
exchange = unknown(
    "exchange rate",
    "mol^-1 s^-1",
    role="constant",
    description="rate for the first transfer",
)
drain = unknown("drain rate", "s^-1", role="constant", description="rate for the second transfer")
return_rate = unknown(
    "return rate", "s^-1", role="constant", description="rate for the third transfer"
)

reference_volume = quantity("1 L")
one_to_two = (
    kinetics.rate(
        exchange * reference_volume, [one / reference_volume, two / reference_volume], [1, 1]
    )
    * reference_volume
)
two_to_three = kinetics.rate(drain, [two / reference_volume], [1]) * reference_volume
three_to_one = kinetics.rate(return_rate, [three / reference_volume], [1]) * reference_volume

# The same three transfers enter one pool and leave another, so they cancel in the sum.
TRANSFERS = [
    (one, three_to_one - one_to_two),
    (two, one_to_two - two_to_three),
    (three, two_to_three - three_to_one),
]

initial_state = [
    one == quantity("1 mol"),
    two == quantity("1 mol"),
    three == quantity("1 mol"),
    initial_total == quantity("3 mol"),
    exchange == quantity("1 mol^-1 s^-1"),
    drain == quantity("1 s^-1"),
    return_rate == quantity("1 s^-1"),
]


@theorem
def every_positive_start_keeps_positive_pools_and_its_total():
    """For all positive starts and rates, each pool stays positive and the sum stays fixed."""
    with given(total == initial_total):
        return lasts(
            TRANSFERS,
            always=[one > 0, two > 0, three > 0, exchange > 0, drain > 0, return_rate > 0],
            never_falls=[total - initial_total >= 0, initial_total - total >= 0],
            example=initial_state,
        )


@theorem
def a_numeric_run_stays_in_the_positive_pools():
    """For the example start and rates, a checked enclosure stays positive for one second."""
    return encloses(
        TRANSFERS,
        start=initial_state,
        time=quantity("1 s"),
        always=[one > 0, two > 0, three > 0],
        digits=6,
        steps=16,
    )


# Prints:
#
#     Three abstract reservoirs start with 1 mol each.
#     Their total remains 3 mol, and every pool stays positive for all time.
#     A separate checked enclosure keeps the example pools positive through 1 s.
@main
def describe_the_closed_cycle():
    """Print the exact example start and the two verified claims about it."""
    print("Three abstract reservoirs start with 1 mol each.")
    print("Their total remains 3 mol, and every pool stays positive for all time.")
    print("A separate checked enclosure keeps the example pools positive through 1 s.")
