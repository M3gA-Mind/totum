"""A dimensionless logistic resource runs out under constant extraction.

Based on the Problems of Life [overfishing problem](
https://api.problemsoflife.xyz/api/catalog/overfishing-empties-the-stock/problem.totum.py).
The variables here are dimensionless mathematical quantities. This is not a model of a fishery,
or a claim about any species or measured stock.
"""

kinetics = use("kinetics")
stock = unknown("stock", role="state", description="dimensionless resource stock")
time = unknown("time", role="state", description="dimensionless elapsed time")
growth = unknown(
    "growth", role="parameter", description="dimensionless intrinsic growth rate", above=0
)
capacity = unknown(
    "capacity", role="parameter", description="dimensionless carrying capacity", above=0
)
catch = unknown("catch", role="parameter", description="dimensionless constant extraction rate")
deadline = unknown("deadline", role="parameter", description="dimensionless deadline")
excess_catch = unknown(
    "excess_catch",
    role="derived",
    definition=catch - growth * capacity / 4,
    description="extraction above the logistic growth maximum",
)

# The logistic rate is written with the reusable mass-action rate law from `kinetics`.
recruitment = kinetics.rate(growth / capacity, [stock, capacity - stock], [1, 1])
rates = [(stock, recruitment - catch), (time, 1)]
sample = [stock == 1, time == 0, growth == 1, capacity == 4, catch == 2, deadline == 1]


@theorem
def excess_extraction_reaches_zero_by_the_deadline():
    """Bound the first time the stock reaches zero, for motions that continue that long.

    The derivative of `-stock` is at least `catch - growth * capacity / 4`, since the
    difference is `growth / capacity * (stock - capacity / 2)**2`. `hits` checks that inequality
    for every state and uses continuity to show an exact zero, not just a negative stock.
    """
    with given(growth > 0, capacity > 0, excess_catch > 0, example=sample):
        return hits(
            -stock,
            rates,
            rising_by=excess_catch,
            clock=time,
            deadline=deadline,
            using=[growth / capacity * (stock - capacity / 2) ** 2 >= 0],
            example=sample,
        )


@theorem(example=sample)
def an_exact_start_reaches_zero_by_one_time_unit():
    """Replay the motion from stock 1 until it reaches zero before time 1."""
    return reaches(
        rates,
        start=sample,
        goal=[stock == 0, time <= deadline],
        within=1,
        digits=12,
    )


# Prints:
#
#     The dimensionless stock reaches zero before its deadline.
@main
def show_extraction_check():
    """Report the exact-start motion check."""
    print("The dimensionless stock reaches zero before its deadline.")
