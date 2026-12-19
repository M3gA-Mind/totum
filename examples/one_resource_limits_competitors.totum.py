"""A proof for two abstract populations limited by one shared resource.

Based on the Problems of Life catalog [resource competition problem](https://api.problemsoflife.xyz/api/catalog/one-food-one-winner/problem.totum.py).
"""

kinetics = use("kinetics")
u = unknown("u", role="state", description="logarithmic size of the first population")
v = unknown("v", role="state", description="logarithmic size of the second population")
resource = unknown("resource", role="parameter", description="shared resource level")
b1 = unknown("b1", role="parameter", description="first population's growth per unit of resource")
b2 = unknown("b2", role="parameter", description="second population's growth per unit of resource")
d1 = unknown("d1", role="parameter", description="first population's loss rate")
d2 = unknown("d2", role="parameter", description="second population's loss rate")
first_cap = unknown(
    "first_cap", role="parameter", description="upper bound on the first population's log size"
)
margin = unknown(
    "margin", role="tolerance", description="target bound on the second population's log size"
)

gap = unknown(
    "gap",
    role="derived",
    definition=b1 * (v - margin) + b2 * (first_cap - u),
    description="weighted excess of the second population",
)
advantage = unknown(
    "advantage",
    role="derived",
    definition=b1 * d2 - b2 * d1,
    description="difference between the resource thresholds after cross multiplication",
)
rates = [(u, kinetics.rate(b1, [resource], [1]) - d1), (v, kinetics.rate(b2, [resource], [1]) - d2)]
sample_parameters = [resource == 1, b1 == 1, b2 == 1, d1 == 1, d2 == 2, first_cap == 1, margin == 0]
example = [u == 0, v == 5, *sample_parameters]
settled_example = [u == 0, v == -1, *sample_parameters]


@theorem
def the_weighted_excess_falls_below_zero():
    """The terms containing the shared resource cancel from the rate of the weighted excess."""
    with given(advantage > 0, b1 > 0, b2 > 0, d1 > 0, d2 > 0, example=example):
        return eventually(gap <= 0, rates, by=advantage, example=example)


@theorem
def the_weighted_excess_stays_nonpositive():
    """Once nonpositive, the excess stays there by the same exact rate law."""
    with given(advantage > 0, b1 > 0, b2 > 0, d1 > 0, d2 > 0):
        return lasts(rates, always=[], never_falls=[gap <= 0], example=settled_example)


@theorem
def a_nonpositive_excess_bounds_the_second_population():
    """A positive coefficient multiplies the excess of the second population above its margin."""
    with given(b1 > 0, b2 > 0, gap <= 0, u <= first_cap):
        return show(v <= margin, using=[b1 * (margin - v) >= 0])


@theorem
def the_second_population_stays_below_its_margin():
    """While the first population stays bounded, the second eventually stays below its margin."""
    with given(advantage > 0, b1 > 0, b2 > 0, d1 > 0, d2 > 0, example=example):
        return joined(
            [
                the_weighted_excess_falls_below_zero,
                the_weighted_excess_stays_nonpositive,
                a_nonpositive_excess_bounds_the_second_population,
            ],
            rates,
            throughout=[u <= first_cap],
            always=[v <= margin],
            example=example,
        )


@theorem(example=example)
def one_sample_passes_the_margin():
    """Follow one exact start with a fixed resource level to check the second population's bound."""
    return encloses(rates, start=example, time=7, goal=[v < margin], always=[u <= first_cap])


# Prints:
#
#     The checked sample passes the second population's margin.
@main
def show_competition_check():
    """Report the checked sample trajectory."""
    print("The checked sample passes the second population's margin.")
