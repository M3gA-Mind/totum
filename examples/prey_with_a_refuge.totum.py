"""A constant refuge keeps an abstract prey population inside its capacity.

The model is from the Problems of Life [constant-number refuge problem](
https://api.problemsoflife.xyz/api/catalog/refuge-keeps-prey-from-being-eaten-out/problem.totum.py).
"""

kinetics = use("kinetics")
prey = unknown("prey", "km^-2", role="state", description="prey per square kilometre")
predator = unknown("predator", "km^-2", role="state", description="predators per square kilometre")
capacity = unknown(
    "capacity", "km^-2", role="parameter", description="prey carrying capacity per square kilometre"
)
refuge = unknown(
    "refuge", "km^-2", role="parameter", description="prey density sheltered in the refuge"
)
growth_per_capacity = unknown(
    "growth_per_capacity",
    "km^2/yr",
    role="parameter",
    description="prey growth rate per unit of capacity",
)
loss = unknown(
    "loss", "yr^-1", role="parameter", description="predator loss rate in the absence of prey"
)
encounter = unknown(
    "encounter",
    "km^2/yr",
    role="parameter",
    description="encounter coefficient between exposed prey and predators",
)
yield_ = unknown("yield", role="parameter", description="predator growth per prey removed")
exposed = unknown(
    "exposed",
    "km^-2",
    role="derived",
    definition=prey - refuge,
    description="prey density outside the refuge",
)


# Use the same bilinear rate law for prey recovery and exposed encounters.
recovery = kinetics.rate(growth_per_capacity, [prey, capacity - prey], [1, 1])
taken = kinetics.rate(encounter, [exposed, predator], [1, 1])
rates = [(prey, recovery - taken), (predator, yield_ * taken - loss * predator)]
sample_time = quantity("0.1 yr")


example = [
    prey == quantity("3 km^-2"),
    predator == quantity("1 km^-2"),
    capacity == quantity("8 km^-2"),
    refuge == quantity("2 km^-2"),
    growth_per_capacity == quantity("0.125 km^2/yr"),
    loss == quantity("1 yr^-1"),
    encounter == quantity("1 km^2/yr"),
    yield_ == 1,
]


@theorem
def the_refuge_and_capacity_bound_the_prey():
    """The open prey interval and positive predator density persist throughout the motion."""
    with given(
        capacity > refuge,
        refuge > 0,
        growth_per_capacity > 0,
        loss > 0,
        encounter > 0,
        yield_ > 0,
        example=example,
    ):
        return lasts(rates, always=[prey > refuge, prey < capacity, predator > 0], example=example)


@theorem(example=example)
def a_sample_motion_stays_in_the_refuge_range():
    """Follow one exact start in bounded boxes for a tenth of a year."""
    return encloses(
        rates,
        start=example,
        time=sample_time,
        always=[prey > refuge, prey < capacity, predator > 0],
    )


# Prints:
#
#     The sample motion stays inside the refuge range.
@main
def show_refuge_check():
    """Report the checked sample trajectory."""
    print("The sample motion stays inside the refuge range.")
