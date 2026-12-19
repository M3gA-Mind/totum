"""Check a finite approach to coexistence in a three-coordinate mathematical model.

The [coexistence problem](https://api.problemsoflife.xyz/api/catalog/two-prey-predator-coexistence-attracts/problem.totum.py)
asks for global attraction. This example checks one nonstationary start from the catalog's
coefficient case, using a finite enclosure.
"""

kinetics = use("kinetics")
margin = unknown("margin", role="tolerance", description="radius of the target ball around rest")

# Coefficients of the catalog's exact case, with unit carrying capacity for both prey and unit loss
# for the consumer.
r1, r2 = 2, 1
a12, a21 = exact("1/2"), exact("1/4")
a13, a23 = 1, 1
a31, a32 = exact("3/2"), 2

# Eliminate the consumer coordinate from the two prey balances. Together with the consumer
# balance, this gives a two-by-two linear system for the prey coordinates at rest.
m = r1 * a23 - a21 * a13
n = r2 * a13 - a12 * a23
offset = r1 * a23 - r2 * a13
denominator = m * a32 + n * a31
rest_first = (offset * a32 + n) / denominator
rest_second = (m - offset * a31) / denominator
rest_consumer = (r1 * (1 - rest_first) - a12 * rest_second) / a13

first_offset = unknown("first_offset", role="state", description="first prey deviation from rest")
second_offset = unknown(
    "second_offset", role="state", description="second prey deviation from rest"
)
consumer_offset = unknown(
    "consumer_offset", role="state", description="consumer deviation from rest"
)
first = unknown(
    "first",
    role="derived",
    definition=rest_first + first_offset,
    description="normalized size of the first prey population",
)
second = unknown(
    "second",
    role="derived",
    definition=rest_second + second_offset,
    description="normalized size of the second prey population",
)
consumer = unknown(
    "consumer",
    role="derived",
    definition=rest_consumer + consumer_offset,
    description="normalized size of the consumer population",
)

rates = [
    (
        first_offset,
        kinetics.rate(r1, [first, 1 - first], [1, 1])
        - kinetics.rate(a12, [first, second], [1, 1])
        - kinetics.rate(a13, [first, consumer], [1, 1]),
    ),
    (
        second_offset,
        kinetics.rate(r2, [second, 1 - second], [1, 1])
        - kinetics.rate(a21, [second, first], [1, 1])
        - kinetics.rate(a23, [second, consumer], [1, 1]),
    ),
    (
        consumer_offset,
        kinetics.rate(a31, [first, consumer], [1, 1])
        + kinetics.rate(a32, [second, consumer], [1, 1])
        - kinetics.rate(1, [consumer], [1]),
    ),
]
squared_distance = unknown(
    "squared_distance",
    role="derived",
    definition=first_offset**2 + second_offset**2 + consumer_offset**2,
    description="squared distance from the positive state of rest",
)
example = [
    first_offset == exact("1/80"),
    second_offset == 0,
    consumer_offset == 0,
    margin == exact("11/1000"),
]


@theorem(example=example)
def the_start_is_outside_the_target_ball():
    """The initial perturbation is deliberately larger than the target radius."""
    with given(first_offset == exact("1/80"), margin == exact("11/1000"), example=example):
        return show(first_offset > margin)


@theorem(example=example)
def the_sample_enters_the_target_ball():
    """Follow one exact positive start until it enters the smaller ball."""
    return encloses(
        rates,
        start=example,
        time=exact("1/5"),
        steps=16,
        always=[first > 0, second > 0, consumer > 0],
        goal=[squared_distance < margin**2],
    )


# Prints:
#
#     The checked sample enters the coexistence target ball.
@main
def show_coexistence_check():
    """Report the finite approach."""
    print("The checked sample enters the coexistence target ball.")
