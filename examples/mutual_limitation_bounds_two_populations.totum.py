"""Bound two dimensionless populations that help each other and limit themselves.

The [mutual limitation problem](https://api.problemsoflife.xyz/api/catalog/help-without-runaway/problem.totum.py)
asks when the self-limitation is enough to bound both modeled populations. The coordinates here
measure how far the scaled population is below the corresponding box edge.
"""

kinetics = use("kinetics")

r1 = unknown("r1", role="parameter", description="intrinsic growth rate of the first population")
r2 = unknown("r2", role="parameter", description="intrinsic growth rate of the second population")
a = unknown("a", role="parameter", description="self-limitation of the first population")
c = unknown("c", role="parameter", description="self-limitation of the second population")
b = unknown("b", role="parameter", description="effect of the second population on the first")
d = unknown("d", role="parameter", description="effect of the first population on the second")
s = unknown("s", role="parameter", description="scale of the bounding box relative to equilibrium")
u = unknown("u", role="state", description="first population's scaled distance below the box edge")
v = unknown("v", role="state", description="second population's scaled distance below the box edge")

determinant = unknown(
    "determinant",
    role="derived",
    definition=a * c - b * d,
    description="difference between products of self-limitation and mutual effects",
)
x_cap = unknown(
    "x_cap",
    role="derived",
    definition=s * (r1 * c + b * r2),
    description="first scaled population bound",
)
y_cap = unknown(
    "y_cap",
    role="derived",
    definition=s * (r2 * a + d * r1),
    description="second scaled population bound",
)
x = unknown(
    "x",
    role="derived",
    definition=x_cap - u,
    description="first population multiplied by the determinant",
)
y = unknown(
    "y",
    role="derived",
    definition=y_cap - v,
    description="second population multiplied by the determinant",
)

# Multiplying the populations by the determinant and dividing the time coordinate by it gives
# the scaled equations. The box condition is positivity of both gap coordinates.
u_rate = kinetics.rate((s - 1) * determinant * r1 - a * u + b * v, [x], [1])
v_rate = kinetics.rate((s - 1) * determinant * r2 + d * u - c * v, [y], [1])
rates = [(u, u_rate), (v, v_rate)]
example = [
    r1 == 1,
    r2 == 1,
    a == 2,
    c == 2,
    b == 1,
    d == 1,
    s == 2,
    u == exact("9/2"),
    v == exact("21/5"),
]


@theorem
def the_first_gap_rate_is_the_negative_first_population_rate():
    """Check the coordinate substitution in the first scaled equation."""
    return show(-u_rate == x * (determinant * r1 - a * x + b * y))


@theorem
def the_second_gap_rate_is_the_negative_second_population_rate():
    """Check the coordinate substitution in the second scaled equation."""
    return show(-v_rate == y * (determinant * r2 + d * x - c * y))


@theorem
def both_populations_stay_below_their_box_edges():
    """Positive gaps remain positive when the self-limitation product is larger."""
    with given(
        r1 > 0, r2 > 0, a > 0, b > 0, c > 0, d > 0, determinant > 0, s >= 1, example=example
    ):
        return lasts(rates, always=[u > 0, v > 0], example=example)


@theorem(example=example)
def the_sample_moves_inside_the_box():
    """Check the finite sample from two different positive population sizes."""
    return encloses(
        rates,
        start=example,
        time=exact("1/20"),
        steps=32,
        always=[u > 0, v > 0, x > 0, y > 0],
        goal=[u < exact("9/2"), v < exact("21/5")],
    )


# Prints:
#
#     The sample grows while both populations stay inside the box.
@main
def show_the_sample():
    """Report the checked trajectory in the bounding box."""
    print("The sample grows while both populations stay inside the box.")
