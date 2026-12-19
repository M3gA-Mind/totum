"""Bound the height predicted by the ideal capillary balance for water.

The parameter bounds are the hypotheses of the Problems of Life [capillary rise problem](https://api.problemsoflife.xyz/api/catalog/capillarity-cannot-lift-sap-up-a-tree/problem.totum.py).
"""

surfaces = use("surfaces")
tension = unknown(
    "tension", "N/m", above=0, role="parameter", description="surface tension of the liquid"
)
density = unknown(
    "density", "kg/m^3", above=0, role="parameter", description="mass density of the liquid"
)
gravity = unknown(
    "gravity", "m/s^2", above=0, role="parameter", description="local gravitational acceleration"
)
radius = unknown(
    "radius", "m", above=0, role="parameter", description="radius of the cylindrical tube"
)
wetting = unknown(
    "wetting", between=(0, 1), role="parameter", description="cosine of the contact angle"
)
lift = unknown(
    "lift",
    "m",
    role="derived",
    definition=2 * wetting * surfaces.capillary_length(tension, density, gravity) ** 2 / radius,
    description="height predicted by the ideal capillary balance",
)

largest_tension = quantity("0.0728 N/m")
least_density = quantity("997 kg/m^3")
least_gravity = quantity("9.78 m/s^2")
least_radius = quantity("10 um")
limit = quantity("1.5 m")

example = [
    tension == largest_tension,
    density == least_density,
    gravity == least_gravity,
    radius == least_radius,
    wetting == 1,
]


@theorem(example=example)
def the_ideal_rise_is_below_one_and_a_half_metres():
    """In this range, the ideal balance gives a height below 1.5 m at every contact cosine."""
    with given(
        tension <= largest_tension,
        density >= least_density,
        gravity >= least_gravity,
        radius >= least_radius,
        example=example,
    ):
        return show(lift < limit)


# Prints:
#
#     The ideal capillary rise is below 1.5 m for the stated bounds.
@main
def show_capillary_limit():
    """Report the result for the stated ideal model."""
    print("The ideal capillary rise is below 1.5 m for the stated bounds.")
