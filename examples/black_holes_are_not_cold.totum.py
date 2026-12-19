"""Why a black hole with entropy must be warm.

Bardeen, Carter and Hawking (1973) compared the surface gravity of a classical black
hole to temperature. Bekenstein proposed that its area measures entropy. The library
shows that for a subextremal Kerr black hole, positive entropy per unit area and the
first law give a positive temperature. In the model of heat transfer to a warmer hole
that emits nothing, a colder room loses more entropy than the hole gains.

Hawking's mode-mixing result gives a temperature for a nonrotating hole of one solar
mass. The thermodynamic argument alone gives no value for the temperature.
"""

_holes = use("rotating_black_holes")
_quanta = use("hawking_quanta")
_solar = use("stars").solar_mass

assert _holes.the_first_law_holds_for_every_mass_and_spin()
assert _holes.an_entropy_makes_a_black_hole_warm()
assert _holes.a_warm_hole_that_never_shines_breaks_the_second_law()


# Prints:
#
#     a black hole of one sun: 61.7 billionths of a kelvin, not zero
@main
def take_its_temperature():
    """Print the temperature that Hawking found in 1974 for a black hole of one sun."""
    warmth = _quanta.temperature_of_pull(_quanta.pull_of_a_still_hole(_solar)) / quantity("1 K")
    billionths = float(warmth.value * 10**9)
    print(f"a black hole of one sun: {billionths:.1f} billionths of a kelvin, not zero")
