"""The glow of hot things, and the puzzle that started quantum physics.

Before 1900, theory gave every wave in a hot oven the same energy. Short waves are so many that
the oven would shine without limit. Planck let energy come only in lumps, and the sum closed.
"""

from totum import *

constants = use("constants")
stars = use("stars")
statistical = use("statistical_mechanics")

sun = stars.sun
STEPS = 120


def slices(shortest, longest):
    """Cut a range of wavelengths into slices, each wider than the last by the same factor."""
    step = log(longest / shortest) / STEPS
    middles = [shortest * exp((i + exact("1/2")) * step) for i in range(STEPS)]
    return [(wavelength, wavelength * step) for wavelength in middles]


def glow(shortest, longest, temperature):
    """The power per area that a black surface gives off between two wavelengths."""
    return sum(
        statistical.blackbody(wavelength, temperature) * width
        for wavelength, width in slices(shortest, longest)
    )


def old_glow(shortest, longest, temperature):
    """What theory said before Planck: each wave holds kT, whatever its length."""
    return sum(
        2
        * pi
        * constants.speed_of_light
        * constants.boltzmann
        * temperature
        / wavelength**4
        * width
        for wavelength, width in slices(shortest, longest)
    )


everything = quantity("100 nm"), quantity("100 um")
whole = glow(*everything, sun.temperature)
share_seen = glow(quantity("380 nm"), quantity("750 nm"), sun.temperature) / whole


@theorem
def the_sum_is_finite_and_right():
    expected = constants.stefan_boltzmann * sun.temperature**4
    return abs(whole / expected - 1) < exact("0.001")


@theorem
def before_planck_the_sum_ran_away():
    """Each time the shortest wavelength is halved, the old answer grows eightfold."""
    long, hot = quantity("100 um"), sun.temperature
    ratio = old_glow(quantity("50 nm"), long, hot) / old_glow(quantity("100 nm"), long, hot)
    return abs(ratio - 8) < exact("0.1") and old_glow(*everything, hot) > 100 * whole


@theorem
def both_agree_for_long_waves():
    long = quantity("1 mm"), quantity("2 mm")
    return abs(old_glow(*long, sun.temperature) / glow(*long, sun.temperature) - 1) < exact("0.01")


@theorem
def almost_half_of_sunlight_is_visible():
    """Eyes have adapted to where the light is."""
    return exact("0.4") < share_seen < exact("0.5")


@theorem
def the_whole_surface_gives_the_power_of_the_sun():
    return stars.star_is_a_blackbody(whole * 4 * pi * sun.radius**2, sun.radius, sun.temperature)


# Prints:
#
#     a person glows most at 9470 nm
#     glowing iron glows most at 2415 nm
#     the Sun glows most at 502 nm
#     44% of sunlight is visible
#
@main
def heat_things_until_they_glow():
    for name, temperature in (
        ("a person", quantity("306 K")),
        ("glowing iron", quantity("1200 K")),
        ("the Sun", sun.temperature),
    ):
        peak = statistical.peak_wavelength(temperature)
        print(f"{name} glows most at {float(peak.value * 10**9):.0f} nm")
    print(f"{float(share_seen.value):.0%} of sunlight is visible")
