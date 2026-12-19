"""Two photons meet at a half-silvered mirror, and leave together (Hong, Ou, and Mandel, 1987).

A crystal turned single photons of ultraviolet light into pairs. One photon of each pair came to a
mirror from each side. If photons were like coins, they would leave on different sides half of the
time. But if they arrive at the same moment, nobody can say whether both passed or both were
reflected. These two ways cancel, and the photons leave on the same side.

By moving the mirror, the two were made to arrive one after the other, and the pairs of clicks came
back. The width of that dip measured a time of about 100 fs, though detectors are far slower.
All measured numbers are from Phys. Rev. Lett. 59, 2044 (1987). It gives no errors for them, so one
in the last digit is assumed here.
"""

# The laws this experiment rests on, each a program in the library.
source("hong-ou-mandel-1987", "Hong, Ou, and Mandel, Phys. Rev. Lett. 59, 2044 (1987)", year=1987)

constants = use("constants")
light = use("quantum_light")

# The speed of light, and the paper that every measured number comes from.
c = constants.speed_of_light
source = "hong-ou-mandel-1987"

# The filters in front of the detectors let a band "of order 5e12 Hz" pass. This is no more than a
# rough size, so what follows from it is rough as well.
band = 2 * pi * quantity("5e12 Hz")

# How much the mirror reflects for each part that it lets pass.
reflected_for_passed = measured("0.95(1)", source)
passed = 1 / (1 + exact("0.95"))  # A state needs an exact number. What that hides is shown below.

# The dip is this wide at half height, in how far the mirror was moved.
moved = measured("16(1) um", source)

# Units to count in: a micrometre, and a femtosecond, 1e-15 s.
micrometre, femtosecond = quantity("1 um"), quantity("1 fs")


def delay(distance):
    """How much later one photon comes, if the mirror is moved. Its image moves twice as far."""
    return 2 * distance / c


def alike(late):
    """How like each other two photons are, if one comes this much later. 1 is fully.

    Their colors are spread like a bell around half of the ultraviolet one, and are opposite for the
    two, as they share one energy. It is the share of the wave of one that meets that of the other.
    """
    return exp(-((band * late) ** 2) / 2)


def chance_apart(late):
    """The chance that the two leave on different sides, from adding photons to beams."""
    return light.alike(alike(late), passed)


def color_by_color(late):
    """The same, for one pair of colors at a time, where only the two ways are added.

    If one photon is bluer by some frequency, the other is redder by as much. Coming later turns the
    way in which both pass against that in which both are reflected, by twice that frequency times
    the delay.

    From one color to the next, that may turn by half a turn at most. With wider steps the colors
    would fall into step again after some delay, and photons far apart would seem to meet.
    """
    half_turns = 8 * band * abs(late) / pi  # From the middle to the edge, at four widths.

    # Enough steps that from one colour to the next the turn is at most half.
    steps = max(60, int(half_turns.value) + 1)

    # The chance of parting, averaged over pairs of colours, each weighed by how
    # bright the band is there.
    total, weights = exact(0), exact(0)
    for k in range(-steps, steps + 1):
        bluer = band * 4 * k / steps  # Out to four widths of the band.
        weight = exp(-((bluer / band) ** 2))

        # They part if both pass, turned by the delay, or if both are
        # reflected, each a quarter turn behind: two quarter turns make -1.
        # The two ways are added, and may cancel.
        both_pass = passed * phase(2 * bluer * late)
        both_back = -(1 - passed)
        total += weight * (both_pass + both_back).probability
        weights += weight
    return total / weights


# One photon a picosecond later: far from the dip.
far = chance_apart(1000 * femtosecond)


@theorem
def photons_are_not_coins():
    """Far apart they part ways half of the time, and together in 1 case of 1500.

    The paper saw the clicks fall to "a few percent" of those far apart, and not as far as this. It
    says that the two beams probably did not overlap fully. Waves without photons could not get
    below half, as the paper quotes.
    """
    # The prediction at the bottom of the dip, when both come together.
    together = chance_apart(0 * femtosecond)
    return abs(far - 1 / 2) < exact("0.001") and 0 < together < 1 / 1500


@theorem
def an_uneven_mirror_hardly_matters():
    """What is left at the bottom, next to far away, is (R - T)^2 / (R^2 + T^2).

    It is below 0.4% even if 0.95 is off by three in the last digit. So the few percent that were
    seen do not come from the mirror.
    """
    # Divided through by T^2, with the measured R / T.
    uneven = (1 - reflected_for_passed) ** 2 / (1 + reflected_for_passed**2)
    return uneven < exact("0.004")


@theorem
def two_ways_that_cancel_are_enough():
    """For every pair of colors only two amplitudes are added. `quantum_light` counts photons."""
    # Compared at five delays, from together to far apart.
    return all(
        abs(color_by_color(x * femtosecond) - chance_apart(x * femtosecond)) < exact("1e-6")
        for x in (0, 13, 27, 50, 1500)
    )


# From half height to half height, the bell of `alike` squared is this wide.
expected = 2 * sqrt(log(exact(2))) / band


@theorem
def the_width_fits_the_filters_only_roughly():
    """The dip is 107 fs wide, and a band of 5e12 Hz gives 53 fs: half of that.

    So the band would have to be half as wide, and "of order 5e12 Hz" does not rule that out. The
    paper draws a curve that fits far better. But it takes the delay to be the distance over c,
    and says elsewhere that the time "should really be doubled".
    """
    # The dip is half as deep at half of `expected` from its middle, so it is
    # that wide. The measured width is the delay that moving the mirror makes.
    depth = far - chance_apart(0 * femtosecond)
    return (
        abs((far - chance_apart(expected / 2)) / depth - 1 / 2) < exact("1e-6")
        and abs(expected - 53 * femtosecond) < femtosecond
        and exact("1.6") < delay(moved) / expected < exact("2.4")
    )


@theorem
def a_mirror_measures_a_tenth_of_a_picosecond():
    """The abstract says about 100 fs. The errors assumed here leave 87 to 127 fs."""
    # The mirror was moved by 16 um, measured, which delays one photon 107 fs.
    return 85 * femtosecond < delay(moved) < 130 * femtosecond


# Prints:
#
#     one comes later by   pairs of clicks, 1 is far from the dip
#       -60 fs  0.971  #################################################
#       -48 fs  0.897  #############################################
#       -36 fs  0.722  ####################################
#       -24 fs  0.434  ######################
#       -12 fs  0.134  #######
#        +0 fs  0.001
#       +12 fs  0.134  #######
#       +24 fs  0.434  ######################
#       +36 fs  0.722  ####################################
#       +48 fs  0.897  #############################################
#       +60 fs  0.971  #################################################
#     width from the filters  53 fs, roughly
#     width measured         107 fs
#
@main
def let_one_come_later():
    """Print the dip in clicks as one photon comes later, and how wide it is."""
    print("one comes later by   pairs of clicks, 1 is far from the dip")

    # The pairs of clicks at each delay, next to those far from the dip.
    for x in range(-60, 61, 12):
        share = float((chance_apart(x * femtosecond) / far).value)
        print(f"  {x:+3d} fs  {share:5.3f}  {'#' * round(share * 50)}")

    # The width that the filters predict, and the width that was measured.
    print(f"width from the filters {float((expected / femtosecond).value):3.0f} fs, roughly")
    print(f"width measured         {float((delay(moved) / femtosecond).value):3.0f} fs")
