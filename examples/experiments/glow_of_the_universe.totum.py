"""The glow of the universe, measured by the COBE satellite in 1990.

Microwaves come from everywhere in the sky, by day and by night. If the universe was once hot and
thick all over, they are its light, stretched by the growth of space. Then they must have the
colours of a black body, which Planck's law gives. No star or dust cloud does that so well.

The FIRAS instrument looked at the sky and at a black body that it had on board, and compared the
two at 43 frequencies. John Mather showed the first spectrum in January 1990, from nine minutes of
looking, and the astronomers in the hall stood up and clapped (Physics Today 59 (12), 18, 2006).

What was measured is the difference between the two, and the team published what was left of it at
each frequency after they had chosen the best temperature and taken away the light of our galaxy. So
these numbers cannot show the temperature, and this program does not claim it. But they could have
shown that the shape is wrong, or that the sky is fainter than the black body on board. The
temperature is checked against others, who used rockets, balloons, the South Pole, and gas between
the stars.
"""

from totum.numbers.units import middle

# The library's constants, its rules for errors, the growth of space, and the
# oldest light.
use("sources")
source("srianand-2008", "Srianand and others, A&A 482, L39 (2008)", year=2008)

constants = use("constants")
errors = use("errors")
expansion = use("expansion")
oldest = use("oldest_light")

# The speed of light, Planck's constant, and Boltzmann's constant.
c, h, k = constants.speed_of_light, constants.planck, constants.boltzmann

# The frequency as waves per centimetre, what the sky gave more than the black body, and the
# standard error of that. Both are brightness in kilojanskys per steradian, where the sky has up to
# 385,000.
# Fixsen et al., ApJ 473, 576 (1996), table 4
table = (
    "2.27 5 14; 2.72 9 19; 3.18 15 25; 3.63 4 23; 4.08 19 22; 4.54 -30 21; 4.99 -30 18; "
    "5.45 -10 18; 5.90 32 16; 6.35 4 14; 6.81 -2 13; 7.26 13 12; 7.71 -22 11; 8.17 8 10; "
    "8.62 8 11; 9.08 -21 12; 9.53 9 14; 9.98 12 16; 10.44 11 18; 10.89 -29 22; 11.34 -46 22; "
    "11.80 58 23; 12.25 6 23; 12.71 -6 23; 13.16 6 22; 13.61 -17 21; 14.07 6 20; 14.52 26 19; "
    "14.97 -12 19; 15.43 -19 19; 15.88 8 21; 16.34 7 23; 16.79 14 26; 17.24 -33 28; 17.70 6 30; "
    "18.15 26 32; 18.61 -26 33; 19.06 -6 35; 19.51 8 41; 19.97 26 55; 20.42 57 88; "
    "20.87 -116 155; 21.33 -432 282"
)
unit = quantity("1e-20 J m^-2")  # A megajansky per steradian.

# The temperature of the black body; the comment above `sky` says why.
warm = quantity("2.725 K")


def with_quanta(waves, temperature=warm):
    """Planck, 1900: light comes in portions, and large ones are rare."""
    return middle(oldest.intensity(waves, temperature) / unit)


def without_quanta(waves, temperature=warm):
    """Rayleigh and Jeans: every wave gets the same energy, so there is ever more at high ones."""
    return middle(2 * (waves * c) ** 2 * k * temperature / c**2 / unit)


def as_wien_had_it(waves, temperature=warm):
    """Wien, 1896: right at high frequencies, and too faint at low ones."""
    often = waves * c
    return middle(2 * h * often**3 / c**2 * exp(-h * often / (k * temperature)) / unit)


# Measured: each frequency, the sky's excess, and its error, in megajanskys.
leftovers = []
for row in table.split("; "):
    waves, more, error = row.split()
    more = middle(measured(f"{more}({error})", "fixsen-1996")) / 1000
    leftovers.append((exact(waves) / quantity("1 cm"), more, exact(error) / 1000))

# The brightness of the sky, put together again: the black body, and what the sky gave more. The
# team did the same with 2.728 K. Their later work on the thermometers made that 2.725 K.
sky = [(waves, with_quanta(waves) + more, error) for waves, more, error in leftovers]

# What is left over if the sky is a black body: a sum of squares, in errors.
left = sum((more / error) ** 2 for _, more, error in leftovers)


def left_by(law, temperature=warm):
    """The same for another law, after stretching its curve up or down until it fits best."""
    # Least squares: the best factor is the curve against the sky, over the
    # curve against itself.
    curve = [law(waves, temperature) for waves, _, _ in sky]
    sure = sum((x / error) ** 2 for x, (_, _, error) in zip(curve, sky, strict=True))
    factor = sum(x * y / error**2 for x, (_, y, error) in zip(curve, sky, strict=True)) / sure

    # What is left with that factor, in errors.
    return middle(
        sum(((y - factor * x) / error) ** 2 for x, (_, y, error) in zip(curve, sky, strict=True))
    )


# What the law without quanta leaves, for comparison.
left_without = left_by(without_quanta)

# Wien's law may choose its temperature as well, from 2 K to 4 K.
left_wien = min(left_by(as_wien_had_it, quantity("0.05 K") * n) for n in range(40, 81))


def strength():
    """How much stronger the sky is than a black body, as a share, and the standard error of that.

    The temperature may shift as well, as a small shift looks much like a change in strength. So two
    curves are fitted to the leftovers at once: the black body, and how it grows with temperature.
    """
    # How the black body changes with temperature, from a small step each way.
    small = quantity("0.0001 K")
    body = [with_quanta(waves) for waves, _, _ in leftovers]
    warmer = [
        (with_quanta(waves, warm + small) - with_quanta(waves, warm - small)) / 2
        for waves, _, _ in leftovers
    ]

    # What is left at each frequency, for the two curves to explain.
    more = [y for _, y, _ in leftovers]

    def together(one, other):
        """Sum the products of two lists, weighted by 1 / error^2."""
        return sum(
            a * b / error**2 for a, b, (_, _, error) in zip(one, other, leftovers, strict=True)
        )

    # Least squares for two curves at once, by Cramer's rule: the share for the
    # black body, and its standard error.
    both = together(body, warmer)
    whole = together(body, body) * together(warmer, warmer) - both**2
    share = (
        together(body, more) * together(warmer, warmer) - both * together(warmer, more)
    ) / whole
    return middle(share), middle(sqrt(together(warmer, warmer) / whole))


# How much stronger the sky is than a black body, and its standard error.
stronger, unsure = strength()

# Others who measured the temperature of the glow, with errors of 50 mK or less, and not with FIRAS.
# Fixsen, ApJ 707, 916 (2009), table 2
others = [
    (middle(measured(f"{kelvin}({error})", "fixsen-2009")), exact(error) / 1000)
    for kelvin, error in (
        ("2.700", 40),
        ("2.740", 50),
        ("2.783", 25),
        ("2.750", 40),
        ("2.736", 17),
        ("2.640", 39),
        ("2.712", 20),
        ("2.796", 39),
        ("2.729", 31),
        ("2.730", 14),
        ("2.694", 32),
        ("2.721", 10),
        ("2.731", 5),
    )
]


@theorem
def the_sky_has_the_colours_of_a_black_body():
    """What is left at the 43 frequencies adds up to 45, and 40 give or take 9 is a good fit.

    It is 40 because the team had fitted the temperature and the light of our galaxy before. They
    count it so themselves, and give 46 (section 6.1). The small links between the errors of
    neighbouring frequencies are left out here.
    """
    # By chance alone, 40 squares in errors add up to 40, give or take the root
    # of 80. Allow two of those.
    return left < 40 + 2 * sqrt(exact(2 * 40))


@theorem
def nothing_thinned_the_light_out():
    """Next to the black body on board it is as strong, to two parts in ten thousand.

    Light that spreads out from a warm body gets thinner and keeps its colours. Light that fills a
    growing universe gets thinner and redder at once, so that it stays a black body, only cooler.

    The temperature is free here, and three standard errors are allowed. They are errors by chance.
    The scale of the thermometers is known to a thousandth of a kelvin, so against an ideal black
    body at a given temperature the strength would be sure only to 1.4 parts in a thousand.
    """
    # Even three standard errors from what was found, it is within two parts in
    # ten thousand.
    return abs(stronger) + 3 * unsure < exact("0.0002")


@theorem
def older_laws_cannot_explain_it():
    """That of Wien, and the one for waves without quanta, which Rayleigh and Jeans worked out.

    Both may choose their own strength, and Wien's its temperature too. They still miss by over a
    hundred thousand times as much.
    """
    return left_without > 100_000 * left and left_wien > 100_000 * left


@theorem
def others_found_the_same_temperature():
    """Thirteen measurements without FIRAS agree with each other, and with its 2.7249(10) K.

    That one comes from the thermometers on its own black body.
    """
    # The best mean of the thirteen, and FIRAS's own temperature, measured with
    # its thermometers.
    mean, spread = errors.best_mean(others)
    thermometer = middle(measured("2.7249(10)", "fixsen-2009"))

    # The two may differ by up to twice their errors together, and the thirteen
    # must agree.
    apart = errors.together(spread, exact("0.001"))
    return abs(middle(mean) - thermometer) < 2 * apart and errors.readings_are_consistent(others)


@theorem
def it_was_hotter_when_the_universe_was_smaller():
    """Gas in a galaxy far away was warmed to 9.15(72) K, when all distances were 3.4 times smaller.

    That is how strongly its carbon monoxide turned, from the light it took out of a quasar behind
    it (Srianand and others, A&A 482, L39, 2008). The glow should have been at 9.3 K then, so it is
    not something near us. They worked out that bumps between the molecules add hardly anything.
    """
    # The measurement, from the gas, and the prediction for the glow when
    # distances were 1 + 2.41837 times smaller: today's temperature, that many
    # times higher.
    gas = measured("9.15(72) K", "srianand-2008")
    then = middle(expansion.temperature_at(1 / (1 + exact("2.41837"))))

    # They agree within two errors, and the gas is far warmer than the glow is
    # today.
    one = quantity("0.72 K")
    return abs(middle(gas) - then) < 2 * one and middle(gas) - warm > 5 * one


def drawing(rows=14):
    """Brightness against frequency. Each * is the sky.

    Each ~ is light without quanta at 2.725 K, which soon leaves the picture at the top.
    """
    # One row for each 30 megajanskys, from the top down, and one column for
    # each frequency.
    lines = []
    for level in range(rows, -1, -1):
        cells = ""
        for waves, seen, _ in sky:
            mark = "~" if round((without_quanta(waves) / 30).value) == level else " "
            cells += "*" if round((seen / 30).value) == level else mark
        lines.append(f"{level * 30:4} |{cells}".rstrip())
    return lines


# Prints:
#     left over, for 43 frequencies: 45 with Planck's law, 14 million with Wien's,
#     and 7040 million if light had no quanta
#     next to a black body it is stronger by 0.7 parts in 100,000, give or take 4.2
#     temperature that others found: 2.729 K
#
#     brightness (megajanskys per steradian), from 2.3 to 21.3 waves per centimetre
#     * the sky, ~ light without quanta at 2.725 K
#      420 |
#      390 |~     ***
#      360 |    **   **
#      330 |   *       **
#      300 |  *          *
#      270 |              *
#      240 | *             **
#      210 |*                *
#      180 |                  *
#      150 |                   **
#      120 |                     **
#       90 |                       ***
#       60 |                          ***
#       30 |                             *******
#        0 |                                    *******
@main
def look_at_the_sky():
    """Print what each law leaves, what others found, and a picture."""
    kelvin = middle(errors.best_mean(others)[0]).value
    print(f"left over, for 43 frequencies: {float(left.value):.0f} with Planck's law,", end=" ")
    print(f"{float(left_wien.value) / 1_000_000:.0f} million with Wien's,")
    print(f"and {float(left_without.value) / 1_000_000:.0f} million if light had no quanta")
    print(f"next to a black body it is stronger by {float(stronger.value) * 100_000:.1f}", end=" ")
    print(f"parts in 100,000, give or take {float(unsure.value) * 100_000:.1f}")
    print(f"temperature that others found: {float(kelvin):.3f} K")
    print()
    print("brightness (megajanskys per steradian), from 2.3 to 21.3 waves per centimetre")
    print("* the sky, ~ light without quanta at 2.725 K")
    print("\n".join(drawing()))
