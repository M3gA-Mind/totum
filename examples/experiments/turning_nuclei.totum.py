"""Nuclei turned over by a radio wave: the first magnetic resonance (Rabi and others, 1939).

A nucleus with spin is a tiny magnet. In a steady field it circles like a tilted top, and a radio
wave that keeps up with it can turn it over. Rabi's group sent a beam of molecules past two magnets
that bend it apart and together again. Between them was a steady field with a radio wave in it. At
just the right field the nuclei flipped, and their molecules missed the detector. This is how
hospital scanners and many qubits work today.

All measured numbers are from Phys. Rev. 55, 526 (1939), tables I and II. A field came back to the
same value within 0.1%, and its true size was known to 0.5%.
"""

from itertools import combinations

# The laws it builds on: magnets of nuclei, and spins turned by waves, as in
# qubits.
source("rabi-1939", "Rabi and others, Phys. Rev. 55, 526 (1939)", year=1939)
source("stone-0794", "Stone, INDC(NDS)-0794")

magnetic_moments = use("magnetic_moments")
physical_qubits = use("physical_qubits")

source = "rabi-1939"

# Table I: megacycles per second, the field in gauss at which the beam was weakest, and the first
# over the second, as printed there.
table = {
    "Li-6": "2.127 3405 624.6, 2.127 3400 625.6, 2.155 3455 623.8, 2.155 3446 625.3, "
    "1.714 2742 625.0, 1.714 2744 624.7, 2.193 3506 625.5, 2.193 3501 626.5",
    "Li-7": "5.611 3399 1651, 5.610 3400 1650, 6.587 3992 1650, 2.113 1278 1654, 5.552 3383 1651, "
    "5.621 3401 1653, 6.580 3981 1653, 3.517 2133 1649, 3.056 1862 1651, 3.084 1879 1652, "
    "3.129 1907 1651",
    "F-19": "5.634 1407 4001, 5.634 1409 3998, 7.799 1949 4001, 7.799 1953 3992, 7.799 1952 3995, "
    "4.204 1053 3994, 4.204 1055 3986",
}

# Each row split into its three numbers, and the spin of each nucleus.
readings = {name: [row.split() for row in rows.split(", ")] for name, rows in table.items()}
spins = {"Li-6": exact(1), "Li-7": exact("3/2"), "F-19": exact("1/2")}

# What is known today, in nuclear magnetons. These come from nuclei in liquids and gases, with far
# better fields, and not from the beams (Stone, INDC(NDS)-0794, 2019).
today = {
    "Li-6": measured("0.822043(3)", "stone-0794"),
    "Li-7": measured("3.256407(12)", "stone-0794"),
    "F-19": measured("2.628321(4)", "stone-0794"),
}

# A gauss is a ten-thousandth of a tesla.
gauss, megahertz = quantity("1e-4 T"), quantity("1 MHz")

# All fields may be off together by this factor, as they were found with the same coil.
true_size = measured("1.000(5)", source)

# And each may be off by this factor next to the others.
set_again = measured("1.000(1)", source)


def ratio(f, field):
    """Frequency over field. The field is good to 0.1%, next to the others."""
    return exact(f) * megahertz / (exact(field) * set_again * gauss)


def fits_its_row(f, field, printed):
    """Whether the printed ratio can come from the two numbers beside it, before rounding."""
    half = exact("1/2")
    digit = half / 10 ** len(printed.partition(".")[2])
    low = (exact(f) * 1000 - half) / (exact(field) + half) * 1000
    high = (exact(f) * 1000 + half) / (exact(field) - half) * 1000
    return low <= exact(printed) + digit and exact(printed) - digit <= high


def mean(numbers):
    """The average of a list of numbers."""
    return sum(numbers) / len(numbers)


def moment(name):
    """The size of the magnet, from a flip that takes the energy g * magneton * field."""
    # The frequency that a g of 1 gives in 1 tesla. Frequency over field, in
    # that unit, is g, and g times the spin is the moment in nuclear magnetons.
    unit = magnetic_moments.resonance(1, magnetic_moments.nuclear_magneton, quantity("1 T"))
    ratios = [ratio(f, field) for f, field, _ in readings[name]]
    return mean(ratios) * quantity("1 T") / unit * spins[name]


# The magnet of each nucleus, from the beam of 1939.
moments = {name: moment(name) for name in readings}


@theorem
def five_rows_do_not_fit_themselves():
    """Four rows for lithium-7 give 1641, where the table prints 1651 or 1652. That is 0.6% off.

    One for fluorine gives 4004 and prints 4001. The other 21 fit, if their numbers were rounded. So
    in these five a number is printed wrong, and nothing says which. All are used as printed. This
    makes the moment of lithium-7 3.242 here, and not 3.250 as in table II.
    """
    odd = {
        name: [row[0] for row in rows if not fits_its_row(*row)] for name, rows in readings.items()
    }
    return odd == {"Li-6": [], "Li-7": ["5.552", "3.056", "3.084", "3.129"], "F-19": ["5.634"]}


@theorem
def the_frequency_grows_with_the_field():
    """Any two of the 21 sound readings agree for one nucleus, at fields up to three times as high.

    A molecule that turns would have a frequency of its own. The limit is that each field may be off
    by three times the 0.1% of the paper. The worst two, for lithium-6, are 0.43% apart, which is
    three spreads of such a difference.
    """
    return all(
        agrees(ratio(*one[:2]), ratio(*other[:2]))
        for rows in readings.values()
        for one, other in combinations([row for row in rows if fits_its_row(*row)], 2)
    )


@theorem
def three_magnets_were_weighed_within_half_a_percent():
    """Each is too small, by 0.2% to 0.5%. The field was known to 0.5%, so they agree with today.

    That all three are off alike points to the field, which they share.
    """
    # How much smaller each is than the value of today, as a share.
    short = [1 - moments[name].value / today[name].value for name in readings]
    return all(0 < x < exact("0.005") for x in short) and all(
        agrees(moments[name] * true_size, today[name]) for name in readings
    )


@theorem
def isotopes_are_told_apart_by_their_magnets():
    """Lithium-7 is 3.96 times as strong a magnet as lithium-6. In a ratio the field cancels."""
    then, now = (found["Li-7"] / found["Li-6"] for found in (moments, today))
    return agrees(then, now) and abs(now - exact("3.96")) < exact("0.002")


# How long must the wave be? The paper works out an example: a nucleus of 1 nuclear magneton and
# spin 1/2, in 1000 gauss, with a wave of 10 gauss, flying at 1 km/s. It finds 6.6 cm.

field, wave, speed = 1000 * gauss, 10 * gauss, quantity("1000 m/s")
unit = magnetic_moments.nuclear_magneton

# How fast the wave turns a nucleus with g = 2, and the time for half a turn.
rate = physical_qubits.turning_rate(2, unit, wave)
needed = physical_qubits.pulse_time(1 / 2, rate)


@theorem
def a_few_centimetres_of_wave_flip_a_nucleus():
    """A pulse of half a turn takes 66 microseconds, or 6.6 cm of flight. It is a NOT gate."""
    # How fast the wave turns it, next to how fast it circles the field.
    strength = rate / (2 * pi * magnetic_moments.resonance(2, unit, field))
    return (
        quantity("65 mm") < needed * speed < quantity("66 mm")
        and abs(strength - 1 / 200) < exact("1e-9")
        and agrees(physical_qubits.chance_flipped(1 / 200, 1 / 2), 1)
        and physical_qubits.chance_flipped.gap(1 / 200, 1 / 2) < exact("0.001")
    )


def dip(offset):
    """The share of such nuclei that stay as they are, if the field is off by this share."""
    off = offset * 2 * pi * magnetic_moments.resonance(2, unit, field)
    return 1 - magnetic_moments.flip_chance(rate, off, needed)


@theorem
def a_longer_wave_is_more_choosy():
    """A pulse that just flips them gives a dip 0.8 / time wide, from half depth to half depth."""
    half = exact("0.4") / needed / magnetic_moments.resonance(2, unit, field)
    return agrees(dip(exact(0)), 0) and abs(dip(half) - 1 / 2) < exact("0.002")


@theorem
def the_real_dips_were_wider():
    """The dip of lithium-7 in figure 4 is 2.1 to 3.2 times as wide as this theory says.

    It was seen at 5.585 MHz. By eye, the beam is at half depth at 3370 and 3402 gauss, each to
    about 3 gauss, which is the "1 percent" of the text. The wave was 4 cm long. The speed is that
    of the paper's example, and slower molecules would make the theory's dip still narrower. The
    wave is taken to be just strong enough to turn a nucleus over once. A stronger one would make
    the dip wider. The paper says that its simple model cannot give the widths, as the nuclei in a
    molecule disturb each other.
    """
    # The field at half depth on each side, read from figure 4, and the width as
    # a share of the field.
    low, high = measured("3370(1)", source), measured("3402(1)", source)
    seen = 2 * (high - low) / (high + low)

    # The width that theory gives: 0.8 over the time in the 4 cm wave, as a
    # share of the frequency.
    expected = exact("0.8") * speed / quantity("4 cm") / quantity("5.585 MHz")
    return exact("2.1") < seen / expected < exact("3.2") and abs(seen.value - 1 / 100) < exact(
        "0.001"
    )


# Prints:
#
#     Li-6: 0.820 magnetons, today 0.822
#     Li-7: 3.242 magnetons, today 3.256
#     F-19: 2.621 magnetons, today 2.628
#     after 6.6 cm of wave, the share that did not flip, if the field is off by
#       -1.50%  #############################################
#       -1.25%  #############################################
#       -1.00%  #################################################
#       -0.75%  #################################################
#       -0.50%  ##################################
#       -0.25%  ###########
#       +0.00%
#       +0.25%  ###########
#       +0.50%  ##################################
#       +0.75%  #################################################
#       +1.00%  #################################################
#       +1.25%  #############################################
#       +1.50%  #############################################
#
@main
def turn_nuclei_over():
    """Print each magnet beside today's, and draw the dip of the beam."""
    for name, found in moments.items():
        print(f"{name}: {float(found.value):.3f} magnetons, today {float(today[name].value):.3f}")

    # How long the wave is, in centimetres, and the dip in steps of a quarter of
    # a percent.
    length = float((needed * speed).value) * 100
    print(f"after {length:.1f} cm of wave, the share that did not flip, if the field is off by")
    for step in range(-6, 7):
        offset = exact(step) / 400
        print(f"  {float(offset):+.2%}  {'#' * round(float(dip(offset).value) * 50)}")
