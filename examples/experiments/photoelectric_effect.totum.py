"""The photoelectric effect: light frees electrons from metal, one photon at a time.

Einstein explained it in 1905. Millikan set out to disprove him, and by 1916 had measured the
Planck constant instead, from the voltage that just stops the electrons.

Millikan's paper prints the stopping voltages only as points on graphs. What it does print, as
numbers, are the slopes of the line of voltage against frequency, for sodium. The program holds
those to h / e, which they never used. Its own voltages come from Einstein's formula, so they can
only show that the formula is a line of that slope, and not that nature follows it.
"""

use("sources")

# The laws this experiment rests on, each a program in the library.
constants = use("constants")
electron = use("particles").electron
light = use("light")
mechanics = use("mechanics")
simulation = use("simulation")

# The metal is caesium, which holds each electron with 1.95 eV: its work
# function, as `light` quotes it. Four colours of light, by wavelength. They are
# chosen, not measured.
metal = light.caesium_hold
colours = {
    "violet": quantity("400 nm"),
    "blue": quantity("450 nm"),
    "green": quantity("530 nm"),
    "red": quantity("700 nm"),
}


def shine(wavelength, power, time):
    """Return how many photons arrive, and the energy of each freed electron, if any are."""
    # Each photon carries h c / wavelength. Light too red for the metal frees no
    # electron at all.
    photons = power * time / light.photon_energy(wavelength)
    if wavelength > light.threshold(metal):
        return photons, None
    return photons, light.freed_electron_energy(wavelength, metal)


def stopping_voltage(wavelength):
    """The voltage that just holds back the fastest electrons."""
    _, energy = shine(wavelength, quantity("1 mW"), quantity("1 s"))

    # An electron of charge e that climbs V volts loses e V of energy, so V is
    # its energy over e.
    return energy / constants.elementary_charge


# A dim light of a microwatt and a strong one of a watt, each shone for a
# second.
dim, strong = quantity("1 uW"), quantity("1 W")
second = quantity("1 s")


@theorem
def strong_red_light_frees_nothing_but_dim_violet_light_does():
    """Over a million times as many red photons free nothing. Dim violet light
    frees electrons.

    A wave strong enough would free electrons, whatever its colour. A photon
    acts alone.
    """
    red_photons, red_energy = shine(colours["red"], strong, second)
    violet_photons, violet_energy = shine(colours["violet"], dim, second)
    return red_photons > violet_photons and red_energy is None and violet_energy > quantity("1 eV")


@theorem
def brighter_light_frees_more_electrons_but_not_faster_ones():
    """A million times the power frees a million times the electrons, each with
    the same energy.
    """
    few, slow = shine(colours["blue"], dim, second)
    many, also_slow = shine(colours["blue"], strong, second)
    return agrees(many, 1_000_000 * few) and agrees(slow, also_slow)


# Millikan's slopes of stopping voltage against frequency for sodium, in 10^-15 volt
# seconds. Source: R. A. Millikan, "A Direct Photoelectric Determination of Planck's h",
# Phys. Rev. 7, 355 (1916), Caltech copy. The final slope is on p. 374 and the nine
# slopes of Table II are on p. 375. A slope is h / e, so it needs no value of e.
#
# He puts the largest error of the final slope at 1 in 200, "a conservative estimate",
# since no point missed the line by more than 0.01 volt over about 2 volts. That is
# 0.021 of 4.124. In `measured` the bound is three times the brackets, so that is
# 4.124(7). Each of the nine got from 1 to 4 per cent when it was taken, so the bound
# used for each is 4 per cent, which is 4/3 per cent in the brackets, rounded up. The
# paper does not say which is which.
millikan_slope = measured("4.124(7)e-15 V s", "millikan-1916")
# Millikan 1916, Table II, p. 375
table_two = [
    measured(f"{slope * 10}({-(-slope * 2 // 15)})e-18 V s", "millikan-1916")
    for slope in (411, 414, 410, 412, 424, 398, 404, 424, 421)
]


@theorem
def the_formulas_voltage_is_a_line_with_the_slope_h_over_e():
    """Einstein's formula gives a straight line of slope h / e. This is not Millikan's
    measurement: the voltages come from the formula, which uses h, so it only checks
    that `light` and the charge on the electron fit together.
    """
    violet, green = colours["violet"], colours["green"]
    frequencies = [constants.speed_of_light / wavelength for wavelength in (violet, green)]
    rise = stopping_voltage(violet) - stopping_voltage(green)
    slope = rise / (frequencies[0] - frequencies[1])
    return agrees(slope * constants.elementary_charge, constants.planck)


@theorem
def millikans_measured_slope_is_the_planck_constant_over_e():
    """Millikan's slope for sodium, measured in 1916, is h / e to within its error.

    This is a test: the slope comes from his readings, and h / e is today's exact value.
    His own e was off by 0.6 per cent, which the slope does not use.
    """
    return agrees(millikan_slope, constants.planck / constants.elementary_charge)


@theorem
def each_of_millikans_nine_runs_agrees_with_h_over_e():
    """Nine slopes from different days and lines, the mean within its own scatter of h / e.

    The nine spread over 6 per cent. Their mean, with the error that their scatter
    gives, holds h / e, so the spread is chance and not a different law.
    """
    expected = constants.planck / constants.elementary_charge
    unit = quantity("1 V s")
    values = [(slope / unit).value for slope in table_two]
    mean, error = simulation.average(values)
    target = (expected / unit).value
    return all(agrees(slope, expected) for slope in table_two) and abs(mean - target) < 2 * error


@theorem
def freed_electrons_are_slow_enough_for_newton():
    """Even from violet light, a freed electron goes below a tenth of the speed
    of light.

    The speed is found from the energy as sqrt(2 E / m), so `energy_of_motion`
    agrees with it by construction. What this tests is the range: that the
    speed is below c / 10, where that law holds.
    """
    energy = light.freed_electron_energy(colours["violet"], metal)
    speed = sqrt(2 * energy / electron.mass)
    return mechanics.energy_of_motion(energy, electron.mass, speed)


# Prints:
#
#     violet: electrons with 1.149604961 eV
#     blue: electrons with 0.8052044096 eV
#     green: electrons with 0.3893244987 eV
#     red: no electrons
#
@main
def shine_each_colour():
    """Shine each colour on caesium, and print the energy of its electrons."""
    for name, wavelength in colours.items():
        _, energy = shine(wavelength, dim, second)
        freed = "no electrons" if energy is None else f"electrons with {energy.show('eV')}"
        print(f"{name}: {freed}")
