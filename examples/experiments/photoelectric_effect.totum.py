"""The photoelectric effect: light frees electrons from metal, one photon at a time.

Einstein explained it in 1905. Millikan set out to disprove him, and by 1916 had measured the
Planck constant instead, from the voltage that just stops the electrons.
"""

# The laws this experiment rests on, each a program in the library.
constants = use("constants")
electron = use("particles").electron
light = use("light")
mechanics = use("mechanics")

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


@theorem
def the_slope_of_the_voltage_is_the_planck_constant():
    """Millikan's method: compare two colours. The metal does not matter."""
    violet, green = colours["violet"], colours["green"]
    frequencies = [constants.speed_of_light / wavelength for wavelength in (violet, green)]

    # The voltages come from the formula here, which uses h. So this shows that
    # the formula is a straight line of slope h / e, as Millikan found. It is
    # not his measurement.
    rise = stopping_voltage(violet) - stopping_voltage(green)
    slope = rise / (frequencies[0] - frequencies[1])
    return agrees(slope * constants.elementary_charge, constants.planck)


@theorem
def freed_electrons_are_slow_enough_for_newton():
    """Even from violet light, a freed electron goes below a tenth of the speed
    of light.

    The law `energy_of_motion` holds only that slowly: using it for a faster one
    is an error.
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
