"""The colours of glowing hydrogen, from the mass and charge of its electron.

Balmer found the pattern in 1885 without knowing why. It follows from the allowed energies.
"""

# The laws this experiment builds on.
hydrogen = use("hydrogen")
isotope = use("isotopes").isotope
light = use("light")

# Ordinary hydrogen, with one proton in its nucleus, and heavy hydrogen
# (deuterium), with a proton and a neutron.
ordinary, heavy = isotope(H, 1), isotope(H, 2)

# Measured wavelengths in a vacuum, rounded to 0.01 nm (NIST Atomic Spectra Database).
measured_lines = {
    3: quantity("656.46 nm"),
    4: quantity("486.27 nm"),
    5: quantity("434.17 nm"),
    6: quantity("410.29 nm"),
}

# The prediction: the light given off as the electron falls from each upper
# level to level 2.
lines = {upper: hydrogen.wavelength(upper, 2, ordinary) for upper in measured_lines}


def visible(wavelength):
    """Whether people can see this light."""
    return quantity("380 nm") < wavelength < quantity("750 nm")


@theorem
def all_four_lines_are_where_they_were_measured():
    """Each measured line is within one part in 50 000 of the predicted one."""
    return all(
        hydrogen.rydberg_formula(found, upper, 2, ordinary)
        for upper, found in measured_lines.items()
    )


@theorem
def each_photon_carries_the_energy_the_atom_loses():
    """Each photon's energy, hc over its wavelength, is what the atom loses."""
    return all(
        agrees(
            light.photon_energy(lines[upper]),
            hydrogen.energy(upper, ordinary) - hydrogen.energy(2, ordinary),
        )
        for upper in lines
    )


@theorem
def only_jumps_to_the_second_level_can_be_seen():
    """Jumps to level 1 are ultraviolet, and those to level 3 are infrared."""
    to_first = [hydrogen.wavelength(n, 1, ordinary) for n in range(2, 10)]
    to_third = [hydrogen.wavelength(n, 3, ordinary) for n in range(4, 10)]
    return all(map(visible, lines.values())) and not any(map(visible, to_first + to_third))


@theorem
def heavy_hydrogen_gives_itself_away():
    """Urey found deuterium in 1931 by this shift of 0.18 nm in the red line."""
    # A heavier nucleus wobbles less, so the electron binds a little more
    # tightly, and the light it gives off is a little bluer.
    shift = lines[3] - hydrogen.wavelength(3, 2, heavy)
    return abs(shift - quantity("0.18 nm")) < quantity("0.005 nm")


# Prints:
#
#     3 -> 2: 656.47 nm
#     4 -> 2: 486.27 nm
#     5 -> 2: 434.17 nm
#     6 -> 2: 410.29 nm
#
@main
def look_at_glowing_hydrogen():
    """Print the predicted wavelength of each line that ends at level 2."""
    for upper, wavelength in lines.items():
        print(f"{upper} -> 2: {float(wavelength.value * 10**9):.2f} nm")
