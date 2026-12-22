"""Nonlinear optics: light bright enough to change the index of what it passes through.

In a transparent material the index rises with the light's intensity I, n = n0 + n2 I (the
optical Kerr effect), as the next order after the linear susceptibility. Over a length L this adds
a phase 2 pi n2 I L / wavelength, the B-integral. A beam is brighter at its centre, so the material
becomes a lens that focuses it. Above a critical power this self-focusing beats diffraction and the
beam collapses, until something else, such as the electrons it frees, stops it. The critical power
does not depend on the beam's width.
"""

# Where the measured numbers below come from.
use("sources")

# The power of the Townes beam, the one shape that neither spreads nor collapses, in units of
# wavelength^2 / (4 pi n0 n2). No beam with less power can collapse (Fibich and Gaeta 2000).
# Computed, not measured: it is the integral of the square of a solution of an equation.
TOWNES = exact("1.86225")

# A Gaussian beam needs a little more, 3.79 wavelength^2 / (8 pi n0 n2), 1.8% above the Townes
# beam (Fibich, as used by Agiotis and Meunier 2021, eq. 1). Marburger's older fit gives 3.77.
GAUSSIAN = exact("3.79") / 2


def kerr_index(linear, nonlinear, intensity):
    """The index of a material lit with `intensity`: n0 + n2 I."""
    return linear + nonlinear * intensity


def nonlinear_phase(wavelength, nonlinear, intensity, length):
    """The phase the Kerr effect adds over `length`, the B-integral: 2 pi n2 I L / wavelength."""
    return 2 * pi * nonlinear * intensity * length / wavelength


def critical_power(wavelength, linear, nonlinear, quality=1):
    """The power above which a Gaussian beam collapses, 3.79 wavelength^2 / (8 pi n0 n2), times
    the square of its beam quality M^2, which is M^4, for a beam less clean than a Gaussian
    (Porras et al., as used by Agiotis and Meunier 2021, eq. 2)."""
    return GAUSSIAN * wavelength**2 / (4 * pi * linear * nonlinear) * quality**2


def townes_power(wavelength, linear, nonlinear):
    """The least power that any beam needs to collapse: 1.86225 wavelength^2 / (4 pi n0 n2)."""
    return TOWNES * wavelength**2 / (4 * pi * linear * nonlinear)


def _a_beam_that_can_focus(power, wavelength, linear, nonlinear):
    """The power, the wavelength, and the two indices are above zero, so that light focuses
    itself."""
    return (
        power > quantity("0 W")
        and wavelength > quantity("0 m")
        and linear > 0
        and nonlinear > quantity("0 m^2/W")
    )


@law(
    when=_a_beam_that_can_focus,
    source=(
        "Fibich and Gaeta, Critical power for self-focusing in bulk media and in hollow "
        "waveguides, Opt. Lett. 25, 335 (2000), doi:10.1364/OL.25.000335"
    ),
)
def no_beam_collapses_below_the_townes_power(power, wavelength, linear, nonlinear):
    """The power at which a beam starts to collapse is at least the Townes power,
    `townes_power`, whatever the beam's shape and width.

    Approximate: it is exact for the paraxial wave equation with a Kerr index alone, for a beam
    whose spread in time does not matter. The power in it is the peak power of a pulse; a
    material that breaks down before the beam collapses can stop it sooner.
    """
    return (power - townes_power(wavelength, linear, nonlinear)).most >= 0


# Water lit with 55 fs pulses at 800 nm, focused into a cell (Agiotis and Meunier 2021): the beam
# turns into white light and its width changes at about 6.7 MW. The beam's quality M^2 was 1.4,
# and the index of water 1.33. The paper prints no uncertainty for these: one unit of the last
# digit.
_water_threshold = measured("6.7(1) MW", "agiotis-2021")
_water_index = measured("1.33(1)", "agiotis-2021")
_red = quantity("800 nm")

# The Kerr index of water near 800 nm from two other experiments, as gathered in Table 1 of the
# same paper: by beam deflection, 2.5e-20 m^2/W within 20%, and by spectral interferometry at
# 815 nm, 1.9e-20 m^2/W within 10%. The paper's own value, 2.1, it worked out from the threshold
# above, so it is not used to test it. The percentages are taken as standard uncertainties.
_water_deflection = measured("2.5(5)e-20 m^2/W", "agiotis-2021")
_water_interferometry = measured("1.9(2)e-20 m^2/W", "agiotis-2021")


@theorem
def water_collapses_above_its_townes_power():
    """Water's beam collapsed at 6.7 MW, above its Townes power of 2.9 MW from the Kerr index by
    beam deflection and 3.7 MW from spectral interferometry. A collapse at 1 MW would break the
    law."""
    law = no_beam_collapses_below_the_townes_power
    beam = (_red, _water_index)
    measured_indices = (_water_deflection, _water_interferometry)
    return all(law(_water_threshold, *beam, n2) for n2 in measured_indices) and not law(
        quantity("1 MW"), *beam, _water_interferometry
    )


@theorem
def a_gaussian_threshold_lies_between_what_the_two_indices_give():
    """For this beam, of quality 1.4, the Gaussian critical power is 5.7 MW from the centre of
    the beam-deflection index and 7.5 MW from that of spectral interferometry: the 6.7 MW seen
    lies between. With their full errors the two indices allow anything from about 2 to 20 MW,
    so this is a report of the centres, not a law."""
    beam, quality = (_red, exact("1.33")), exact("1.4")
    low = critical_power(*beam, quantity("2.5e-20 m^2/W"), quality)
    high = critical_power(*beam, quantity("1.9e-20 m^2/W"), quality)
    return quantity("5.6 MW") < low < quantity(
        "5.8 MW"
    ) < _water_threshold and _water_threshold < quantity("7.4 MW") < high < quantity("7.6 MW")


@theorem
def a_gaussian_needs_a_little_more_than_the_townes_beam():
    """A clean Gaussian beam needs 1.8% more power than the Townes beam, the least that any
    beam can collapse with."""
    share = critical_power(_red, 1, quantity("1e-20 m^2/W")) / townes_power(
        _red, 1, quantity("1e-20 m^2/W")
    )
    return exact("1.017") < share < exact("1.019")


@theorem
def a_tenth_of_a_millimetre_of_bright_water_adds_a_kerr_phase():
    """Water lit with 1e12 W/cm^2 over 0.1 mm at 800 nm: n2 = 2e-20 m^2/W raises its index by
    2e-4 and adds pi / 20, about 0.16 radians, of phase."""
    n2, intensity = quantity("2e-20 m^2/W"), quantity("1e12 W/cm^2")
    raised = kerr_index(exact("1.33"), n2, intensity) - exact("1.33")
    phase = nonlinear_phase(_red, n2, intensity, quantity("0.1 mm"))
    return raised == exact("2e-4") and agrees(phase, pi / 20)


@theorem
def a_material_that_defocuses_is_refused():
    """A material whose index falls with intensity does not focus a beam, and is outside the
    law."""
    law = no_beam_collapses_below_the_townes_power
    beam = (_red, _water_index)
    return not law.applies(_water_threshold, *beam, quantity("-1e-20 m^2/W")) and law.applies(
        _water_threshold, *beam, _water_interferometry
    )
