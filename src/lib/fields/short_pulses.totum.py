"""Short pulses of light in glass: group-velocity dispersion, and how a pulse spreads.

A pulse is many frequencies at once. In glass each travels at its own speed, so a short pulse,
which needs many, comes apart. Its middle moves at the group speed, set by dk/domega, and the
spread comes from the next derivative, beta_2 = d^2 k / d omega^2, the group-velocity
dispersion. From the index n(lambda) it is beta_2 = lambda^3 / (2 pi c^2) d^2 n / d lambda^2;
fibre makers quote instead D = -(2 pi c / lambda^2) beta_2. A Gaussian pulse of half width T0
(at 1/e of its peak power) with no chirp keeps its shape but widens as
T0 sqrt(1 + (z / L_D)^2) over a distance z, where L_D = T0^2 / |beta_2|. It does not matter
whether beta_2 is positive or negative; only the sign of the chirp it leaves differs.

The glass here is fused silica, from Malitson's index fit that `optics` holds.
"""

_constants = use("constants")
_c = _constants.speed_of_light
_optics = use("optics")


def dispersion_length(width, dispersion):
    """L_D = T0^2 / |beta_2|: how far a pulse of half width `width` goes before it widens by a
    root of two."""
    return width**2 / abs(dispersion)


def spread_width(width, dispersion, distance):
    """The half width of an unchirped Gaussian pulse after `distance`:
    T0 sqrt(1 + (z / L_D)^2)."""
    return width * sqrt(1 + (distance / dispersion_length(width, dispersion)) ** 2)


def dispersion_parameter(dispersion, wavelength):
    """D = -(2 pi c / lambda^2) beta_2, in the units fibre makers use."""
    return -2 * pi * _c * dispersion / wavelength**2


def dispersion_from_index(wavelength, curvature):
    """beta_2 = lambda^3 / (2 pi c^2) d^2 n / d lambda^2, from the `curvature` of the index."""
    return wavelength**3 * curvature / (2 * pi * _c**2)


def sellmeier_curvature(wavelength, bands):
    """d^2 n / d lambda^2 for n^2 = 1 + sum of B lambda^2 / (lambda^2 - l^2), taken exactly:
    with e = n^2, n'' = e'' / (2 n) - e'^2 / (4 n^3), where each band adds
    -2 B l^2 lambda / (lambda^2 - l^2)^2 to e' and 2 B l^2 (3 lambda^2 + l^2) / (lambda^2 - l^2)^3
    to e''."""
    n = use("dielectrics").sellmeier_index(wavelength, bands)
    slope = sum(
        (-2 * b * pole**2 * wavelength / (wavelength**2 - pole**2) ** 2 for b, pole in bands),
        0 / wavelength,
    )
    bend = sum(
        (
            2 * b * pole**2 * (3 * wavelength**2 + pole**2) / (wavelength**2 - pole**2) ** 3
            for b, pole in bands
        ),
        0 / wavelength**2,
    )
    return bend / (2 * n) - slope**2 / (4 * n**3)


def silica_dispersion(wavelength):
    """beta_2 of fused silica at `wavelength`, from Malitson's fit (0.21 to 3.71 um)."""
    _optics.fused_silica_index(wavelength)  # refuses a wavelength outside the fit
    return dispersion_from_index(wavelength, sellmeier_curvature(wavelength, _optics.silica_bands))


def _a_gaussian_pulse(width_after, width, dispersion, distance):
    """The half width is above zero, the dispersion is not zero, and the distance is not below
    zero."""
    return width > quantity("0 s") and dispersion != 0 * dispersion and distance >= quantity("0 m")


@law(
    when=_a_gaussian_pulse,
    source=(
        "Agrawal, Nonlinear Fiber Optics, chapter 3; in the form of the group-velocity "
        "dispersion article of Wikipedia, sigma_post = sqrt(sigma^2 + (d GVD / (2 sigma))^2)"
    ),
)
def gaussian_pulse_spreads(width_after, width, dispersion, distance):
    """The half width of an unchirped Gaussian pulse after `distance` in a medium of
    group-velocity dispersion `dispersion` agrees with `spread_width`.

    Approximate: it keeps beta_2 and drops beta_3 and higher, which matter near the wavelength
    where beta_2 is zero or for pulses of a few cycles; the light must be weak enough that the
    index does not depend on it, and the medium must not absorb.
    """
    return agrees(width_after, spread_width(width, dispersion, distance))


@theorem
def after_one_dispersion_length_a_pulse_is_a_root_two_wider():
    """At z = L_D the width is sqrt(2) T0; at 3 L_D it is sqrt(10) T0; far beyond, it grows in
    proportion to the distance, T0 z / L_D, to within a part in two million at 1000 L_D."""
    t0, beta = quantity("100 fs"), quantity("3.6e-26 s^2/m")  # 36 fs^2/mm
    length = dispersion_length(t0, beta)
    far = spread_width(t0, beta, 1000 * length)
    return (
        gaussian_pulse_spreads(sqrt(2) * t0, t0, beta, length)
        and gaussian_pulse_spreads(sqrt(10) * t0, t0, beta, 3 * length)
        and gaussian_pulse_spreads(sqrt(2) * t0, t0, -beta, length)
        and 1000 * t0 < far < 1000 * t0 * exact("1.0000006")
    )


@theorem
def fused_silica_spreads_red_light_and_not_light_near_1_27_micrometres():
    """From Malitson's fit, fused silica has beta_2 = 36.16 fs^2/mm at 800 nm and -27.9 at
    1550 nm, where D is 21.9 ps/(nm km); beta_2 changes sign between 1.26 and 1.28 um."""
    red, telecom = quantity("800 nm"), quantity("1550 nm")
    unit = quantity("1e-27 s^2/m")
    return (
        exact("36.1") < silica_dispersion(red) / unit < exact("36.2")
        and exact("-28.0") < silica_dispersion(telecom) / unit < exact("-27.9")
        and exact("21.9")
        < dispersion_parameter(silica_dispersion(telecom), telecom) / quantity("1e-6 s/m^2")
        < exact("22.0")
        and silica_dispersion(quantity("1.26 um")) > 0 * unit
        and silica_dispersion(quantity("1.28 um")) < 0 * unit
    )


@theorem
def a_centimetre_of_glass_spreads_ten_femtoseconds_but_not_a_hundred():
    """Through 1 cm of fused silica at 800 nm a pulse of half width 100 fs widens by less than a
    tenth of a per cent (L_D = 277 mm), but one of 10 fs (L_D = 2.8 mm) comes out 37 to 38 fs."""
    beta = silica_dispersion(quantity("800 nm"))
    long, short = quantity("100 fs"), quantity("10 fs")
    glass = quantity("1 cm")
    return (
        quantity("276 mm") < dispersion_length(long, beta) < quantity("277 mm")
        and spread_width(long, beta, glass) < long * exact("1.001")
        and quantity("37 fs") < spread_width(short, beta, glass) < quantity("38 fs")
    )


@theorem
def a_pulse_of_no_width_is_refused():
    """A pulse needs a width; and with no dispersion there is no dispersion length."""
    law = gaussian_pulse_spreads
    t0, beta = quantity("100 fs"), quantity("3.6e-26 s^2/m")
    return (
        law.applies(t0, t0, beta, quantity("0 m"))
        and not law.applies(t0, quantity("0 fs"), beta, quantity("1 m"))
        and not law.applies(t0, t0, 0 * beta, quantity("1 m"))
    )
