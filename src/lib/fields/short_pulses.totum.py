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

Bright light also shifts the phase by gamma P per metre, the Kerr effect of `nonlinear_optics`
in a fibre, over the nonlinear length L_NL = 1 / (gamma P0). Where beta_2 is negative the chirp
it leaves undoes the one from dispersion: the soliton order N^2 = L_D / L_NL = gamma P0 T0^2 /
abs(beta_2) says which wins, and at N = 1 a sech pulse goes on unchanged.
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


_SOLITONS = (
    "Travers, Optical solitons in hollow-core fibres, arXiv:2311.17550, eqs. 3, 6 and 7 and the"
    " text after eq. 3; Hasegawa and Tappert, Appl. Phys. Lett. 23, 142 (1973),"
    " doi:10.1063/1.1654836; Agrawal, Nonlinear Fiber Optics (2019), chapter 5"
)


def fibre_nonlinearity(wavelength, nonlinear, area):
    """gamma = 2 pi n_2 / (lambda A_eff): the Kerr phase per metre per watt of a guided mode."""
    return 2 * pi * nonlinear / (wavelength * area)


def nonlinear_length(nonlinearity, power):
    """L_NL = 1 / (gamma P0): how far a pulse of peak power P0 goes before the Kerr effect turns
    its peak by a radian."""
    return 1 / (nonlinearity * power)


def soliton_order_squared(nonlinearity, power, width, dispersion):
    """N^2 = L_D / L_NL = gamma P0 T0^2 / abs(beta_2)."""
    return dispersion_length(width, dispersion) / nonlinear_length(nonlinearity, power)


def fission_length(nonlinearity, power, width, dispersion):
    """L_fiss = L_D / N = sqrt(L_D L_NL): about where a pulse of order N above one has squeezed
    itself shortest and breaks into solitons."""
    return sqrt(dispersion_length(width, dispersion) * nonlinear_length(nonlinearity, power))


def _a_bright_pulse_in_anomalous_dispersion(order, nonlinearity, power, width, dispersion):
    """The dispersion is negative, and the nonlinearity, the peak power and the half width are
    above zero.

    With beta_2 below zero blue light runs faster, while the Kerr effect reddens the front of a
    pulse and blues its back: the back catches up and the two can balance. Where beta_2 is above
    zero, as in a gas or in silica in the visible, red runs faster and both spread the pulse, so
    there is no bright soliton."""
    return (
        dispersion < 0 * dispersion
        and nonlinearity > 0 * nonlinearity
        and power > 0 * power
        and width > 0 * width
    )


@law(when=_a_bright_pulse_in_anomalous_dispersion, source=_SOLITONS)
def soliton_order(order, nonlinearity, power, width, dispersion):
    """A pulse of peak power P0 and half width T0 has soliton order N with
    N^2 = gamma P0 T0^2 / abs(beta_2): N = 1 is the fundamental soliton, N above one squeezes and
    then breaks up near L_D / N."""
    return agrees(order**2, soliton_order_squared(nonlinearity, power, width, dispersion))


@theorem
def a_sech_pulse_of_order_one_keeps_its_shape():
    """A = sqrt(P0) sech(T / T0) exp(i z / (2 L_D)) solves the nonlinear Schrodinger equation
    i A_z - (beta_2 / 2) A_TT + gamma abs(A)^2 A = 0 for beta_2 = -b below zero when gamma P0 =
    b / T0^2: when N = 1. The phase turns by -z / (2 L_D) A, which leaves the profile u with
    -(b / (2 T0^2)) u + (b / 2) u'' + gamma u^3 = 0, shown here for every T, T0, b and amplitude,
    in any consistent units."""
    time = unknown("T")
    width = unknown("T0", above=0)
    b = unknown("b", above=0)
    amplitude = unknown("amplitude", above=0)
    profile = amplitude * 2 / (exp(time / width) + exp(-time / width))
    gamma = b / (width**2 * amplitude**2)
    turn = b / (2 * width**2)
    bend = partial(partial(profile, time), time)
    return show(-turn * profile + b / 2 * bend + gamma * profile**3 == 0) and show(
        gamma * amplitude**2 * width**2 / b == 1
    )


@theorem
def a_sech_pulse_is_1_763_half_widths_across_at_half_power():
    """The power sech^2(T / T0) falls to half at T = T0 ln(1 + sqrt(2)), so the full width at half
    power is 2 ln(1 + sqrt(2)) T0 = 1.763 T0, the factor Travers gives. And the fission length
    L_D / N is sqrt(L_D L_NL) for every pulse."""
    edge = log(1 + sqrt(exact(2)))
    sech = 2 / (exp(edge) + exp(-edge))
    g, p0 = unknown("gamma", "W^-1 m^-1", above=0), unknown("P0", "W", above=0)
    t0, b = unknown("T0", "s", above=0), unknown("b", "s^2/m", above=0)
    order_squared = g * p0 * t0**2 / b
    return (
        agrees(sech**2, exact("1/2"))
        and exact("1.762") < 2 * edge < exact("1.763")
        and show(((t0**2 / b) / (1 / (g * p0))) == order_squared)
    )


@theorem
def a_silica_fibre_pulse_of_four_picoseconds_holds_together_near_a_watt():
    """Over one nonlinear length the Kerr phase of `nonlinear_optics` turns the peak by exactly a
    radian, whatever n_2 and the area are. In silica at 1550 nm, beta_2 = -27.9 ps^2/km from
    Malitson's fit; taking, for illustration, gamma = 1.3 per watt per km, a pulse of half width
    4 ps is a fundamental soliton at a peak of 1.3 W. Four times that power gives N = 2, which
    breaks up near half of L_D. The same pulse in light of positive beta_2, 800 nm, is refused."""
    kerr = use("nonlinear_optics")
    wavelength, area = quantity("1550 nm"), quantity("80 um^2")
    nonlinear = quantity("2.6e-20 m^2/W")
    gamma_here = fibre_nonlinearity(wavelength, nonlinear, area)
    peak = quantity("1 W")
    turn = kerr.nonlinear_phase(
        wavelength, nonlinear, peak / area, nonlinear_length(gamma_here, peak)
    )
    gamma = quantity("1.3 W^-1 km^-1")
    beta = silica_dispersion(wavelength)
    width = quantity("4 ps")
    one = abs(beta) / (gamma * width**2)
    law = soliton_order
    return (
        agrees(turn, 1)
        and quantity("1.3 W") < one < quantity("1.4 W")
        and law(1, gamma, one, width, beta)
        and law(2, gamma, 4 * one, width, beta)
        and not law(2, gamma, one, width, beta)
        and agrees(fission_length(gamma, 4 * one, width, beta), dispersion_length(width, beta) / 2)
        and not law.applies(1, gamma, one, width, silica_dispersion(quantity("800 nm")))
    )
