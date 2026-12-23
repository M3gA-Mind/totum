"""Turbulent velocity increments, measured spectra, and shedding from a cylinder.

The four-fifths law describes the signed transfer of energy to small scales in the inertial limit.
Two experimental comparisons cover the shape of velocity spectra and the frequency of a wake.
"""

use("sources")


def _four_fifths_range(moment, dissipation, separation, homogeneous, isotropic, inertial_limit):
    """Homogeneous and isotropic incompressible turbulence in the stationary inertial limit.

    Use positive separation and positive mean dissipation per mass.
    """
    return (
        homogeneous is True
        and isotropic is True
        and inertial_limit is True
        and dissipation > quantity("0 m^2/s^3")
        and separation > quantity("0 m")
    )


@law(
    when=_four_fifths_range,
    source="Kolmogorov, Proc. R. Soc. A 434, 15 (1991), doi:10.1098/rspa.1991.0076",
)
def kolmogorov_four_fifths(
    moment, dissipation, separation, homogeneous: bool, isotropic: bool, inertial_limit: bool
):
    """The longitudinal velocity increment cubed, ensemble averaged, is -4 epsilon r/5.

    In three-dimensional incompressible Navier-Stokes turbulence, take the stationary inertial
    limit where separation lies far above the viscous scale and far below the forcing scale,
    with finite positive limiting dissipation. The flow is statistically homogeneous and
    isotropic. The caller attests those statistical and limit hypotheses.
    With those hypotheses the Kármán-Howarth balance gives
    d(r^4 S_3)/dr = -4 epsilon r^4, with the integration constant zero by regularity.
    The exact coefficient follows by integration. Deriving that statistical balance and
    taking its limit in a certificate from navier_stokes remain open under #321.
    See Frisch (1995), Turbulence, §6.2.4, and Saddoughi and Veeravalli (1994), eq. (4).
    """
    return agrees(5 * moment, -4 * dissipation * separation)


@theorem
def the_inertial_flux_integrates_to_four_fifths():
    """Integrate the inertial flux source from zero, for arbitrary positive r and dissipation."""
    x, r = unknown("integration separation", "m"), unknown("separation", "m")
    epsilon = unknown("mean dissipation per mass", "m^2/s^3")
    given(r > 0, epsilon > 0, example=[r == quantity("1 m"), epsilon == quantity("1 m^2/s^3")])
    return show(
        5 * integral(-4 * epsilon * x**5 / 5, [(x, 1)], by=x, start=quantity("0 m"), end=r)
        == -4 * epsilon * r**5
    )


@theorem
def the_four_fifths_law_needs_the_inertial_limit():
    """Check the signed moment in the limiting model and refuse a finite-scale request."""
    values = quantity("-8 m^3/s^3"), quantity("5 m^2/s^3"), quantity("2 m")
    return kolmogorov_four_fifths(*values, True, True, True) and not kolmogorov_four_fifths.applies(
        *values, True, True, False
    )


def _spectrum_range(low_k, high_k, low_level, high_level, mid_layer):
    """Mid-layer longitudinal spectra for the two wind-tunnel runs in Figures 12-13.

    Both k eta values must be between 0.004 and 0.012 inclusive, in increasing order.
    Both compensated spectral densities must be positive.
    """
    return (
        mid_layer is True
        and exact("0.004") <= low_k < high_k <= exact("0.012")
        and low_level > 0
        and high_level > 0
    )


@law(when=_spectrum_range, fitted_on="saddoughi-veeravalli-1994-spectra")
def inertial_spectrum(low_k, high_k, low_level, high_level, mid_layer: bool):
    """Check the empirical -5/3 slope by its compensated ratio, within 25 percent.

    Pass the dimensionless plotted levels epsilon^(-2/3) k^(5/3) E_11(k), at low_k and high_k
    given as k eta. The slope predicts a ratio of one. A shared dissipation calibration cancels,
    even in the high-speed run where the authors used the plateau to estimate dissipation.
    """
    return abs(high_level / low_level - 1) < exact("0.25")


def _shedding_range(strouhal_number, reynolds, unheated_circular_cylinder):
    """The unheated circular-cylinder case in Hu and Koochesfahani (2011),
    nominal diameter Re 135.
    """
    return unheated_circular_cylinder is True and reynolds == 135


@law(when=_shedding_range, fitted_on="hu-koochesfahani-2011-cylinder")
def cylinder_shedding(strouhal_number, reynolds, unheated_circular_cylinder: bool):
    """A circular cylinder sheds alternating vortices with Strouhal number of order 0.2.

    This comparison allows an absolute difference below 0.04 for the cited water-channel case.
    The measured 0.171 is 0.029 below 0.2.
    """
    return abs(strouhal_number - exact("0.2")) < exact("0.04")


@theorem
def mid_layer_spectra_are_nearly_flat_after_compensation():
    """Figures 12(a) and 13(a), point-cloud levels near k eta = 0.004 and 0.012.

    The low-speed ratio is about 1.02, and the high-speed ratio is about 1.02. These are
    readings of the plotted measured levels, with about 0.05 allowed for scatter and reading
    the graph. The model ratio is 1 in both cases. The low-wavenumber rise is outside this range.
    """
    k1, k2 = exact("0.004"), exact("0.012")
    key = "saddoughi-veeravalli-1994-spectra"
    for low, high in (("0.500(17)", "0.510(17)"), ("0.510(17)", "0.520(17)")):
        levels = measured(low, key), measured(high, key)
        if not inertial_spectrum(k1, k2, *levels, True):
            return False
    return not inertial_spectrum.applies(exact("0.001"), k2, *levels, True)


@theorem
def shedding_frequency_is_compared_with_the_unheated_wake():
    """Hu and Koochesfahani, Figure 19 and §4.4, read shedding from a wake velocity time series."""
    # Allow three last-place digits for reporting precision. Figure 19 shows sample-size errors.
    observed = measured("0.171(1)", "hu-koochesfahani-2011-cylinder")
    return cylinder_shedding(observed, 135, True) and not cylinder_shedding.applies(
        observed, 135, False
    )


# The smallest eddies. Energy cascades down from the large eddies at the rate epsilon per mass,
# until eddies are so small that viscosity turns their motion to heat as fast as it arrives. Only
# epsilon and the kinematic viscosity nu are left to set that size, and from them only one length,
# one speed, and one time can be made (Kolmogorov, 1941). Fractional powers are not exact, so the
# law checks them raised to whole powers:
# eta^4 epsilon = nu^3, u^4 = nu epsilon, tau^2 epsilon = nu.
_KOLMOGOROV = (
    "Kolmogorov, Dokl. Akad. Nauk SSSR 30, 301 (1941), translated in Sov. Phys. Usp. 10, 734 "
    "(1968), doi:10.1070/PU1968v010n06ABEH003710; in the form of the Wikipedia article "
    "Kolmogorov microscales"
)


def kolmogorov_length(viscosity, dissipation):
    """eta = (nu^3 / epsilon)^(1/4): the size of the smallest eddies."""
    return sqrt(sqrt(viscosity**3 / dissipation))


def kolmogorov_speed(viscosity, dissipation):
    """u_eta = (nu epsilon)^(1/4): how fast the smallest eddies turn."""
    return sqrt(sqrt(viscosity * dissipation))


def kolmogorov_time(viscosity, dissipation):
    """tau_eta = (nu / epsilon)^(1/2): how long the smallest eddies last."""
    return sqrt(viscosity / dissipation)


def _a_dissipating_flow(length, speed, time, viscosity, dissipation):
    """The viscosity and the dissipation are above zero.

    A flow that turns no energy into heat has no cascade to end, and so no smallest eddy; with
    no viscosity there is nothing to end it."""
    return viscosity > 0 * viscosity and dissipation > 0 * dissipation


@law(when=_a_dissipating_flow, source=_KOLMOGOROV)
def kolmogorov_scales(length, speed, time, viscosity, dissipation):
    """The smallest eddies have eta^4 = nu^3 / epsilon, u^4 = nu epsilon, and tau^2 = nu / epsilon.

    Approximate: they are set by the mean dissipation, which in a real flow comes and goes in
    bursts, so that the smallest scales vary from place to place (Kolmogorov, 1962); and only
    to an order of magnitude, as no constant in front is fixed by the argument."""
    return (
        agrees(length**4 * dissipation, viscosity**3)
        and agrees(speed**4, viscosity * dissipation)
        and agrees(time**2 * dissipation, viscosity)
    )


@theorem
def the_smallest_eddies_have_a_reynolds_number_of_one():
    """u_eta eta / nu = 1, and eta / u_eta = tau_eta: at the smallest scale inertia and viscosity
    are even, for any nu and epsilon. A flow with no dissipation is refused."""
    nu, epsilon = quantity("1.5e-5 m^2/s"), quantity("0.1 m^2/s^3")
    eta = kolmogorov_length(nu, epsilon)
    speed = kolmogorov_speed(nu, epsilon)
    time = kolmogorov_time(nu, epsilon)
    law = kolmogorov_scales
    return (
        agrees(speed * eta / nu, 1)
        and agrees(eta / speed, time)
        and law(eta, speed, time, nu, epsilon)
        and not law.applies(eta, speed, time, nu, 0 * epsilon)
    )


@theorem
def the_largest_eddies_are_re_to_the_three_quarters_times_the_smallest():
    """If the large eddies of size L and speed U pass on their energy in one turn, epsilon =
    C U^3 / L, then (L / eta)^4 = C Re^3 with Re = U L / nu, exactly: L / eta grows as Re^(3/4), and
    a grid fine enough for the smallest eddies needs (L / eta)^3, about Re^(9/4), points."""
    nu = quantity("1e-6 m^2/s")
    size, speed = quantity("1 m"), quantity("1 m/s")
    c = exact("1/2")
    epsilon = c * speed**3 / size
    reynolds = speed * size / nu
    ratio = size / kolmogorov_length(nu, epsilon)
    return agrees(ratio**4, c * reynolds**3)


# The 1024^3 forced isotropic run of the Johns Hopkins Turbulence Databases, in the run's own
# units. The README gives each to its last digit and no error, so one unit of it is taken as the
# error: that is an assumption, not the database's number.
_JHTDB = "jhtdb-isotropic1024"
_jh_viscosity = measured("0.000185(1)", _JHTDB)
_jh_dissipation = measured("0.103(1)", _JHTDB)
_jh_rms_speed = measured("0.686(1)", _JHTDB)
_jh_integral_scale = measured("1.364(1)", _JHTDB)


@theorem
def a_simulated_cascade_runs_over_five_hundred_to_one():
    """From the database's viscosity and dissipation, eta is 0.00280 and tau_eta 0.0424, as its
    README lists them; it computed them the same way, so this checks the numbers, not nature.

    The size is in the scaling: with the integral scale L = 1.364 and u' = 0.686, the large eddies
    pass on their energy with C = epsilon L / u'^3 = 0.44, and L / eta is 490, against
    Re^(3/4) = 600 for C = 1: Re^(3/4) C^(1/4), as the scaling says."""
    nu, epsilon = _jh_viscosity, _jh_dissipation
    eta = kolmogorov_length(nu, epsilon)
    c = epsilon * _jh_integral_scale / _jh_rms_speed**3
    ratio = _jh_integral_scale / eta
    reynolds = _jh_rms_speed * _jh_integral_scale / nu
    return (
        exact("0.00279") < eta.value < exact("0.00281")
        and exact("0.0423") < kolmogorov_time(nu, epsilon).value < exact("0.0425")
        and exact("0.43") < c.value < exact("0.44")
        and exact("480") < ratio.value < exact("495")
        and exact(595) ** 4 < (reynolds**3).value < exact(605) ** 4
    )
