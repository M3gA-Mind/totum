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
