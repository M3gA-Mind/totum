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


# Magnetised turbulence. A magnetic field gives the cascade a second clock. Eddies pass their
# energy on only where oppositely travelling Alfvén packets overlap, and the field carries a packet
# out of an eddy in the time 1 / (k_par v_A). Iroshnikov (1963) and Kraichnan (1965) took those
# collisions to stay isotropic, which slows the cascade and flattens the spectrum from -5/3 to
# -3/2. Goldreich and Sridhar (1995) instead kept the two clocks equal at every scale, which leaves
# the spectrum across the field at -5/3 and stretches the eddies along it.
_IROSHNIKOV_KRAICHNAN = (
    "Kraichnan, Inertial-Range Spectrum of Hydromagnetic Turbulence, Phys. Fluids 8, 1385 (1965), "
    "doi:10.1063/1.1761412, and Iroshnikov, Astron. Zh. 40, 742 (1963), translated in Sov. Astron. "
    "7, 566 (1964); as equations (28) and (29) of Bruno and Carbone (2013), "
    "doi:10.12942/lrsp-2013-2"
)
_GOLDREICH_SRIDHAR = (
    "Goldreich and Sridhar, Toward a Theory of Interstellar Turbulence. II. Strong Alfvénic "
    "Turbulence, ApJ 438, 763 (1995), doi:10.1086/175121; its reduced spectra as reported by "
    "Bruno and Carbone (2013), doi:10.12942/lrsp-2013-2, section 3.1.1"
)


def alfven_crossing_rate(parallel_wavenumber, alfven_speed):
    """k_par v_A: how fast the field carries a wave packet out of an eddy of that length."""
    return parallel_wavenumber * alfven_speed


def eddy_turnover_rate(perpendicular_wavenumber, increment):
    """k_perp u: how fast an eddy of that width turns over."""
    return perpendicular_wavenumber * increment


def spectral_index(increment_exponent):
    """-(1 + 2h): the slope of E(k) when the increment over a separation ell grows as ell^h.

    The energy in a band is E(k) k, and it is the increment squared, so E(k) ~ ell^(2h) / k.
    Kolmogorov's h = 1/3 gives -5/3 and the Iroshnikov-Kraichnan h = 1/4 gives -3/2.
    """
    return -(1 + 2 * increment_exponent)


def parallel_index(perpendicular_index, anisotropy_exponent):
    """(p + 1) / a - 1: the reduced spectrum along the field when k_par ~ k_perp^a.

    The energy in a band is the same counted either way, so E(k_par) = E(k_perp) dk_perp/dk_par.
    Critical balance has a = 2/3, which turns the -5/3 across the field into -2 along it.
    """
    return (perpendicular_index + 1) / anisotropy_exponent - 1


def _a_strong_field_cascade(
    parallel_wavenumber, perpendicular_wavenumber, alfven_speed, increment, inertial_limit
):
    """An Alfvénic cascade in the inertial limit, turning over no faster than the field carries it.

    Use positive wavenumbers and a positive Alfvén speed, and an increment above zero and at most
    the Alfvén speed: where the eddies turn over faster than that the field is too weak to order
    the cascade, and the hydrodynamic laws above apply instead.
    """
    return (
        inertial_limit is True
        and parallel_wavenumber > 0 * parallel_wavenumber
        and perpendicular_wavenumber > 0 * perpendicular_wavenumber
        and alfven_speed > 0 * alfven_speed
        and 0 * increment < increment <= alfven_speed
    )


@law(when=_a_strong_field_cascade, source=_GOLDREICH_SRIDHAR)
def critical_balance(
    parallel_wavenumber, perpendicular_wavenumber, alfven_speed, increment, inertial_limit: bool
):
    """A packet crosses an eddy in the time the eddy turns over: k_par v_A = k_perp u.

    Approximate, and an assumption about the cascade rather than a consequence of the MHD
    equations: a cascade out of balance is driven back towards it, because a packet that turns
    over faster than the field carries it away cascades in width alone, and one that turns over
    slower is sheared coherently until it catches up. No constant in front is fixed by that
    argument, so the equality holds to an order of magnitude. The Alfvén speed is the parallel
    root that `plasma_waves.alfven_dispersion` certifies. The caller attests the inertial limit.
    """
    return agrees(
        alfven_crossing_rate(parallel_wavenumber, alfven_speed),
        eddy_turnover_rate(perpendicular_wavenumber, increment),
    )


def _an_isotropic_alfvenic_cascade(
    increment, dissipation, alfven_speed, separation, isotropic, inertial_limit
):
    """An Alfvénically slowed cascade taken to stay isotropic, in the inertial limit.

    Use a positive separation, a positive mean dissipation per mass, a positive Alfvén speed, and
    an increment above zero and at most the Alfvén speed. The solar wind does not satisfy that
    isotropy, so it has to be attested rather than assumed.
    """
    return (
        isotropic is True
        and inertial_limit is True
        and separation > 0 * separation
        and dissipation > 0 * dissipation
        and alfven_speed > 0 * alfven_speed
        and 0 * increment < increment <= alfven_speed
    )


@law(when=_an_isotropic_alfvenic_cascade, source=_IROSHNIKOV_KRAICHNAN)
def iroshnikov_kraichnan_increment(
    increment, dissipation, alfven_speed, separation, isotropic: bool, inertial_limit: bool
):
    """The increment to the fourth is epsilon v_A ell, which is a k^(-3/2) spectrum.

    Approximate. Each collision of two packets transfers only the fraction (u / v_A) of an eddy's
    energy that the crossing allows, and the collisions are taken to add as a random walk, so the
    cascade takes v_A / u times longer than Kolmogorov's and the increment grows as the fourth root
    of the separation rather than the cube root. The fourth power is written out because a fourth
    root is not exact. No constant in front is fixed by the argument, so the equality holds to an
    order of magnitude. The caller attests isotropy and the inertial limit.
    """
    return agrees(increment**4, dissipation * alfven_speed * separation)


@theorem
def the_eddies_stretch_along_the_field_as_the_two_thirds_power():
    """Eight times narrower is four times shorter: k_par grows as k_perp^(2/3), exactly.

    Take one cascade rate epsilon = u^3 k_perp, as Kolmogorov's phenomenology has it across the
    field, at two widths a factor of eight apart. The narrower eddies turn over at half the speed,
    which keeps epsilon the same, and critical balance then puts their length at a quarter.
    Both scales satisfy (k_par v_A)^3 = epsilon k_perp^2, the whole-power form of the 2/3 law.
    An eddy that turns over faster than the field carries it is refused.
    """
    speed, alfven = quantity("4 km/s"), quantity("50 km/s")
    across = quantity("1e-9 m^-1")
    dissipation = speed**3 * across
    lengths = []
    for width, turnover in ((across, speed), (8 * across, speed / 2)):
        along = width * turnover / alfven
        lengths.append(along)
        if not critical_balance(along, width, alfven, turnover, True):
            return False
        if not agrees((along * alfven) ** 3, dissipation * width**2):
            return False
    wide, narrow = lengths
    return narrow == 4 * wide and not critical_balance.applies(
        narrow, 8 * across, alfven, 2 * alfven, True
    )


@theorem
def the_two_cascades_part_by_a_sixth_in_the_spectral_index():
    """-3/2 against -5/3, and -2 along the field; the measured background spectrum is -1.64.

    The two phenomenologies differ only in how fast the increment grows, 1/4 against 1/3, which
    parts their spectra by exactly 1/6. Critical balance keeps -5/3 across the field and predicts
    -2 along it, which Horbury et al. (2008) report for wave vectors within about 45 degrees of
    the field. Tu and Marsch read a slope of -1.64 for the inward Alfvénic spectrum, the one that
    does not evolve with distance; it is quoted to two decimals with no error, so one unit of the
    last place is taken as the error, which is an assumption and not their number. It lands on
    Kolmogorov's side of -19/12, the midpoint of the two predictions, so this measurement tells
    the isotropic cascade of Iroshnikov and Kraichnan against the critically balanced one.
    """
    kolmogorov, kraichnan = spectral_index(exact("1/3")), spectral_index(exact("1/4"))
    observed = measured("-1.64(1)", "bruno-carbone-2013-solar-wind")
    return (
        kolmogorov == exact("-5/3")
        and kraichnan == exact("-3/2")
        and kraichnan - kolmogorov == exact("1/6")
        and parallel_index(kolmogorov, exact("2/3")) == -2
        and observed < (kolmogorov + kraichnan) / 2
    )


@theorem
def the_isotropic_cascade_refuses_the_wind_it_was_written_for():
    """The fourth-power law holds where it is granted isotropy, and is refused without it.

    Iroshnikov and Kraichnan wrote this for the interplanetary field, and Russell's composite
    spectrum did show the -3/2 range they predict between 1e-4 and 1e-1 Hz. The anisotropy that
    Horbury et al. (2008) later measured is the reason the range asks for isotropy rather than
    assuming it: the slope in the wind depends on the angle to the mean field, which an isotropic
    cascade cannot produce. The law is stated here for the case it was derived for, not for the
    wind. The dissipation below is read off the law itself, so this checks the range and not the
    law against nature; the measurement that does judge it is the theorem above.
    """
    alfven, separation = quantity("50 km/s"), quantity("1e9 m")
    increment = quantity("5 km/s")
    dissipation = increment**4 / (alfven * separation)
    return iroshnikov_kraichnan_increment(
        increment, dissipation, alfven, separation, True, True
    ) and not iroshnikov_kraichnan_increment.applies(
        increment, dissipation, alfven, separation, False, True
    )


# Closing the averaged equations: Prandtl's mixing length and the eddy viscosity it gives.
_MIXING_LENGTH = (
    "Heisel, de Silva, Hutchins, Marusic and Guala, On the mixing length eddies and logarithmic"
    " mean velocity profile in wall turbulence, J. Fluid Mech. 887, R1 (2020),"
    " doi:10.1017/jfm.2020.23, arXiv:1912.02208, eqs. 1.1 and 1.2, after Prandtl (1925)"
)
_mixing_calculus = use("calculus")

# The von Karman constant, about 0.4 in the source; measured values run from 0.37 to 0.42.
von_karman = exact("0.4")


def _positive(name, value, unit):
    # The lowest value its bounds allow must be above zero, not only its centre.
    if value.dimension != quantity(f"1 {unit}").dimension or not value.least > 0:
        raise ChemError(f"the {name} must be a quantity in {unit} above zero")


def eddy_viscosity(mixing_length, shear):
    """nu_t = l^2 |dU/dz|: how much faster the eddies carry momentum across the flow than
    the molecules do, in m^2/s."""
    _positive("mixing length", mixing_length, "m")
    if shear.dimension != quantity("1 s^-1").dimension:
        raise ChemError("the shear dU/dz must be a quantity in 1/s")
    return mixing_length**2 * abs(shear)


def wall_mixing_length(height):
    """l = kappa z: near a wall the eddies are as big as their distance from it."""
    _positive("height", height, "m")
    return von_karman * height


def _a_turbulent_shear_layer(stress, density, mixing_length, shear):
    """The flow is turbulent and sheared one way, as near a wall above its viscous sublayer; the
    density and the mixing length are above zero, the stress is in Pa and the shear in 1/s."""
    try:
        _positive("density", density, "kg/m^3")
        eddy_viscosity(mixing_length, shear)
    except ChemError, AttributeError:
        return False
    return getattr(stress, "dimension", None) == quantity("1 Pa").dimension


@law(when=_a_turbulent_shear_layer, source=_MIXING_LENGTH)
def mixing_length(stress, density, mixing_length, shear):
    """The eddies carry a shear stress of size tau = rho l^2 (dU/dz)^2 = rho nu_t |dU/dz| (eq. 1.2).

    Prandtl pictured lumps of fluid carried a distance l across the flow before mixing in, so
    each carries a velocity difference l dU/dz. With l = kappa z near a wall and the stress there
    rho u_tau^2, the shear is u_tau / (kappa z), and its integral is the log law
    U+ = (1 / kappa) ln z+ + A (eq. 1.1). It is a closure, not a law of motion: l has to be chosen
    for each flow, and the model fails where the eddies do not see one simple shear.
    """
    return agrees(stress, density * mixing_length**2 * shear**2)


@theorem
def a_mixing_length_that_grows_with_height_gives_the_log_law():
    """With l = kappa z and a stress rho u_tau^2 that does not change with height, the shear is
    u_tau / (kappa z) for every z, kappa and u_tau above zero. The log law U = (u_tau / kappa)
    ln z has exactly that slope, checked at z = 1/10, 1 and 7, and the eddy viscosity is then
    kappa u_tau z, growing straight from the wall."""
    z, kappa, friction = unknown("z", "m"), unknown("kappa"), unknown("u_tau", "m/s")
    rho = unknown("rho", "kg/m^3")
    with given(z > 0, kappa > 0, friction > 0, rho > 0):
        shear = friction / (kappa * z)
        balanced = show(rho * (kappa * z) ** 2 * shear**2 == rho * friction**2)
        viscous = show((kappa * z) ** 2 * shear == kappa * friction * z)
    slopes = all(
        agrees(
            _mixing_calculus.slope(lambda h: _mixing_calculus.logarithm(h) / von_karman, at),
            1 / (von_karman * at),
        )
        for at in (exact("1/10"), exact(1), exact(7))
    )
    return balanced and viscous and slopes


@theorem
def ten_centimetres_above_a_river_bed_the_eddies_carry_momentum_2000_times_faster():
    """With u_tau = 5 cm/s in water, 10 cm above the bed: l = 4 cm, the shear is 1.25 per
    second, nu_t = 2e-3 m^2/s, 2000 times water's 1e-6, and the stress is 2.5 Pa, rho u_tau^2.
    The law holds there, fails for a stress twice as big, and is refused at no density."""
    friction, height, rho = quantity("5 cm/s"), quantity("10 cm"), quantity("1000 kg/m^3")
    length = wall_mixing_length(height)
    shear = friction / length
    nu_t = eddy_viscosity(length, shear)
    stress = rho * friction**2
    return (
        length == quantity("4 cm")
        and shear == quantity("1.25 s^-1")
        and nu_t == quantity("2e-3 m^2/s")
        and nu_t / quantity("1e-6 m^2/s") == 2000
        and stress == quantity("2.5 Pa")
        and mixing_length(stress, rho, length, shear)
        and not mixing_length(2 * stress, rho, length, shear)
        and not mixing_length.applies(stress, 0 * rho, length, shear)
    )
