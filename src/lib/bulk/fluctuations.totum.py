"""Thermal motion and response close to equilibrium.

In one dimension with constant mobility and diffusion, the Itô Langevin model
has drift along the force and random displacement with local variance 2 D dt.
The Fokker-Planck equation moves probability according to those same two terms.
For an equilibrium bath the Einstein relation in `equilibrium_diffusion` ties
the two coefficients together. The density and current are per unit volume
and cross-sectional area, respectively, with variation along one coordinate.
Normalize the density with the volume measure.

See Arovas, Thermodynamics and Statistical Mechanics, chapter 8, for Brownian
motion and activated escape, and Kubo (1966), The fluctuation-dissipation
theorem, for the linear response and classical noise conventions.
"""

_equilibrium = use("equilibrium_diffusion")
_constants = use("constants")
_h, _k = _constants.planck, _constants.boltzmann
_AROVAS = "Arovas, Thermodynamics and Statistical Mechanics, chapter 8, Brownian Motion"
_KUBO = "Kubo (1966), The fluctuation-dissipation theorem, doi:10.1088/0034-4885/29/1/306"

_mu = unknown("mobility", "m s^-1 N^-1")
_d = unknown("diffusion", "m^2/s")
_f = unknown("force", "N")
_b = unknown("local drift", "m/s")
_a = unknown("local variance rate", "m^2/s")


def _constant_diffusion(variance_rate, diffusion):
    """Nonnegative constant diffusion."""
    return diffusion >= 0


@law(when=_constant_diffusion, over=(_a, _d), source=_AROVAS)
def langevin_variance(variance_rate, diffusion):
    """The overdamped Itô displacement has local variance 2 D dt.

    The model uses standard Wiener increments, independent of the past.
    """
    return variance_rate == 2 * diffusion


def _constant_mobility(drift, force, mobility):
    """Positive constant mobility."""
    return mobility > 0


@law(when=_constant_mobility, over=(_b, _f, _mu), source=_AROVAS)
def langevin_drift(drift, force, mobility):
    """The overdamped Itô displacement has local mean mobility times force times dt."""
    return drift == mobility * force


_rho = unknown("density", "m^-3")
_dx = unknown("density gradient", "m^-4")
_dxx = unknown("density curvature", "m^-5")
_dt = unknown("density time derivative", "m^-3 s^-1")
_fx = unknown("force gradient", "N/m")
_pde = (_dt, _rho, _dx, _dxx, _f, _fx, _mu, _d)


def _smooth_transport(
    rate, density, gradient, curvature, force, force_gradient, mobility, diffusion
):
    """Nonnegative smooth density and differentiable force, with positive constant
    mobility and nonnegative constant diffusion.
    """
    return density >= 0, mobility > 0, diffusion >= 0


@law(when=_smooth_transport, over=_pde, source=_AROVAS)
def fokker_planck(rate, density, gradient, curvature, force, force_gradient, mobility, diffusion):
    """The density obeys rho_t = -mu (F rho_x + F_x rho) + D rho_xx.

    The derivatives are supplied at one point. The equation is local.
    """
    return rate == diffusion * curvature - mobility * (force * gradient + force_gradient * density)


_thermal = unknown("thermal energy", "J")
_flux = unknown("probability current", "m^-2 s^-1")
_stationary = (_rho, _dx, _f, _mu, _thermal, _d, _flux)


def _boltzmann_range(density, gradient, force, mobility, thermal, diffusion, flux):
    """Positive density, mobility, and thermal energy with diffusion equal to
    mobility times thermal energy.
    """
    return density > 0, mobility > 0, thermal > 0, diffusion == mobility * thermal


@law(
    when=_boltzmann_range,
    over=_stationary,
    from_=[_equilibrium.smoluchowski_flux, _equilibrium.boltzmann_density_gradient],
    example=[
        _rho == quantity("1 m^-3"),
        _dx == 0,
        _f == 0,
        _mu == quantity("2 m s^-1 N^-1"),
        _thermal == quantity("1 J"),
        _d == quantity("2 m^2/s"),
        _flux == 0,
    ],
)
def stationary_boltzmann(density, gradient, force, mobility, thermal, diffusion, flux):
    """The Boltzmann density for a static conservative force has zero probability current.

    This holds pointwise, including at zero gradient. With a finite normalizing
    integral and natural or reflecting boundaries, the normalized density is
    stationary because Fokker-Planck sets its time derivative to minus the
    derivative of that identically zero current.
    """
    return flux == 0


_mean_square = unknown("mean square voltage", "V^2")
_resistance = unknown("mean dissipative impedance", "ohm")
_temperature = unknown("temperature", "K")
_band = unknown("bandwidth", "Hz")
_high = unknown("highest frequency", "Hz")
_spectrum = (_mean_square, _resistance, _temperature, _band, _high)


def classical_band(mean_square, impedance, temperature, band, highest):
    """The highest frequency is so low that h f is below a fiftieth of k T."""
    return 50 * _h * highest < _k * temperature


def equilibrium_voltage_noise(impedance, temperature, band):
    """The classical voltage variance for a band with the given mean real impedance."""
    return 4 * _k * temperature * impedance * band


@law(when=classical_band, over=_spectrum, source=_KUBO, agreement=True)
def classical_voltage_fluctuation(mean_square, impedance, temperature, band, highest):
    """An equilibrium linear one-port has one-sided classical spectrum 4 k T Re Z(f).

    Integrating over a band gives 4 k T times its width and its mean real impedance.
    The cutoff bounds the thermal-mode correction to 1 percent. The quantum
    spectral derivation needs operator correlations and spectral limits, beyond #292.
    """
    return mean_square, equilibrium_voltage_noise(impedance, temperature, band)


def _activated(rate_scale, mobility, thermal, barrier, well_curvature, saddle_curvature):
    """Positive mobility, thermal energy and curvature magnitudes, with the barrier
    above the thermal energy.
    """
    return (
        mobility > 0
        and thermal > 0
        and barrier > thermal
        and well_curvature > 0
        and saddle_curvature > 0
    )


@law(
    when=_activated,
    source=(
        "Kramers, Physica 7, 284 (1940), doi:10.1016/S0031-8914(40)90098-2; Hanggi, Talkner and "
        "Borkovec, Rev. Mod. Phys. 62, 251 (1990), doi:10.1103/RevModPhys.62.251"
    ),
)
def kramers_escape(rate_scale, mobility, thermal, barrier, well_curvature, saddle_curvature):
    """The leading rate is mu sqrt(U''(well) |U''(saddle)|)/(2 pi) exp(-barrier/kT).

    Use for a smooth static one-dimensional well, with a single nondegenerate
    minimum and exit maximum, and absorption beyond the maximum. The range is
    asymptotic as barrier/kT tends to infinity for a fixed potential. rate_scale
    is the leading term, with no uniform finite-barrier error bound. The
    derivation needs first-passage boundary problems and Laplace asymptotics
    beyond #292 and #285.
    """
    return agrees(
        rate_scale,
        mobility * sqrt(well_curvature * saddle_curvature) / (2 * pi) * exp(-barrier / thermal),
    )


_response = unknown("response kernel", "J^-1 s^-1")
_correlation_rate = unknown("correlation time derivative", "s^-1")
_lag = unknown("time lag", "s")
_energy = unknown("thermal energy", "J")


def _positive_lag(response, correlation_rate, lag, thermal):
    """Positive time lag and thermal energy in classical equilibrium linear response."""
    return lag > 0, thermal > 0


@law(
    when=_positive_lag,
    over=(_response, _correlation_rate, _lag, _energy),
    source=_KUBO,
)
def fluctuation_dissipation(response, correlation_rate, lag, thermal):
    """For a perturbing energy -h B, the response of A obeys kT R_AB(t) = -d C_AB(t)/dt.

    Supply the derivative of the connected equilibrium correlation
    C_AB(t) = mean(A(t) B(0)) - mean(A) mean(B), with dimensionless observables.
    The microscopic derivation needs stationarity and correlation functions
    for stochastic dynamics beyond #283.
    """
    return thermal * response == -correlation_rate


_coefficient = unknown("normalized linear transport coefficient", "J^-1")
_correlation = unknown("integrated equilibrium current correlation")
_temperature_energy = unknown("positive thermal energy", "J")


def _linear_equilibrium(transport, correlation, thermal):
    """Positive thermal energy for a stationary equilibrium state in the linear response limit."""
    return thermal > 0


@law(
    when=_linear_equilibrium,
    over=(_coefficient, _correlation, _temperature_energy),
    source=_KUBO,
)
def green_kubo(transport, correlation, thermal):
    """In conjugate coordinates, kT L equals the integral of the connected current correlation.

    The currents and forces use matching units and a fixed normalization
    (such as the same system volume in both coefficients). Supply the
    convergent integral on positive time. The derivation from equilibrium
    response needs correlation functions of stochastic processes and their
    integrals, beyond #283 and #285.
    """
    return thermal * transport == correlation


_lij, _lji = unknown("forward response", "J^-1"), unknown("reciprocal response", "J^-1")
_cij, _cji = unknown("forward correlation integral"), unknown("reciprocal correlation integral")
_time_reversal = unknown("time reversal symmetry indicator")
_parity_product = unknown("product of current parities")
_reciprocity = (_lij, _lji, _cij, _cji, _temperature_energy, _time_reversal, _parity_product)
_reciprocal_example = [
    _lij == quantity("3 J^-1"),
    _lji == quantity("3 J^-1"),
    _cij == 3,
    _cji == 3,
    _temperature_energy == quantity("1 J"),
    _time_reversal == 1,
    _parity_product == 1,
]


def _reversible(ij, ji, integrated_ij, integrated_ji, thermal, symmetry, parity_product):
    """Positive thermal energy, time reversal symmetry, and two currents of the same time
    reversal parity.
    """
    return thermal > 0, symmetry == 1, parity_product == 1


@law(when=_reversible, over=_reciprocity, source=_KUBO)
def reversible_correlations(
    ij, ji, integrated_ij, integrated_ji, thermal, symmetry, parity_product
):
    """Time reversal and stationarity exchange the order of the two current correlations.

    For currents of equal parity and in the absence of a time reversal breaking
    field, the resulting equilibrium correlation integrals are equal.
    Supply a symmetry indicator of 1 for time reversal invariant dynamics
    and the product of the two current parities, each +1 or -1.
    """
    return integrated_ij == integrated_ji


@law(
    when=_reversible,
    over=_reciprocity,
    example=_reciprocal_example,
    from_=[
        reversible_correlations,
        (green_kubo, (_lij, _cij, _temperature_energy)),
        (green_kubo, (_lji, _cji, _temperature_energy)),
    ],
)
def onsager_reciprocity(ij, ji, integrated_ij, integrated_ji, thermal, symmetry, parity_product):
    """In conjugate coordinates the reciprocal linear responses agree.

    In the normalized units the correlation integral is dimensionless,
    and each response is measured in inverse joules.
    """
    return ij == ji


@theorem
def overdamped_transport_has_the_expected_drift_variance_and_ranges():
    """An exact model case and a check outside the diffusion and density ranges."""
    force = quantity("3 N")
    mobility = quantity("2 m s^-1 N^-1")
    diffusion = quantity("5 m^2/s")
    pde = (
        quantity("4 m^-3 s^-1"),
        quantity("1 m^-3"),
        quantity("1 m^-4"),
        quantity("2 m^-5"),
        force,
        quantity("0 N/m"),
        mobility,
        diffusion,
    )
    return (
        langevin_drift(quantity("6 m/s"), force, mobility)
        and not langevin_drift.applies(quantity("6 m/s"), force, -mobility)
        and langevin_variance(quantity("10 m^2/s"), diffusion)
        and not langevin_variance.applies(quantity("10 m^2/s"), -diffusion)
        and fokker_planck(*pde)
        and not fokker_planck.applies(pde[0], -pde[1], *pde[2:])
    )


@theorem
def boltzmann_current_vanishes_at_a_potential_minimum():
    """An equilibrium with flat density slope is included."""
    case = (quantity("1 m^-3"), 0, 0, quantity("2 m s^-1 N^-1"), quantity("1 J"))
    return stationary_boltzmann(*case, quantity("2 m^2/s"), 0) and not stationary_boltzmann.applies(
        *case, quantity("1 m^2/s"), 0
    )


@theorem
def classical_voltage_fluctuations_have_a_low_frequency_range():
    """A classical band at room temperature is allowed and a terahertz band is refused."""
    thermal = quantity("300 K")
    impedance, width = quantity("1 ohm"), quantity("1 kHz")
    variance = quantity("1.6567788e-17 V^2")
    case = (variance, impedance, thermal, width)
    return classical_voltage_fluctuation(
        *case, width
    ) and not classical_voltage_fluctuation.applies(*case, quantity("10 THz"))


@theorem
def reciprocal_responses_use_the_same_integral():
    """Reciprocity holds in the normalized response model at positive temperature."""
    response, thermal = quantity("3 J^-1"), quantity("1 J")
    return (
        fluctuation_dissipation(
            quantity("2 J^-1 s^-1"), quantity("-2 s^-1"), quantity("1 s"), thermal
        )
        and not fluctuation_dissipation.applies(
            quantity("2 J^-1 s^-1"), quantity("-2 s^-1"), 0, thermal
        )
        and green_kubo(response, 3, thermal)
        and reversible_correlations(response, response, 3, 3, thermal, 1, 1)
        and not reversible_correlations.applies(response, response, 3, 3, thermal, 1, -1)
        and onsager_reciprocity(response, response, 3, 3, thermal, 1, 1)
        and not green_kubo.applies(response, 3, 0)
        and not onsager_reciprocity.applies(response, response, 3, 3, thermal, 1, -1)
        and not onsager_reciprocity.applies(response, response, 3, 3, thermal, 0, 1)
    )


@theorem
def the_activated_factor_matches_a_given_barrier():
    """In normalized units take curvatures of 1 and 4, mobility 2 and barrier/kT of 20."""
    rate = 2 * exp(-20) / pi
    return (
        kramers_escape(rate, 2, 1, 20, 1, 4)
        and not kramers_escape.applies(rate, 2, 1, 20, 1, 0)
        and not kramers_escape.applies(rate, 2, 1, exact("1/2"), 1, 4)
    )
