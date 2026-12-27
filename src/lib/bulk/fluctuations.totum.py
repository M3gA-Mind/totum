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


# A walker on a spring (Ornstein and Uhlenbeck), the time to leave an interval, and the slowing
# down of both as a stable state nears its end.

_GREBENKOV = (
    "Grebenkov, First exit times of harmonically trapped particles: a didactic review,"
    " J. Phys. A 48, 013001 (2015), arXiv:1411.3598, eqs. 4-5; Uhlenbeck and Ornstein,"
    " Phys. Rev. 36, 823 (1930)"
)
_HOLMES_CERFON = (
    "Holmes-Cerfon, Applied Stochastic Analysis, lecture 11 (2022), eq. 5 and example 11.1,"
    " https://personal.math.ubc.ca/~holmescerfon/teaching/asa22/handout-Lecture11_2022.pdf"
)
_KUEHN = (
    "Kuehn, A mathematical framework for critical transitions, Physica D 240, 1020 (2011),"
    " arXiv:1101.2899, proposition 2.10 and eq. 24"
)
_per_s, _diffusivity = quantity("1 s^-1"), quantity("1 m^2/s")


def _need_above_zero(**values):
    """Refuse a value that is zero or less, and say which."""
    for name, value in values.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def ou_variance(time, damping, diffusion):
    """The spread of dx = -gamma x dt + sqrt(2 D) dW a time t after it starts at a fixed place:
    (D / gamma)(1 - exp(-2 gamma t))."""
    _need_above_zero(damping=damping, diffusion=diffusion)
    return diffusion / damping * (1 - exp(-2 * damping * time))


def ou_correlation(lag, damping, diffusion):
    """How alike the settled walker is to itself a lag tau later:
    (D / gamma) exp(-gamma |tau|)."""
    _need_above_zero(damping=damping, diffusion=diffusion)
    return diffusion / damping * exp(-damping * abs(lag))


def _a_spring_that_pulls_back(variance, damping, diffusion):
    """The pull back toward the middle and the diffusion are both above zero."""
    return damping > 0 * _per_s and diffusion > 0 * _diffusivity


@law(when=_a_spring_that_pulls_back, source=_GREBENKOV)
def ou_stationary_variance(variance, damping, diffusion):
    """An Ornstein-Uhlenbeck walker, dx = -gamma x dt + sqrt(2 D) dW, settles to a Gaussian of
    variance D / gamma, whatever its start.

    Without a pull back, gamma = 0, it is free diffusion, whose spread 2 D t grows without end:
    there is no settled variance, and the law refuses it.
    """
    return agrees(variance, diffusion / damping)


def mean_first_passage(place, length, diffusion):
    """The mean time for a free walker starting at x to reach either end of [0, L]:
    x (L - x) / (2 D), the solution of D T'' = -1 with T = 0 at both ends."""
    _need_above_zero(length=length, diffusion=diffusion)
    if not 0 * place <= place <= length:
        raise ChemError(f"the walker must start inside the interval: it is at {place}")
    return place * (length - place) / (2 * diffusion)


def _inside_the_interval(time, place, length, diffusion):
    """The interval and the diffusion are above zero, and the walker starts inside it."""
    return length > 0 * length and diffusion > 0 * _diffusivity and 0 * place <= place <= length


@law(when=_inside_the_interval, source=_HOLMES_CERFON)
def interval_escape(time, place, length, diffusion):
    """A free walker with diffusion D starting at x in [0, L], absorbed at both ends, takes on
    average x (L - x) / (2 D) to leave, longest, L^2 / (8 D), from the middle.

    A walker that starts outside the interval has already left it, and the law refuses it.
    """
    return agrees(time, mean_first_passage(place, length, diffusion))


def recovery_rate(distance, kind):
    """How fast a small push dies away near the end of a stable state, a distance mu before it:
    2 sqrt(mu) before a fold, where the state meets another and both vanish, and mu before a
    pitchfork or a transcritical split (Kuehn, proposition 2.10). The distance and the rate are
    in the normal form's own units, as plain numbers."""
    _need_above_zero(distance=distance)
    if kind == "fold":
        return 2 * sqrt(distance)
    if kind in ("pitchfork", "transcritical"):
        return distance
    raise ChemError(f"the kind is fold, pitchfork or transcritical, not {kind!r}")


@theorem
def the_spring_settles_to_d_over_gamma_and_the_interval_keeps_x_l_minus_x_over_2d():
    """For every gamma > 0 and D > 0, the variance's own equation, d(sigma^2)/dt =
    -2 gamma sigma^2 + 2 D, stands still at D / gamma, and any other spread falls toward it at
    2 gamma. For every x, L and D > 0, T = x (L - x) / (2 D) solves D T'' = -1."""
    gamma, d = unknown("damping", "s^-1"), unknown("diffusion", "m^2/s")
    spread = unknown("variance", "m^2")
    x, length = unknown("place", "m"), unknown("length", "m")
    with given(gamma > 0, d > 0):
        still = show(-2 * gamma * (d / gamma) + 2 * d == 0)
        falls = show(-2 * gamma * spread + 2 * d == -2 * gamma * (spread - d / gamma))
        time = x * (length - x) / (2 * d)
        backward = show(d * change(change(time, [(x, 1)]), [(x, 1)]) == -1)
    gamma_n, d_n, length_n = quantity("2 s^-1"), quantity("1 um^2/s"), quantity("4 um")
    settled = d_n / gamma_n
    middle = length_n / 2
    outside = 2 * length_n
    return (
        still
        and falls
        and backward
        and ou_variance(quantity("0 s"), gamma_n, d_n) == 0 * settled
        and ou_variance(quantity("10 s"), gamma_n, d_n) < settled
        and agrees(ou_correlation(quantity("0 s"), gamma_n, d_n), settled)
        and ou_stationary_variance(settled, gamma_n, d_n)
        and not ou_stationary_variance(2 * settled, gamma_n, d_n)
        and ou_stationary_variance.applies(settled, gamma_n, d_n)
        # No spring: free diffusion never settles.
        and not ou_stationary_variance.applies(settled, 0 * gamma_n, d_n)
        and mean_first_passage(0 * length_n, length_n, d_n) == 0 * quantity("1 s")
        and agrees(mean_first_passage(middle, length_n, d_n), length_n**2 / (8 * d_n))
        and interval_escape(quantity("2 s"), middle, length_n, d_n)
        and not interval_escape(quantity("1 s"), middle, length_n, d_n)
        and interval_escape.applies(quantity("2 s"), middle, length_n, d_n)
        # A walker that starts outside has already left.
        and not interval_escape.applies(quantity("2 s"), outside, length_n, d_n)
    )


@theorem
def near_its_end_a_stable_state_slows_down_and_spreads():
    """A state pulled back at rate gamma is an Ornstein-Uhlenbeck walker of variance D / gamma.
    Before a pitchfork, gamma = mu, so for every mu > 0 the variance times mu is D: it grows as
    1 / mu. Before a fold, gamma = 2 sqrt(mu), so the square of the variance times 4 mu is D^2:
    it grows only as 1 / sqrt(mu). The lag-one correlation exp(-gamma dt) rises toward 1."""
    mu, d, gamma = unknown("distance"), unknown("diffusion"), unknown("rate")
    with given(mu > 0, d > 0):
        pitchfork = show((d / mu) * mu == d)
    with given(mu > 0, d > 0, gamma > 0, gamma**2 == 4 * mu):
        fold = show((d / gamma) ** 2 * 4 * mu == d**2)
    # In the state's own units of time and size: plain numbers.
    near, far = exact("1/10000"), exact("1/100")
    step, d_n = exact(1), exact(1)
    lag = ou_correlation(step, recovery_rate(near, "pitchfork"), d_n) / ou_correlation(
        0 * step, recovery_rate(near, "pitchfork"), d_n
    )
    return (
        pitchfork
        and fold
        and ou_correlation(0 * step, recovery_rate(near, "fold"), d_n)
        < ou_correlation(0 * step, recovery_rate(near, "pitchfork"), d_n)
        and recovery_rate(near, "fold") < recovery_rate(far, "fold")
        and exact("0.999") < lag < 1
    )


# The early warning. A record taken every dt of a state that is pulled back at rate gamma is a
# chain x_{n+1} = alpha x_n + noise, with alpha = exp(-gamma dt): the correlation of the settled
# walker a lag dt apart over its variance (Grebenkov, eqs. 4-5). As the end of the state nears,
# gamma falls to zero (`recovery_rate`), so alpha climbs toward 1 and the variance D / gamma
# grows: the record remembers its last value longer and wanders further. Rising autocorrelation
# and variance are the warnings proposed for ecosystems and climate (Scheffer et al. 2009; Kuehn,
# section 9, item 9 of section 1).
_WARNING = (
    _KUEHN + ", section 9; Scheffer et al., Early-warning signals for critical transitions, "
    "Nature 461, 53 (2009), doi:10.1038/nature08227; " + _GREBENKOV
)


def lag_correlation(rate, interval):
    """alpha = exp(-gamma dt): how alike a settled record is to itself one sample later."""
    _need_above_zero(rate=rate, interval=interval)
    return exp(-rate * interval)


def _sampled_while_stable(correlation, rate, interval):
    """The state is still pulled back, gamma above zero, and the samples are a time above zero
    apart, with gamma dt a plain number. At gamma = 0 the state has reached its end and has no
    settled record to sample."""
    plain = getattr(rate * interval, "dimension", pi.dimension) == pi.dimension
    return plain and rate > 0 * rate and interval > 0 * interval


@law(when=_sampled_while_stable, source=_WARNING)
def slowing_down_raises_autocorrelation(correlation, rate, interval):
    """The lag-one autocorrelation of a record of a stable state, sampled every dt, is
    exp(-gamma dt), and it rises toward 1 as the recovery rate gamma falls toward its end.

    Approximate: the state is linear about its rest, as an Ornstein-Uhlenbeck walker, and the
    record is long enough to have settled; the pull back changes slowly against dt. A real record
    estimates alpha with an error that shrinks only as one over the root of its length, so one
    record may show the rise or not (Kuehn, section 9).
    """
    return agrees(correlation, lag_correlation(rate, interval))


@theorem
def a_sampled_spring_is_a_chain_whose_variance_is_d_over_gamma():
    """Sampled every dt, the walker of `ou_stationary_variance` is x_{n+1} = alpha x_n + noise,
    with the noise's variance that of a walker let go from a fixed place for dt,
    (D / gamma)(1 - alpha^2). The chain's settled variance, noise / (1 - alpha^2), is then D /
    gamma again, at gamma of 1/2, 1/20 and 1/2000."""
    d, dt = exact(1), exact(1)
    for gamma in (exact("1/2"), exact("1/20"), exact("1/2000")):
        alpha = lag_correlation(gamma, dt)
        noise = ou_variance(dt, gamma, d)
        if not (
            agrees(noise, d / gamma * (1 - alpha**2))
            and agrees(noise / (1 - alpha**2), d / gamma)
            and agrees(alpha, ou_correlation(dt, gamma, d) / ou_correlation(0 * dt, gamma, d))
        ):
            return False
    return True


@theorem
def autocorrelation_climbs_toward_one_as_a_pitchfork_nears():
    """Before a pitchfork gamma = mu: from mu = 1/10 to 1/1000, sampled at dt = 1, alpha rises
    from 0.905 to 0.999, and the variance a hundredfold. Before a fold, gamma = 2 sqrt(mu), the
    rise is slower: alpha at mu = 1/1000 is only 0.939. The law refuses the end itself,
    gamma = 0."""
    dt, law = exact(1), slowing_down_raises_autocorrelation
    far, near = (
        recovery_rate(exact("1/10"), "pitchfork"),
        recovery_rate(exact("1/1000"), "pitchfork"),
    )
    fold = recovery_rate(exact("1/1000"), "fold")
    return (
        exact("0.904") < lag_correlation(far, dt) < exact("0.905")
        and exact("0.999") < lag_correlation(near, dt) < 1
        and exact("0.938") < lag_correlation(fold, dt) < exact("0.939")
        and agrees(ou_correlation(0 * dt, near, 1) / ou_correlation(0 * dt, far, 1), 100)
        and law(lag_correlation(near, dt), near, dt)
        and not law(lag_correlation(far, dt), near, dt)
        and law.applies(lag_correlation(near, dt), near, dt)
        and not law.applies(exact(1), 0 * near, dt)
    )
