"""Linear electric response in homogeneous, isotropic matter.

The field varies as exp(-i ω t). Permittivities here are relative to vacuum, so
a positive imaginary part means loss. Use angular frequencies in inverse seconds.
The models describe weak fields and local, linear response.
"""

use("sources")
_constants = use("constants")
_SOURCE = "M. Fox, Optical Properties of Solids, 2nd ed., sections 1.3, 2.2 and 7.3.1"


def _in(unit, **values):
    """Require the indicated units, allowing exact scalars for dimensionless inputs."""
    dimension = quantity(f"1 {unit}").dimension if unit else pi.dimension
    for name, value in values.items():
        if isinstance(value, Quantity) and value.dimension == dimension:
            continue
        if not unit and isinstance(value, int | type(exact(1))) and not isinstance(value, bool):
            continue
        raise ChemError(
            f"the {name} must be in {unit}" if unit else f"the {name} must be dimensionless"
        )


_a, _b, _strength = (unknown(name) for name in ("detuning", "loss", "strength"))
_real, _imaginary = unknown("chi_real"), unknown("chi_imaginary")
_oscillator = (_a, _b, _strength, _real, _imaginary)


def _oscillator_range(detuning, loss, strength, real, imaginary):
    """Nonnegative strength and loss, with detuning and loss not both zero."""
    return strength >= 0, loss >= 0, detuning**2 + loss**2 > 0


@law(when=_oscillator_range, over=_oscillator, source=_SOURCE)
def lorentz_in_phase(detuning, loss, strength, real, imaginary):
    """The real part of (detuning - i loss) χ is the oscillator strength.

    Detuning is ω₀² - ω² and loss is gamma ω. Use the same frequency-squared unit
    for detuning, loss and strength, so the equation uses their numerical values.
    This is the driven, damped oscillator equation in the exp(-iωt) convention.
    """
    return detuning * real + loss * imaginary == strength


@law(when=_oscillator_range, over=_oscillator, source=_SOURCE)
def lorentz_in_quadrature(detuning, loss, strength, real, imaginary):
    """The imaginary part of (detuning - i loss) χ vanishes for a real driving force."""
    return detuning * imaginary == loss * real


def lorentz_permittivity(angular_frequency, resonance, damping, strength):
    """Return εᵣ = 1 + strength / (ω₀² - ω² - i gamma ω) for a single oscillator.

    Frequencies and damping are in s^-1 and strength is in s^-2. All are nonnegative.
    The detuning and loss must exclude a simultaneous zero within their bounds.
    """
    _in("s^-1", angular_frequency=angular_frequency, resonance=resonance, damping=damping)
    _in("s^-2", strength=strength)
    if any(value.least < 0 for value in (angular_frequency, resonance, damping, strength)):
        raise ChemError("oscillator frequencies, damping and strength must be nonnegative")
    denominator = amplitude(resonance**2 - angular_frequency**2, -(damping * angular_frequency))
    if denominator.probability.least <= 0:
        raise ChemError("the frequency and damping must exclude an undamped resonance")
    return 1 + amplitude(strength) / denominator


_fraction, _epsilon, _index = (
    unknown(name) for name in ("N_alpha_over_epsilon0", "epsilon_r", "n")
)


def _local_field_range(fraction, *_case):
    """Nonnegative N alpha/ε₀ below 3, on the finite, stable side of the local-field pole."""
    return fraction >= 0, fraction < 3


@law(when=_local_field_range, over=(_fraction, _epsilon), source=_SOURCE)
def lorentz_local_field(fraction, epsilon):
    """P = N alpha (E + P/(3ε₀)), with P = ε₀(εᵣ - 1)E, for an isotropic Lorentz cavity.

    The microscopic polarizability is real and nonnegative at the frequency considered. Fraction
    means N alpha/ε₀, where N is number density and alpha is the dipole moment per local field.
    """
    return epsilon - 1 == fraction * (1 + (epsilon - 1) / 3)


def _transmits(epsilon, index):
    """Positive permittivity and index for a nonmagnetic propagating wave."""
    return epsilon > 0, index > 0


@law(when=_transmits, over=(_epsilon, _index), source=_SOURCE)
def nonmagnetic_wave_index(epsilon, index):
    """A transparent plane wave with relative permeability one has n² = εᵣ.

    For a source-free transverse wave, Faraday's law gives B = n E and the
    Ampere-Maxwell law gives n B = εᵣ E in normalized units. Eliminating B gives
    the index relation for a nonzero field. The certificate remains open under
    tinyhumansai/totum#321, pending symbolic plane-wave substitution into the
    complex field equations in maxwell.matter_maxwell.
    """
    return index**2 == epsilon


_local_case = [_fraction == 1, _epsilon == exact("5/2")]


@law(
    when=_local_field_range,
    over=(_fraction, _epsilon),
    from_=[lorentz_local_field],
    example=_local_case,
)
def clausius_mossotti(fraction, epsilon):
    """The ratio (εᵣ - 1)/(εᵣ + 2) is N alpha/(3ε₀) in the stable Lorentz cavity range."""
    return 3 * (epsilon - 1) == fraction * (epsilon + 2)


def _local_transmission(fraction, epsilon, index):
    """The stable Lorentz cavity and the positive-index transmission branch."""
    return (*_local_field_range(fraction), *_transmits(epsilon, index))


@law(
    when=_local_transmission,
    over=(_fraction, _epsilon, _index),
    from_=[
        (clausius_mossotti, (_fraction, _epsilon)),
        (nonmagnetic_wave_index, (_epsilon, _index)),
    ],
    example=[_fraction == exact("3/2"), _epsilon == 4, _index == 2],
)
def lorentz_lorenz(fraction, epsilon, index):
    """The ratio (n² - 1)/(n² + 2) is N alpha/(3ε₀) for a transparent nonmagnetic medium."""
    return 3 * (index**2 - 1) == fraction * (index**2 + 2)


def clausius_mossotti_permittivity(density, polarizability):
    """Return real εᵣ from number density and dipole polarizability in C m²/V."""
    _in("m^-3", density=density)
    _in("C m^2/V", polarizability=polarizability)
    fraction = density * polarizability / _constants.vacuum_permittivity
    if density.least < 0 or polarizability.least < 0 or fraction.most >= 3:
        raise ChemError(
            "density and polarizability must be nonnegative with N alpha / epsilon0 below 3"
        )
    return 1 + 3 * fraction / (3 - fraction)


_wavelength, _band, _weight = (unknown(name) for name in ("wavelength", "resonance", "weight"))
_sellmeier = (_wavelength, _band, _weight, _real)


def _sellmeier_range(wavelength, resonance, weight, contribution):
    """Wavelength and resonance are positive and distinct, and weight is nonnegative."""
    return wavelength > 0, resonance > 0, weight >= 0, (wavelength**2 - resonance**2) ** 2 > 0


@law(
    when=_sellmeier_range,
    over=_sellmeier,
    from_=[
        (lorentz_in_phase, (_wavelength**2 - _band**2, 0, _weight * _wavelength**2, _real, 0)),
    ],
    example=[_wavelength == 2, _band == 1, _weight == 3, _real == 4],
)
def sellmeier_band(wavelength, resonance, weight, contribution):
    """One undamped Lorentz band contributes Bλ²/(λ² - λ₀²) to εᵣ - 1.

    Divide the oscillator equation by ω₀² and use ω/ω₀ = λ₀/λ, then clear λ².
    Wavelengths on either side of a pole are allowed. The pole is excluded.
    """
    return (wavelength**2 - resonance**2) * contribution == weight * wavelength**2


_long, _long_contribution = unknown("long_wavelength"), unknown("long_contribution")


def _same_band(short, long, resonance, weight, at_short, at_long):
    """Positive increasing wavelengths on the same side of a positive pole, with B > 0."""
    return (
        *_sellmeier_range(short, resonance, weight, at_short),
        *_sellmeier_range(long, resonance, weight, at_long),
        short < long,
        weight > 0,
        (short**2 - resonance**2) * (long**2 - resonance**2) > 0,
    )


@law(
    when=_same_band,
    over=(_wavelength, _long, _band, _weight, _real, _long_contribution),
    from_=[
        (sellmeier_band, (_wavelength, _band, _weight, _real)),
        (sellmeier_band, (_long, _band, _weight, _long_contribution)),
    ],
    example=[
        _wavelength == 2,
        _long == 3,
        _band == 1,
        _weight == 1,
        _real == exact("4/3"),
        _long_contribution == exact("9/8"),
    ],
)
def sellmeier_normal_dispersion(short, long, resonance, weight, at_short, at_long):
    """Each positive Sellmeier band contributes more at the shorter wavelength.

    Both wavelengths must be on the same side of the pole. The sum therefore
    falls with wavelength throughout a transmission band with positive weights.
    """
    return at_short > at_long


def sellmeier_index(wavelength, bands):
    """Return the bounded real index sqrt(1 + Σ B λ²/(λ² - λ₀²)).

    Use vacuum wavelength and pairs (dimensionless weight B, resonance wavelength λ₀).
    The model represents a nonmagnetic medium with negligible damping in its
    transmission bands. Bounds must exclude every pole and keep εᵣ positive.
    """
    _in("m", wavelength=wavelength)
    if wavelength.least <= 0:
        raise ChemError("the wavelength must be positive")
    epsilon = 1
    for weight, resonance in bands:
        _in("", weight=weight)
        _in("m", resonance=resonance)
        if not (weight >= 0 and resonance.least > 0):
            raise ChemError(
                "each Sellmeier band needs a nonnegative weight and positive wavelength"
            )
        gap = wavelength**2 - resonance**2
        if gap.least <= 0 <= gap.most:
            raise ChemError("the wavelength bound must exclude a Sellmeier pole")
        epsilon += weight * wavelength**2 / gap
    if not epsilon > 0:
        raise ChemError("the Sellmeier permittivity must stay positive")
    return sqrt(epsilon)


_x, _y = unknown("omega_tau"), unknown("plasma_omega_tau")
_drude = (_x, _y, _real, _imaginary)


def _ac_range(omega_tau, plasma_tau, real, imaginary):
    """Angular frequency, plasma angular frequency and collision time are positive."""
    return omega_tau > 0, plasma_tau > 0


_drude_oscillator = (-(_x**2), _x, _y**2, _real, _imaginary)
_drude_premises = [
    (lorentz_in_phase, _drude_oscillator),
    (lorentz_in_quadrature, _drude_oscillator),
]
_drude_case = [_x == 1, _y == 2, _real == -2, _imaginary == 2]


@law(when=_ac_range, over=_drude, from_=_drude_premises, example=_drude_case)
def ac_drude_real(omega_tau, plasma_tau, real, imaginary):
    """The real part of εᵣ - 1 is -(ωₚτ)²/(1 + (ωτ)²) for free carriers."""
    return (1 + omega_tau**2) * real == -(plasma_tau**2)


@law(when=_ac_range, over=_drude, from_=_drude_premises, example=_drude_case)
def ac_drude_imaginary(omega_tau, plasma_tau, real, imaginary):
    """The loss part of εᵣ is (ωₚτ)²/(ωτ (1 + (ωτ)²)) for free carriers."""
    return omega_tau * (1 + omega_tau**2) * imaginary == plasma_tau**2


def drude_permittivity(angular_frequency, density, collision_time):
    """The free-electron εᵣ = 1 - ωₚ²/(ω² + iω/τ) using the plasma program's ωₚ.

    Angular frequency, electron number density and collision time must be positive.
    Use an isotropic free-electron medium with one collision time and no bound carriers.
    """
    _in("s^-1", angular_frequency=angular_frequency)
    _in("s", collision_time=collision_time)
    if angular_frequency.least <= 0 or collision_time.least <= 0:
        raise ChemError("the angular frequency and collision time must be positive")
    plasma_frequency = use("plasma").plasma_frequency(density)
    return lorentz_permittivity(
        angular_frequency, 0 * angular_frequency, 1 / collision_time, plasma_frequency**2
    )


_relaxation = (_b, _strength, _real, _imaginary)


def _debye_range(omega_tau, strength, real, imaginary):
    """Nonnegative angular frequency times relaxation time and nonnegative dielectric strength."""
    return omega_tau >= 0, strength >= 0


_debye_oscillator = (1, _b, _strength, _real, _imaginary)
_debye_premises = [
    (lorentz_in_phase, _debye_oscillator),
    (lorentz_in_quadrature, _debye_oscillator),
]
_debye_case = [_b == 1, _strength == 2, _real == 1, _imaginary == 1]


@law(when=_debye_range, over=_relaxation, from_=_debye_premises, example=_debye_case)
def debye_real(omega_tau, strength, real, imaginary):
    """The real part of the relaxing susceptibility is Δε/(1 + (ωτ)²).

    For a single first-order relaxation, omit the inertial term from the
    Lorentz equation and divide by the static restoring term. The loss is ωτ,
    where τ is the damping rate divided by the square of the resonance frequency.
    """
    return (1 + omega_tau**2) * real == strength


@law(when=_debye_range, over=_relaxation, from_=_debye_premises, example=_debye_case)
def debye_imaginary(omega_tau, strength, real, imaginary):
    """The loss part of the relaxing susceptibility is Δε ωτ/(1 + (ωτ)²)."""
    return (1 + omega_tau**2) * imaginary == strength * omega_tau


def debye_permittivity(angular_frequency, relaxation_time, static, fast):
    """Return bounded εᵣ for a single first-order dielectric relaxation.

    The angular frequency is nonnegative, the time is positive, and static
    permittivity is at least the positive background permittivity fast.
    This response describes a relaxation with no inertia. As an approximation
    to a Lorentz oscillator it applies when the omitted ω² term is small
    compared with the magnitude of the restoring and damping terms.
    """
    _in("s^-1", angular_frequency=angular_frequency)
    _in("s", relaxation_time=relaxation_time)
    _in("", static=static, fast=fast)
    if angular_frequency.least < 0 or relaxation_time.least <= 0:
        raise ChemError("Debye relaxation needs a nonnegative frequency and positive time")
    strength = static - fast
    if not (strength >= 0 and fast > 0):
        raise ChemError("Debye permittivities need static at least fast and fast positive")
    return amplitude(fast) + amplitude(strength) / amplitude(
        1, -(angular_frequency * relaxation_time)
    )


def _causal(angular_frequency, resonance, damping, strength, principal_value):
    """A damped bound Lorentz oscillator at a nonnegative angular frequency."""
    return (
        angular_frequency >= 0 * angular_frequency
        and resonance > 0 * resonance
        and damping > 0 * damping
        and strength >= 0 * strength
    )


@law(
    when=_causal,
    source=(
        "David Tong, Electromagnetism lecture notes, §7.5.4, Causality and the "
        "Kramers-Kronig Relation, https://davidtong.org/teaching/electromagnetism/. The"
        " proof from the oscillator waits on tinyhumansai/totum#321."
    ),
)
def kramers_kronig(angular_frequency, resonance, damping, strength, principal_value):
    """For the bound Lorentz oscillator, Re(εᵣ - 1) equals 2/π times the principal value
    from 0 to infinity of u Im εᵣ(u)/(u² - ω²) du.

    Supply that integral as principal_value. The derivation remains open under
    tinyhumansai/totum#321. The infinity rule from #285 handles exponential tails,
    while this integral needs a rational tail bound and a Cauchy principal value.
    """
    response = lorentz_permittivity(angular_frequency, resonance, damping, strength)
    return agrees(response.re - 1, 2 * principal_value / pi)


def _causal_positive(angular_frequency, resonance, damping, strength, principal_value):
    """A damped bound Lorentz oscillator at a positive angular frequency."""
    return angular_frequency > 0 * angular_frequency and _causal(
        angular_frequency, resonance, damping, strength, principal_value
    )


@law(
    when=_causal_positive,
    source=(
        "David Tong, Electromagnetism lecture notes, §7.5.4, Causality and the "
        "Kramers-Kronig Relation, https://davidtong.org/teaching/electromagnetism/. The"
        " proof from the oscillator waits on tinyhumansai/totum#321."
    ),
)
def kramers_kronig_loss(angular_frequency, resonance, damping, strength, principal_value):
    """For the bound Lorentz oscillator, Im εᵣ equals -2ω/π times the principal value
    from 0 to infinity of Re(εᵣ(u) - 1)/(u² - ω²) du.

    Supply the integral in seconds. As with the real-part relation, the proof
    awaits rational tails and Cauchy principal values under tinyhumansai/totum#321.
    """
    _in("s", principal_value=principal_value)
    response = lorentz_permittivity(angular_frequency, resonance, damping, strength)
    return agrees(response.im, -2 * angular_frequency * principal_value / pi)


@theorem
def the_lorentz_response_has_the_right_sign_and_rejects_a_pole():
    """Detuning 5, loss 2 and strength 29 give susceptibility 5 + 2i."""
    response = lorentz_permittivity(
        quantity("2 s^-1"), quantity("3 s^-1"), quantity("1 s^-1"), quantity("29 s^-2")
    )
    return response == amplitude(6, 2) and all(
        item(5, 2, 29, response.re - 1, response.im) and not item.applies(0, 0, 29, 0, 0)
        for item in (lorentz_in_phase, lorentz_in_quadrature)
    )


@theorem
def a_stable_cavity_increases_the_permittivity_and_index():
    """A cavity with N alpha/ε₀ = 3/2 gives εᵣ = 4 and n = 2."""
    fraction = exact("3/2")
    return (
        lorentz_local_field(fraction, 4)
        and not lorentz_local_field.applies(3, 4)
        and nonmagnetic_wave_index(4, 2)
        and not nonmagnetic_wave_index.applies(4, -2)
        and clausius_mossotti(fraction, 4)
        and not clausius_mossotti.applies(3, 4)
        and lorentz_lorenz(fraction, 4, 2)
        and not lorentz_lorenz.applies(3, 4, 2)
    )


@theorem
def a_sellmeier_band_falls_between_its_poles():
    """On the long-wavelength side of a unit resonance, the contribution falls from 4/3 to 9/8."""
    short, long = exact("4/3"), exact("9/8")
    return (
        sellmeier_band(2, 1, 1, short)
        and not sellmeier_band.applies(1, 1, 1, short)
        and sellmeier_normal_dispersion(2, 3, 1, 1, short, long)
        and not sellmeier_normal_dispersion.applies(2, 3, exact("5/2"), 1, short, long)
    )


@theorem
def free_carrier_response_has_loss_at_the_collision_rate():
    """For ωτ = 1 and ωₚτ = 2, the susceptibility is -2 + 2i."""
    return all(
        item(1, 2, -2, 2) and not item.applies(0, 2, -2, 2)
        for item in (ac_drude_real, ac_drude_imaginary)
    )


@theorem
def one_debye_relaxation_reaches_half_its_strength_at_its_inverse_time():
    """With ωτ = 1, static εᵣ = 4 and fast εᵣ = 2, the response is 3 + i."""
    response = debye_permittivity(quantity("1 s^-1"), quantity("1 s"), 4, 2)
    return response == amplitude(3, 1) and all(
        item(1, 2, response.re - 2, response.im) and not item.applies(-1, 2, 1, 1)
        for item in (debye_real, debye_imaginary)
    )


@theorem
def the_static_limit_agrees_with_the_integral_for_critical_damping():
    """For unit resonance and damping 2, integrate 2/(1 + u²)² to get π/2.

    The elementary antiderivative is atan(u) + u/(1 + u²).
    """
    omega, resonance, damping = (quantity(f"{value} s^-1") for value in (0, 1, 2))
    strength = quantity("1 s^-2")
    return kramers_kronig(
        omega, resonance, damping, strength, pi / 2
    ) and not kramers_kronig.applies(omega, resonance, 0 * damping, strength, pi / 2)


@theorem
def the_loss_agrees_with_the_integral_at_critical_damping_and_resonance():
    """For unit resonance and damping 2, the loss integrand at resonance is
    -1/(1 + u²)² after cancelling the removable singularity. Its area is -π/4 s.
    """
    omega = quantity("1 s^-1")
    strength = quantity("1 s^-2")
    integral_ = -pi * quantity("1 s") / 4
    return kramers_kronig_loss(
        omega, omega, 2 * omega, strength, integral_
    ) and not kramers_kronig_loss.applies(0 * omega, omega, 2 * omega, strength, integral_)


@theorem
def helium_refractivity_from_atomic_polarizability():
    """For helium at 632.99 nm, the prediction is 8.7e-8 and 1.0e-7 below two measured n - 1 values.

    Birch (JOSA A 8, 647, 1991), Table 1, gives fringe-counted refractivities
    at each run's pressure and temperature. The comparison uses these readings
    before any conversion to molar refraction. The model uses ideal-gas density
    and the independent ab initio molar polarizability of Stone and Stejskal
    (Metrologia 41, 189, 2004), Eq. (8).
    https://doi.org/10.1364/JOSAA.8.000647
    https://doi.org/10.1088/0026-1394/41/3/012
    """
    wavelength_nm = exact("632.99")
    molar = quantity("1 cm^3/mol") * (
        exact("0.51725407")
        + exact("1197.5410") / wavelength_nm**2
        + exact("3.290677e6") / wavelength_nm**4
        + exact("9.800874e9") / wavelength_nm**6
    )
    polarizability = 3 * _constants.vacuum_permittivity * molar / _constants.avogadro
    source_ = "birch-1991"
    runs = (
        ("102179.1 Pa", "287.823 K", "3.3408(0)e-5", "8.6e-8", "8.8e-8"),
        ("102178.6 Pa", "287.822 K", "3.3421(0)e-5", "9.9e-8", "1.01e-7"),
    )
    # Table 1 lists central readings without individual uncertainties.
    for pressure, temperature, observed, low, high in runs:
        density = quantity(pressure) / (_constants.boltzmann * quantity(temperature))
        predicted = sqrt(clausius_mossotti_permittivity(density, polarizability)) - 1
        if not exact(low) < measured(observed, source_) - predicted < exact(high):
            return False
    return True


@theorem
def sodiums_plasma_edge_is_in_the_ultraviolet():
    """One free electron per sodium atom gives a collisionless cutoff at 209.7 nm.

    The Oak Ridge estimate of 218 nm inferred from optical data is about 8.3 nm
    longer (JAEA R&D Review 2014, 5-12). At 121.6 nm the predicted index is 0.815,
    about 0.027 below the 0.842 determined from reflected-light interference by
    Sutherland et al. (JOSA 57, 645, 1967), Table I. Daido et al. directly saw transmission
    near 120 nm. The collisionless model gives the propagation side of the edge. Actual slab
    transmission also depends on loss, interfaces and thickness.
    https://rdreview.jaea.go.jp/review_en/2014/e2014_5_12.html
    https://doi.org/10.1364/JOSA.57.000645
    https://doi.org/10.1364/OE.21.028182
    """
    # Use the tabulated density at 20 °C as a central value.
    mass_density = measured("0.968(0) g/cm^3", "merck-index-13")
    molar_mass = measured("22.98976928(2) g/mol", "nist-sodium-atomic-weight")
    density = mass_density * _constants.avogadro / molar_mass
    angular_frequency = use("plasma").plasma_frequency(density)
    light = 2 * pi * _constants.speed_of_light
    cutoff = light / angular_frequency
    difference = quantity("218 nm") - cutoff
    zero, strength = 0 * angular_frequency, angular_frequency**2
    ultraviolet = light / quantity("121.6 nm")
    visible = light / quantity("550 nm")
    ultraviolet_epsilon = lorentz_permittivity(ultraviolet, zero, zero, strength).re
    observed_index = measured("0.842(0)", "sutherland-1967")
    return (
        quantity("8.2 nm") < difference < quantity("8.4 nm")
        and ultraviolet_epsilon > 0
        and exact("0.027") < observed_index - sqrt(ultraviolet_epsilon) < exact("0.028")
        and lorentz_permittivity(visible, zero, zero, strength).re < 0
    )
