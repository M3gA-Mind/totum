"""Exterior transmission and Hawking power bounds for a free massless scalar.

Use a fixed, positive-mass Schwarzschild exterior in units G = c = hbar = k = 1.
Take the stationary Unruh state: incoming modes from past null infinity are in
their vacuum, and outgoing horizon modes have the Hawking occupation from the
affine horizon vacuum. Ignore back-reaction and transients. The exterior
potential is real and stationary, so scattering preserves frequency and does
not mix its positive and negative signs.

The greybody factor is the fraction of the incident mode energy that reaches
infinity. Its bounds use the entire tortoise line for each positive angular
frequency and whole degree l >= 0. The power interval at future null
infinity sums only l = 0 and 1/8 <= M omega <= 1/4. See the gravity scattering
notes for the asymptotic argument connecting the checked differential
inequalities to the transmission bound.
"""

_fields = use("black_hole_fields")
_hawking = use("hawking_quanta")

_BAND_START, _BAND_END = exact("1/8"), exact("1/4")
_FRACTION = type(exact(1))


def _potential_tail(mass_, degree, inverse_radius):
    """Integral of the potential from radius r to infinity, using inverse_radius = 1/r."""
    return degree * (degree + 1) * inverse_radius + mass_ * inverse_radius**2


@theorem
def the_potential_tail_differentiates_to_minus_the_barrier():
    """The primitive of -V in tortoise radius and its values at both ends.

    In inverse radius, the primitive is a polynomial continuous on [0, 1/(2M)].
    Its two endpoint values therefore include both tails without truncation.
    """
    mass_, radius = unknown("M", above=0), unknown("r", above=0)
    degree = unknown("degree")
    with given(radius > 2 * mass_, degree >= 0, example=[mass_ == 1, radius == 4, degree == 0]):
        tail = _potential_tail(mass_, degree, 1 / radius)
        potential = _fields.regge_wheeler_potential(mass_, radius, degree)
        return (
            show(_fields.tortoise_derivative(mass_, radius, tail) == -potential)
            and show(_potential_tail(mass_, degree, 0) == 0)
            and show(
                _potential_tail(mass_, degree, 1 / (2 * mass_))
                == (2 * degree * (degree + 1) + 1) / (4 * mass_)
            )
        )


def _radial_rates(a, b, p, q, frequency, coupling):
    """Tortoise rates for u = a + i b and u'/omega = p + i q, with coupling V/omega."""
    return [
        (a, frequency * p),
        (b, frequency * q),
        (p, (coupling - frequency) * a),
        (q, (coupling - frequency) * b),
    ]


@theorem
def the_radial_mode_conserves_current_and_bounds_amplitude_growth():
    """For u'' = (V - omega²)u the current is constant and |E'| <= VE/omega.

    Write u = a + i b, u'/omega = p + i q, and E = |u|² + |u'/omega|².
    All derivatives are in tortoise radius. The two differences in the rate
    bound are V/omega times sums of squares.
    """
    a, b, p, q = [unknown(name) for name in ("a", "b", "p", "q")]
    frequency, potential = unknown("omega", above=0), unknown("V", above=0)
    coupling = potential / frequency
    rates = _radial_rates(a, b, p, q, frequency, coupling)
    energy = a**2 + b**2 + p**2 + q**2
    slope = change(energy, rates)
    return (
        show(change(a * q - b * p, rates) == 0)
        and show(coupling * energy + slope == coupling * ((a + p) ** 2 + (b + q) ** 2))
        and show(coupling * energy - slope == coupling * ((a - p) ** 2 + (b - q) ** 2))
        and show(slope >= -coupling * energy)
        and show(slope <= coupling * energy)
    )


@theorem
def the_free_coefficients_change_at_a_rate_controlled_by_the_potential():
    """Each phase-rotated coefficient has squared slope (V/(2 omega))² |u|²."""
    a, b, p, q = [unknown(name) for name in ("a", "b", "p", "q")]
    cosine, sine = unknown("cosine"), unknown("sine")
    frequency, coupling = unknown("omega", above=0), unknown("V over omega", above=0)
    rates = [
        *_radial_rates(a, b, p, q, frequency, coupling),
        (cosine, -frequency * sine),
        (sine, frequency * cosine),
    ]
    with given(cosine**2 + sine**2 == 1, example=[cosine == 1, sine == 0]):
        for direction in (1, -1):
            re, im = a + direction * q, b - direction * p
            real = (cosine * re + direction * sine * im) / 2
            imag = (cosine * im - direction * sine * re) / 2
            slope_squared = change(real, rates) ** 2 + change(imag, rates) ** 2
            if not show(slope_squared == coupling**2 * (a**2 + b**2) / 4):
                return False
    return True


@theorem
def the_tail_weight_gives_a_monotone_amplitude_bound():
    """E exp(-Q/omega) is nondecreasing when Q'=-V and E' >= -VE/omega."""
    energy, tail, slope = [unknown(name) for name in ("E", "Q", "E'")]
    frequency, potential = unknown("omega", above=0), unknown("V", above=0)
    coupling = potential / frequency
    with given(
        slope >= -coupling * energy,
        example=[slope == 0, energy == 1, potential == 1, frequency == 1],
    ):
        weighted = energy * exp(-tail / frequency)
        derivative = change(weighted, [(energy, slope), (tail, -potential)])
        factor = slope + coupling * energy
        return show(derivative == exp(-tail / frequency) * factor) and show(derivative >= 0)


@theorem
def free_wave_amplitudes_give_the_energy_and_current_at_each_end():
    """At any matching point write u=A+B and u'/omega=i(A-B), absorbing phases.

    The wave norm is 2(|A|²+|B|²), and the outward current divided by omega
    is |A|²-|B|². Equal wave numbers at the two ends make transmission a
    squared amplitude ratio without an extra velocity factor.
    """
    a, b, c, d = [unknown(name) for name in ("Re A", "Im A", "Re B", "Im B")]
    re, im, p, q = a + c, b + d, d - b, a - c
    outgoing, incoming = a**2 + b**2, c**2 + d**2
    return show(re**2 + im**2 + p**2 + q**2 == 2 * (outgoing + incoming)) and show(
        re * q - im * p == outgoing - incoming
    )


def _transmission_lower(barrier):
    """Lower bound from the growth of the weighted wave norm."""
    weight = exp(-barrier)
    return 2 * weight / (1 + weight)


@theorem
def the_asymptotic_norm_bound_limits_transmission():
    """Unit outgoing amplitude at infinity gives left coefficients A and B.

    Current conservation gives |A|²-|B|²=1. Monotonicity of the weighted
    norm gives |A|²+|B|² <= exp(Q(horizon)/omega). Dividing the entire
    mode by A gives unit incidence from the horizon and transmission 1/|A|².
    """
    outgoing, incoming = unknown("A squared", above=0), unknown("B squared")
    barrier = unknown("integrated barrier over omega")
    with given(
        outgoing - incoming == 1,
        incoming >= 0,
        barrier >= 0,
        outgoing + incoming <= exp(barrier),
        example=[outgoing == 1, incoming == 0, barrier == 0],
    ):
        gamma = 1 / outgoing
        return show(gamma <= 1) and show(
            gamma >= _transmission_lower(barrier), using=[exp(barrier) * exp(-barrier) == 1]
        )


def _positive_input(value, name):
    """Check a numerical input in Planck units before rounding its result to a rational."""
    if not isinstance(value, int | _FRACTION) or not value > 0:
        raise ChemError(f"the {name} must be positive and exact")


def transmission_bounds(mass_, frequency, degree):
    """Return lower and upper bounds on scalar energy transmission from the horizon.

    Give positive exact Schwarzschild mass and angular frequency in Planck units,
    and a nonnegative whole harmonic degree. Both ends of the exterior are included. The lower
    bound is rounded down to a nonnegative rational; the upper bound is one.
    """
    _positive_input(mass_, "mass")
    _positive_input(frequency, "angular frequency")
    if not isinstance(degree, int) or degree < 0:
        raise ChemError("the degree must be a nonnegative whole number")

    barrier = _potential_tail(mass_, degree, 1 / (2 * mass_)) / frequency
    return max(0, _transmission_lower(barrier).least), 1


def _occupation(scaled_frequency, circle):
    """The Schwarzschild horizon occupation at kappa = 1/(4M)."""
    return _hawking.number_in_the_mode(_hawking.mixing_weight(scaled_frequency, 1 / 4, circle))


@theorem
def the_s_wave_band_bounds_the_thermal_occupation():
    """The occupation throughout the band is bounded by its values at the two ends."""
    z, circle = unknown("M omega", above=0), unknown("circle", above=3)
    with given(z >= _BAND_START, z <= _BAND_END, example=[z == _BAND_START, circle == 4]):
        return show(_occupation(z, circle) >= _occupation(_BAND_END, circle)) and show(
            _occupation(z, circle) <= _occupation(_BAND_START, circle)
        )


@theorem
def the_s_wave_transmission_lower_bound_increases_with_frequency():
    """The bound at any positive start frequency applies also above it."""
    z, start = unknown("M omega", above=0), unknown("band start", above=0)
    with given(z >= start, example=[z == 1 / 4, start == 1 / 8]):
        return show(_transmission_lower(1 / (4 * z)) >= _transmission_lower(1 / (4 * start)))


def _band_weight(mass_, circle):
    """Integral of omega/(2 pi) over the frequency band."""
    return (_BAND_END**2 - _BAND_START**2) / (4 * circle * mass_**2)


@theorem
def the_s_wave_band_weight_is_the_integrated_energy_per_mode():
    """The energy omega times the mode density 1/(2 pi) integrates to the band weight."""
    mass_, z = unknown("M", above=0), unknown("M omega")
    circle = unknown("circle", above=3)
    # With omega = z/M, omega d omega = z dz/M².
    primitive = z**2 / (4 * circle * mass_**2)
    return show(partial(primitive, z) == (z / mass_) / (2 * circle * mass_)) and show(
        integral(primitive, [(z, 1)], by=z, start=_BAND_START, end=_BAND_END)
        == _band_weight(mass_, circle)
    )


@theorem
def multiplying_transmission_and_occupation_bounds_the_power_density():
    """If L <= Γ <= 1 and n_min <= n <= n_max, then L n_min <= Γ n <= n_max."""
    lower, gamma, n_min, n, n_max = [
        unknown(name, above=0) for name in ("L", "Gamma", "n min", "n", "n max")
    ]
    with given(
        lower <= gamma,
        gamma <= 1,
        n_min <= n,
        n <= n_max,
        example=[lower == 1 / 2, gamma == 3 / 4, n_min == 1, n == 2, n_max == 3],
    ):
        return show(lower * n_min <= gamma * n) and show(gamma * n <= n_max)


def s_wave_band_power_bounds(mass_):
    """Return lower and upper power bounds for l=0 and 1/8 <= M omega <= 1/4.

    Use positive exact mass and a free massless scalar in the stationary Unruh state,
    ignoring back-reaction. Power is measured at future null infinity, in units
    with G = c = hbar = k = 1. There is one angular mode in this band at l = 0.
    """
    _positive_input(mass_, "mass")

    weight = _band_weight(mass_, pi)
    lower, _ = transmission_bounds(mass_, _BAND_START / mass_, 0)
    return (
        (lower * _occupation(_BAND_END, pi) * weight).least,
        (_occupation(_BAND_START, pi) * weight).most,
    )
