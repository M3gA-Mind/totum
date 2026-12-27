"""Slow roll of one homogeneous canonical scalar field with a quadratic potential.

The potential is a hypothesis about the inflaton. This example uses a spatially flat
background dominated by the field and reduced Planck units (c = hbar = 8 pi G = 1).
The positive-field branch rolls towards smaller field values. The potential slow-roll
parameters diagnose where the approximation is plausible. The e-fold count is exact
in the leading-order slow-roll equations, which drop the field's kinetic energy in
Friedmann's equation and its acceleration in the field equation. The same parameters give
what the sky shows: the tilt n_s - 1 = 2 eta - 6 epsilon of the curvature spectrum and the
tensor-to-scalar ratio r = 16 epsilon, which Planck's n_s matches for this potential and its
bound on r rules out. The height of the potential sets how strong the ripples are,
A_s = V / (24 pi^2 epsilon), and Planck's A_s with its bound on r caps the energy of inflation.

See David Tong, Cosmology, chapter 1, "Slow Roll Solutions".
https://www.damtp.cam.ac.uk/user/tong/cosmo/cosmohtml/S1.html
"""

_expansion = use("expansion")
_constants = use("constants")
use("sources")
_SOURCE = "David Tong, Cosmology, chapter 1, Slow Roll Solutions"
_field, _mass_squared, _energy = unknown("field"), unknown("mass_squared"), unknown("energy")
_rate, _speed, _force = unknown("H"), unknown("field_speed"), unknown("potential_gradient")
_parameter, _curvature = unknown("slow_roll_parameter"), unknown("potential_curvature")


def _potential(field, mass_squared):
    return mass_squared * field**2 / 2


def _mass_is_positive(energy, field, mass_squared):
    """The squared inflaton mass is positive."""
    return mass_squared > 0


@law(
    when=_mass_is_positive,
    over=(_energy, _field, _mass_squared),
    source="Quadratic inflaton potential hypothesis. " + _SOURCE,
)
def quadratic_potential(energy, field, mass_squared):
    """The hypothesized energy density is half the squared mass times the squared field."""
    return energy == _potential(field, mass_squared)


def _positive_energy(parameter, energy, curvature):
    """The potential energy density is positive."""
    return energy > 0


@law(when=_positive_energy, over=(_parameter, _energy, _curvature), source=_SOURCE)
def potential_eta(parameter, energy, curvature):
    """Eta is the second derivative of the potential divided by the potential."""
    return parameter * energy == curvature


def _nonzero_field(parameter, field, mass_squared):
    """The field is nonzero and its squared mass is positive."""
    return field != 0, mass_squared > 0


_quadratic_premise = quadratic_potential, (_energy, _field, _mass_squared)


@law(
    when=_nonzero_field,
    over=(_parameter, _field, _mass_squared),
    context=(_energy,),
    assuming=lambda parameter, field, mass_squared, energy: energy > 0,
    from_=[
        _quadratic_premise,
        (potential_eta, (_parameter, _energy, _mass_squared)),
    ],
    example=[_parameter == 1 / 2, _field == 2, _mass_squared == 1, _energy == 2],
)
def quadratic_slow_roll(parameter, field, mass_squared):
    """Both potential slow-roll parameters equal 2 divided by the squared field.

    Eta is V''/V. Epsilon is (V'/V)^2/2, which equals eta here because (V')^2 = 2 V V''.
    Both must be much below one for leading-order slow roll.
    """
    return parameter * field**2 == 2


def _expanding_with_potential(rate, energy):
    """The universe expands and the potential energy density is positive."""
    return rate > 0, energy > 0


@law(
    when=_expanding_with_potential,
    over=(_rate, _energy),
    from_=[(_expansion.friedmann_constraint, (_rate**2, 1, 0, 0, 0, _energy / 3))],
    example=[_rate == 1, _energy == 3],
)
def slow_roll_friedmann(rate, energy):
    """At leading order in slow roll, the potential sets the squared expansion rate.

    The background is flat and field dominated. Evaluate the constraint at an
    instant where the scale factor is normalized to one, using a reference rate
    of one in reduced Planck units. Dropping the kinetic energy leaves V/3 in
    the vacuum slot and gives 3 H^2 = V.
    """
    return 3 * rate**2 == energy


def _expanding(rate, speed, force):
    """The universe expands."""
    return rate > 0


@law(when=_expanding, over=(_rate, _speed, _force), source=_SOURCE)
def slow_roll_friction(rate, speed, force):
    """At leading order in slow roll, Hubble friction balances the potential gradient.

    Dropping the field acceleration from the canonical scalar equation gives 3 H φ̇ = -V'.
    """
    return 3 * rate * speed == -force


def _rolling_down(rate, speed, field, mass_squared):
    """The universe expands on the positive-field branch with positive squared mass."""
    return rate > 0, field > 0, mass_squared > 0


@law(
    when=_rolling_down,
    over=(_rate, _speed, _field, _mass_squared),
    context=(_energy,),
    assuming=lambda rate, speed, field, mass_squared, energy: energy > 0,
    from_=[
        _quadratic_premise,
        (slow_roll_friedmann, (_rate, _energy)),
        (slow_roll_friction, (_rate, _speed, _mass_squared * _field)),
    ],
    example=[_rate == 1, _speed == -1, _field == 2, _mass_squared == 3 / 2, _energy == 3],
)
def quadratic_roll_rate(rate, speed, field, mass_squared):
    """In the leading-order equations, the field times its speed is minus twice H."""
    return field * speed == -2 * rate


def _within_slow_roll(folds, start, end, tolerance):
    """The positive field rolls downhill and both diagnostics stay within the stated tolerance.

    The tolerance is positive and below one. The diagnostics are largest at the end.
    """
    return 0 < tolerance < 1 and start >= end > 0 and tolerance * end**2 >= 2


@law(
    when=_within_slow_roll,
    source=(
        "Baumann, TASI Lectures on Inflation, arXiv:0907.5424, slow-roll inflation and "
        "the number of e-folds"
    ),
)
def efolds(folds, start, end, tolerance):
    """The leading-order logarithmic growth between two positive field values.

    From the roll rate, dN/dφ = H/φ̇ = -φ/2. Integrating from start to end
    gives N = (start^2 - end^2)/4. The tolerance limits the potential diagnostics,
    and does not bound the error against the exact field evolution. The named-law
    derivation waits on tinyhumansai/totum#321 for integrating a named premise
    along a trajectory.
    """
    return 4 * folds == start**2 - end**2


@theorem
def the_roll_integral_counts_the_e_folds():
    """Integrating minus half the field gives the e-fold formula for every downhill interval."""
    start, end = unknown("start"), unknown("end")
    with given(start >= end, end > 0, example=[start == 17, end == 7]):
        total = integral(-(_field**2) / 4, [(_field, 1)], by=_field, start=start, end=end)
        return show(4 * total == start**2 - end**2)


@theorem
def the_quadratic_diagnostics_agree():
    """Differentiate the hypothesis to check (V')^2 = 2 V V'' and the value of V''."""
    potential = _potential(_field, _mass_squared)
    slope = change(potential, [(_field, 1)])
    curvature = change(slope, [(_field, 1)])
    return show(slope**2 == 2 * potential * curvature) and show(curvature == _mass_squared)


@theorem
def sixty_e_folds_on_the_positive_branch():
    """The field gives sixty e-folds from 17 to 7 within the requested slow-roll range."""
    return (
        quadratic_potential(2, -2, 1)
        and not quadratic_potential.applies(2, 2, 0)
        and quadratic_slow_roll(1 / 2, -2, 1)
        and not quadratic_slow_roll.applies(1 / 2, 0, 1)
        and potential_eta(1 / 2, 2, 1)
        and not potential_eta.applies(0, 0, 1)
        and slow_roll_friedmann(1, 3)
        and not slow_roll_friedmann.applies(1, 0)
        and slow_roll_friction(1, -1, 3)
        and not slow_roll_friction.applies(0, -1, 3)
        and quadratic_roll_rate(1, -1, 2, 3 / 2)
        and not quadratic_roll_rate.applies(1, -1, -2, 3 / 2)
        and efolds(60, 17, 7, 1 / 20)
        and not efolds.applies(60, 17, 7, 1 / 30)
    )


# What the sky shows of inflation. Quantum ripples of the field, stretched past the horizon,
# leave a spectrum of curvature that is nearly the same at every scale:
# P(k) = A_s (k / k0)^(n_s - 1).
# The tilt n_s - 1, and the strength r of the gravitational waves made alongside, are set by the
# slow-roll parameters where the scales we see left the horizon.
_BAUMANN = (
    "Baumann, TASI Lectures on Inflation, arXiv:0907.5424, eqs. 225, 233, 236, 239 and 89; "
    "Liddle and Lyth, Cosmological Inflation and Large-Scale Structure (2000), chapter 7"
)


def scalar_tilt(epsilon, eta):
    """n_s - 1 = 2 eta - 6 epsilon: how far the curvature spectrum leans from the same at every
    scale."""
    return 2 * eta - 6 * epsilon


def tensor_ratio(epsilon):
    """r = 16 epsilon: the power in gravitational waves over the power in curvature."""
    return 16 * epsilon


def tensor_tilt(epsilon):
    """n_t = -2 epsilon: the lean of the spectrum of gravitational waves."""
    return -2 * epsilon


def _slowly_rolling(tilt, ratio, epsilon, eta):
    """Epsilon is above zero and below one, and eta between minus one and one: the field still
    rolls slowly. At epsilon = 1 inflation ends, and these first-order forms no longer hold."""
    return 0 < epsilon < 1 and -1 < eta < 1


@law(when=_slowly_rolling, source=_BAUMANN)
def slow_roll_observables(tilt, ratio, epsilon, eta):
    """At first order in slow roll, n_s - 1 = 2 eta - 6 epsilon and r = 16 epsilon.

    Approximate: first order, the parameters taken where the scale left the horizon, and one
    field with the usual kinetic term."""
    return tilt == scalar_tilt(epsilon, eta) and ratio == tensor_ratio(epsilon)


@theorem
def the_waves_obey_the_consistency_relation():
    """r = -8 n_t for every epsilon: one field leaves no freedom between how strong its
    gravitational waves are and how their spectrum leans."""
    epsilon = unknown("epsilon")
    return show(tensor_ratio(epsilon) == -8 * tensor_tilt(epsilon))


def quadratic_observables(folds):
    """For V = m^2 phi^2 / 2, with the scales leaving `folds` e-folds before the end:
    n_s - 1 and r. The field there has phi^2 = 4 N + 2, as the e-fold count from phi^2 = 2,
    where epsilon reaches one, gives, and epsilon = eta = 2 / phi^2."""
    field_squared = 4 * folds + 2
    epsilon = 2 / exact(field_squared)
    return scalar_tilt(epsilon, epsilon), tensor_ratio(epsilon)


@theorem
def a_mass_term_alone_tilts_the_spectrum_right_but_makes_too_many_waves():
    """Sixty e-folds before the end, the quadratic potential gives n_s = 117 / 121 = 0.967 and
    r = 16 / 121 = 0.13; fifty give 0.960 and 0.16. Planck finds n_s = 0.9649(42), which both
    agree with, but with BICEP2 and Keck it bounds r below 0.056 at 95%: the mass term alone is
    ruled out. Epsilon = 1, where inflation ends, is refused."""
    planck_tilt = measured("0.9649(42)", "planck-2018-x")
    r_bound = exact("0.056")
    law = slow_roll_observables
    tilt, ratio = quadratic_observables(60)
    tilt_50, ratio_50 = quadratic_observables(50)
    epsilon = exact("1/121")
    return (
        tilt == -exact("4/121")
        and ratio == exact("16/121")
        and law(tilt, ratio, epsilon, epsilon)
        and agrees(1 + tilt, planck_tilt)
        and agrees(1 + tilt_50, planck_tilt)
        and ratio > r_bound
        and ratio_50 > r_bound
        and not law.applies(scalar_tilt(1, 1), tensor_ratio(1), 1, 1)
    )


# How strong the ripples are, and how their strength runs with scale. Planck writes the curvature
# spectrum as A_s (k / k*)^(n_s - 1) and that of gravitational waves as r A_s (k / k*)^n_t, about a
# pivot k* = 0.05 per Mpc (Planck 2018 X, eqs. 3 and 5). In slow roll, with 3 H^2 = V,
# Baumann's A_s = H^2 / (8 pi^2 epsilon) and A_t = 2 H^2 / pi^2 become the two below.
_SPECTRA = (
    "Baumann, TASI Lectures on Inflation, arXiv:0907.5424, eqs. 148, 152, 216, 222 and 225; "
    "Planck 2018 results X, arXiv:1807.06211, eqs. 3, 5 and 32, doi:10.1051/0004-6361/201833887"
)


def scalar_amplitude(energy, epsilon):
    """A_s = V / (24 pi^2 epsilon): the strength of the curvature ripples, in reduced Planck units,
    from H^2 / (8 pi^2 epsilon) with 3 H^2 = V."""
    return energy / (24 * pi**2 * epsilon)


def tensor_amplitude(energy):
    """A_t = 2 V / (3 pi^2): the strength of the gravitational waves, from 2 H^2 / pi^2 with
    3 H^2 = V. It depends on the height of the potential alone."""
    return 2 * energy / (3 * pi**2)


def power_spectrum(amplitude, tilt, wavenumber, pivot):
    """A (k / k*)^tilt: a spectrum that leans by `tilt` in log k, as A_s with n_s - 1 or r A_s
    with n_t. It drops the running of the tilt, which Planck finds -0.0045(67), consistent with
    zero."""
    if not (wavenumber > 0 and pivot > 0):
        raise ChemError(f"wavenumbers are above zero: {wavenumber} and {pivot}")
    return amplitude * exp(tilt * log(wavenumber / pivot))


def _a_slowly_rolling_hill(scalar, tensor, energy, epsilon):
    """The potential is above zero, and epsilon above zero and below one. At epsilon = 1
    inflation ends, and with V at zero there is nothing to ripple."""
    return energy > 0 and 0 < epsilon < 1


@law(when=_a_slowly_rolling_hill, source=_SPECTRA)
def primordial_amplitudes(scalar, tensor, energy, epsilon):
    """At first order in slow roll the curvature spectrum has strength V / (24 pi^2 epsilon) and
    that of gravitational waves 2 V / (3 pi^2), in reduced Planck units, both where the scale
    left the horizon.

    Approximate: first order in slow roll, one field with the usual kinetic term. Their ratio is
    r = 16 epsilon, so this fixes the height of the potential from A_s and r alone:
    V = 3 pi^2 A_s r / 2.
    """
    return agrees(scalar, scalar_amplitude(energy, epsilon)) and agrees(
        tensor, tensor_amplitude(energy)
    )


# Planck's measured strength of the ripples: ln(10^10 A_s) = 3.044(14), Table 2, TT,TE,EE+lowE+
# lensing. With BICEP2 and Keck, r is below 0.056 at 95%, which they turn into an energy scale
# of inflation below 1.6 x 10^16 GeV (eq. 32).
_log_amplitude = measured("3.044(14)", "planck-2018-x")
_measured_amplitude = exp(_log_amplitude) / 10**10
_c = _constants.speed_of_light
_REDUCED_PLANCK_GEV = (
    sqrt(_constants.reduced_planck * _c / (8 * pi * _constants.gravitational))
    * _c**2
    / quantity("1 GeV")
)


@theorem
def the_two_amplitudes_give_the_tensor_ratio():
    """A_t / A_s is 16 epsilon, the r of `slow_roll_observables`, for epsilon of 1/121, 1/100
    and 1/2, and a potential of 1e-10; the law refuses epsilon = 1, where inflation ends, and a
    potential of zero."""
    energy, law = exact("1e-10"), primordial_amplitudes
    for epsilon in (exact("1/121"), exact("1/100"), exact("1/2")):
        scalar, tensor = scalar_amplitude(energy, epsilon), tensor_amplitude(energy)
        if not (
            law(scalar, tensor, energy, epsilon) and agrees(tensor / scalar, tensor_ratio(epsilon))
        ):
            return False
    return (
        not law(2 * scalar, tensor, energy, exact("1/2"))
        and law.applies(scalar, tensor, energy, exact("1/2"))
        and not law.applies(scalar, tensor, energy, exact(1))
        and not law.applies(scalar, tensor, exact(0), exact("1/2"))
    )


@theorem
def plancks_tensor_bound_caps_inflation_near_the_unification_scale():
    """With A_s = e^3.044 / 10^10 = 2.1e-9 and r below 0.056, V = 3 pi^2 A_s r / 2 puts the
    fourth root of the potential below 1.57e16 GeV, as Planck finds, 1.6e16 (eq. 32), and below
    1.65e16 within the error of A_s. The reduced Planck mass, 2.435e18 GeV, comes from hbar, c
    and G."""
    energy = 3 * pi**2 * _measured_amplitude * exact("0.056") / 2
    scale = sqrt(sqrt(energy)) * _REDUCED_PLANCK_GEV
    return (
        agrees(_measured_amplitude, exact("2.1e-9"))
        and exact("2.43e18") < _REDUCED_PLANCK_GEV < exact("2.44e18")
        and agrees(scale, exact("1.6e16"))
        and scale < exact("1.65e16")
    )


@theorem
def the_spectrum_leans_by_its_tilt_over_a_decade():
    """At the pivot the spectrum is A_s; ten times further in k, with Planck's n_s = 0.9649, it
    is 10^-0.0351 = 0.922 of it, so smaller scales ripple a little less. Its log falls by the
    tilt times ln 10 over the decade."""
    # The pivot is 0.05 per Mpc; only k / k* enters, so it is a plain number here.
    tilt, pivot = exact("0.9649") - 1, exact("0.05")
    at_pivot = power_spectrum(exact(1), tilt, pivot, pivot)
    decade = power_spectrum(exact(1), tilt, 10 * pivot, pivot)
    return (
        agrees(at_pivot, 1)
        and exact("0.922") < decade < exact("0.923")
        and agrees(log(decade), tilt * log(exact(10)))
    )


@theorem
def sixty_e_folds_of_a_mass_term_need_a_mass_of_six_millionths():
    """For V = m^2 phi^2 / 2 sixty e-folds before the end, phi^2 = 242 and epsilon = 1/121, so
    A_s = 121^2 m^2 / (24 pi^2); Planck's A_s then needs m = 5.8e-6 reduced Planck masses, about
    1.4e13 GeV."""

    def needed(amplitude):
        """The mass that gives this A_s, sixty e-folds before the end."""
        return sqrt(24 * amplitude) * pi / 121

    # The formula run back: that mass gives an exact A_s of 2.1e-9 again.
    exact_mass = needed(exact("2.1e-9"))
    mass = needed(_measured_amplitude)
    return (
        agrees(scalar_amplitude(121 * exact_mass**2, exact("1/121")), exact("2.1e-9"))
        and agrees(mass, exact("5.8e-6"))
        and agrees(mass * _REDUCED_PLANCK_GEV, exact("1.4e13"))
    )
