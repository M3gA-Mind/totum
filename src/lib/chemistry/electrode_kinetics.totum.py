"""Current at one electrode and the barrier for transfer between two wells."""

use("sources")

_constants = use("constants")
_F, _R = _constants.faraday, _constants.gas_constant

_current, _scale = unknown("j", "A/m^2"), unknown("scale", "A/m^2")
_red, _ox, _bias = unknown("a_red"), unknown("a_ox"), unknown("bias")
_electrode = (_scale, _red, _ox, _bias)
_zero = quantity("0 A/m^2")
_unit = quantity("1 A/m^2")


def _positive_electrode(scale, reduced, oxidized, bias):
    """The current scale, surface activities and exponential bias are positive."""
    return scale > 0, reduced > 0, oxidized > 0, bias > 0


def _current_range(current, scale, reduced, oxidized, bias):
    """The current scale, surface activities and exponential bias are positive."""
    return _positive_electrode(scale, reduced, oxidized, bias)


def _net_current(scale, reduced, oxidized, bias):
    """Subtract the cathodic branch from the anodic branch."""
    return scale * (reduced * bias - oxidized)


@law(
    when=_current_range,
    over=(_current, *_electrode),
    agreement=True,
    source=(
        "COMSOL 6.3, Electroanalytical Butler-Volmer Equation, "
        "https://doc.comsol.com/6.3/doc/com.comsol.help.edecm/edecm_ug_modeling.05.08.html"
    ),
)
def butler_volmer(current, scale, reduced, oxidized, bias):
    """One elementary one-electron step gives anodic current minus cathodic current.

    Surface activities, standard current density and absolute temperature are positive.
    With u = F(E-E°)/(RT), bias is exp(u) and scale is the standard current density
    times exp(-(1-alpha)u). The anodic transfer coefficient alpha is between 0 and 1.
    This is the charge-transfer model at fixed surface activities, with no side currents.
    """
    return current, _net_current(scale, reduced, oxidized, bias)


@law(
    when=_positive_electrode,
    over=_electrode,
    from_=[(butler_volmer, (_zero, *_electrode))],
    agreement=True,
    example=[_scale == _unit, _red == 1, _ox == 2, _bias == 2],
)
def nernst_zero_current(scale, reduced, oxidized, bias):
    """At zero net current the reduced activity times the bias equals the oxidized activity.

    The scale, activities and bias are positive. Taking the logarithm gives
    E = E° - (RT/F) ln(a_red/a_ox).
    """
    return reduced * bias, oxidized


def _balanced_electrode(current, scale, reduced, oxidized, bias):
    """The positive activities balance at the given bias, with a positive scale."""
    return *_positive_electrode(scale, reduced, oxidized, bias), reduced * bias == oxidized


@law(
    when=_balanced_electrode,
    over=(_current, *_electrode),
    from_=[butler_volmer],
    agreement=True,
    example=[_current == _zero, _scale == _unit, _red == 1, _ox == 2, _bias == 2],
)
def current_at_balance(current, scale, reduced, oxidized, bias):
    """The current vanishes at the bias that balances the two positive activities."""
    return current, _zero


def _voltage_scale(temperature):
    """Thermal voltage for one electron at positive absolute temperature."""
    if not temperature > quantity("0 K"):
        raise ChemError("electrode temperature must be above zero")
    return _R * temperature / _F


def current_density(voltage, standard, temperature, standard_current, alpha, reduced, oxidized):
    """Net current density, positive for oxidation, for the Butler-Volmer model."""
    if not (standard_current > _zero and reduced > 0 and oxidized > 0 and 0 < alpha < 1):
        raise ChemError("give positive current scale and activities, and alpha between 0 and 1")
    u = (voltage - standard) / _voltage_scale(temperature)
    return _net_current(standard_current * exp(-(1 - alpha) * u), reduced, oxidized, exp(u))


def exchange_current_density(standard_current, alpha, reduced, oxidized):
    """The magnitude of either partial current at equilibrium, for positive inputs.

    The common current is j° a_red exp(alpha ln(a_ox/a_red)), from substituting the
    balance bias into the anodic branch. Alpha must be strictly between zero and one.
    """
    if not (standard_current > _zero and reduced > 0 and oxidized > 0 and 0 < alpha < 1):
        raise ChemError("give positive current scale and activities, and alpha between 0 and 1")
    return standard_current * reduced * exp(alpha * log(oxidized / reduced))


def _anodic_tafel(current, scale, reduced, oxidized, bias):
    """The positive cathodic branch is at most one hundredth of the anodic branch."""
    return *_positive_electrode(scale, reduced, oxidized, bias), 100 * oxidized <= reduced * bias


def _cathodic_tafel(current, scale, reduced, oxidized, bias):
    """The positive anodic branch is at most one hundredth of the cathodic branch."""
    return *_positive_electrode(scale, reduced, oxidized, bias), 100 * reduced * bias <= oxidized


@law(
    when=_anodic_tafel,
    over=(_current, *_electrode),
    from_=[butler_volmer],
    example=[_current == 99 * _unit, _scale == _unit, _red == 1, _ox == 1, _bias == 100],
)
def anodic_tafel(current, scale, reduced, oxidized, bias):
    """Dropping reduction overestimates anodic current by at most 1% of the retained branch.

    The positive cathodic branch is at most one hundredth of the anodic branch, or
    E-E_eq is at least (RT/F) ln(100).
    """
    dominant = scale * reduced * bias
    return (dominant - current) * (100 * current - 99 * dominant) >= 0


@law(
    when=_cathodic_tafel,
    over=(_current, *_electrode),
    from_=[butler_volmer],
    example=[_current == -99 * _unit, _scale == _unit, _red == 1, _ox == 100, _bias == 1],
)
def cathodic_tafel(current, scale, reduced, oxidized, bias):
    """Dropping oxidation overestimates cathodic current by at most 1% of the retained magnitude.

    The positive anodic branch is at most one hundredth of the cathodic branch, or
    E_eq-E is at least (RT/F) ln(100).
    """
    dominant = scale * oxidized
    magnitude = -current
    return (dominant - magnitude) * (100 * magnitude - 99 * dominant) >= 0


def tafel_slope(temperature, transfer):
    """Positive volts per decade of the retained branch of Butler-Volmer.

    Use alpha for oxidation and 1-alpha for reduction. For a tenfold increase
    the branch exponent grows by ln(10), hence the voltage changes by RT ln(10)/(F transfer).
    This is the limiting slope as the opposing current becomes negligible.
    """
    if not 0 < transfer < 1:
        raise ChemError("the transfer coefficient must be between zero and one")
    return _voltage_scale(temperature) * log(10) / transfer


def _tafel_slope_range(slope, temperature, transfer):
    """Temperature is positive and the directional transfer coefficient is between zero and one."""
    return temperature > quantity("0 K") and 0 < transfer < 1


@law(
    when=_tafel_slope_range,
    source=(
        "Wikipedia, Butler–Volmer equation, "
        "https://en.wikipedia.org/wiki/Butler%E2%80%93Volmer_equation, read on "
        "2026-12-20; Wikipedia, Tafel equation, "
        "https://en.wikipedia.org/wiki/Tafel_equation, read on 2026-12-20"
    ),
    source=(
        "Wikipedia, Butler-Volmer equation, "
        "https://en.wikipedia.org/wiki/Butler%E2%80%93Volmer_equation, read on "
        "2026-12-20; Wikipedia, Tafel equation, "
        "https://en.wikipedia.org/wiki/Tafel_equation, read on 2026-12-20"
    ),
)
def limiting_tafel_slope(slope, temperature, transfer):
    """The retained branch gains one decade per RT ln(10)/(F transfer) volts.

    At positive temperature, use the anodic coefficient for oxidation and its
    complement for reduction. The directional coefficient is between zero and one.
    The theorem below certifies branch scaling. The named analytic derivation from
    Butler-Volmer waits on nonpolynomial law declarations tracked in #321.
    """
    return agrees(slope, tafel_slope(temperature, transfer))


@theorem
def a_tafel_step_multiplies_the_retained_branch_by_the_chosen_factor():
    """At fixed activity, a directional voltage step adds the logarithm of the current factor.

    Write the exponent increment as transfer * voltage_step / (RT/F).
    A factor of ten gives the Tafel slope in either direction. The opposing
    branch error is covered by the anodic and cathodic Tafel laws.
    """
    transfer, start = unknown("transfer"), unknown("start")
    advance, factor = unknown("advance"), unknown("factor")
    example = [transfer == exact("0.5"), start == 1, advance == 0, factor == 1]
    with given(transfer > 0, transfer < 1, factor > 0, example=example):
        with given(transfer * advance == log(factor), example=example):
            increment = show(exp(transfer * advance) == factor)
        with given(exp(transfer * advance) == factor, example=example):
            branch = show(exp(transfer * (start + advance)) == factor * exp(transfer * start))
        return increment and branch


_energy, _lambda = unknown("energy", "J/mol"), unknown("lambda", "J/mol")
_x = unknown("x")
_gap = unknown("gap", "J/mol")
_surface = (_energy, _lambda, _x)
_crossing = (_energy, _lambda, _x, _gap)
_marcus_source = "A. Tokmakoff, Time-Dependent Quantum Mechanics and Spectroscopy, §19.4, https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/Time-Dependent_Quantum_Mechanics_and_Spectroscopy_2025e_%28Tokmakoff%29/19%3A_Energy_and_Charge_Transfer/19.04%3A_Marcus_Theory_for_Electron_Transfer"


def _positive_reorganization(energy, reorganization, coordinate):
    """The reorganization free energy is positive."""
    return reorganization > 0


@law(when=_positive_reorganization, over=_surface, source=_marcus_source)
def marcus_surface(energy, reorganization, coordinate):
    """Each weakly coupled Marcus surface is quadratic above its own minimum.

    Measure displacement in units of the separation between the minima. The two surfaces
    share a positive reorganization free energy and have minima at x = 0 and x = 1.
    """
    return energy == reorganization * coordinate**2


def _positive_crossing(energy, reorganization, coordinate, driving):
    """The reorganization free energy is positive."""
    return reorganization > 0


@law(
    when=_positive_crossing,
    over=_crossing,
    from_=[(marcus_surface, _surface), (marcus_surface, (_energy - _gap, _lambda, _x - 1))],
)
def marcus_crossing(energy, reorganization, coordinate, driving):
    """The two equal-curvature surfaces meet only at x = (1 + ΔG°/λ)/2, with positive λ."""
    return 2 * reorganization * coordinate == reorganization + driving


def crossing_coordinate(reorganization, driving):
    """Crossing coordinate, with reactant at zero and product at one."""
    if not reorganization > quantity("0 J/mol"):
        raise ChemError("the reorganization free energy must be positive")
    return (1 + driving / reorganization) / 2


def marcus_barrier(reorganization, driving):
    """Forward activation free energy above the reactant minimum."""
    return reorganization * crossing_coordinate(reorganization, driving) ** 2


_driving = unknown("normalized_driving")
_barrier = (_energy, _lambda, _driving)


def _positive_barrier(energy, reorganization, driving):
    """The reorganization free energy is positive."""
    return reorganization > 0


@law(
    when=_positive_barrier,
    over=_barrier,
    from_=[(marcus_surface, (_energy, _lambda, (1 + _driving) / 2))],
)
def marcus_activation(energy, reorganization, driving):
    """The barrier at the crossing is λ(1+g)²/4, where g = ΔG°/λ and λ is positive."""
    return 4 * energy == reorganization * (1 + driving) ** 2


_other_energy = unknown("other_energy", "J/mol")
_other_driving = unknown("other_driving")


def _inverted_range(energy, lower, reorganization, driving, milder):
    """At positive λ, both normalized driving energies are below -1 and strictly ordered."""
    return reorganization > 0, driving < milder, milder < -1


@law(
    when=_inverted_range,
    over=(_energy, _other_energy, _lambda, _driving, _other_driving),
    from_=[
        (marcus_activation, _barrier),
        (marcus_activation, (_other_energy, _lambda, _other_driving)),
    ],
    example=[
        _energy == quantity("1 J/mol"),
        _other_energy == quantity("0.25 J/mol"),
        _lambda == quantity("1 J/mol"),
        _driving == -3,
        _other_driving == -2,
    ],
)
def marcus_inverted(energy, lower, reorganization, driving, milder):
    """Beyond ΔG° = -λ a more exergonic transfer has a higher barrier.

    At fixed temperature and prefactor this lowers the rate. Both transfers use the same
    positive λ, and both normalized driving energies are below -1.
    """
    return energy > lower


def _linear_range(energy, reorganization, driving):
    """The absolute driving energy is at most one fifth of the positive reorganization energy."""
    return reorganization > 0, -exact("0.2") <= driving, driving <= exact("0.2")


@law(when=_linear_range, over=_barrier, from_=[marcus_activation])
def bell_evans_polanyi(energy, reorganization, driving):
    """Near thermoneutrality the barrier rises by half the change in reaction free energy.

    With |ΔG°| at most λ/5 and λ positive, the free-energy version of the Bell-Evans-Polanyi
    line is λ/4 + ΔG°/2. Its exact shortfall is (ΔG°)²/(4λ), at most λ/100.
    An enthalpy line requires the entropy terms to stay fixed across the series.
    """
    return 4 * energy - reorganization * (1 + 2 * driving) == reorganization * driving**2


_gain, _acidity = unknown("gain"), unknown("acidity")


def _bronsted_range(gain, reorganization, acidity):
    """The acidity change expressed in energy units is at most one fifth of positive λ."""
    return _linear_range(gain, reorganization, acidity)


@law(
    when=_bronsted_range,
    over=(_gain, _lambda, _acidity),
    from_=[(bell_evans_polanyi, (_lambda * (exact("0.25") - _gain), _lambda, -_acidity))],
)
def bronsted(gain, reorganization, acidity):
    """For a proton-transfer series the limiting slope of log10(k/k0) against ΔpKa is one half.

    ΔpKa is acceptor conjugate acid pKa minus donor acid pKa. Acidity is
    RT ln(10) ΔpKa/λ and gain is RT ln(10) log10(k/k0)/λ. Here k0 is the rate
    at ΔpKa = 0. With shared temperature, prefactor, and positive λ, the
    linear gain acidity/2 overstates the gain by acidity²/4. The acidity
    magnitude is at most 1/5, so the error in gain is at most 1/100.
    """
    return 4 * gain == 2 * acidity - acidity**2


def _endothermic_crossing(energy, reorganization, coordinate, driving):
    """The endergonic driving energy is positive and no larger than the positive λ."""
    return reorganization > 0, driving > 0, driving <= reorganization


def _exothermic_crossing(energy, reorganization, coordinate, driving):
    """The exergonic driving energy is negative and no smaller than minus the positive λ."""
    return reorganization > 0, driving < 0, driving >= -reorganization


@law(when=_endothermic_crossing, over=_crossing, from_=[marcus_crossing])
def hammond_endergonic(energy, reorganization, coordinate, driving):
    """For 0 < ΔG° ≤ λ the Marcus crossing is closer to the product minimum."""
    return (coordinate - 1) ** 2 < coordinate**2


@law(when=_exothermic_crossing, over=_crossing, from_=[marcus_crossing])
def hammond_exergonic(energy, reorganization, coordinate, driving):
    """For -λ ≤ ΔG° < 0 the Marcus crossing is closer to the reactant minimum."""
    return coordinate**2 < (coordinate - 1) ** 2


_HER = "brulle-schneider-stimming-2012"


@theorem
def platinum_hydrogen_evolution_slope_is_about_two_millivolts_above_the_model():
    """At 297 K the Pt(111) slope is reported as about 120 mV/dec, against 117.9 predicted.

    Figure 2 reports slopes from current-potential measurements in concentrated perchloric
    acid. The overall hydrogen evolution branch gives about 120 mV/dec at larger cathodic
    overpotentials. A symmetric one-electron barrier (transfer coefficient 1/2) is assumed
    independently of the measured slope. The nominal gap is 2.1 mV/dec. The paper gives
    no slope uncertainty. The check assumes a standard uncertainty of 1 mV/dec, with
    Totum rounding that bound outward. This comparison does not identify a mechanism.
    """
    observed = measured("120(1) mV", _HER)
    expected = tafel_slope(quantity("297 K"), exact("0.5"))
    gap = quantity("120 mV") - expected
    return (
        quantity("117.8 mV") < expected < quantity("118.0 mV")
        and quantity("2.0 mV") < gap < quantity("2.2 mV")
        and limiting_tafel_slope(observed, quantity("297 K"), exact("0.5"))
        and not limiting_tafel_slope.applies(observed, quantity("297 K"), 1)
    )


@theorem
def each_current_branch_at_balance_equals_the_exchange_current():
    """At activities 1 and 4 the symmetric exchange current is twice the standard current."""
    t = quantity("300 K")
    standard = quantity("0 V")
    alpha = exact("0.5")
    voltage = standard + _voltage_scale(t) * log(4)
    return (
        agrees(current_density(voltage, standard, t, _unit, alpha, 1, 4), _zero)
        and agrees(exchange_current_density(_unit, alpha, 1, 4), 2 * _unit)
        and current_density(standard, standard, t, _unit, alpha, 1, 4) < _zero
        and butler_volmer(_zero, _unit / 2, 1, 4, 4)
        and nernst_zero_current(_unit / 2, 1, 4, 4)
        and current_at_balance(_zero, _unit / 2, 1, 4, 4)
        and not butler_volmer.applies(_zero, _zero, 1, 4, 4)
        and not nernst_zero_current.applies(_unit, 0, 4, 4)
        and not current_at_balance.applies(_zero, _unit, 1, 4, 3)
    )


@theorem
def tafel_error_is_bounded_in_both_directions():
    """At a branch ratio of 100 the retained current exceeds the net magnitude by 1% of itself."""
    return (
        anodic_tafel(99 * _unit, _unit, 1, 1, 100)
        and cathodic_tafel(-99 * _unit, _unit, 1, 100, 1)
        and not anodic_tafel.applies(98 * _unit, _unit, 1, 1, 99)
        and not cathodic_tafel.applies(-98 * _unit, _unit, 1, 99, 1)
    )


@theorem
def the_marcus_crossing_moves_and_the_barrier_turns_back_up():
    """A fixed λ of 100 kJ/mol gives a barrierless transfer at ΔG° = -λ."""
    scale = quantity("100 kJ/mol")
    downhill, uphill = -scale / 2, scale / 2
    early = crossing_coordinate(scale, downhill)
    late = crossing_coordinate(scale, uphill)
    low, high = marcus_barrier(scale, downhill), marcus_barrier(scale, uphill)
    return (
        marcus_surface(low, scale, early)
        and marcus_surface(low - downhill, scale, early - 1)
        and marcus_crossing(low, scale, early, downhill)
        and marcus_activation(high, scale, exact("0.5"))
        and hammond_exergonic(low, scale, early, downhill)
        and hammond_endergonic(high, scale, late, uphill)
        and not hammond_exergonic.applies(high, scale, late, uphill)
        and not hammond_endergonic.applies(low, scale, early, downhill)
        and agrees(marcus_barrier(scale, -scale), quantity("0 J/mol"))
        and marcus_inverted(marcus_barrier(scale, -3 * scale), scale / 4, scale, -3, -2)
        and not marcus_inverted.applies(low, low, scale, -1, 0)
        and not marcus_surface.applies(low, -scale, early)
        and not marcus_crossing.applies(low, -scale, early, downhill)
        and not marcus_activation.applies(low, -scale, 0)
    )


@theorem
def the_linear_limits_retain_the_quadratic_error():
    """At the edge of the linear range the line misses the Marcus barrier by λ/100."""
    scale = quantity("100 kJ/mol")
    g = exact("0.2")
    barrier = marcus_barrier(scale, scale * g)
    return (
        barrier == quantity("36 kJ/mol")
        and bell_evans_polanyi(barrier, scale, g)
        and bronsted(exact("0.09"), scale, g)
        and not bell_evans_polanyi.applies(barrier, scale, exact("0.21"))
        and not bronsted.applies(exact("0.09"), scale, exact("-0.21"))
    )
