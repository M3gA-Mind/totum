"""Current at one electrode and the barrier for transfer between two wells."""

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
    source="COMSOL 6.3, Modeling Electrochemical Reactions, Electroanalytical Butler–Volmer Equation, https://doc.comsol.com/6.3/doc/com.comsol.help.edecm/edecm_ug_modeling.05.08.html",
)
def butler_volmer(current, scale, reduced, oxidized, bias):
    """One elementary one-electron step gives anodic current minus cathodic current.

    Surface activities, standard current density and absolute temperature are positive.
    With u = F(E−E°)/(RT), bias is exp(u) and scale is the standard current density
    times exp(−(1−alpha)u). The anodic transfer coefficient alpha is between 0 and 1.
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
    E = E° − (RT/F) ln(a_red/a_ox).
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
    if not temperature > 0:
        raise ChemError("electrode temperature must be above zero")
    return _R * temperature / _F


def current_density(voltage, standard, temperature, standard_current, alpha, reduced, oxidized):
    """Net current density, positive for oxidation, for the Butler–Volmer model."""
    if not (standard_current > 0 and reduced > 0 and oxidized > 0 and 0 < alpha < 1):
        raise ChemError("give positive current scale and activities, and alpha between 0 and 1")
    u = (voltage - standard) / _voltage_scale(temperature)
    return _net_current(standard_current * exp(-(1 - alpha) * u), reduced, oxidized, exp(u))


def exchange_current_density(standard_current, alpha, reduced, oxidized):
    """The magnitude of either partial current at equilibrium, for positive inputs.

    The common current is j° a_red exp(alpha ln(a_ox/a_red)), from substituting the
    balance bias into the anodic branch. Alpha must be strictly between zero and one.
    """
    if not (standard_current > 0 and reduced > 0 and oxidized > 0 and 0 < alpha < 1):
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
    E−E_eq is at least (RT/F) ln(100).
    """
    dominant = scale * reduced * bias
    return 100 * current >= 99 * dominant


@law(
    when=_cathodic_tafel,
    over=(_current, *_electrode),
    from_=[butler_volmer],
    example=[_current == -99 * _unit, _scale == _unit, _red == 1, _ox == 100, _bias == 1],
)
def cathodic_tafel(current, scale, reduced, oxidized, bias):
    """Dropping oxidation overestimates cathodic current magnitude by at most 1% of the retained branch.

    The positive anodic branch is at most one hundredth of the cathodic branch, or
    E_eq−E is at least (RT/F) ln(100).
    """
    return -100 * current >= 99 * scale * oxidized


def tafel_slope(temperature, transfer):
    """Positive volts per decade of the retained branch of Butler–Volmer.

    Use alpha for oxidation and 1−alpha for reduction. For a tenfold increase
    the branch exponent grows by ln(10), hence the voltage changes by RT ln(10)/(F transfer).
    This is the limiting slope as the opposing current becomes negligible.
    """
    if not 0 < transfer < 1:
        raise ChemError("the transfer coefficient must be between zero and one")
    return _voltage_scale(temperature) * log(10) / transfer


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
    from_=[(marcus_surface, _surface),
           (marcus_surface, (_energy - _gap, _lambda, _x - 1))],
)
def marcus_crossing(energy, reorganization, coordinate, driving):
    """The two equal-curvature surfaces meet only at x = (1 + ΔG°/λ)/2, with positive λ."""
    return 2 * reorganization * coordinate == reorganization + driving


def crossing_coordinate(reorganization, driving):
    """Crossing coordinate, with reactant at zero and product at one."""
    if not reorganization > 0:
        raise ChemError("the reorganization free energy must be positive")
    return (1 + driving / reorganization) / 2


def marcus_barrier(reorganization, driving):
    """Forward activation free energy above the reactant minimum."""
    return reorganization * crossing_coordinate(reorganization, driving)**2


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
    return 4 * energy == reorganization * (1 + driving)**2


_other_energy = unknown("other_energy", "J/mol")
_other_driving = unknown("other_driving")


def _inverted_range(energy, lower, reorganization, driving, milder):
    """At positive λ, both normalized driving energies are below −1 and strictly ordered."""
    return reorganization > 0, driving < milder, milder < -1


@law(
    when=_inverted_range,
    over=(_energy, _other_energy, _lambda, _driving, _other_driving),
    from_=[(marcus_activation, _barrier),
           (marcus_activation, (_other_energy, _lambda, _other_driving))],
    example=[_energy == quantity("1 J/mol"), _other_energy == quantity("0.25 J/mol"),
             _lambda == quantity("1 J/mol"), _driving == -3, _other_driving == -2],
)
def marcus_inverted(energy, lower, reorganization, driving, milder):
    """Beyond ΔG° = −λ a more exergonic transfer has a higher barrier.

    At fixed temperature and prefactor this lowers the rate. Both transfers use the same
    positive λ, and both normalized driving energies are below −1.
    """
    return energy > lower


def _linear_range(energy, reorganization, driving):
    """The absolute driving energy is at most one fifth of the positive reorganization energy."""
    return reorganization > 0, -exact("0.2") <= driving, driving <= exact("0.2")


@law(when=_linear_range, over=_barrier, from_=[marcus_activation])
def bell_evans_polanyi(energy, reorganization, driving):
    """Near thermoneutrality the barrier rises by half the change in reaction free energy.

    With |ΔG°| at most λ/5 and λ positive, the free-energy version of the Bell–Evans–Polanyi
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
    return (coordinate - 1)**2 < coordinate**2


@law(when=_exothermic_crossing, over=_crossing, from_=[marcus_crossing])
def hammond_exergonic(energy, reorganization, coordinate, driving):
    """For −λ ≤ ΔG° < 0 the Marcus crossing is closer to the reactant minimum."""
    return coordinate**2 < (coordinate - 1)**2
