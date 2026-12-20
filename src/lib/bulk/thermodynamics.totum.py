"""Energy, entropy, and which way things go."""

# The gas constant R, Boltzmann's constant times a mole (6.022e23 of anything).
_R = use("constants").gas_constant
_statistical = use("statistical_mechanics")
_gases = use("gases")


@law(
    always="Energy is conserved for every closed system, whatever the change.",
    over=(unknown("energy", "J"), unknown("heat", "J"), unknown("work", "J")),
    source="OpenStax College Physics, §15.1, The First Law of Thermodynamics",
)
def first_law(energy_change, heat_in, work_in):
    """Energy is conserved: a closed system gains exactly the heat and work put into it."""
    return energy_change == heat_in + work_in


def _entropy_is_nondecreasing(total):
    """Compare the total entropy change to zero, including for bounded quantities."""
    return total >= quantity("0 J/K")


@law(
    always="The second law holds for every process of a system and its surroundings.",
    over=(unknown("total_entropy_change", "J/K"),),
    source="OpenStax College Physics 2e, §15.3, Introduction to the Second Law of Thermodynamics",
)
def total_entropy_nondecrease(total):
    """The total entropy of a system and its surroundings never decreases."""
    return _entropy_is_nondecreasing(total)


@law(
    always="The second law holds for every process, so it holds for the parts of one as well.",
    source="Arovas, Thermodynamics and Statistical Mechanics, §2.6, The Entropy",
)
def second_law(system_entropy_change, surroundings_entropy_change):
    """Check total entropy nondecrease from its parts, including with measured changes."""
    return _entropy_is_nondecreasing(system_entropy_change + surroundings_entropy_change)


def gibbs_change(enthalpy_change, temperature, entropy_change):
    """The change in Gibbs energy at a fixed temperature."""
    return enthalpy_change - temperature * entropy_change


def _at_a_temperature(enthalpy_change, temperature, entropy_change):
    """The temperature is above zero."""
    return temperature > 0 * temperature


@law(
    when=_at_a_temperature,
    source="Arovas, Thermodynamics and Statistical Mechanics, §2.9, Equilibrium and Stability",
)
def spontaneous(enthalpy_change, temperature, entropy_change):
    """At fixed temperature and pressure, a change can go by itself if it lowers Gibbs energy.

    This says nothing about how fast it goes.
    """
    change = gibbs_change(enthalpy_change, temperature, entropy_change)
    return change < 0 * change


def reaction_enthalpy(r, formation):
    """The heat of a reaction, from the enthalpy of formation of each species (Hess's law).

    `formation` maps each species to its enthalpy per mole. The values must
    be for the phases you mean, because a species does not record its phase.
    """

    def side(contents):
        """The enthalpy of formation of all that is on one side of it."""
        return sum(n * formation[s] for s, n in contents.amounts.items())

    return side(r.products) - side(r.reactants)


def gibbs_at(standard, temperature, quotient):
    """The Gibbs energy of a reaction away from standard conditions, per mole."""
    return standard + _R * temperature * log(quotient)


def equilibrium_constant(standard, temperature):
    """The reaction quotient at which neither direction lowers Gibbs energy."""
    return exp(-standard / (_R * temperature))


def carnot_efficiency(hot, cold):
    """The largest share of heat that any engine can turn into work."""
    if not 0 * cold < cold < hot:
        raise ChemError("an engine needs a hot side and a colder side, both above 0 K")
    return 1 - cold / hot


def _an_engine_between_two_heats(work_out, heat_in, hot, cold):
    """The cold side is above 0 K and colder than the hot side, and the heat in is not below
    zero.
    """
    return 0 * cold < cold < hot and heat_in >= 0 * heat_in


@law(
    when=_an_engine_between_two_heats,
    source=(
        "Arovas, Thermodynamics and Statistical Mechanics, §2.5, Heat Engines and the Second "
        "Law of Thermodynamics"
    ),
)
def carnot_limit(work_out, heat_in, hot, cold):
    """No engine between two temperatures beats the Carnot efficiency."""
    best = heat_in * carnot_efficiency(hot, cold)
    return agrees(work_out, best) or work_out < best


# Methane burns in oxygen to carbon dioxide and water.
_methane, _oxygen = molecule(C + H * 4), molecule(O * 2)
_carbon_dioxide, _water = molecule(C + O * 2), molecule(H * 2 + O)
_burn = reaction(_methane + 2 * _oxygen >> _carbon_dioxide + 2 * _water)

# Rounded standard values at 298.15 K, with liquid water.
_formation = {
    _methane: quantity("-74.8 kJ/mol"),
    _oxygen: quantity("0 kJ/mol"),
    _carbon_dioxide: quantity("-393.5 kJ/mol"),
    _water: quantity("-285.8 kJ/mol"),
}


@theorem
def burning_methane_releases_heat():
    """Burning a mole of methane gives off 890.3 kJ, from the enthalpies of
    formation alone.

    Hess's law needs no measurement of the flame itself: only what each species
    is made from.
    """
    return reaction_enthalpy(_burn, _formation) == quantity("-890.3 kJ/mol")


@theorem
def ice_melts_only_when_warm():
    """Ice melts by itself at 10 degrees Celsius, but not at -10.

    Melting takes heat but gains entropy, and above about 273 K the entropy
    wins.
    """
    # The heat and the entropy that melting one mole of ice takes in.
    enthalpy, entropy = quantity("6010 J/mol"), quantity("22 J/mol/K")
    warm, cold = quantity("283 K"), quantity("263 K")
    return spontaneous(enthalpy, warm, entropy) and not spontaneous(enthalpy, cold, entropy)


@theorem
def heat_flows_from_hot_to_cold():
    """Heat may flow from a hot body to a cold one, but never back by itself.

    The cold body gains more entropy than the hot one loses, because it is
    colder.
    """
    heat, hot, cold = quantity("1200 J"), quantity("400 K"), quantity("300 K")
    return second_law(-heat / hot, heat / cold) and not second_law(heat / hot, -heat / cold)


@theorem
def energy_adds_up():
    """A gas that takes in 100 J of heat and does 30 J of work keeps 70 J."""
    return first_law(quantity("70 J"), quantity("100 J"), quantity("-30 J"))


@theorem
def the_carnot_limit_is_the_second_law():
    """At the limit total entropy stays the same, and beyond it entropy would fall."""
    heat, hot, cold = quantity("1000 J"), quantity("600 K"), quantity("300 K")

    def obeys(work):
        """Whether an engine that does this much work leaves total entropy no
        lower.
        """
        return second_law(-heat / hot, (heat - work) / cold)

    # Between 600 K and 300 K, the Carnot efficiency is one half.
    best, more = quantity("500 J"), quantity("501 J")
    return (
        carnot_limit(best, heat, hot, cold)
        and obeys(best)
        and not carnot_limit(more, heat, hot, cold)
        and not obeys(more)
    )


@theorem
def heat_over_temperature_is_entropy_from_counting():
    """Warm a system with two levels a little, as `statistical_mechanics` describes it."""
    levels = {"low": (quantity("0 eV"), 1), "high": (quantity("0.05 eV"), 1)}

    # Two temperatures a thousandth of a kelvin apart, either side of 300 K.
    cool, warm = quantity("299.999 K"), quantity("300.001 K")

    # The heat it takes in, and the entropy it gains, counted from its two
    # levels.
    heat = _statistical.mean_energy(levels, warm) - _statistical.mean_energy(levels, cool)
    gained = _statistical.entropy(
        _statistical.populations(levels, warm).values()
    ) - _statistical.entropy(_statistical.populations(levels, cool).values())

    # Clausius: the entropy gained is the heat taken in over the temperature.
    return abs(gained * quantity("300 K") / heat - 1) < exact("1e-9")


_CYCLE_SOURCE = "Daniel P. Arovas, Thermodynamics and Statistical Mechanics, §2.5"
# https://phys.libretexts.org/Bookshelves/Thermodynamics_and_Statistical_Mechanics/Thermodynamics_and_Statistical_Mechanics_%28Arovas%29/02%3A_Thermodynamics/2.05%3A_Heat_Engines_and_the_Second_Law_of_Thermodynamics

_heat, _capacity, _delta = unknown("Q", "J"), unknown("C", "J/K"), unknown("delta_T", "K")


def _positive_capacity(heat, capacity, rise):
    """The heat capacity is positive."""
    return capacity > 0


@law(when=_positive_capacity, over=(_heat, _capacity, _delta), source=_CYCLE_SOURCE)
def heat_at_fixed_volume_or_pressure(heat, capacity, rise):
    """Heat is C times the temperature rise on an isochore or isobar with constant C.

    Use C_v on an isochore or C_p on an isobar.
    """
    return heat == capacity * rise


_eta, _compression = unknown("eta"), unknown("compression_factor")
_rho, _cutoff_factor, _gamma = unknown("rho"), unknown("cutoff_factor"), unknown("gamma")
_t1, _t2, _t3, _t4 = (unknown(f"T{i}", "K") for i in range(1, 5))
_qin, _qout = unknown("Q_in", "J"), unknown("Q_out", "J")


def _adiabat_range(before, after, before_factor, after_factor):
    """Temperatures and both volume factors are positive."""
    return before > 0, after > 0, before_factor > 0, after_factor > 0


@law(
    when=_adiabat_range,
    agreement=True,
    over=(_t1, _t2, _compression, _cutoff_factor),
    source=_CYCLE_SOURCE,
)
def ideal_gas_adiabatic_temperature(before, after, before_factor, after_factor):
    """A reversible ideal-gas adiabat with constant heat capacities keeps T V^(gamma-1) fixed.

    Compute each factor with adiabatic_volume_factor(V/V_ref, gamma), using
    the same reference volume V_ref and gamma = C_p/C_v at both endpoints.
    """
    return after * after_factor, before * before_factor


def adiabatic_volume_factor(ratio, gamma):
    """Compute (V/V_ref)^(gamma-1), with a bound on rounding for noninteger powers."""
    if ratio <= 0 or gamma <= 1:
        raise ChemError("an ideal-gas adiabat needs a positive volume ratio and gamma above one")
    return exp((gamma - 1) * log(ratio))


def _otto_range(eta, compression):
    """The adiabatic compression temperature factor is greater than one."""
    return compression > 1


def _otto_cycle(eta, compression, t1, t2, t3, t4, cv, qin, qout):
    """The states have positive temperatures, heat capacity and heat input."""
    return t1 > 0, t2 > 0, t3 > 0, t4 > 0, cv > 0, qin > 0


@law(
    when=_otto_range,
    agreement=True,
    over=(_eta, _compression),
    context=(_t1, _t2, _t3, _t4, _capacity, _qin, _qout),
    assuming=_otto_cycle,
    from_=[
        (ideal_gas_adiabatic_temperature, (_t1, _t2, _compression, 1)),
        (ideal_gas_adiabatic_temperature, (_t4, _t3, _compression, 1)),
        (heat_at_fixed_volume_or_pressure, (_qin, _capacity, _t3 - _t2)),
        (heat_at_fixed_volume_or_pressure, (_qout, _capacity, _t4 - _t1)),
        (first_law, (0, _qin - _qout, -_eta * _qin)),
    ],
    example=[
        _eta == exact("1/2"),
        _compression == 2,
        _capacity == quantity("1 J/K"),
        _t1 == quantity("300 K"),
        _t2 == quantity("600 K"),
        _t3 == quantity("800 K"),
        _t4 == quantity("400 K"),
        _qin == quantity("200 J"),
        _qout == quantity("100 J"),
    ],
)
def otto_efficiency(eta, compression):
    """An ideal Otto cycle turns 1 - 1/r^(gamma-1) of its heat input into work.

    The two adiabats share a volume ratio r. Supply compression as r^(gamma-1).
    Heat enters and leaves at fixed volume, and the heat capacities are constant.
    """
    return eta * compression, compression - 1


def _diesel_range(eta, compression, cutoff, cutoff_factor, gamma):
    """The cutoff ratio, cutoff volume factor and heat capacity ratio exceed one, and
    the compression volume factor exceeds the cutoff volume factor.
    """
    return cutoff > 1, cutoff_factor > 1, compression > cutoff_factor, gamma > 1


def _diesel_temperatures(t1, t3, compression, cutoff):
    """Temperatures are positive, and the compression factor and cutoff ratio exceed one."""
    return t1 > 0, t3 > 0, compression > 1, cutoff > 1


def _positive_compressed_temperature(t1, t3, compression, cutoff, t2):
    """The compressed gas has positive temperature."""
    return t2 > 0


_volume_unit = quantity("1 m^3")


@law(
    when=_diesel_temperatures,
    over=(_t1, _t3, _compression, _rho),
    context=(_t2,),
    assuming=_positive_compressed_temperature,
    from_=[
        (ideal_gas_adiabatic_temperature, (_t1, _t2, _compression, 1)),
        (
            _gases.charles,
            (_volume_unit, _t2, _rho * _volume_unit, _t3, quantity("1 mol"), quantity("1 Pa")),
        ),
    ],
    example=[
        _t1 == quantity("1 K"),
        _t2 == quantity("4 K"),
        _t3 == quantity("8 K"),
        _compression == 4,
        _rho == 2,
    ],
)
def diesel_temperature_after_heat_input(t1, t3, compression, cutoff):
    """Adiabatic compression multiplies T1 by r^(gamma-1). Isobaric heating multiplies T2 by rho."""
    return t3 == t1 * compression * cutoff


def _diesel_expansion_range(t1, t4, compression, cutoff, cutoff_factor):
    """Temperatures are positive, the cutoff ratio exceeds one, and the compression factor
    exceeds the cutoff factor, which exceeds one.
    """
    return t1 > 0, t4 > 0, cutoff > 1, cutoff_factor > 1, compression > cutoff_factor


def _positive_heated_temperature(t1, t4, compression, cutoff, cutoff_factor, t3):
    """The gas after heat input has positive temperature."""
    return t3 > 0


@law(
    when=_diesel_expansion_range,
    over=(_t1, _t4, _compression, _rho, _cutoff_factor),
    context=(_t3,),
    assuming=_positive_heated_temperature,
    from_=[
        (
            diesel_temperature_after_heat_input,
            (_t1, _t3, _compression, _rho, _t1 * _compression),
        ),
        (ideal_gas_adiabatic_temperature, (_t3, _t4, _cutoff_factor, _compression)),
    ],
    example=[
        _t1 == quantity("1 K"),
        _t3 == quantity("8 K"),
        _t4 == quantity("4 K"),
        _compression == 4,
        _rho == 2,
        _cutoff_factor == 2,
    ],
)
def diesel_temperature_after_expansion(t1, t4, compression, cutoff, cutoff_factor):
    """The final adiabat gives T4 = T1 rho^gamma, with cutoff_factor = rho^(gamma-1)."""
    return t4 == t1 * cutoff * cutoff_factor


_scale = unknown("Cv_T1", "J")
_kelvin = quantity("1 K")


def _diesel_heat_input_range(heat, scale, compression, cutoff, gamma):
    """The thermal energy scale is positive, and compression, cutoff and gamma exceed one."""
    return scale > 0, compression > 1, cutoff > 1, gamma > 1


def _diesel_hot_leg(heat, scale, compression, cutoff, gamma, t2, t3):
    """Both endpoint temperatures of the isobar are positive."""
    return t2 > 0, t3 > 0


@law(
    when=_diesel_heat_input_range,
    over=(_qin, _scale, _compression, _rho, _gamma),
    context=(_t2, _t3),
    assuming=_diesel_hot_leg,
    from_=[
        (ideal_gas_adiabatic_temperature, (_kelvin, _t2, _compression, 1)),
        (diesel_temperature_after_heat_input, (_kelvin, _t3, _compression, _rho, _t2)),
        (heat_at_fixed_volume_or_pressure, (_qin, _gamma * _scale / _kelvin, _t3 - _t2)),
    ],
    example=[
        _qin == quantity("8 J"),
        _scale == quantity("1 J"),
        _compression == 4,
        _rho == 2,
        _gamma == 2,
        _t2 == quantity("4 K"),
        _t3 == quantity("8 K"),
    ],
)
def diesel_heat_input(heat, scale, compression, cutoff, gamma):
    """The isobar adds Cv T1 times gamma r^(gamma-1) (rho - 1).

    Scale temperatures by T1 and heat capacities by Cv.
    """
    return heat == scale * gamma * compression * (cutoff - 1)


def _diesel_heat_rejection_range(heat, scale, compression, cutoff, cutoff_factor):
    """The thermal energy scale is positive, the cutoff ratio exceeds one, and
    the compression factor exceeds the cutoff factor, which exceeds one.
    """
    return scale > 0, cutoff > 1, cutoff_factor > 1, compression > cutoff_factor


def _diesel_cold_leg(heat, scale, compression, cutoff, cutoff_factor, t3, t4):
    """The temperatures after heat input and expansion are positive."""
    return t3 > 0, t4 > 0


@law(
    when=_diesel_heat_rejection_range,
    over=(_qout, _scale, _compression, _rho, _cutoff_factor),
    context=(_t3, _t4),
    assuming=_diesel_cold_leg,
    from_=[
        (
            diesel_temperature_after_expansion,
            (_kelvin, _t4, _compression, _rho, _cutoff_factor, _t3),
        ),
        (heat_at_fixed_volume_or_pressure, (_qout, _scale / _kelvin, _t4 - _kelvin)),
    ],
    example=[
        _qout == quantity("3 J"),
        _scale == quantity("1 J"),
        _compression == 4,
        _rho == 2,
        _cutoff_factor == 2,
        _t3 == quantity("8 K"),
        _t4 == quantity("4 K"),
    ],
)
def diesel_heat_rejection(heat, scale, compression, cutoff, cutoff_factor):
    """The isochore rejects Cv T1 times (rho^gamma - 1)."""
    return heat == scale * (cutoff * cutoff_factor - 1)


def _diesel_cycle(eta, compression, cutoff, cutoff_factor, gamma, scale, qin, qout, t2, t3, t4):
    """The scaled temperatures, thermal energy scale and heat input are positive."""
    return scale > 0, qin > 0, t2 > 0, t3 > 0, t4 > 0


@law(
    when=_diesel_range,
    agreement=True,
    over=(_eta, _compression, _rho, _cutoff_factor, _gamma),
    context=(_scale, _qin, _qout, _t2, _t3, _t4),
    assuming=_diesel_cycle,
    from_=[
        (diesel_heat_input, (_qin, _scale, _compression, _rho, _gamma, _t2, _t3)),
        (diesel_heat_rejection, (_qout, _scale, _compression, _rho, _cutoff_factor, _t3, _t4)),
        (first_law, (0, _qin - _qout, -_eta * _qin)),
    ],
    example=[
        _eta == exact("5/8"),
        _compression == 4,
        _rho == 2,
        _cutoff_factor == 2,
        _gamma == 2,
        _scale == quantity("1 J"),
        _t2 == quantity("4 K"),
        _t3 == quantity("8 K"),
        _t4 == quantity("4 K"),
        _qin == quantity("8 J"),
        _qout == quantity("3 J"),
    ],
)
def diesel_efficiency(eta, compression, cutoff, cutoff_factor, gamma):
    """An ideal Diesel cycle has efficiency 1 - (rho^gamma - 1)/(r^(gamma-1) gamma (rho - 1)).

    Supply compression as r^(gamma-1), cutoff as rho = V3/V2, cutoff_factor as rho^(gamma-1),
    and gamma as C_p/C_v. In the ideal cycle 1 < rho < r and heat capacities are
    constant. Heat enters at fixed pressure, and leaves at fixed volume.

    The first adiabat gives T2 = T1 r^(gamma-1). The isobar gives T3 = rho T2.
    On the last adiabat, T4 r^(gamma-1) = T3 rho^(gamma-1), so T4 = T1 rho^gamma.
    """
    input_scale = compression * gamma * (cutoff - 1)
    return eta * input_scale, input_scale - (cutoff * cutoff_factor - 1)


_cop = unknown("COP")
_hot, _cold = unknown("hot", "K"), unknown("cold", "K")
_work = unknown("work", "J")
_hot_entropy, _cold_entropy = unknown("S_hot", "J/K"), unknown("S_cold", "J/K")


def _reservoir_temperature(heat, temperature, entropy):
    """The reservoir temperature is positive."""
    return temperature > 0


@law(when=_reservoir_temperature, over=(_heat, _hot, _hot_entropy), source=_CYCLE_SOURCE)
def reservoir_entropy(heat, temperature, entropy):
    """An isothermal reservoir gains entropy Q/T when it receives heat Q."""
    return entropy * temperature == heat


def _refrigerator_range(cop, hot, cold):
    """COP is nonnegative, the hot reservoir is warmer than the cold one, and
    the cold reservoir is above 0 K.
    """
    return cop >= 0, hot > cold, cold > 0


def _work_supplied(cop, hot, cold, work, heat_out, hot_entropy, cold_entropy):
    """The refrigerator consumes positive work per cycle."""
    return work > 0


@law(
    when=_refrigerator_range,
    over=(_cop, _hot, _cold),
    context=(_work, _qout, _hot_entropy, _cold_entropy),
    assuming=_work_supplied,
    from_=[
        (first_law, (0, _cop * _work - _qout, _work)),
        (reservoir_entropy, (_qout, _hot, _hot_entropy)),
        (reservoir_entropy, (-_cop * _work, _cold, _cold_entropy)),
        (total_entropy_nondecrease, (_hot_entropy + _cold_entropy,)),
    ],
    example=[
        _cop == 1,
        _hot == quantity("600 K"),
        _cold == quantity("300 K"),
        _work == quantity("300 J"),
        _qout == quantity("600 J"),
        _hot_entropy == quantity("1 J/K"),
        _cold_entropy == quantity("-1 J/K"),
    ],
)
def refrigerator_carnot_limit(cop, hot, cold):
    """A cyclic refrigerator between two reservoirs has COP at most T_cold/(T_hot - T_cold).

    COP is the heat removed from the cold reservoir per unit of work supplied. By
    the first law the hot reservoir gains their sum. The second law requires the
    sum of the two reservoir entropy changes to be nonnegative.
    """
    return cop * (hot - cold) <= cold


@theorem
def the_cycle_laws_reject_degenerate_inputs():
    """Check the cycles and exercise each law on both sides of its range."""
    t, hotter = quantity("300 K"), quantity("600 K")
    q, capacity = quantity("300 J"), quantity("1 J/K")
    return (
        heat_at_fixed_volume_or_pressure(q, capacity, t)
        and not heat_at_fixed_volume_or_pressure.applies(q, 0, t)
        and ideal_gas_adiabatic_temperature(t, hotter, 2, 1)
        and not ideal_gas_adiabatic_temperature.applies(t, hotter, 0, 1)
        and otto_efficiency(1 / 2, 2)
        and not otto_efficiency.applies(0, 1)
        and diesel_temperature_after_heat_input(t, 8 * t, 4, 2)
        and not diesel_temperature_after_heat_input.applies(t, 4 * t, 4, 1)
        and diesel_temperature_after_expansion(t, 4 * t, 4, 2, 2)
        and not diesel_temperature_after_expansion.applies(t, 4 * t, 2, 2, 2)
        and diesel_heat_input(8 * q, q, 4, 2, 2)
        and not diesel_heat_input.applies(0, q, 4, 1, 2)
        and diesel_heat_rejection(3 * q, q, 4, 2, 2)
        and not diesel_heat_rejection.applies(0, q, 2, 2, 2)
        and diesel_efficiency(5 / 8, 4, 2, 2, 2)
        and not diesel_efficiency.applies(0, 4, 1, 1, 2)
        and reservoir_entropy(q, t, capacity)
        and not reservoir_entropy.applies(q, 0, capacity)
        and refrigerator_carnot_limit(1, hotter, t)
        and not refrigerator_carnot_limit.applies(1, t, t)
    )


@theorem
def a_change_needs_a_temperature_and_an_engine_needs_two_heats():
    """No temperature, a cold side that is hotter, and heat taken out are refused."""
    warm, cold = quantity("400 K"), quantity("300 K")
    work, heat = quantity("1 J"), quantity("10 J")
    change = quantity("-100 kJ/mol"), quantity("-100 J/mol/K")
    return (
        spontaneous.applies(change[0], warm, change[1])
        and carnot_limit.applies(work, heat, warm, cold)
        and not any(
            (
                spontaneous.applies(change[0], 0 * warm, change[1]),
                carnot_limit.applies(work, heat, cold, warm),
                carnot_limit.applies(work, -heat, warm, cold),
            )
        )
    )
