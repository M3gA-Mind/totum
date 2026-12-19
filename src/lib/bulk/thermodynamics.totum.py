"""Energy, entropy, and which way things go."""

# The gas constant R, Boltzmann's constant times a mole (6.022e23 of anything).
_R = use("constants").gas_constant
_statistical = use("statistical_mechanics")


@law(
    over=(unknown("energy", "J"), unknown("heat", "J"), unknown("work", "J")),
    source="OpenStax College Physics, §15.1, The First Law of Thermodynamics",
)
def first_law(energy_change, heat_in, work_in):
    """Energy is conserved: a closed system gains exactly the heat and work put into it."""
    return energy_change == heat_in + work_in


@law(source="OpenStax College Physics 2e, §15.3, Introduction to the Second Law of Thermodynamics")
def second_law(system_entropy_change, surroundings_entropy_change):
    """The total entropy of a system and its surroundings never decreases."""
    return system_entropy_change + surroundings_entropy_change >= quantity("0 J/K")


def gibbs_change(enthalpy_change, temperature, entropy_change):
    """The change in Gibbs energy at a fixed temperature."""
    return enthalpy_change - temperature * entropy_change


@law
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


@law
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
