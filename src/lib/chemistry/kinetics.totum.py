"""How fast reactions go."""

# R, the gas constant: Boltzmann's constant for a mole of molecules rather than
# one.
_R = use("constants").gas_constant
_equilibrium = use("equilibrium")
_statistical = use("statistical_mechanics")


def rate(constant, concentrations, orders):
    """The rate of a reaction: each concentration raised to its measured order."""
    for concentration, order in zip(concentrations, orders, strict=True):
        constant = constant * concentration**order
    return constant


def mass_action_motion(r, concentrations, forward, reverse):
    """Make the concentration rates for one reversible reaction by mass action.

    `concentrations` maps each reactant and product to its changing concentration. `forward` and
    `reverse` are the rate constants for the two directions. The returned motion gives each
    concentration its stoichiometric change times the forward rate less the reverse rate:

        model = mass_action_motion(split, amounts, there, back)
        settles(amounts[halves], model, at=last, within=margin, never_above=start * 2)

    Reaction orders are the coefficients, as mass action requires. This describes elementary
    steps; measured orders for a multi-step mechanism belong in `rate` instead.
    """
    participants = set(r.reactants.amounts) | set(r.products.amounts)
    missing = participants - concentrations.keys()
    if missing:
        raise ChemError(
            "mass_action_motion needs a concentration for every species in the reaction; missing "
            + ", ".join(sorted(map(str, missing)))
        )
    forward_rate = rate(
        forward,
        [concentrations[s] for s in r.reactants.amounts],
        list(r.reactants.amounts.values()),
    )
    reverse_rate = rate(
        reverse,
        [concentrations[s] for s in r.products.amounts],
        list(r.products.amounts.values()),
    )
    net = forward_rate - reverse_rate
    pairs = []
    for species in sorted(participants, key=str):
        change = r.products.amounts.get(species, 0) - r.reactants.amounts.get(species, 0)
        if change:
            pairs.append((concentrations[species], change * net))
    return motion(pairs)


@law
def rate_law(rate_, constant, concentrations, orders):
    """The rate depends on concentrations through orders that experiments must supply.

    The orders equal the coefficients only if the reaction happens in a single step.
    """
    return agrees(rate_, rate(constant, concentrations, orders))


def left_first_order(start, constant, time):
    """What is left when the rate is proportional to the concentration."""
    return start * exp(-constant * time)


def left_second_order(start, constant, time):
    """What is left when the rate is proportional to the concentration squared."""
    return start / (1 + constant * time * start)


def half_life_first_order(constant):
    """The time for half to react, which does not depend on how much there was."""
    return log(2) / constant


def half_life_second_order(constant, start):
    """The time for half to react, which grows as the reactant runs out."""
    return 1 / (constant * start)


@theorem
def first_order_mass_action_holds_at_every_time():
    """For every positive start, rate constant, and time, the first-order solution starts at the
    given concentration and its slope is the mass-action rate.

    This proves the ideal rate equation for a single first-order step; the measured examples below
    still check particular substances and constants.
    """
    start = unknown("start", "mol/L", above=0)
    constant = unknown("constant", "s^-1", above=0)
    time = unknown("time", "s", above=0)
    left = left_first_order(start, constant, time)
    return show(left_first_order(start, constant, quantity("0 s")) == start) and show(
        change(left, [(time, 1)]) == -rate(constant, [left], [1])
    )


@theorem
def second_order_mass_action_holds_at_every_time():
    """For every positive start, rate constant, and time, the second-order solution starts at the
    given concentration and its slope is the mass-action rate.

    This proves the ideal rate equation for two identical reactants; the measured examples below
    still check particular substances and constants.
    """
    start = unknown("start", "mol/L", above=0)
    constant = unknown("constant", "L/mol/s", above=0)
    time = unknown("time", "s", above=0)
    left = left_second_order(start, constant, time)
    return show(left_second_order(start, constant, quantity("0 s")) == start) and show(
        change(left, [(time, 1)]) == -rate(constant, [left], [2])
    )


def activation_energy(cold, cold_constant, hot, hot_constant):
    """The energy barrier per mole, from rate constants at two temperatures."""
    return _R * log(hot_constant / cold_constant) / (1 / cold - 1 / hot)


def rate_constant_at(temperature, known_temperature, known_constant, barrier):
    """The rate constant at another temperature (Arrhenius)."""
    return known_constant * exp(barrier / _R * (1 / known_temperature - 1 / temperature))


@law
def arrhenius(constant, temperature, known_constant, known_temperature, barrier):
    """Rates grow with temperature, because more collisions carry enough energy.

    Approximate: within a quarter, over a range in which the rate itself may change 100,000
    times, for a mechanism that does not change with temperature.
    """
    expected = rate_constant_at(temperature, known_temperature, known_constant, barrier)
    return abs(constant - expected) < expected / 4


def _let_molecules_react(start, there, back):
    """Compute the stationary half-concentration of a 1000-pair birth/death chain exactly.

    State k has 1000 - k pairs and 2k halves. Its split rate is 1000 - k, and its join rate is
    `together * 2k * (2k - 1)`, where `together` is the rate of a given pair of halves meeting,
    relative to one pair splitting. Adjacent stationary weights obey detailed balance: the weight
    of state k + 1 is the weight of state k times its split rate over the next state's join rate.
    All neighboring states communicate, so this finite chain has a unique stationary distribution.
    Normalizing its weights gives the exact long-time mean, independently of the mass-action
    formula it checks.
    """
    pairs = 1000

    # Each molecule stands for this much concentration, and `together` is how
    # fast two given halves meet, as a share of how fast one pair splits.
    each = start / pairs
    together = (back * each / there).value
    weights = [exact(1)]
    for state in range(pairs):
        split = pairs - state
        join = together * (2 * state + 2) * (2 * state + 1)
        weights.append(weights[-1] * split / join)
    return sum(2 * state * weight for state, weight in enumerate(weights)) / sum(weights) * each


# Each case is a start, how fast a pair splits, and how fast two halves join.
# From about a tenth to over half of the pairs split before they settle, and the
# formula must match to 2%.
@reduction(
    of=_let_molecules_react,
    tried=[
        (quantity("0.5 mol/L"), quantity("2 s^-1"), quantity("100 L/mol/s")),
        (quantity("0.1 mol/L"), quantity("3 s^-1"), quantity("10 L/mol/s")),
        (quantity("2 mol/L"), quantity("1 s^-1"), quantity("1 L/mol/s")),
    ],
    within=exact("0.02"),
)
def halves_at_rest(start, there, back):
    """How much of a substance is in halves once pairs split as often as halves join.

    It solves the law of mass action. `start` is the concentration of pairs before any has split.
    """
    constant = there / back

    # The positive root of the quadratic that mass action gives for the halves.
    return (sqrt(constant**2 / 4 + 4 * constant * start) - constant / 2) / 2


# Hydrogen iodide coming apart, from OpenStax, Chemistry 2e, example 12.13.
# Each temperature maps to the measured rate constant there, a second-order one
# in L/mol/s.
_unit = quantity("1 L/mol/s")
_iodide = {
    quantity("555 K"): exact("3.52e-7") * _unit,
    quantity("575 K"): exact("1.22e-6") * _unit,
    quantity("645 K"): exact("8.59e-5") * _unit,
    quantity("700 K"): exact("1.16e-3") * _unit,
    quantity("781 K"): exact("3.95e-2") * _unit,
}


@theorem
def hydrogen_iodide_follows_arrhenius():
    """The coldest and hottest rates fix the barrier, and the rest fall within a quarter."""
    temperatures = list(_iodide)
    cold, hot = temperatures[0], temperatures[-1]
    barrier = activation_energy(cold, _iodide[cold], hot, _iodide[hot])

    # The barrier must come out at 185 kJ/mol, to within 1 kJ/mol.
    return abs(barrier - quantity("185 kJ/mol")) < quantity("1 kJ/mol") and all(
        arrhenius(_iodide[t], t, _iodide[cold], cold, barrier) for t in temperatures
    )


@theorem
def peroxide_halves_every_six_hours():
    """Measured: 1.000, 0.500, 0.250, 0.125, and 0.0625 mol/L, six hours apart."""
    # A first-order rate constant is ln 2 over the half-life; four half-lives
    # leave a sixteenth.
    start, constant = quantity("1 mol/L"), log(2) / quantity("6 h")
    return agrees(half_life_first_order(constant), quantity("6 h")) and agrees(
        left_first_order(start, constant, quantity("24 h")), quantity("0.0625 mol/L")
    )


@theorem
def butadiene_reacts_in_pairs():
    """Measured: 1.00e-2 mol/L falls to 5.04e-3 after 1600 s, and to 2.08e-3 after 6200 s."""
    start, later = quantity("1.00e-2 mol/L"), quantity("5.04e-3 mol/L")

    # Fit each order to the first two points, and let each predict the third.
    constant = (1 / later - 1 / start) / quantity("1600 s")
    second = left_second_order(start, constant, quantity("6200 s"))
    first = left_first_order(start, log(start / later) / quantity("1600 s"), quantity("6200 s"))
    measured_ = quantity("2.08e-3 mol/L")

    # Second order lands within 1%; first order misses by more than 10%, so the
    # order is two.
    return abs(second - measured_) < measured_ / 100 and abs(first - measured_) > measured_ / 10


@theorem
def arrhenius_is_the_boltzmann_factor():
    """The change in rate is the change in how many molecules can cross the barrier."""
    cold, hot, barrier = quantity("300 K"), quantity("310 K"), quantity("50 kJ/mol")

    # The barrier for one molecule, rather than for a mole.
    each = barrier / use("constants").avogadro

    # Boltzmann's factor: the share of molecules with that much energy, hot
    # against cold.
    share = _statistical.boltzmann_ratio(each, hot) / _statistical.boltzmann_ratio(each, cold)
    return agrees(rate_constant_at(hot, cold, _unit, barrier) / _unit, share)


@theorem
def at_equilibrium_both_directions_go_equally_fast():
    """For one-step reactions, the rate constants divide to give the equilibrium constant."""
    # Dinitrogen tetroxide, N2O4, splits into two nitrogen dioxide, NO2, which
    # can join again.
    pair, single = molecule(N * 2 + O * 4), molecule(N + O * 2)
    there, back = quantity("2 s^-1"), quantity("100 L/mol/s")
    mixture = {pair: quantity("0.5 mol/L"), single: quantity("0.1 mol/L")}

    # Divided by 1 mol/L, the standard concentration, the ratio of rate
    # constants has no unit.
    constant = there / back / quantity("1 mol/L")
    forward = rate(there, [mixture[pair]], [1])

    # This mixture is at equilibrium, and there the forward rate equals the
    # backward one.
    return _equilibrium.mass_action(reaction(pair >> 2 * single), mixture, constant) and rate_law(
        forward, back, [mixture[single]], [2]
    )


@theorem
def reacting_molecules_settle_where_mass_action_says():
    """Molecules that split and join settle where the law of mass action says.

    `halves_at_rest` stands for the simulation of single molecules, and is
    checked against it.
    """
    pair, single = molecule(N * 2 + O * 4), molecule(N + O * 2)
    start, there, back = quantity("0.5 mol/L"), quantity("2 s^-1"), quantity("100 L/mol/s")
    halves = halves_at_rest(start, there, back)

    # Two halves come from each pair that split, so the pairs left are the start
    # less half.
    return _equilibrium.mass_action(
        reaction(pair >> 2 * single),
        {pair: start - halves / 2, single: halves},
        there / back / quantity("1 mol/L"),
    )


@theorem
def a_half_life_leaves_half():
    """For a second-order reaction, one half-life leaves exactly half the start.

    Unlike first order, this half-life depends on how much there was at the
    start.
    """
    start, constant = quantity("0.02 mol/L"), quantity("0.06 L/mol/s")
    left = left_second_order(start, constant, half_life_second_order(constant, start))
    return left == start / 2


@theorem
def a_wrong_barrier_is_refused():
    """Half the barrier would make hydrogen iodide far too slow when hot."""
    cold, hot = quantity("555 K"), quantity("781 K")

    # 92 kJ/mol is about half of the 185 kJ/mol that the measurements give.
    return not arrhenius(_iodide[hot], hot, _iodide[cold], cold, quantity("92 kJ/mol"))


@theorem
def mass_action_builds_a_motion_from_stoichiometry():
    """A reversible reaction gives each concentration its stoichiometric rate."""
    pair, single = molecule(N * 2 + O * 4), molecule(N + O * 2)
    pair_amount = unknown("pair amount", "mol/L", above=0)
    single_amount = unknown("single amount", "mol/L", above=0)
    there = unknown("there", "s^-1", above=0)
    back = unknown("back", "L/mol/s", above=0)
    forward = rate(there, [pair_amount], [1])
    reverse = rate(back, [single_amount], [2])
    model = mass_action_motion(
        reaction(pair >> 2 * single),
        {pair: pair_amount, single: single_amount},
        there,
        back,
    )
    combined = model + model
    net = forward - reverse
    return model.rates == ((pair_amount, -net), (single_amount, 2 * net)) and combined.rates == (
        (pair_amount, -2 * net),
        (single_amount, 4 * net),
    )
