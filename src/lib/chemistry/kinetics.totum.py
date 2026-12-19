"""How fast reactions go."""

# A random draw with a fixed seed, so the simulation below gives the same answer
# every run.
from random import Random as _Random

# R, the gas constant: Boltzmann's constant for a mole of molecules rather than
# one.
_R = use("constants").gas_constant
_counting = use("counting")
_equilibrium = use("equilibrium")
_statistical = use("statistical_mechanics")


def rate(constant, concentrations, orders):
    """The rate of a reaction: each concentration raised to its measured order."""
    for concentration, order in zip(concentrations, orders, strict=True):
        constant = constant * concentration**order
    return constant


@law
def rate_law(rate_, constant, concentrations, orders):
    """The rate depends on concentrations through orders that experiments must supply.

    The orders equal the coefficients only if the reaction happens in a single step.
    """
    return agrees(rate_, rate(constant, concentrations, orders))


def left_zero_order(start, constant, time):
    """What is left with a constant loss, from the start through depletion."""
    _counting.no_truth_values(start=start, constant=constant, time=time)
    left = start - constant * time
    if (
        not start > 0 * start
        or not constant > 0 * constant
        or not time >= 0 * time
        or not left >= 0 * left
    ):
        raise ChemError("zero-order loss needs a positive start and rate, through depletion")
    return left


def left_first_order(start, constant, time):
    """What is left when the rate is proportional to the concentration."""
    _counting.no_truth_values(start=start, constant=constant, time=time)
    return start * exp(-constant * time)


def left_second_order(start, constant, time):
    """What is left when the rate is proportional to the concentration squared."""
    _counting.no_truth_values(start=start, constant=constant, time=time)
    return start / (1 + constant * time * start)


def left_third_order(start, constant, time):
    """What is left when the loss rate is proportional to the concentration cubed."""
    _counting.no_truth_values(start=start, constant=constant, time=time)
    if not start > 0 * start or not constant > 0 * constant or not time >= 0 * time:
        raise ChemError("third-order loss needs a positive start and rate and nonnegative time")
    return start / sqrt(1 + 2 * constant * time * start**2)


def left_pseudo_first_order(start, constant, partner, time):
    """The A left for A + B when free B is held at a fixed positive concentration.

    The apparent rate constant is k[B]. No claim about a finite unbuffered
    excess is made because such a partner is gradually depleted.
    """
    _counting.no_truth_values(start=start, constant=constant, partner=partner, time=time)
    if (
        not start > 0 * start
        or not constant > 0 * constant
        or not partner > 0 * partner
        or not time >= 0 * time
    ):
        raise ChemError(
            "pseudo-first-order loss needs positive start, rate and partner, and nonnegative time"
        )
    return left_first_order(start, constant * partner, time)


# Concentrations and elapsed time below are numbers in a fixed choice of units.
# Each k is in the corresponding rate units. Use the same rate() as the general
# law above, with a single product of concentrations as the mass-action factor.
# https://goldbook.iupac.org/terms/view/O04322
_k, _c, _dc = unknown("k"), unknown("c"), unknown("dc")
_t, _factor, _partner = unknown("time"), unknown("factor"), unknown("partner")
_reciprocal = unknown("reciprocal")
_motion = (_c, _dc, _k, _t)
_start_case = [_c == 1, _dc == -1, _k == 1, _t == 0]


def _loss_range(product, slope, constant):
    """The concentration product is nonnegative and the rate constant positive."""
    return product >= 0, constant > 0


@law(
    when=_loss_range,
    over=(_factor, _dc, _k),
    source="IUPAC Gold Book O04322, order of reaction, https://goldbook.iupac.org/terms/view/O04322",
)
def mass_action_loss(product, slope, constant):
    """For a single irreversible loss, the slope is minus k times the concentration product."""
    return slope == -rate(constant, [product], [1])


def _loss_interval(c, slope, constant, time):
    """Concentration and elapsed time are nonnegative and the rate constant positive."""
    return c >= 0, time >= 0, constant > 0


@law(
    when=_loss_interval,
    over=_motion,
    from_=[(mass_action_loss, (1, _dc, _k))],
    example=_start_case,
)
def zero_order_integral(c, slope, constant, time):
    """Through depletion, C + kt stays at its initial value in zero-order loss."""
    return change(c + constant * time, [(c, slope), (time, 1)]) == 0


def _positive_factor(c, slope, constant, time, factor):
    """Concentration, rate constant and exponential factor are positive and time is nonnegative."""
    return c > 0, constant > 0, factor > 0, time >= 0


@law(
    when=_positive_factor,
    over=(*_motion, _factor),
    from_=[(mass_action_loss, (_c, _dc, _k))],
    example=[*_start_case, _factor == 1],
)
def first_order_integral(c, slope, constant, time, factor):
    """For first-order loss the product of C and exp(kt) is constant.

    The integrating factor has derivative k times itself. The formula with
    the exponential is differentiated again in the all-cases theorem below.
    """
    return change(c * factor, [(c, slope), (factor, constant * factor)]) == 0


def _positive_reciprocal(c, slope, constant, time, reciprocal):
    """Concentration and rate constant are positive, time nonnegative, and the reciprocal is 1/C."""
    return c > 0, constant > 0, time >= 0, c * reciprocal == 1


@law(
    when=_positive_reciprocal,
    over=(*_motion, _reciprocal),
    from_=[(mass_action_loss, (_c**2, _dc, _k))],
    example=[*_start_case, _reciprocal == 1],
)
def second_order_integral(c, slope, constant, time, reciprocal):
    """For second-order loss, 1/C - kt is constant by the reciprocal derivative rule."""
    return (
        change(reciprocal - constant * time, [(reciprocal, -slope * reciprocal**2), (time, 1)]) == 0
    )


@law(
    when=_positive_reciprocal,
    over=(*_motion, _reciprocal),
    from_=[(mass_action_loss, (_c**3, _dc, _k))],
    example=[*_start_case, _reciprocal == 1],
)
def third_order_integral(c, slope, constant, time, reciprocal):
    """For third-order loss, 1/C squared minus 2kt is constant."""
    return (
        change(
            reciprocal**2 - 2 * constant * time, [(reciprocal, -slope * reciprocal**2), (time, 1)]
        )
        == 0
    )


def _fixed_partner(c, slope, constant, time, factor, partner):
    """Concentration, rate constant, exponential factor and fixed partner are positive, with
    nonnegative time.
    """
    return (*_positive_factor(c, slope, constant, time, factor), partner > 0)


@law(
    when=_fixed_partner,
    over=(*_motion, _factor, _partner),
    from_=[(mass_action_loss, (_c * _partner, _dc, _k))],
    example=[*_start_case, _factor == 1, _partner == 1],
)
def pseudo_first_order_integral(c, slope, constant, time, factor, partner):
    """Holding B fixed makes A exp(k[B]t) constant for a bimolecular loss."""
    return change(c * factor, [(c, slope), (factor, constant * partner * factor)]) == 0


@theorem
def each_integrated_rate_has_a_case_and_a_boundary():
    """Check the five invariants and exclude negative time and a depleted partner."""
    return (
        mass_action_loss(1, -1, 1)
        and not mass_action_loss.applies(-1, -1, 1)
        and zero_order_integral(0, -1, 1, 1)
        and not zero_order_integral.applies(-1, -1, 1, 1)
        and first_order_integral(2, -2, 1, 0, 1)
        and not first_order_integral.applies(2, -2, 1, -1, 1)
        and second_order_integral(2, -4, 1, 0, 1 / 2)
        and not second_order_integral.applies(2, -4, 1, 0, 1)
        and third_order_integral(2, -8, 1, 0, 1 / 2)
        and not third_order_integral.applies(0, 0, 1, 0, 1)
        and pseudo_first_order_integral(2, -6, 1, 0, 1, 3)
        and not pseudo_first_order_integral.applies(2, 0, 1, 0, 1, 0)
    )


@theorem
def a_fixed_partner_gives_the_bimolecular_rate_at_every_time():
    """For every positive start, rate constant and held partner, the initial value and rate
    agree.
    """
    start, k, partner = unknown("start", above=0), unknown("k", above=0), unknown("B", above=0)
    t = unknown("t")
    with given(t >= 0):
        left = left_pseudo_first_order(start, k, partner, t)
        factor = exp(k * partner * t)
        return (
            show(left_pseudo_first_order(start, k, partner, 0) == start)
            and show(change(left, [(t, 1)]) == -rate(k, [left, partner], [1, 1]))
            and show(change(factor, [(t, 1)]) == k * partner * factor)
        )


def half_life_first_order(constant):
    """The time for half to react, which does not depend on how much there was."""
    return log(2) / constant


def half_life_second_order(constant, start):
    """The time for half to react, which grows as the reactant runs out."""
    return 1 / (constant * start)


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
    """Follow 1000 pairs of molecules that fall apart, while halves that meet join up again.

    Which of the two happens next is drawn at random, by how often each would happen with the
    molecules that are there at that moment. After 5,000 events to settle down, the number of
    halves is averaged over the time that 15,000 more take.
    """
    draw, pairs, halves = _Random(1), 1000, 0

    # Each molecule stands for this much concentration, and `together` is how
    # fast two given halves meet, as a share of how fast one pair splits.
    each = start / pairs
    together = back * each / there
    waited, seen = 0, 0
    for event in range(20_000):
        # Rates count in units of `there`: how fast one pair falls apart.
        split, join = exact(pairs), together * halves * (halves - 1)
        total = split + join

        # The wait before the next event is 1 / total on average, so weight each
        # count by it.
        if event >= 5_000:
            waited += 1 / total
            seen += halves / total

        # Split with chance split / total, drawn as a whole number to stay
        # exact; else join.
        if draw.randrange(10**15) * total < split * 10**15:
            pairs, halves = pairs - 1, halves + 2
        else:
            pairs, halves = pairs + 1, halves - 2
    return seen / waited * each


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
def zero_order_concentration_is_linear():
    """For any positive start and constant loss, the formula holds through depletion."""
    start, constant = unknown("start", above=0), unknown("k", above=0)
    time = unknown("time")
    with given(time >= 0, start - constant * time >= 0):
        left = left_zero_order(start, constant, time)
        return show(change(left, [(time, 1)]) == -constant) and show(left >= 0)


@theorem
def first_and_second_order_concentrations_obey_their_rates():
    """For a positive start and rate constant, differentiate the formulas for any time."""
    start, constant = unknown("start", above=0), unknown("k", above=0)
    time = unknown("time")
    with given(time >= 0):
        first = left_first_order(start, constant, time)
        second = left_second_order(start, constant, time)
        return (
            show(change(first, [(time, 1)]) == -constant * first)
            and show(1 + constant * time * start > 0)
            and show(change(second, [(time, 1)]) == -constant * second**2)
        )


@theorem
def third_order_concentration_obeys_its_rate():
    """For a positive start and rate constant, the loss rate is the cube times the constant."""
    start, constant = unknown("start", above=0), unknown("k", above=0)
    time = unknown("time")
    with given(time >= 0):
        left = left_third_order(start, constant, time)
        return show(change(left, [(time, 1)]) == -constant * left**3)


@theorem
def integrated_rate_formulas_begin_at_the_given_concentration():
    """Substituting zero elapsed time gives the initial value for each order."""
    start, constant = unknown("start", above=0), unknown("k", above=0)
    return all(
        show(law(start, constant, 0) == start)
        for law in (
            left_zero_order,
            left_first_order,
            left_second_order,
            left_third_order,
        )
    )
