"""Why one product wins over another when a molecule can react in two ways.

Two reactions that start from the same molecule at the same time make products in the ratio of
their rate constants, which is `exp(gap / RT)` for a gap between their barriers: the lower
barrier wins (kinetic control). If the products can turn back, the ratio at last follows their
energies instead: the lower energy wins (thermodynamic control). Two forms of a molecule that
swap faster than they react make products by the barriers of the two ways out alone, not by
how much there was of each form (Curtin and Hammett). Each rule is held against raw steps in
time. Hydrogen bromide on 1,3-butadiene is the measured case of the first two, with both products
drawn by a `mechanism` from one cation. A small error in energy is a large error in the ratio, and
that is why predicting which product wins is hard.
"""

use("sources")

_constants = use("constants")
_R = _constants.gas_constant
_barriers = use("barriers")
_conjugation = use("conjugation")
_simulation = use("simulation")

# The most steps that a raw run in time may take, to keep it short.
_MOST_STEPS = 20_000
_RESOLVED = exact("1e-6")  # the least share of the start that the raw run follows to each product


def _above_zero(what, value):
    """Refuse a quantity that is not above zero, saying which one."""
    if not value > 0 * value:
        raise ChemError(f"{what} must be above zero: it is {value}")


def ratio_from_gap(gap, temperature):
    """The ratio of two products for a gap of free energy between their ways: exp(gap / RT)."""
    _above_zero("the temperature", temperature)
    return exp(gap / (_R * temperature))


def gap_from_ratio(ratio, temperature):
    """The gap of free energy that gives a ratio of products, RT ln(ratio)."""
    _above_zero("the temperature", temperature)
    _above_zero("the ratio of products", ratio)
    return _R * temperature * log(ratio)


# A raw run counts amounts and rates in whole steps of 1e-18.
_FINE = 10**18


def _count(rate_times_time):
    """A rate times a time, as a plain number."""
    return _simulation.middle(rate_times_time).value


def _run(flows, state, steps, size):
    """Follow amounts through `steps` steps of one `size`, by Runge and Kutta, in whole numbers.

    `flows` says how each amount changes: row i holds pairs (j, rate) that add rate times amount j.
    Amounts and rates are kept in units of 1e-18, and every division is rounded down, so a long
    run stays short and exact in what it does. Runs over 20,000 steps are refused.
    """
    if steps > _MOST_STEPS:
        raise ChemError(
            f"this run needs {steps} steps and at most {_MOST_STEPS} are taken: "
            "bring the rates closer together or look for a shorter time"
        )

    # Rates and amounts as whole numbers of 1e-18, and the step as a fraction.
    rows = [[(j, round(rate * _FINE)) for j, rate in row] for row in flows]
    now = [round(amount * _FINE) for amount in state]
    top, bottom = size.numerator, size.denominator

    def slope(at):
        """How fast each amount changes, at these amounts."""
        return [sum(rate * at[j] for j, rate in row) // _FINE for row in rows]

    def shift(k, share):
        """The amounts now, moved along slope `k` for a step over `share`."""
        return [a + b * top // (share * bottom) for a, b in zip(now, k, strict=True)]

    # Each step tries the slope at the start, twice half way, and at the
    # end, and moves by a mix of them weighted 1, 2, 2, 1.
    for _ in range(steps):
        k1 = slope(now)
        k2 = slope(shift(k1, 2))
        k3 = slope(shift(k2, 2))
        k4 = slope(shift(k3, 1))
        now = [
            a + (b + 2 * c + 2 * d + e) * top // (6 * bottom)
            for a, b, c, d, e in zip(now, k1, k2, k3, k4, strict=True)
        ]
    return [exact(amount) / _FINE for amount in now]


def _fast_ones(barrier_b, barrier_c, energy_b, energy_c, temperature):
    """The four rate constants: the two ways forward, and the two ways back."""
    eyring = _barriers.eyring_constant
    return (
        eyring(barrier_b, temperature),
        eyring(barrier_c, temperature),
        eyring(barrier_b - energy_b, temperature),
        eyring(barrier_c - energy_c, temperature),
    )


def _counts(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """Each of the four rate constants times the time, as plain numbers."""
    rates = _fast_ones(barrier_b, barrier_c, energy_b, energy_c, temperature)
    return tuple(_count(k * time) for k in rates)


def _steps_for(counts):
    """The steps of the raw run: four for each life of the fastest rate, and one more."""
    return int(4 * max(counts)) + 1


def _let_both_run(barrier_b, barrier_c, energy_b, energy_c, temperature, time, halves=1):
    """Follow a start A that turns to B and to C, each way able to go back, in steps of time.

    `barrier_b` and `barrier_c` are the free energies at the top of each way, and `energy_b` and
    `energy_c` the free energies of B and C, all from A. The way back from B climbs
    `barrier_b - energy_b`. Rate constants are those of `barriers` (Eyring), per molecule. Each
    step is a quarter of the life of the fastest rate (`halves` makes them shorter). The answer is
    the amount of B over the amount of C after `time`.
    """
    counts = _counts(barrier_b, barrier_c, energy_b, energy_c, temperature, time)
    forward_b, forward_c, back_b, back_c = counts
    steps = halves * _steps_for(counts)

    # A loses to B and to C and gains what comes back; B and C gain from A
    # and lose what goes back. Time is counted in units of `time`.
    flows = [
        [(0, -(forward_b + forward_c)), (1, back_b), (2, back_c)],
        [(0, forward_b), (1, -back_b)],
        [(0, forward_c), (2, -back_c)],
    ]

    # All of the start is A.
    _, b, c = _run(flows, [exact(1), exact(0), exact(0)], steps, exact(1) / steps)
    if not (b > 0 and c > 0):
        raise ChemError(
            "the time is too short: under 1e-18 of the start has reached B or C, "
            "which the raw run cannot count; take a longer time"
        )
    return b / c


def _bigger(first, second):
    """The larger of two rates, compared by their middles, for rates that may be equal."""
    return first if _simulation.middle(first) >= _simulation.middle(second) else second


def _smallest(rates):
    """The smallest of some rates, compared by their middles."""
    return min(rates, key=_simulation.middle)


def _sensible(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """The temperature and time are above zero, and each way up and each way back is a climb."""
    return (
        temperature > 0 * temperature
        and time > 0 * time
        and barrier_b > 0 * barrier_b
        and barrier_c > 0 * barrier_c
        and barrier_b > energy_b
        and barrier_c > energy_c
    )


def kinetic_lasts(barrier_b, barrier_c, energy_b, energy_c, temperature):
    """How long kinetic control lasts: a twenty-fifth of the life of the faster way back.

    After that the products start to return, and the ratio drifts towards the one of their energies.
    """
    _above_zero("the temperature", temperature)
    _above_zero("the barrier to B", barrier_b)
    _above_zero("the barrier to C", barrier_c)
    _above_zero("the way back from B", barrier_b - energy_b)
    _above_zero("the way back from C", barrier_c - energy_c)
    *_, back_b, back_c = _fast_ones(barrier_b, barrier_c, energy_b, energy_c, temperature)

    # The life of a rate constant k is 1 / k.
    return 1 / (25 * _bigger(back_b, back_c))


def settles_after(barrier_b, barrier_c, energy_b, energy_c, temperature):
    """When the ratio of thermodynamic control is reached: twenty lives of the slowest rate.

    Of the four rates, two lead out of A and two lead back to it.
    """
    _above_zero("the temperature", temperature)
    _above_zero("the barrier to B", barrier_b)
    _above_zero("the barrier to C", barrier_c)
    _above_zero("the way back from B", barrier_b - energy_b)
    _above_zero("the way back from C", barrier_c - energy_c)
    rates = _fast_ones(barrier_b, barrier_c, energy_b, energy_c, temperature)
    return 20 / _smallest(rates)


def _before_they_turn_back(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """Time is above zero, under a twenty-fifth of the life of the faster way back, at least a
    millionth of the start has gone to each product, and the raw run takes at most 20,000 steps.

    Each way back must be a climb. Shorter times, which the raw run cannot count, and cases that
    need more steps than that were never compared.
    """
    if not _sensible(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
        return False
    if time > kinetic_lasts(barrier_b, barrier_c, energy_b, energy_c, temperature):
        return False
    counts = _counts(barrier_b, barrier_c, energy_b, energy_c, temperature, time)

    # Enough has gone each way forward for the raw run to count it.
    return min(counts[:2]) >= _RESOLVED and _steps_for(counts) <= _MOST_STEPS


def _after_they_settle(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """Time is above zero, over twenty lives of the slowest of the four rates, and the raw run
    takes at most 20,000 steps.

    Each way back must be a climb. Cases that need more steps than that were never compared.
    """
    if not _sensible(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
        return False
    if time < settles_after(barrier_b, barrier_c, energy_b, energy_c, temperature):
        return False
    counts = _counts(barrier_b, barrier_c, energy_b, energy_c, temperature, time)
    return _steps_for(counts) <= _MOST_STEPS


# Units, and room temperature, 25 degrees Celsius.
_KJ, _K = quantity("1 kJ/mol"), quantity("1 K")
_ROOM = quantity("298.15 K")


@reduction(
    of=_let_both_run,
    tried=[
        (70 * _KJ, 72 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM, quantity("0.056 s")),
        (70 * _KJ, 72 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM, quantity("0.001 s")),
        (60 * _KJ, 58 * _KJ, -2 * _KJ, 3 * _KJ, 273 * _K, quantity("0.000232 s")),
        (75 * _KJ, 75 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM, quantity("0.44 s")),
        (50 * _KJ, 60 * _KJ, -10 * _KJ, -5 * _KJ, _ROOM, quantity("0.000208 s")),
    ],
    within=exact("0.05"),
    when=_before_they_turn_back,
)
def kinetic_ratio(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """The ratio of B to C is exp(gap / RT) for the gap between the tops of their barriers.

    Two ways from one start run side by side, and each takes molecules at its own rate constant.
    This holds only while few molecules have come back, which is under a twenty-fifth of the life
    of the faster way back. At that edge the formula is 2 to 4.2% off over the cases tried, so
    `within` is 5%. The steps are a quarter of the fastest life, and the answer stays the same to
    1e-5 when they are halved (the bounds do not cover the steps). The energies of the products
    do not matter in this range. The raw run is refused above 20,000 steps, so rates over
    about 5,000 times apart are not checked.
    """
    return ratio_from_gap(barrier_c - barrier_b, temperature)


@reduction(
    of=_let_both_run,
    tried=[
        (60 * _KJ, 58 * _KJ, -2 * _KJ, 3 * _KJ, 273 * _K, quantity("2.6 s")),
        (75 * _KJ, 75 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM, quantity("1120 s")),
    ],
    within=exact("0.0001"),
    when=_after_they_settle,
)
def thermodynamic_ratio(barrier_b, barrier_c, energy_b, energy_c, temperature, time):
    """The ratio of B to C is exp(-gap / RT) for the gap between their free energies.

    Every way back is open, so the products trade through the start until each is as likely to
    go as to come. This holds once the time is over twenty lives of the slowest of the four rate
    constants. The barriers of the ways forward do not matter in this range. The raw run is
    refused above 20,000 steps, so rates over about 250 times apart are not checked.
    """
    return ratio_from_gap(energy_c - energy_b, temperature)


def _swap_rates(first_barrier, second_barrier, difference, swap_barrier, temperature):
    """Rate constants of the two reactions, and of the swap there and back."""
    eyring = _barriers.eyring_constant
    return (
        eyring(first_barrier, temperature),
        eyring(second_barrier, temperature),
        eyring(swap_barrier, temperature),
        eyring(swap_barrier - difference, temperature),
    )


def _swap_plan(first_barrier, second_barrier, difference, swap_barrier, temperature):
    """The four rates in units of the fastest, how long the run lasts in those, and its steps."""
    # Each rate over the fastest, so that the fastest is 1.
    rates = _swap_rates(first_barrier, second_barrier, difference, swap_barrier, temperature)
    fastest = max(_simulation.middle(r) for r in rates)
    kf, kg, to_g, to_f = (_simulation.middle(r / fastest).value for r in rates)
    in_g = to_g / (to_g + to_f)  # the share of G once the forms have settled

    # The rate of reaction of the settled mixture. Ten lives of it leave a
    # share of about e^-10 of the start, under a ten-thousandth.
    pace = kf * (1 - in_g) + kg * in_g
    lasts = 10 / pace
    return kf, kg, to_g, to_f, lasts, int(lasts) + 1


def _let_two_forms_swap(
    first_barrier, second_barrier, difference, swap_barrier, share, temperature
):
    """Follow forms F and G that swap, and each turn to its own product, until all has reacted.

    G lies `difference` above F. F climbs `first_barrier` to make P, and G climbs
    `second_barrier` to make Q, each measured from its own form. The swap climbs `swap_barrier`
    from F, and so `swap_barrier - difference` from G. `share` of the start is F. Rates are those
    of `barriers`. Each step is the life of the fastest rate, and the run lasts 10 lives of
    the reaction at the pace that the forms would settle to. The answer is Q over P.
    """
    kf, kg, to_g, to_f, lasts, steps = _swap_plan(
        first_barrier, second_barrier, difference, swap_barrier, temperature
    )

    # F and G swap with each other, and each feeds its own product: P from
    # F, and Q from G.
    flows = [
        [(0, -(kf + to_g)), (1, to_f)],
        [(0, to_g), (1, -(kg + to_f))],
        [(0, kf)],
        [(1, kg)],
    ]
    start = [exact(share), exact(1) - exact(share), exact(0), exact(0)]
    *_, p, q = _run(flows, start, steps, lasts / steps)
    return q / p


def _swap_fast(first_barrier, second_barrier, difference, swap_barrier, share, temperature):
    """The temperature is above zero, each form swaps out 100 times as fast as it reacts, and the
    raw run takes at most 20,000 steps.

    The swap must climb from each form, and `share` is from 0 to 1. Cases that need more steps than
    that were never compared.
    """
    if not (temperature > 0 * temperature and first_barrier > 0 * first_barrier):
        return False
    if not (second_barrier > 0 * second_barrier and 0 <= share <= 1):
        return False
    if not (swap_barrier > 0 * swap_barrier and swap_barrier > difference):
        return False
    kf, kg, to_g, to_f = _swap_rates(
        first_barrier, second_barrier, difference, swap_barrier, temperature
    )

    # Each form swaps out at least 100 times as fast as it reacts.
    middle = _simulation.middle
    if not (middle(to_g) >= 100 * middle(kf) and middle(to_f) >= 100 * middle(kg)):
        return False
    *_, steps = _swap_plan(first_barrier, second_barrier, difference, swap_barrier, temperature)
    return steps <= _MOST_STEPS


@reduction(
    of=_let_two_forms_swap,
    tried=[
        (60 * _KJ, 60 * _KJ, 4 * _KJ, 48 * _KJ, exact("0.5"), _ROOM),
        (60 * _KJ, 60 * _KJ, 4 * _KJ, 48 * _KJ, exact("0.99"), _ROOM),
        (60 * _KJ, 60 * _KJ, 4 * _KJ, 48 * _KJ, exact("0.01"), _ROOM),
        (60 * _KJ, 55 * _KJ, 3 * _KJ, 43 * _KJ, exact("0.9"), _ROOM),
        (60 * _KJ, 70 * _KJ, -2 * _KJ, 43 * _KJ, exact("0.1"), 330 * _K),
    ],
    within=exact("0.02"),
    when=_swap_fast,
)
def curtin_hammett_ratio(
    first_barrier, second_barrier, difference, swap_barrier, share, temperature
):
    """The ratio of Q to P is exp(-gap / RT), the gap between the tops of the two reactions.

    The tops are measured from one zero: the top for P is `first_barrier` above F, and the top for
    Q is `difference + second_barrier` above F. It does not depend on `share`, the amount of each
    form at the start, nor on the swap, if each form swaps out at least 100 times as fast as it
    reacts. At that edge it is 1% off (the largest of eight cases), so `within` is 2%. The steps of
    the raw run are the life of the fastest rate, and the answer is the same to 1e-12 when they
    are halved or quartered. The run is refused above 20,000 steps, so forms more than about
    8 kJ/mol apart at the edge are not checked: the formula is not claimed there.
    """
    return ratio_from_gap(first_barrier - difference - second_barrier, temperature)


def _above_zero_kelvin(observed, gap, temperature):
    """The temperature is above zero."""
    return temperature > 0 * temperature


@law(
    when=_above_zero_kelvin,
    source=(
        "Wikipedia, Thermodynamic and kinetic reaction control, "
        "https://en.wikipedia.org/wiki/Thermodynamic_versus_kinetic_reaction_control, "
        "read on 2026-12-20; Eyring, J. Chem. Phys. 3:107 (1935), doi:10.1063/1.1749604, "
        "the activated complex"
    ),
    source=(
        "Wikipedia, Thermodynamic and kinetic reaction control, "
        "https://en.wikipedia.org/wiki/Thermodynamic_versus_kinetic_reaction_control, "
        "read on 2026-12-20; Eyring, J. Chem. Phys. 3:107 (1935), doi:10.1063/1.1749604, "
        "the activated complex"
    ),
)
def product_ratio(observed, gap, temperature):
    """The ratio of two products is exp(gap / RT), for the gap that decides between them.

    Approximate: to 10%. Under kinetic control the gap is between the tops of the two barriers, and
    the product with the lower one is the numerator. Under thermodynamic control it is between
    the free energies of the products. The tolerance is the uncertainty of the least certain
    measured ratio below: 2 sigma, adding the relative 2 sigma errors of its two rates, is 6% to
    10% (9.7% at 334 K), so no sharper test would mean anything. A gap doubled, or a gap of
    nothing, fails it. The comparison is made from the middle of `observed`, as the bounds of a
    measured ratio are wide.
    """
    expected = ratio_from_gap(gap, temperature)

    # Within 10% of what the gap gives.
    return abs(_simulation.middle(observed) - expected) < expected / 10


@theorem
def a_gap_of_one_kilojoule_gives_one_and_a_half_and_the_ratio_follows_the_sign_and_size():
    """RT is 2.48 kJ/mol at room temperature, so 1 kJ/mol is a ratio of 1.5, and 10 is 5.7."""
    # The gap that gives a ratio of 10, and the ratios for 1 kJ/mol either
    # way, which must multiply to 1.
    ten = gap_from_ratio(10, _ROOM)
    return (
        exact("1.49") < ratio_from_gap(_KJ, _ROOM) < exact("1.50")
        and agrees(ratio_from_gap(-_KJ, _ROOM) * ratio_from_gap(_KJ, _ROOM), exact(1))
        and quantity("5.70 kJ/mol") < ten < quantity("5.72 kJ/mol")
        and not product_ratio.applies(exact(2), _KJ, 0 * _K)
        and not product_ratio.applies(exact(2), _KJ, -300 * _K)
    )


# Two made-up cases, as barriers to B and C, energies of B and C, and the
# temperature. In the first B has the lower barrier; in the second they tie.
_EARLY = (70 * _KJ, 72 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM)
_EQUAL = (75 * _KJ, 75 * _KJ, -4 * _KJ, -8 * _KJ, _ROOM)


@theorem
def the_product_that_forms_first_is_not_the_one_that_lasts():
    """With B made faster and C more stable, B leads at first and C at last, by the raw steps.

    Barriers of 75 kJ/mol each, and B 4 and C 8 kJ/mol under A, at 298 K: the barriers are
    alike, so B and C are made alike, and only the energies decide at last (0.2 of B to C).
    Each formula is tried outside its own range, where it is far off, and is refused there.
    """
    # Early, the raw ratio is near what the barriers say. Late, it is far
    # from it, and each formula is refused where the other holds.
    early, late = quantity("0.01 s"), quantity("1200 s")
    return (
        kinetic_ratio.applies(*_EARLY, quantity("0.05 s"))
        and thermodynamic_ratio.applies(*_EQUAL, late)
        and not kinetic_ratio.applies(*_EQUAL, late)
        and not thermodynamic_ratio.applies(*_EARLY, early)
        and kinetic_ratio.gap(*_EARLY, early) < exact("0.05")
        and kinetic_ratio.gap(*_EQUAL, late) > 3
        and ratio_from_gap(_EARLY[1] - _EARLY[0], _ROOM) > 1 > ratio_from_gap(-4 * _KJ, _ROOM)
    )


@theorem
def kinetic_control_lasts_under_half_a_second_here_and_settling_takes_two_thousand_times_longer():
    """For barriers of 75 kJ/mol and products 4 and 8 kJ/mol down: 0.45 s, and 1,120 s.

    Control by barriers lasts until a twenty-fifth of the life of the faster way back, and the
    ratio of energies is there after twenty lives of the slowest rate. The first window ends at the
    time where the raw ratio is 2.4% off, and the formula is refused just past it.
    """
    lasts, settles = kinetic_lasts(*_EQUAL), settles_after(*_EQUAL)

    # Each formula holds just inside its edge, and is refused just outside.
    return (
        quantity("0.44 s") < lasts < quantity("0.45 s")
        and quantity("1110 s") < settles < quantity("1130 s")
        and settles > 1000 * lasts
        and kinetic_ratio.applies(*_EQUAL, lasts * exact("0.99"))
        and not kinetic_ratio.applies(*_EQUAL, lasts * exact("1.02"))
        and thermodynamic_ratio.applies(*_EQUAL, settles * exact("1.01"))
        and not thermodynamic_ratio.applies(*_EQUAL, settles * exact("0.98"))
    )


# A made-up case of two forms: each barrier, how far G is above F, and the
# barrier of the swap.
_SWAPS = (60 * _KJ, 60 * _KJ, 4 * _KJ, 48 * _KJ)


@theorem
def forms_that_swap_fast_give_the_same_products_from_any_start_and_slow_ones_do_not():
    """Curtin and Hammett: products follow the tops of the two barriers, not the start.

    F and G lie 4 kJ/mol apart and each reacts over 60 kJ/mol from its own level. The swap is over
    48 kJ/mol, which is fast enough, and then starting with 1% or 99% of F gives the same ratio of
    Q to P (0.2), by the raw steps. A swap over 80 kJ/mol is slower than either reaction, and then
    the ratio is that of the start: it is refused, and the raw ratios are far apart.
    """
    # Starts with 1% and 99% of F, and the same forms with a slow swap.
    cold, warm = exact("0.01"), exact("0.99")
    slow = (*_SWAPS[:3], 80 * _KJ)
    ends = [_let_two_forms_swap(*_SWAPS, share, _ROOM) for share in (cold, warm)]
    apart = [_let_two_forms_swap(*slow, share, _ROOM) for share in (cold, warm)]
    return (
        curtin_hammett_ratio.applies(*_SWAPS, cold, _ROOM)
        and not curtin_hammett_ratio.applies(*slow, cold, _ROOM)
        and not curtin_hammett_ratio.applies(*_SWAPS, exact(2), _ROOM)
        and not curtin_hammett_ratio.applies(*_SWAPS, cold, -300 * _K)
        and abs(ends[0] / ends[1] - 1) < exact("0.05")
        and curtin_hammett_ratio.gap(*slow, cold, _ROOM) > exact("0.9")
        and apart[0] / apart[1] > 20
    )


# Hydrogen bromide on 1,3-butadiene, drawn by arrows. A proton takes one end of the diene, which
# leaves a cation. Its charge is shared by two carbons, so it can be drawn at either, and a
# bromide can take either: the one next to the new hydrogen (the 1,2 product), or the far one (the
# 1,4 product).
_proton, _bromide = ion(H, 1), ion(Br, -1)

# Butadiene, CH2=CH-CH=CH2, and a methyl group, CH3.
_butadiene = molecule(C(H * 2) - double - C(H) - C(H) - double - C(H * 2))
_METHYL = C(H * 3)

# The proton takes the pair of a double bond, and bonds to one of its two
# carbons. The other is left with the charge.
_hydrogen, _first, _second = site(H, charge=1), site(C), site(C)
_protonate = mechanism(
    (_hydrogen, _first - double - _second), arrow(_first - _second, _first - _hydrogen)
)

# Bromide gives a pair to a carbon with a charge, and bonds to it.
_bromine, _charged = site(Br, charge=-1), site(C, charge=1)
_add_to_charge = mechanism((_bromine, _charged), arrow(_bromine, _bromine - _charged))

# The cation with its charge beside the double bond, the one with its charge
# at the end, and the two adducts: 3-bromobut-1-ene and 1-bromobut-2-ene.
_conjugated = ion(_METHYL - C(H, charge=1) - C(H) - double - C(H * 2))
_end = ion(C(H * 2, charge=1) - C(H * 2) - C(H) - double - C(H * 2))
_adduct_12 = molecule(_METHYL - C(H, Br) - C(H) - double - C(H * 2))
_adduct_14 = molecule(Br - C(H * 2) - C(H) - double - C(H) - _METHYL)


def _made(found):
    """What each reaction in a list made, as lists of species."""
    return [list(r.products.amounts) for r in found]


@theorem
def the_arrows_give_both_adducts_from_one_cation_and_a_proton_at_the_other_end_gives_a_worse_one():
    """A proton can take either end of the diene, and bromide can take either end of the cation.

    The arrows alone make these: two cations, and from the better one exactly two adducts, as its
    charge can be drawn at either of two carbons: 3-bromobut-1-ene (1,2) and 1-bromobut-2-ene
    (1,4, without its cis or trans side). They say what is possible and not what happens. The
    better cation has its charge beside a double bond, so the charge is shared over three carbons,
    which Huckel's levels count: the two carbons that bromide may take get the same share of a
    bond to the middle one (0.71 of a double bond, equal to 1e-6 here), and sharing gains energy
    that a lone charge does not have.
    """
    cations = _made(_protonate(_proton, _butadiene))
    adducts = _made(_add_to_charge(_bromide, _conjugated))

    # The charge is shared over three carbons in a row, with 2 electrons.
    chain, electrons = _conjugation.chain(3), 2
    levels = _conjugation.chain_levels(3)
    return (
        sorted(map(len, cations)) == [1, 1]
        and [_conjugated] in cations
        and [_end] in cations
        and len(adducts) == 2
        and [_adduct_12] in adducts
        and [_adduct_14] in adducts
        and abs(
            _conjugation.bond_order(chain, electrons, 0, 1)
            - _conjugation.bond_order(chain, electrons, 1, 2)
        )
        < exact("1e-6")
        and _conjugation.shared_energy(levels, electrons) > 0
    )


# Hydrogen bromide on 1,3-butadiene, OpenStax, Organic Chemistry (McMurry), section 14.3,
# https://openstax.org/books/organic-chemistry/pages/14-3-kinetic-versus-thermodynamic-control-of-reactions
# (opened): "addition of HBr to 1,3-butadiene at 0 C yields a 71 : 29 mixture of 1,2 and 1,4
# adducts" and "the same reaction carried out at 40 C yields a 15 : 85 mixture"; at 40 C "the
# addition process [becomes] reversible", and heating the 0 C mixture to 40 C in HBr slowly moves it
# from 71 : 29 to 15 : 85. The page gives whole percentages and no error, so one unit in the
# last digit is assumed. The temperatures are taken as exact.
_cold_12, _cold_14 = (
    measured("71(1)", "openstax-organic-chemistry"),
    measured("29(1)", "openstax-organic-chemistry"),
)
_warm_12, _warm_14 = (
    measured("15(1)", "openstax-organic-chemistry"),
    measured("85(1)", "openstax-organic-chemistry"),
)

# 0 C and 40 C, in kelvin.
_ICE, _WARM = quantity("273.15 K"), quantity("313.15 K")


@theorem
def hydrogen_bromide_on_butadiene_leads_by_two_kilojoules_cold_and_trails_by_four_and_a_half_warm():
    """71 : 29 at 0 C is a barrier gap of 2.0 kJ/mol, and 15 : 85 at 40 C an energy gap of 4.5.

    The 1,2 adduct is made faster, by a barrier lower by 2.0 kJ/mol (the bounds give plus or
    minus 0.5), but it is the less stable one, by 4.5 kJ/mol (plus or minus 1.1), so the order of
    the two reverses. Each gap is read from its ratio with the formula, so this does not test the
    formula. It shows how small the gaps are: 2 kJ/mol is under the 2.5 of RT, and to tell such
    a ratio apart the energies must be known to 1 kJ/mol. The bounds are those of whole
    percentages, and they are wide.
    """
    # Cold, 1,2 leads, so its barrier is lower. Warm, 1,4 leads, so it is the
    # more stable.
    barrier_gap = gap_from_ratio(_cold_12 / _cold_14, _ICE)
    energy_gap = gap_from_ratio(_warm_14 / _warm_12, _WARM)
    return (
        quantity("1.5 kJ/mol") < barrier_gap < quantity("2.6 kJ/mol")
        and quantity("3.3 kJ/mol") < energy_gap < quantity("5.7 kJ/mol")
        and barrier_gap < energy_gap
    )


@theorem
def raw_steps_with_those_gaps_make_71_to_29_early_and_15_to_85_late_and_say_how_long_each_lasts():
    """With a barrier of 70 kJ/mol assumed, the raw run is 71 : 29 at 0 C and 15 : 85 at 40 C.

    Only the two gaps are measured (see above). The barrier of 70 kJ/mol and the energies of the
    adducts (-0.5 and -5 kJ/mol from the cation) are assumed, not measured, and so are the times
    set by them: they scale as exp(barrier / RT). The barrier gap is also taken to be the same at
    0 C and at 40 C, which assumes that it has no entropy in it. What does not depend on the
    assumed barrier: the ratio of the settling time to the time that the first ratio lasts,
    which is about 5,000 at 40 C (4 ms and 22 s here). The run gives back 71 : 29 and 15 : 85
    by construction, because its gaps were read from those ratios with the same formula. What
    is tested is that the raw steps and the formula agree at these gaps (to 5% and 2%), and that
    the two windows exist. Reading the gaps from the middle of the bounds, a lead for 1,2 of
    71 : 29 shows at 0 C within the window, and at 40 C the same window gives 68 : 32, not yet
    15 : 85.
    """
    barrier_gap = gap_from_ratio(_simulation.middle(_cold_12 / _cold_14), _ICE)
    energy_gap = gap_from_ratio(_simulation.middle(_warm_14 / _warm_12), _WARM)

    # B is the 1,2 adduct, and C the 1,4. The barrier of 70 kJ/mol and the
    # energy of -5 kJ/mol are assumed; only the two gaps come from the ratios.
    way = (70 * _KJ, 70 * _KJ + barrier_gap, -5 * _KJ + energy_gap, -5 * _KJ)
    cold, warm = (*way, _ICE), (*way, _WARM)

    # Run cold for half the time that kinetic control lasts, and warm until
    # just after the products have settled.
    window = kinetic_lasts(*cold) / 2
    settled = settles_after(*warm) * exact("1.01")
    first = _let_both_run(*cold, window)
    last = _let_both_run(*warm, settled)
    return (
        kinetic_ratio.applies(*cold, window)
        and thermodynamic_ratio.applies(*warm, settled)
        and abs(first - exact(71) / 29) < exact("0.05") * first
        and abs(last - exact(15) / 85) < exact("0.02") * last
        and exact("2.1") < ratio_from_gap(barrier_gap, _WARM) < exact("2.3")
        and settles_after(*warm) > 4000 * kinetic_lasts(*warm)
    )


# Chlorine atoms on propane, Fojcik, Mierzwa, Latajka and Sarzynski, Molecules 30 (2025) 4406,
# Table 1, https://pmc.ncbi.nlm.nih.gov/articles/PMC12654972/ (opened): rate constants of the
# primary and secondary sites, as relative rates (each over a reference reaction, with 2 sigma):
# primary 1.09 +- 0.03, 1.06 +- 0.06, 0.98 +- 0.03 and secondary 1.32 +- 0.04, 1.23 +- 0.05,
# 1.13 +- 0.05, at 298, 334 and 387 K. The table says these errors are 2 sigma, so the standard
# uncertainty is half of each (1.090(15) and so on), and the bound is three of those.
# The paper says the rate falls as the temperature rises and that there is no classical barrier, so
# the gap here is one of free energy between the tops, not an activation energy.
# The paper's absolute values at 298 K, 6.14e-11 and 7.43e-11 cm^3/molecule/s, give 45% at the
# primary site, which it gives too. Each is a channel (six primary hydrogens, two secondary). The
# temperatures are taken as exact. The gap is set from 298 K alone; the other two were not used.
# The hottest of the three temperatures, used again below.
_HOT = quantity("387 K")
# Fojcik et al., Molecules 30, 4406 (2025), Table 1,
# https://pmc.ncbi.nlm.nih.gov/articles/PMC12654972/
_propane = {
    quantity("298 K"): (measured("1.090(15)", "fojcik-2025"), measured("1.320(20)", "fojcik-2025")),
    quantity("334 K"): (measured("1.060(30)", "fojcik-2025"), measured("1.230(25)", "fojcik-2025")),
    quantity("387 K"): (measured("0.980(15)", "fojcik-2025"), measured("1.130(25)", "fojcik-2025")),
}


@theorem
def chlorine_atoms_pick_the_secondary_site_of_propane_by_half_a_kilojoule_at_three_temperatures():
    """The gap from 298 K gives the ratio at 334 K and 387 K to 2% and 0.5%, and not if wrong.

    This gap is between the two sites as wholes, with the six hydrogens of one and the two of the
    other counted in it. For one hydrogen against one, three times as many are taken from the
    secondary site, and the gap is 3.2 kJ/mol, as `radical_chains` finds from another source. That
    one is not the same at 387 K, where it is 4.0, since the count adds RT ln 3.
    Secondary over primary is 1.21 at 298 K, a gap of 0.47 kJ/mol. With that one gap, assumed the
    same at the others, the formula gives 1.19 and 1.16, and the measured ratios are 1.16 and 1.15.
    A gap of twice that, of nothing, or of the other sign is refused. The measured ratios are 6%
    to 10% wide (2 sigma), and from 298 K to 387 K the formula changes the ratio by 4.3%, so the
    three temperatures cannot tell a gap in energy from one that does not move with temperature,
    and nothing here says whether the entropy of the two sites differs. The test is not circular
    (the gap is from 298 K and is held against other temperatures), but it is weak, and the
    three come from one paper. The bound on each rate is that of its table value; the paper's
    other rates, of the reference, are common to both.
    """
    # Secondary over primary at each temperature, and the gap from 298 K.
    ratio = {t: _simulation.middle(s / p) for t, (p, s) in _propane.items()}
    base = quantity("298 K")
    gap = gap_from_ratio(ratio[base], base)
    others = [t for t in ratio if t != base]

    # The gap holds at the others, and wrong gaps do not. Last, per hydrogen:
    # three times the ratio, as the primary site has six and the other two.
    return (
        quantity("0.4 kJ/mol") < gap < quantity("0.55 kJ/mol")
        and all(product_ratio(ratio[t], gap, t) for t in others)
        and not any(product_ratio(ratio[t], 2 * gap, t) for t in others)
        and not any(product_ratio(ratio[t], 0 * gap, t) for t in others)
        and not any(product_ratio(ratio[t], -gap, t) for t in others)
        and quantity("3.1 kJ/mol") < gap_from_ratio(3 * ratio[base], base) < quantity("3.3 kJ/mol")
        and quantity("3.9 kJ/mol") < gap_from_ratio(3 * ratio[_HOT], _HOT) < quantity("4.1 kJ/mol")
    )


@theorem
def an_energy_error_of_six_kilojoules_is_a_factor_of_ten_and_hides_the_butadiene_leader():
    """At 298 K the ratio moves 10-fold for each 5.7 kJ/mol, so computed energies rarely decide.

    A gap of 1 kcal/mol (4.184 kJ/mol, one kilocalorie as chemists define it) in the energy of
    either barrier moves a ratio by 5.4, far more than the 2.4 that hydrogen bromide gives
    between its two adducts at 0 C (a gap of 2.0 kJ/mol): an error that size cannot even say which
    adduct is first. Each 1 kJ/mol of error is a factor of 1.5. And a ratio is refused for a
    temperature that is not above zero, so a confused unit does not give a plausible one.
    """
    # One kilocalorie per mole, and the barrier gap of the butadiene case.
    kcal = quantity("4.184 kJ/mol")
    cold = gap_from_ratio(_simulation.middle(_cold_12 / _cold_14), _ICE)

    # A temperature of zero must be refused.
    try:
        ratio_from_gap(kcal, 0 * _K)
        refused = False
    except ChemError:
        refused = True
    return (
        exact("5.40") < ratio_from_gap(kcal, _ROOM) < exact("5.42")
        and ratio_from_gap(kcal, _ICE) > ratio_from_gap(cold, _ICE)
        and abs(gap_from_ratio(exact(10), _ROOM) - quantity("5.7 kJ/mol")) < quantity("0.02 kJ/mol")
        and refused
    )
