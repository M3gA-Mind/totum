"""Catalysts change how fast a reaction goes, and never where it ends.

A catalyst is on both sides of its reaction, so it balances as before, and it lowers the barrier
both ways, so the equilibrium stays. This program holds the formula of Michaelis and Menten for an
enzyme against all its steps followed in time, and the isotherm of Langmuir for a surface against
molecules landing and leaving by chance. It also compares measured enzymes with how fast molecules
can meet in water. The dimensionless Brusselator model has a periodic orbit at A = 1 and
B = 11/5, and a supercritical Hopf bifurcation at A = 1 and B = 2. Measured yeast
triosephosphate isomerase
is not shown to be a perfect enzyme: the numbers behind that claim do not settle it.
"""

from math import lcm as _lcm

use("sources")

# The gas constant and Avogadro's number; Arrhenius,
# Stokes and Einstein, and steps in time.
_R = use("constants").gas_constant
_avogadro = use("constants").avogadro
_counting = use("counting")
_kinetics = use("kinetics")
_diffusion = use("diffusion")
_simulation = use("simulation")

# One per second, to take the unit off a rate, and no concentration at all.
_per_second = quantity("1 s^-1")
_none = quantity("0 mol/L")


@law(
    always=(
        "A catalyst on both sides in equal amounts adds the same atoms and charge to each side, "
        "so it cannot change whether the reaction balances."
    ),
    source="OpenStax Chemistry 2e, §12.7, Catalysis (a catalyst is not consumed)",
    source="OpenStax Chemistry 2e, §12.7, Catalysis (a catalyst is not consumed)",
)
def catalyst_keeps_the_balance(plain, catalysed, catalyst):
    """A catalyst stands on both sides in the same amount, so the reaction balances as before.

    The catalyst comes out as it went in. A reaction that used some up would not be catalysed.
    """
    # As much on each side, more than none, and
    # balanced exactly when the plain one is.
    return (
        amount(catalyst, catalysed.reactants) == amount(catalyst, catalysed.products)
        and amount(catalyst, catalysed.reactants) > 0
        and balanced(plain) == balanced(catalysed)
    )


def rate_constant(prefactor, barrier, temperature):
    """How fast one molecule crosses a barrier of this height per mole (Arrhenius)."""
    # The share of molecules with the energy to cross falls as exp(-E / RT).
    return prefactor * exp(-barrier / (_R * temperature))


def _four_rate_constants(forward, back, forward_catalysed, back_catalysed):
    """All four rate constants are above zero."""
    return all(x > 0 * x for x in (forward, back, forward_catalysed, back_catalysed))


@law(
    when=_four_rate_constants,
    source=(
        "OpenStax Chemistry 2e, §13.3, Shifting Equilibria: Le Châtelier's Principle "
        "(effect of a catalyst)"
    ),
    source=(
        "OpenStax Chemistry 2e, §13.3, Shifting Equilibria: Le Châtelier's Principle "
        "(effect of a catalyst)"
    ),
)
def catalyst_leaves_equilibrium(forward, back, forward_catalysed, back_catalysed):
    """The ratio of the two rate constants is the same with the catalyst as without it.

    The equilibrium constant is that ratio. A catalyst only lowers the pass between the two
    valleys, so it speeds up both ways by one factor and leaves the valleys where they were.
    """
    return agrees(forward_catalysed / back_catalysed, forward / back)


def _two_states(forward, back, duration):
    """Follow a substance that turns into another and back, in small steps, until it settles."""
    # All of it starts as the first substance,
    # and the time is cut into 160 steps.
    one = quantity("1 mol/L")
    steps = 160
    start = (one, quantity("0 mol/L"))

    def rule(state):
        """How fast each amount changes: the
        net flow from the first to the second.
        """
        here, there = state
        flow = forward * here - back * there
        return (-flow, flow)

    # The second over the first at the end; at rest, that is forward over back.
    end = _simulation.follow(rule, start, duration / steps, steps)[-1]
    return end[1] / end[0]


def michaelis_constant(binds, unbinds, turns_over):
    """The substrate concentration at which an enzyme works at half its top speed."""
    return (unbinds + turns_over) / binds


def top_speed(enzyme, turns_over):
    """The rate when every enzyme molecule is busy."""
    return turns_over * enzyme


def saturation(substrate, enzyme, turns_over, michaelis):
    """The Michaelis-Menten rate for nonnegative substrate, enzyme, and turnover, and Km > 0.

    The rate tends to the top speed as substrate increases. It rises strictly when the enzyme
    concentration and turnover are both positive, and is zero when either is zero.
    """
    return top_speed(enzyme, turns_over) * substrate / (michaelis + substrate)


# Let x = [S]/Km, i = [I]/Ki and j = [I]/Ki' for the free and substrate-bound
# enzyme respectively. Fractions f and b count active free and active bound
# enzyme. Inactive complexes then take fractions i f and j b. The relative
# turnover v/Vmax equals b. The same two-state balance gives Hill occupancy
# when no inhibitor is present and x = ([L]/K)^n.
# https://www.andrew.cmu.edu/course/03-231/LecF05/Lec19/Lec19.pdf
_BINDING = "Carnegie Mellon 03-231, Biochemistry I, lecture 19 (2005), enzyme inhibition"
_x, _i, _j = unknown("x"), unknown("i"), unknown("j")
_f, _b = unknown("free"), unknown("bound")
_binding = (_x, _i, _j, _f, _b)
_balanced = [_x == 1, _i == 1, _j == 1, _f == 1 / 4, _b == 1 / 4]


def _binding_range(x, i, j, free, bound):
    """Relative activities are nonnegative and both active fractions lie between zero and one."""
    return x >= 0, i >= 0, j >= 0, free >= 0, free <= 1, bound >= 0, bound <= 1


@law(when=_binding_range, over=_binding, source=_BINDING)
def binding_balance(x, i, j, free, bound):
    """At steady state the active bound fraction is the free fraction times relative activity."""
    return bound == free * x


@law(when=_binding_range, over=_binding, source=_BINDING)
def binding_total(x, i, j, free, bound):
    """The free and substrate-bound fractions, including their inhibited forms, sum to one."""
    return free * (1 + i) + bound * (1 + j) == 1


@law(when=_binding_range, over=_binding, from_=[binding_balance, binding_total], example=_balanced)
def inhibited_rate(x, i, j, free, bound):
    """For reversible binding, the relative rate is x divided by 1 + i + x(1 + j)."""
    return bound * (1 + i + x * (1 + j)) == x


def _inhibitor_range(x, i, free, bound):
    """Substrate and inhibitor activities are nonnegative and both active fractions lie in [0,
    1].
    """
    return x >= 0, i >= 0, free >= 0, free <= 1, bound >= 0, bound <= 1


@law(
    when=_inhibitor_range,
    over=(_x, _i, _f, _b),
    from_=[(inhibited_rate, (_x, _i, 0, _f, _b))],
    example=[_x == 1, _i == 1, _f == 1 / 3, _b == 1 / 3],
)
def competitive_inhibition(x, i, free, bound):
    """Inhibitor binds only free enzyme. Apparent Km increases by a factor 1 + i."""
    return bound * (1 + i + x) == x


@law(
    when=_inhibitor_range,
    over=(_x, _i, _f, _b),
    from_=[(inhibited_rate, (_x, _i, _i, _f, _b))],
    example=[_x == 1, _i == 1, _f == 1 / 4, _b == 1 / 4],
)
def pure_noncompetitive_inhibition(x, i, free, bound):
    """Equal inhibitor affinities leave Km unchanged and divide the top speed by 1 + i."""
    return bound * (1 + x) * (1 + i) == x


def _population(x, free, bound):
    """Activity is nonnegative and the free and bound fractions lie in [0, 1]."""
    return x >= 0, free >= 0, free <= 1, bound >= 0, bound <= 1


@law(
    when=_population,
    over=(_x, _f, _b),
    from_=[(inhibited_rate, (_x, 0, 0, _f, _b))],
    example=[_x == 1, _f == 1 / 2, _b == 1 / 2],
)
def hill_occupancy(x, free, bound):
    """For two states related by activity x, the occupied share is x/(1+x).

    With all n ligands binding together x = ([L]/K)^n, the Hill equation.
    The n=1 case is the Michaelis-Menten fraction with x = [S]/Km.
    Intermediate states require a different binding model.
    """
    return (1 + x) * bound == x


def hill_activity(ligand, half, count_):
    """Compute ([L]/K)^n from a ligand concentration, its half point and a whole site count."""
    _counting.no_truth_values(count=count_)
    if not isinstance(count_, int) or count_ < 1:
        raise ChemError("the all-or-none model needs a positive whole number of sites")
    if not ligand >= 0 * ligand or not half > 0 * half:
        raise ChemError("give a nonnegative ligand concentration and a positive half point")
    return (ligand / half) ** count_


_rx, _rb = unknown("inverse_x"), unknown("inverse_rate")


def _reciprocals(x, free, bound, inverse_x, inverse_rate):
    """Activity and relative rate are positive with their reciprocals, and the fractions lie in
    [0, 1].
    """
    return (
        *_population(x, free, bound),
        x > 0,
        bound > 0,
        x * inverse_x == 1,
        bound * inverse_rate == 1,
    )


@law(
    when=_reciprocals,
    over=(_x, _f, _b, _rx, _rb),
    from_=[(hill_occupancy, (_x, _f, _b))],
    example=[_x == 1, _f == 1 / 2, _b == 1 / 2, _rx == 1, _rb == 2],
)
def lineweaver_burk(x, free, bound, inverse_x, inverse_rate):
    """For x = [S]/Km and bound = v/Vmax, the reciprocal line is Vmax/v = 1 + Km/[S]."""
    return inverse_rate == 1 + inverse_x


@theorem
def equal_inhibitor_affinities_depress_the_top_speed():
    """At S = Km and I = Ki, the competitive rate is a third and the pure noncompetitive a
    quarter.
    """
    case = (1, 1, 1, 1 / 4, 1 / 4)
    return (
        all(
            item(*case) and not item.applies(-1, *case[1:])
            for item in (binding_balance, binding_total, inhibited_rate)
        )
        and competitive_inhibition(1, 1, 1 / 3, 1 / 3)
        and not competitive_inhibition.applies(1, -1, 1 / 3, 1 / 3)
        and pure_noncompetitive_inhibition(1, 1, 1 / 4, 1 / 4)
        and not pure_noncompetitive_inhibition.applies(1, -1, 1 / 4, 1 / 4)
    )


@theorem
def the_two_state_balance_matches_the_turnover_and_reciprocal_formulas():
    """Twice the half concentration gives two thirds for one site and four fifths for a pair."""
    ligand, half = quantity("2 mol/L"), quantity("1 mol/L")
    enzyme, turns = quantity("1 umol/L"), quantity("3 s^-1")
    bound = saturation(ligand, enzyme, turns, half) / top_speed(enzyme, turns)
    return (
        hill_occupancy(hill_activity(ligand, half, 1), 1 - bound, bound)
        and hill_occupancy(hill_activity(ligand, half, 2), 1 / 5, 4 / 5)
        and lineweaver_burk(2, 1 - bound, bound, 1 / 2, 1 / bound)
        and not hill_occupancy.applies(-1, 0, 0)
        and not lineweaver_burk.applies(0, 1, 0, 0, 0)
    )


# Time is in waiting times and complex is a fraction of the complex at
# the initial substrate. Depletion is the lost share of initial free substrate.
_mm_time = unknown("enzyme_time", role="state", description="Time in units of the waiting time.")
_mm_bound = unknown(
    "enzyme_complex",
    role="state",
    description="Complex divided by its value at initial-substrate saturation.",
)
_mm_depletion = unknown(
    "enzyme_substrate_depletion",
    role="state",
    description="Share of initial free substrate bound or turned into product.",
)
_mm_sink = unknown(
    "enzyme_sink_factor",
    role="state",
    description="Integrating factor for unbinding and turnover of the complex.",
)
_mm_grow = unknown(
    "enzyme_relaxation_factor",
    role="state",
    description="Integrating factor for relaxation at the initial substrate.",
)
_mm_on, _mm_drain, _mm_small, _mm_share = (
    unknown("enzyme_relaxation", description="Initial relaxation rate times the waiting time."),
    unknown(
        "enzyme_drain",
        description="Substrate share turned into product per waiting time at saturation.",
    ),
    unknown("enzyme_smallness", description="Total enzyme divided by initial substrate plus Km."),
    unknown("enzyme_saturation", description="Bound enzyme share at initial-substrate saturation."),
)
_mm_model_parameters = (_mm_on, _mm_drain, _mm_small, _mm_share)
_mm_stop = 5 / 4
_mm_reading_example = [_mm_time == _mm_stop, _mm_grow == 1000, _mm_bound == 1]
_mm_loss = 7 / 2000
_mm_start = [(_mm_time, 0), (_mm_bound, 0), (_mm_depletion, 0), (_mm_sink, 1), (_mm_grow, 1)]
_mm_clock_range = [_mm_time >= 0, _mm_time <= _mm_stop]
_mm_parameter_range = [
    _mm_on >= 6,
    _mm_drain > 0,
    _mm_drain <= 1 / 500,
    _mm_small > 0,
    _mm_small <= 1 / 1000,
    _mm_share > 0,
    _mm_share < 1,
]
_mm_initial_claims = [name == value for name, value in _mm_start]
_mm_model_example = [
    _mm_on == 8,
    _mm_drain == 1 / 1000,
    _mm_small == 1 / 1000,
    _mm_share == 1 / 2,
    *_mm_initial_claims,
]


def _mm_rates(on, drain, small, share, bound, depletion):
    """Mass action after eliminating free enzyme and substrate by conservation.

    Free enzyme is E0 times (1 - share * bound), and free substrate is S0
    times (1 - depletion). Substrate lost from solution is in the complex
    or the product, so depletion rises with the sum of their rates.
    """
    change = on * (1 - bound - depletion * (1 - share * bound))
    return change, small * change + drain * bound


def _mm_motion(on, drain, small, share):
    """Mass action, a clock, and two integrating factors."""
    bound, depletion = _mm_rates(on, drain, small, share, _mm_bound, _mm_depletion)
    return [
        (_mm_time, 1),
        (_mm_bound, bound),
        (_mm_depletion, depletion),
        (_mm_sink, on * (1 - share) * _mm_sink),
        (_mm_grow, on * _mm_grow),
    ]


_mm_factor_rates = _mm_motion(*_mm_model_parameters)[-2:]
_mm_positive_factors = [_mm_sink > 0, _mm_grow > 0]


@theorem
def _mm_factors_stay_positive():
    """The two positive integrating factors keep their sign."""
    return lasts(_mm_factor_rates, always=_mm_positive_factors, example=_mm_model_example)


_mm_conservation = [
    _mm_bound >= 0,
    _mm_bound <= 1,
    _mm_depletion >= 0,
    _mm_depletion <= _mm_small + _mm_drain * _mm_time,
    1 - _mm_share * _mm_bound >= 0,
]


@theorem
def _mm_substrate_stays_near_its_start():
    """Conservation bounds the complex and the depletion from binding and product formation."""
    on, drain, small, share = _mm_model_parameters
    time, bound, depletion, sink, grow = _mm_time, _mm_bound, _mm_depletion, _mm_sink, _mm_grow
    with given(*_mm_parameter_range, example=_mm_model_example):
        return lasts(
            _mm_motion(*_mm_model_parameters),
            always=[1 - depletion > 0, 1 - share * bound > 0],
            never_falls=[
                # The first derivative is binding alone times the sink factor.
                sink * bound >= 0,
                # Depletion less the bound substrate is product, which only rises.
                depletion - small * bound >= 0,
                # The complex cannot overshoot the equilibrium for the initial substrate.
                grow * (1 - bound) >= 0,
                # Product rises at most as fast as it would with that complex.
                drain * time - depletion + small * bound >= 0,
            ],
            throughout=[*_mm_clock_range, *_mm_positive_factors],
            using=[
                (1 - depletion) * (1 - share * bound) >= 0,
                on * sink >= 0,
                bound >= 0,
                depletion >= 0,
                depletion * (1 - share * bound) >= 0,
                bound <= 1,
                share * bound <= share,
                depletion <= small + drain * time,
                drain * time <= 1 / 400,
            ],
            so=_mm_conservation,
            example=_mm_model_example,
        )


_mm_gap_tube = _mm_grow * (_mm_bound + _mm_loss - 1) >= -1


@theorem
def _mm_complex_tracks_the_initial_saturation():
    """Multiplying the complex deficit by the integrating factor gives a Gronwall bound."""
    on, drain, small, share = _mm_model_parameters
    time, bound, depletion, grow = _mm_time, _mm_bound, _mm_depletion, _mm_grow
    with given(on >= 6, drain <= 1 / 500, small <= 1 / 1000, share > 0, example=_mm_model_example):
        return lasts(
            _mm_motion(*_mm_model_parameters),
            always=[],
            never_falls=[_mm_gap_tube],
            throughout=[*_mm_clock_range, *_mm_conservation, grow > 0],
            using=[
                drain * time <= 1 / 400,
                depletion <= _mm_loss,
                1 - share * bound <= 1,
                depletion * (1 - share * bound) <= depletion,
                depletion * (1 - share * bound) <= _mm_loss,
                on * grow > 0,
            ],
            example=_mm_model_example,
        )


def _mm_taylor_bounds():
    """Successive Taylor lower bounds for the relaxation factor."""
    polynomial, term = 1, 1
    bounds = [_mm_grow >= polynomial]
    for k in range(1, 7):
        term = term * 6 * _mm_time / k
        polynomial += term
        bounds.append(_mm_grow >= polynomial)
    return bounds


@theorem
def _mm_transient_has_decayed():
    """The relaxation factor exceeds the sixth Taylor polynomial of exp(6 t)."""
    with given(_mm_on >= 6, example=_mm_model_example):
        return lasts(
            [(_mm_time, 1), _mm_factor_rates[-1]],
            always=[],
            never_falls=_mm_taylor_bounds(),
            throughout=[_mm_time >= 0, _mm_grow > 0],
            using=[_mm_on * _mm_grow >= 6 * _mm_grow],
            example=_mm_model_example,
        )


@theorem
def _mm_error_envelope():
    """The mass-action complex stays in a checked tube around the initial-substrate approximation.

    The smallness parameter E0/(Km + S0) is from Segel and Slemrod (1989),
    https://doi.org/10.1137/1031091. See also Eilertsen, Schnell and Walcher,
    https://arxiv.org/abs/2305.12602, on bounds using the complex's displacement
    from its nullcline. Here the tube accounts for depletion before sampling.
    The polynomial mass-action solution extends to the sampling time because
    the complex and substrate stay bounded. The integrating factors are linear
    with fixed rates, so they too stay finite on that time interval.
    """
    with given(*_mm_parameter_range, example=_mm_model_example):
        joined(
            [
                _mm_factors_stay_positive,
                _mm_substrate_stays_near_its_start,
                _mm_complex_tracks_the_initial_saturation,
                _mm_transient_has_decayed,
            ],
            _mm_motion(*_mm_model_parameters),
            start=_mm_initial_claims,
            throughout=_mm_clock_range,
            always=[_mm_bound <= 1, _mm_gap_tube, _mm_taylor_bounds()[-1]],
            example=_mm_model_example,
        )

    with given(
        _mm_gap_tube, _mm_taylor_bounds()[-1], _mm_time == _mm_stop, example=_mm_reading_example
    ):
        return show(
            _mm_bound >= 200 / 201,
            using=[
                _mm_grow >= 680,
                (1 / 201 - _mm_loss) * _mm_grow >= 1,
                (_mm_bound - 200 / 201) * _mm_grow >= 0,
            ],
        )


def _mm_scales(substrate, enzyme, binds, unbinds, turns_over):
    """Relaxation, product depletion, enzyme smallness, and saturation in model units."""
    binding_rate = binds * substrate
    relaxation = binding_rate + unbinds + turns_over
    wait = 12 / (relaxation + unbinds + turns_over)
    small = binds * enzyme / relaxation
    return relaxation * wait, small * turns_over * wait, small, binding_rate / relaxation


def _mm_model(substrate, enzyme, binds, unbinds, turns_over):
    """The exact instantaneous production rate at five quarters of the waiting time."""
    scales = _mm_scales(substrate, enzyme, binds, unbinds, turns_over)
    rate_scale = turns_over * enzyme * scales[-1]
    return _mm_motion(*scales), _mm_start, (_mm_time, _mm_stop), rate_scale * _mm_bound


def _let_the_enzyme_work(substrate, enzyme, binds, unbinds, turns_over):
    """Step the mass-action equations, then read the instantaneous product rate.

    Start with free enzyme and substrate and no complexes or product. Read the
    rate after five quarters of 12 / (kon [S0] + 2 koff + 2 kcat) seconds.
    """
    scales = _mm_scales(substrate, enzyme, binds, unbinds, turns_over)

    def rule(state):
        """The rates of formation of the bound pair and the product."""
        return _mm_rates(*scales, *state)

    steps = 80
    bound, _depletion = _simulation.follow(rule, (0, 0), _mm_stop / steps, steps)[-1]
    return turns_over * enzyme * scales[-1] * bound


def _enzyme(substrate, enzyme, binds="1000000", unbinds="1000", turns_over="100"):
    """One case for the enzyme: concentrations, then rate constants in L/mol/s and s^-1."""
    rates = (binds + " L/mol/s", unbinds + " s^-1", turns_over + " s^-1")
    return (quantity(substrate), quantity(enzyme), *map(quantity, rates))


_mm_over = (
    unknown("initial_substrate", "mol/L", description="Free substrate concentration at the start."),
    unknown("total_enzyme", "mol/L", description="Total enzyme concentration, initially free."),
    unknown(
        "binding_constant", "L/mol/s", description="Rate constant for enzyme and substrate binding."
    ),
    unknown(
        "unbinding_constant", "s^-1", description="Rate constant for the complex coming apart."
    ),
    unknown(
        "turnover_constant", "s^-1", description="Rate constant for the complex forming product."
    ),
)


def _plenty(substrate, enzyme, binds, unbinds, turns_over):
    """Positive substrate, enzyme, binding and turnover, and nonnegative unbinding. Enzyme is at
    most 1/1000 of Km + [S0], and 24 kcat [E0] / ((kon [S0] + 2 koff + 2 kcat) (Km + [S0])) is at
    most 1/250.

    The first bound controls substrate held by the enzyme. The second controls substrate loss
    through product formation during twice the waiting time.
    """
    relaxation = binds * substrate + unbinds + turns_over
    return (
        substrate > _none,
        enzyme > _none,
        binds > 0 * binds,
        unbinds >= 0 * unbinds,
        turns_over > 0 * turns_over,
        relaxation > 0 * turns_over,
        relaxation + unbinds + turns_over > 0 * turns_over,
        1000 * binds * enzyme <= relaxation,
        6000 * turns_over * binds * enzyme <= relaxation * (relaxation + unbinds + turns_over),
    )


@reduction(
    of=_let_the_enzyme_work,
    # Substrate and enzyme, then binds, unbinds and
    # turns over where they differ from the usual.
    tried=[
        _enzyme("1 mmol/L", "1 umol/L"),
        _enzyme("0.1 mmol/L", "1 umol/L"),
        _enzyme("10 mmol/L", "10 umol/L", "100000", "50", "10"),
        _enzyme("0.5 mmol/L", "1 umol/L", "1000000", "250", "250"),  # enzyme / (Km + S) = 1/1000
    ],
    within=exact("0.005"),
    when=_plenty,
    over=_mm_over,
    model=_mm_model,
    example=_mm_reading_example,
    proof=lambda *inputs: _mm_error_envelope.where(
        list(zip(_mm_model_parameters, _mm_scales(*inputs), strict=True))
    ),
)
def turnover_rate(substrate, enzyme, binds, unbinds, turns_over):
    """The rate of making product, from the formula of Michaelis and Menten.

    For inputs in range it is within 0.5% of the exact instantaneous mass-action rate,
    sampled after five quarters of the waiting time. The numerical trials use the
    same rates and sampling time.
    """
    michaelis = michaelis_constant(binds, unbinds, turns_over)
    return saturation(substrate, enzyme, turns_over, michaelis)


def _share_held(sticking, leaving, pressures, seed=1):
    """Let 200 sites catch and let go of gas molecules, one chance event at a time.

    An empty site takes a molecule of kind i at the rate of its sticking constant times that gas's
    pressure. A held molecule leaves at its own rate. Each event is drawn at random by those
    rates, and waits are taken at their means. After 3,000 events to settle, the share of sites
    that hold the first kind is averaged over the time that 117,000 more take.

    The rates are scaled to whole numbers, so that each event is drawn and each wait is summed
    in whole numbers. A wait is the mean 1 / total, kept as a whole number of parts of 10^-30
    (each rounded down). The bounds of the quantities do not cover the dice or the settling.
    """
    dice, sites, settle, events, fine = _simulation.Dice(seed), 200, 3_000, 120_000, 10**30

    # The rate at which one site takes each gas,
    # and lets each go, per second, without units.
    land = [(a * p / _per_second).value for a, p in zip(sticking, pressures, strict=True)]
    go = [(d / _per_second).value for d in leaving]

    # Times the least common multiple of their
    # denominators, they are all whole numbers.
    scale = _lcm(*(r.denominator for r in (*land, *go)))
    land, go = [int(r * scale) for r in land], [int(r * scale) for r in go]
    held, waited, seen = [0] * len(land), 0, 0
    for event in range(events):
        # Every event that can happen next: a gas
        # lands on a free site, or a held one leaves.
        free = sites - sum(held)
        chances = [(1, kind, free * on) for kind, on in enumerate(land)]
        chances += [(-1, kind, held[kind] * off) for kind, off in enumerate(go)]
        total = sum(weight for _, _, weight in chances)

        # Once settled, add the mean wait, and
        # the first gas's count over that wait.
        if event >= settle:
            waited += fine // total
            seen += held[0] * fine // total

        # Draw one event, each as likely as its weight.
        mark = dice.below(total)
        for change, kind, weight in chances:
            if mark < weight:
                held[kind] += change
                break
            mark -= weight

    # The share of sites held by the first gas, averaged over time.
    return exact(seen) / (exact(waited) * sites)


def _refuse_for_the_surface(sticking, leaving, pressures):
    """Refuse unequal lists, no gas, a gas that never leaves, or a pressure below zero."""
    if not len(sticking) == len(leaving) == len(pressures) > 0:
        raise ChemError(
            "give one sticking constant, one leaving rate and one pressure for each gas, "
            f"and at least one gas: there are {len(sticking)}, {len(leaving)} and {len(pressures)}"
        )
    for name, values in (
        ("sticking", sticking),
        ("leaving rate", leaving),
        ("pressure", pressures),
    ):
        for value in values:
            if value < 0 * value:
                raise ChemError(f"the {name} cannot be below zero: it is {value}")
    for value in leaving:
        if not value > 0 * value:
            raise ChemError(
                f"the leaving rate must be above zero, or a gas never leaves: it is {value}"
            )


def shares_covered(sticking, leaving, pressures):
    """The share of sites held by each gas when they compete (Langmuir)."""
    _refuse_for_the_surface(sticking, leaving, pressures)

    # K p for each gas, K being sticking over
    # leaving. Free sites count as 1 among them.
    weights = [a / d * p for a, d, p in zip(sticking, leaving, pressures, strict=True)]
    return [w / (1 + sum(weights)) for w in weights]


def _gases(*gases):
    """A case for the surface: for each gas, its sticking, leaving and pressure, as text."""
    ads, off, bar = zip(*gases, strict=True)
    return (
        [quantity(a + " bar^-1 s^-1") for a in ads],
        [quantity(d + " s^-1") for d in off],
        [quantity(p + " bar") for p in bar],
    )


def _first_gas_has_half_of_the_events(sticking, leaving, pressures):
    """The first gas lands on at least half of the occasions on which any gas lands, which is a
    limit of the dice and not of Langmuir's law.

    Langmuir's law holds for any share. The dice follow 117,000 events, and the first gas's share
    is a mean over them. When another gas makes most of the events, few are the first gas's, and
    that mean is noisy. Leaving the range claims nothing about the law.
    """
    _refuse_for_the_surface(sticking, leaving, pressures)

    # How often each gas lands on one free
    # site: its sticking times its pressure.
    landing = [a * p for a, p in zip(sticking, pressures, strict=True)]
    return landing[0] > 0 * landing[0] and 2 * landing[0] >= sum(landing, 0 * landing[0])


@reduction(
    of=_share_held,
    # For each gas: sticking in bar^-1 s^-1,
    # leaving in s^-1, and pressure in bar.
    tried=[
        _gases(("2", "4", "1")),
        _gases(("2", "4", "10")),
        _gases(("2", "4", "1"), ("2", "4", "1")),  # the edge: half of the landings
        _gases(("2", "4", "1"), ("4", "2", "0.5")),  # the edge again, with other rates
        _gases(("2", "1", "1"), ("1", "8", "2")),
        _gases(("2", "4", "1"), ("1", "2", "0.5")),
    ],
    within=exact("0.03"),  # 3.6 times the widest spread of the dice, see below
    when=_first_gas_has_half_of_the_events,
)
def share_covered(sticking, leaving, pressures):
    """The share of sites that the first gas holds, from the formula of Langmuir.

    The dice are noisy, and `within` is above their noise and not a property of the formula.
    Over 40 seeds with 120,000 events, the spread (standard deviation) was 0.6% of the share for
    two like gases with half of the landings each. The widest found in the range was 0.84%, where
    the first of two gases leaves 10 to 30 times sooner than the other, and no seed was more than
    2.6% off, so `within` is 3.6 times that spread. The wait is taken at its mean, and the bounds
    of the quantities do not cover the dice.
    """
    return shares_covered(sticking, leaving, pressures)[0]


def _one_gas_that_leaves(covered, sticking, leaving, pressure):
    """The sticking and the pressure are not below zero, and the leaving rate is above zero."""
    return not sticking < 0 * sticking and not pressure < 0 * pressure and leaving > 0 * leaving


@law(
    when=_one_gas_that_leaves,
    source=(
        "Langmuir, J. Am. Chem. Soc. 40:1361 (1918), doi:10.1021/ja02242a004; Wikipedia, "
        "Langmuir adsorption model, "
        "https://en.wikipedia.org/wiki/Langmuir_adsorption_model, read on 2026-12-20"
    ),
    source=(
        "Langmuir, J. Am. Chem. Soc. 40:1361 (1918), doi:10.1021/ja02242a004; Wikipedia, "
        "Langmuir adsorption model, "
        "https://en.wikipedia.org/wiki/Langmuir_adsorption_model, read on 2026-12-20"
    ),
)
def langmuir_isotherm(covered, sticking, leaving, pressure):
    """One gas on a surface covers K p / (1 + K p) of the sites, where K = sticking / leaving.

    Approximate: each site holds one molecule, all sites are alike, and held molecules do not
    pull on each other. Real surfaces drift from it at high cover.
    """
    return agrees(covered, shares_covered([sticking], [leaving], [pressure])[0])


def swing(a, b, steps=600):
    """The lowest and highest amount of X in the Brusselator, over the second half of a run.

    The model has `A -> X`, `2 X + Y -> 3 X`, `B + X -> Y + D`, and `X -> E`, with A and B held
    fixed. It is a toy made to show that mass action can swing, and no real mixture follows it.
    The run starts a little off the steady point, in steps of a tenth.
    """

    if not a > 0 or not b > 0:
        raise ChemError(f"A and B must be above zero: they are {a} and {b}")
    if steps < 2:
        raise ChemError(f"the run needs at least 2 steps to have a second half: it has {steps}")

    # Start a little off the steady point: X at A, and Y one above B over A.
    path = _simulation.follow(
        lambda state: brusselator_rates(a, b, *state), (a, b / a + 1), exact("1/10"), steps
    )

    # Only the second half counts, once the start has been forgotten.
    late = [x for x, _ in path[steps // 2 :]]
    return min(late), max(late)


def steady_point(a, b):
    """Where the Brusselator stands still: X at A, and Y at B over A."""
    if not a > 0 or not b > 0:
        raise ChemError(f"A and B must be above zero: they are {a} and {b}")
    return a, b / a


def brusselator_rates(a, b, x, y):
    """Mass-action rates of X and Y in the Brusselator with feeds A and B held fixed."""
    # A → X, B + X → Y + D, 2 X + Y → 3 X, and X → E, with unit rate constants.
    # Prigogine and Lefever (1968), https://doi.org/10.1063/1.1668896
    transfer = b * x - x * x * y
    return a - x - transfer, transfer


# Water at 25 C, "about 0.89 mPa s" (https://en.wikipedia.org/wiki/Viscosity, the section on
# temperature); no error is given, so one unit in the last digit is taken.
_water = measured("0.89(1) mPa s", "wikipedia-viscosity")

# 25 C, in kelvin.
_room = quantity("298.15 K")


def meeting_rate(viscosity, temperature, radius, other_radius):
    """The most molecules can react in a liquid if they react whenever they touch (Smoluchowski).

    Each moves by the spread of Einstein, and they react at the distance of their radii together.
    The rate is per mole of each, in water-like units: 4 pi (D + D') R times Avogadro. The
    viscosity, temperature and radii must be above zero.
    """
    for name, value in (
        ("viscosity", viscosity),
        ("temperature", temperature),
        ("radius", radius),
        ("other radius", other_radius),
    ):
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")

    # Each spreads at Einstein's rate for
    # Stokes's drag, and the two spreads add.
    spread = _diffusion.spread_rate(
        temperature, _diffusion.friction(viscosity, radius)
    ) + _diffusion.spread_rate(temperature, _diffusion.friction(viscosity, other_radius))

    # They meet at the sum of their radii; per mole, times Avogadro's number.
    return 4 * pi * spread * (radius + other_radius) * _avogadro


def _neither_pulls(specificity, limit, charge, other_charge):
    """At least one of the two is uncharged, so nothing pulls them together or pushes them apart."""
    _counting.no_truth_values(charge=charge, other_charge=other_charge)
    return charge * other_charge == 0


@law(
    when=_neither_pulls,
    source=(
        "Alberty and Hammes, J. Phys. Chem. 62:154 (1958), doi:10.1021/j150560a005, "
        "diffusion-controlled reactions of enzymes; Bar-Even et al., Biochemistry 50:4402 "
        "(2011), doi:10.1021/bi2002289, enzyme kcat/Km far below the diffusion limit"
    ),
    source=(
        "Alberty and Hammes, J. Phys. Chem. 62:154 (1958), doi:10.1021/j150560a005, "
        "diffusion-controlled reactions of enzymes; Bar-Even et al., Biochemistry 50:4402 "
        "(2011), doi:10.1021/bi2002289, enzyme kcat/Km far below the diffusion limit"
    ),
)
def no_faster_than_meeting(specificity, limit, charge, other_charge):
    """An enzyme's kcat/Km is no more than the rate at which it and its substrate meet.

    Approximate: the limit takes both as plain spheres. An electric pull between them can raise
    the real limit above it, so the law is not asked of two charged molecules. For equal spheres
    the limit is the least, since unequal ones meet faster by (R + r)^2 / (4 R r), so an enzyme
    under the equal-sphere limit is under all of them. `charge` and `other_charge` are those of
    the enzyme and the substrate.
    """
    if not specificity.value > 0:
        raise ChemError(f"the specificity must be above zero: it is {specificity}")
    return specificity < limit


# 10^8 L/mol/s, the low end of the range of
# perfect enzymes (see `kinetically_perfect`).
_PERFECT = quantity("100000000 L/mol/s")


def _an_enzyme_that_does_something(specificity):
    """The specificity is above zero at its measured value, whatever its error bound."""
    return specificity.value > 0


@law(
    when=_an_enzyme_that_does_something,
    source=(
        "Albery and Knowles, Biochemistry 15:5631 (1976), doi:10.1021/bi00670a032, "
        "catalytic efficiency and perfect enzymes; Bar-Even et al., Biochemistry 50:4402 "
        "(2011), doi:10.1021/bi2002289"
    ),
    source=(
        "Albery and Knowles, Biochemistry 15:5631 (1976), doi:10.1021/bi00670a032, "
        "catalytic efficiency and perfect enzymes; Bar-Even et al., Biochemistry 50:4402 "
        "(2011), doi:10.1021/bi2002289"
    ),
)
def kinetically_perfect(specificity):
    """The enzyme's kcat/Km is at least 10^8 L/mol/s, the low end of the range for perfect ones.

    Such an enzyme turns over nearly every substrate it meets, and the wait for the substrate to
    arrive is most of what is left to speed up. The range is 10^8 to 10^10 M^-1 s^-1, as given for
    "kinetically perfect" enzymes (Stroppolo et al. 2001) at
    https://en.wikipedia.org/wiki/Enzyme_kinetics.
    """
    return specificity >= _PERFECT


# Measured: yeast triosephosphate isomerase with D-glyceraldehyde 3-phosphate, at pH 7.5 (30 mM
# triethanolamine), 25 C, ionic strength 0.10. Table 3 of Go et al., Biochemistry 2010
# (PMC2890037): "Wildtype 7300 +- 400 s-1, 1.1 +- 0.2 mM", standard errors of fits. The table's
# kcat/Km of 6.6 x 10^6 M-1 s-1 is marked "Calculated as the ratio" of the two, so it is not a
# measurement of its own and is not used. The errors are large (the bound is three standard
# errors, so Km is 1.1 +- 0.6 mM).
_tim_turns_over = measured(
    "7.3(4)e3 s^-1",
    "go-2010",
    organism="Saccharomyces cerevisiae",
    temperature=_room,
    ph=exact("7.5"),
)
_tim_michaelis = measured(
    "1.1(2)e-3 mol/L",
    "go-2010",
    organism="Saccharomyces cerevisiae",
    temperature=_room,
    ph=exact("7.5"),
)

# kcat/Km: how fast the enzyme acts when its
# substrate is scarce, per mole of each.
_tim_specificity = _tim_turns_over / _tim_michaelis

# The same paper says glyceraldehyde 3-phosphate is 95% hydrate and 5% free carbonyl (the
# reactive form), but "in D2O at pD 7.9" and from another reference, so it is not a measurement
# for these conditions in water. It is not used as a number here; see the theorem on TIM.

# Measured: human carbonic anhydrase II, kcat/Km of CO2 hydration at 25 C, by exchange of 18O
# without buffer. "HCA II 120 +- 4" in M-1 us-1 (Table 2 of PMC4353399, "apparent values of pKa
# and maximal rate constants"); the pH is not stated in the table.
_ca_specificity = measured(
    "1.20(4)e8 L/mol/s",
    "carbonic-anhydrase-pmc4353399",
    organism="Homo sapiens",
    temperature=_room,
)

# Published: the average enzyme has kcat/Km of about 10^5 s-1 M-1 (Bar-Even et al., Biochemistry
# 2011, 50, 4402, as quoted at https://en.wikipedia.org/wiki/Enzyme_kinetics; a median over
# thousands). The abstract itself was not opened.
_average_specificity = quantity("100000 L/mol/s")

# For equal spheres the rate does not depend on their size: D falls as 1/R and the distance
# 2R grows as R, so the radius cancels. The 1 nm is only a place to start.
_floor = meeting_rate(_water, _room, quantity("1 nm"), quantity("1 nm"))


# Hydrogen peroxide breaks down to water and oxygen, and iodide speeds it up.
_iodide = ion(I, -1)
_peroxide = reaction(2 * hydrogen_peroxide >> 2 * water + oxygen)


@theorem
def iodide_takes_part_in_the_peroxide_breakdown_and_is_not_used():
    """Iodide takes part in the breakdown of hydrogen peroxide and comes out whole."""
    # The same reaction, with one iodide on each side.
    catalysed = reaction(_peroxide.reactants + _iodide >> _peroxide.products + _iodide)
    return catalyst_keeps_the_balance(_peroxide, catalysed, _iodide)


@theorem
def a_catalyst_that_is_used_up_is_refused():
    """Iodide lost on the way, or never there, is no catalyst of the reaction."""
    # Iodide goes in and does not come out; then
    # the plain reaction, with no iodide at all.
    lost = 2 * hydrogen_peroxide + _iodide >> 2 * water + oxygen
    return not catalyst_keeps_the_balance(_peroxide, lost, _iodide) and not (
        catalyst_keeps_the_balance(_peroxide, _peroxide, _iodide)
    )


@theorem
def a_lower_barrier_both_ways_leaves_the_equilibrium():
    """A drop of 30 kJ/mol speeds each way over 100,000 times, and the ratio stays."""
    # Round numbers, not a measured reaction:
    # barriers of 80 kJ/mol one way and 60 the other.
    warm, drop = quantity("298.15 K"), quantity("30 kJ/mol")
    prefactor, there, back = quantity("1e13 s^-1"), quantity("80 kJ/mol"), quantity("60 kJ/mol")
    slow = [rate_constant(prefactor, b, warm) for b in (there, back)]
    quick = [rate_constant(prefactor, b - drop, warm) for b in (there, back)]

    # Lowering the barrier one way only would
    # move the equilibrium, and is refused.
    return (
        catalyst_leaves_equilibrium(*slow, *quick)
        and quick[0] > 100_000 * slow[0]
        and quick[1] > 100_000 * slow[1]
        and not catalyst_leaves_equilibrium(*slow, quick[0], slow[1])
    )


@theorem
def barrier_rates_follow_the_arrhenius_law_of_kinetics():
    """Warming from 298.15 K to 310 K changes a rate as `kinetics` says."""
    barrier, cold, warm = quantity("60 kJ/mol"), quantity("298.15 K"), quantity("310 K")
    one = quantity("1 s^-1")

    # The ratio of the rates at the two temperatures,
    # as found here and as `kinetics` gives it.
    ratio = rate_constant(one, barrier, warm) / rate_constant(one, barrier, cold)
    return agrees(ratio, _kinetics.rate_constant_at(warm, cold, one, barrier) / one)


@theorem
def stepping_in_time_reaches_one_equilibrium_with_or_without_a_catalyst():
    """With rates a thousand times larger, the mixture settles at the same ratio, much sooner."""
    # Forward four times as fast as back, so the settled ratio is 4.
    # The catalysed run is a thousand times quicker and a thousand
    # times shorter; the plain one, stopped as soon, is not done.
    slow, fast = quantity("1 s^-1"), quantity("1000 s^-1")
    plain = _two_states(slow, slow / 4, quantity("20 s"))
    catalysed = _two_states(fast, fast / 4, quantity("0.02 s"))
    unfinished = _two_states(slow, slow / 4, quantity("0.02 s"))
    return (
        abs(plain - 4) < exact("0.001") and abs(catalysed - 4) < exact("0.001") and unfinished < 1
    )


@theorem
def michaelis_and_menten_agree_with_every_step_when_substrate_is_plentiful():
    """The simulated rate is within 1% in the dilute case and far off with equal amounts."""
    # A thousand times more substrate than
    # enzyme, then as much enzyme as substrate.
    inside, equal = _enzyme("1 mmol/L", "1 umol/L"), _enzyme("1 mmol/L", "1 mmol/L")
    return (
        turnover_rate.applies(*inside)
        and abs(turnover_rate.gap(*inside)) < exact("0.01")
        and not turnover_rate.applies(*equal)
        and abs(turnover_rate.gap(*equal)) > exact("0.3")
    )


_substrate = unknown("substrate", "mol/L", description="substrate concentration")
_more_substrate = unknown("more substrate", "mol/L", description="higher substrate concentration")
_enzyme_amount = unknown("enzyme", "mol/L", description="total enzyme concentration")
_turnover = unknown("turnover", "s^-1", description="turnover rate per bound enzyme")
_michaelis = unknown("Km", "mol/L", description="Michaelis constant")
_rate_gap = unknown("rate gap", "mol/L/s", role="tolerance", description="allowed absolute gap")
_mm_parameters = (
    _enzyme_amount >= 0 * _enzyme_amount,
    _turnover >= 0 * _turnover,
    _michaelis > 0 * _michaelis,
)
_mm_example = [
    _substrate == quantity("1 mmol/L"),
    _enzyme_amount == quantity("1 umol/L"),
    _turnover == quantity("100 s^-1"),
    _michaelis == quantity("1 mmol/L"),
]


@theorem(example=_mm_example)
def michaelis_menten_rate_stays_between_zero_and_top_speed():
    """The model starts at zero, reaches half speed at Km, and never exceeds its top speed."""
    with given(*_mm_parameters, _substrate >= 0 * _substrate):
        top = top_speed(_enzyme_amount, _turnover)
        rate = saturation(_substrate, _enzyme_amount, _turnover, _michaelis)
        return (
            show(saturation(0 * _substrate, _enzyme_amount, _turnover, _michaelis) == 0 * top)
            and show(saturation(_michaelis, _enzyme_amount, _turnover, _michaelis) == top / 2)
            and show(rate >= 0 * top)
            and show(rate <= top)
        )


@theorem(example=[*_mm_example, _more_substrate == quantity("2 mmol/L")])
def michaelis_menten_rate_rises_with_substrate():
    """The rate is nondecreasing, and rises strictly with positive enzyme and turnover."""
    with given(*_mm_parameters, _substrate >= 0 * _substrate, _more_substrate >= _substrate):
        low = saturation(_substrate, _enzyme_amount, _turnover, _michaelis)
        high = saturation(_more_substrate, _enzyme_amount, _turnover, _michaelis)
        nondecreasing = show(high >= low)
        with given(
            _enzyme_amount > 0 * _enzyme_amount,
            _turnover > 0 * _turnover,
            _more_substrate > _substrate,
        ):
            return nondecreasing and show(high > low)


@theorem(example=[*_mm_example, _rate_gap == quantity("100 umol/L/s")])
def michaelis_menten_rate_approaches_top_speed():
    """For any positive gap, the error is smaller once substrate is at least Vmax Km / gap."""
    with given(*_mm_parameters, _substrate >= 0 * _substrate, _rate_gap > 0 * _rate_gap):
        top = top_speed(_enzyme_amount, _turnover)
        threshold = top * _michaelis / _rate_gap
        with given(_substrate >= threshold):
            rate = saturation(_substrate, _enzyme_amount, _turnover, _michaelis)
            return show(top - rate < _rate_gap)


@theorem
def half_the_top_speed_at_the_michaelis_constant_and_second_order_far_below_it():
    """The rate is half the top speed at Km, and far below Km it goes as (kcat/Km) [E] [S].

    The second is the rate law of `kinetics`, with kcat/Km as its constant. These are round
    numbers and not measurements: this checks the algebra against `kinetics`.
    """
    turns, michaelis, enzyme = quantity("100 s^-1"), quantity("1 mmol/L"), quantity("1 nmol/L")
    half = saturation(michaelis, enzyme, turns, michaelis)

    # A thousandth of Km, against the second-order
    # rate law with kcat/Km as its constant.
    little = michaelis / 1000
    second = _kinetics.rate(turns / michaelis, [enzyme, little], [1, 1])
    return half == top_speed(enzyme, turns) / 2 and abs(
        saturation(little, enzyme, turns, michaelis) / second - 1
    ) < exact("0.01")


@theorem
def one_gas_on_a_surface_follows_langmuir():
    """Half of the sites are held when K p is 1, and nine tenths when it is 9."""
    # K is 2 / 4 = 1/2 per bar, so 2 bar gives K p = 1, and 18 bar gives 9.
    a, d = quantity("2 bar^-1 s^-1"), quantity("4 s^-1")
    return (
        langmuir_isotherm(exact("1/2"), a, d, quantity("2 bar"))
        and langmuir_isotherm(exact("9/10"), a, d, quantity("18 bar"))
        and not langmuir_isotherm(exact("1/3"), a, d, quantity("2 bar"))
    )


@theorem
def a_second_gas_crowds_out_the_first():
    """With K1 p1 = 1 and K2 p2 = 1, the first gas holds a quarter, in formula and in dice.

    That case is at the edge of the range of the reduction: the first gas has half of the
    landings, and the dice are within 3% of the formula. When the second gas lands a little more
    often (K2 p2 = 1.02) or much more often (5), the range does not hold and nothing is claimed.
    """
    # Each gas is (sticking, leaving, pressure).
    # K p is 2 / 4 x 1 = 1/2 for the first gas.
    both = _gases(("2", "4", "1"), ("2", "4", "1"))
    just_over = _gases(("2", "4", "1"), ("2", "4", "1.02"))
    crowded = _gases(("2", "4", "1"), ("6", "2", "5"))

    # With no pressure the second gas is absent:
    # the first holds 1/2 / (1 + 1/2), a third.
    alone = _gases(("2", "4", "1"), ("6", "2", "0"))
    return (
        share_covered.applies(*both)
        and share_covered(*both) == exact("1/4")
        and abs(share_covered.gap(*both)) < exact("0.03")
        and not share_covered.applies(*just_over)
        and not share_covered.applies(*crowded)
        and share_covered(*alone) == exact("1/3")
    )


_swing_x = unknown("X", role="state", description="Amount of X in the Brusselator")
_swing_y = unknown("Y", role="state", description="Amount of Y in the Brusselator")
_swing_b = unknown("B", role="parameter", description="Fixed feed B in the Brusselator")
_swing_rates = list(
    zip((_swing_x, _swing_y), brusselator_rates(1, exact("11/5"), _swing_x, _swing_y), strict=True)
)


@theorem
def the_brusselator_has_a_periodic_orbit():
    """At A = 1 and B = 11/5, some nonconstant motion returns exactly to its start."""
    return periodic_orbit(
        _swing_rates,
        section=_swing_x,
        level=1,
        interval=(exact("2.7267"), exact("2.7268")),
        within=7,
        digits=6,
    )


@theorem
def the_brusselator_goes_round_for_ever():
    """At A = 1 and B = 11/5, the returning motion repeats for all future time."""
    return comes_back(the_brusselator_has_a_periodic_orbit, _swing_rates)


@theorem
def the_brusselator_has_a_supercritical_hopf_bifurcation():
    """At A = 1, a small attracting cycle emerges as B increases across 2."""
    return hopf_at(
        brusselator_rates(1, _swing_b, _swing_x, _swing_y),
        (_swing_x, _swing_y),
        _swing_b,
        (1, 2, 2),
        kind="supercritical",
        crossing="increasing",
    )


def _refused_for_zero_or_less():
    """Whether a specificity of zero or less is refused, with the reason."""
    # Each must raise a ChemError that says
    # "above zero"; one that passes is a failure.
    for bad in (-_ca_specificity, 0 * _ca_specificity):
        try:
            no_faster_than_meeting(bad, _floor, 0, 0)
        except ChemError as error:
            if "above zero" not in str(error):
                return False
        else:
            return False
    return True


@theorem
def a_brusselator_without_its_feed_and_a_rate_of_zero_or_less_are_refused():
    """A of zero divided by zero, and a negative A or rate passed the laws; now each is refused."""
    # A steady point with A of zero, and a run
    # with A below zero, must each be refused.
    refused = 0
    for ask in (lambda: steady_point(exact(0), exact(1)), lambda: swing(exact(-1), exact(3))):
        try:
            ask()
        except ChemError as error:
            refused += "above zero" in str(error)

    return refused == 2 and _refused_for_zero_or_less()


@theorem
def the_meeting_rate_for_equal_spheres_is_8_rt_over_3_eta():
    """With equal sizes it is 8 R T / 3 eta, 7.4 x 10^9 L/mol/s in water at 0.89 mPa s and 25 C.

    The raw side is Einstein's spread and Stokes' friction, in `diffusion`; the closed form
    comes from adding the two. The size does not matter, and two spheres of different size meet
    faster than equal ones.
    """
    # The closed form, a pair of bigger spheres, and an unequal pair.
    closed = 8 * _R * _room / (3 * _water)
    bigger = meeting_rate(_water, _room, quantity("3 nm"), quantity("3 nm"))
    unequal = meeting_rate(_water, _room, quantity("2 nm"), quantity("0.4 nm"))
    return (
        agrees(_floor, closed)
        and agrees(bigger, _floor)
        and unequal > _floor
        and quantity("7e9 L/mol/s") < _floor < quantity("8e9 L/mol/s")
    )


@theorem
def the_edge_of_perfect_is_about_seventy_times_under_the_meeting_rate():
    """The low end of the perfect range, 10^8 L/mol/s, is about 1/74 of the meeting rate."""
    return quantity("60") < _floor / _PERFECT < quantity("90")


@theorem
def carbonic_anhydrase_is_perfect_and_the_average_enzyme_is_not():
    """Measured: carbonic anhydrase II is at 1.2 x 10^8, over the edge, and 60 times under meeting.

    The average enzyme, at 10^5, is not perfect. The errors of the carbonic anhydrase number are
    small enough to settle that it is over 10^8.
    """
    # 5e7 is under the edge. CO2 has no charge, so the meeting limit
    # is asked of it; it is not asked of two charged molecules.
    return (
        kinetically_perfect(_ca_specificity)
        and not kinetically_perfect(_average_specificity)
        and not kinetically_perfect(quantity("5e7 L/mol/s"))
        and no_faster_than_meeting(_ca_specificity, _floor, 1, 0)  # carbon dioxide has no charge
        and not no_faster_than_meeting.applies(_ca_specificity, _floor, 2, -1)
    )


@theorem
def yeast_tim_is_not_shown_to_be_perfect_by_these_numbers():
    """Measured: per mole of glyceraldehyde phosphate, yeast TIM is near 7 x 10^6, not perfect.

    Its errors are large (Km is 1.1 +- 0.6 mM), so kcat/Km is somewhere between 3.6 x 10^6 and
    1.7 x 10^7 L/mol/s, and it is under 10^8 on any reading. TIM acts only on the free carbonyl
    form, which the paper puts at 5% in D2O at pD 7.9, and if that held here, the rate per
    reactive molecule would be 20 times more, from 7 x 10^7 to 3 x 10^8: the edge of perfect is
    inside it. So the numbers allow TIM to be perfect only if less than a sixth of the substrate
    is the free carbonyl, and they neither show it nor rule it out. Whether it is in these
    conditions is not measured in the paper, so nothing more is claimed. Its substrate carries
    a phosphate group, charged at pH 7.5, so the meeting rate is not a limit that is asked of
    it: a pull can raise it. The charges shown (-1 and -2) are to say that, not measured here.
    """
    # The share of free carbonyl at or below which
    # TIM would be perfect on the reactive form.
    needed = _tim_specificity / _PERFECT

    # Under 1/5 on any reading, and the 1/20
    # of the paper lies inside its bounds.
    return (
        not kinetically_perfect(_tim_specificity)
        and not no_faster_than_meeting.applies(_tim_specificity, _floor, -1, -2)
        and needed < exact("1/5")
        and needed.least < exact("1/20") < needed.most
    )


@theorem
def the_rate_laws_refuse_a_rate_of_none_and_a_gas_that_never_leaves():
    """A rate constant of none, a pressure below zero, and an idle enzyme are refused."""
    rate = quantity("1 s^-1")
    sticking, leaving, pressure = quantity("2 bar^-1 s^-1"), quantity("4 s^-1"), quantity("2 bar")
    return (
        catalyst_leaves_equilibrium.applies(rate, rate, 2 * rate, 2 * rate)
        and not catalyst_leaves_equilibrium.applies(rate, 0 * rate, 2 * rate, 2 * rate)
        and not catalyst_leaves_equilibrium.applies(rate, rate, 2 * rate, 0 * rate)
        and langmuir_isotherm.applies(exact("1/2"), sticking, leaving, pressure)
        and not langmuir_isotherm.applies(exact("1/2"), sticking, 0 * leaving, pressure)
        and not langmuir_isotherm.applies(exact("1/2"), sticking, leaving, -pressure)
        and kinetically_perfect.applies(quantity("1e9 L/mol/s"))
        and not kinetically_perfect.applies(quantity("0 L/mol/s"))
    )
