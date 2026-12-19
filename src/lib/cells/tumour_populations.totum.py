"""A two-population mathematical toy model, with no patient or treatment parameters.

Each population is positive. Both have the same net density-limited proliferation, so that part
cancels from the change in their share. During one abstract phase, the less affected population
has a constant loss no greater than the other's. Under those assumptions its share cannot fall.

With losses absent, each population grows at the same per-cell rate growth * (1 - N),
where N is the total divided by capacity. Their normalized total follows the logistic
equation. The normalized return claim starts below capacity and applies while that equation holds.

The shared-medium version tracks one substrate pool as well as the two biomass pools. It uses
the same vessel assumptions as cells_populations: unit yield, immediate recycling of deaths,
and cell-free feed and washout. The populations are present from the start, with no mutation
or switching between them. They have equal uptake and basal death, so resistance carries no
untreated growth cost in this model. See Strobl et al. (2021),
https://doi.org/10.1158/0008-5472.CAN-20-0806, for two-population competition models
that distinguish the costs of resistance from turnover.

A finite treatment phase adds constant mortality and ends with no jump in any pool. The
less affected population's share cannot fall. Above the untreated break-even substrate
requirement, a balanced positive mixture recovers to the positive untreated equilibrium
after treatment is removed. Exposure integrates a constant abstract signal through a fixed
observation time.
"""


_counting = use("counting")


def resistant_share_derivative(sensitive, resistant, sensitive_loss, resistant_loss):
    """Instantaneous derivative of the resistant fraction under shared net proliferation.

    The population equations are S' = S(g - loss_S) and R' = R(g - loss_R), for any shared
    proliferation value g. Losses are constant during the phase.
    """
    if not sensitive > 0 or not resistant > 0:
        raise ChemError("both population sizes must be above zero")
    if not sensitive_loss >= resistant_loss:
        raise ChemError("the sensitive population's loss must be no smaller")
    if not sensitive_loss >= 0 or not resistant_loss >= 0:
        raise ChemError("abstract losses must be nonnegative")
    return _share_derivative(sensitive, resistant, sensitive_loss, resistant_loss)


def _share_derivative(sensitive, resistant, sensitive_loss, resistant_loss):
    return sensitive * resistant * (sensitive_loss - resistant_loss) / (sensitive + resistant) ** 2


def _population_rates(sensitive, resistant, common_growth, sensitive_loss, resistant_loss):
    return [
        (sensitive, sensitive * (common_growth - sensitive_loss)),
        (resistant, resistant * (common_growth - resistant_loss)),
    ]


@theorem
def greater_loss_cannot_lower_the_resistant_share():
    """For every pair of positive populations and ordered losses, the resistant share's
    instantaneous derivative is nonnegative. Any shared proliferation cancels exactly.
    """
    sensitive = unknown("S", above=0)
    resistant = unknown("R", above=0)
    sensitive_loss, resistant_loss = unknown("loss_S"), unknown("loss_R")
    common_growth = unknown("g")
    rates = _population_rates(sensitive, resistant, common_growth, sensitive_loss, resistant_loss)
    total = sensitive + resistant
    derivative = _share_derivative(sensitive, resistant, sensitive_loss, resistant_loss)
    with given(
        sensitive_loss >= resistant_loss,
        resistant_loss >= 0,
        example=[sensitive_loss == 2, resistant_loss == 1],
    ):
        return show(change(resistant / total, rates) == derivative) and show(
            derivative >= 0, using=[sensitive * resistant >= 0, total**2 > 0]
        )


@theorem
def the_untreated_total_follows_the_logistic_equation():
    """With losses absent, adding the rates of the two populations gives the total's rate."""
    sensitive, resistant = unknown("S", above=0), unknown("R", above=0)
    growth = unknown("growth", above=0)
    total = sensitive + resistant
    common_growth = growth * (1 - total)
    rates = _population_rates(sensitive, resistant, common_growth, 0, 0)
    return show(change(total, rates) == growth * total * (1 - total))


@theorem
def the_untreated_population_approaches_capacity():
    """A continuing, untreated motion from a positive total below capacity approaches one.

    The total cannot drop below its initial floor. Below the target 1 - margin it grows
    at least as fast as growth * floor * margin, so it reaches and keeps the target
    if the motion continues that long. One can choose the margin arbitrarily small.
    """
    total = unknown("N")
    growth = unknown("growth", above=0)
    floor = unknown("initial", above=0)
    margin = unknown("margin", above=0)
    rate = growth * total * (1 - total)
    motion = [(total, rate)]
    with given(floor < 1, margin < 1 - floor, example=[floor == 1 / 4, margin == 1 / 4]):
        return lasts(
            motion,
            always=[total > 0, 1 - total > 0],
            never_falls=[total - floor >= 0],
            using=[growth * total >= 0, rate >= 0],
        ) and eventually(
            total >= 1 - margin,
            motion,
            by=growth * floor * margin,
            throughout=[total >= floor, total < 1],
            using=[
                growth * (total - floor) * (1 - total) >= 0,
                growth * floor * (1 - total - margin) >= 0,
            ],
            example=[growth == 1, floor == 1 / 4, total == 1 / 4, margin == 1 / 4],
        )


@theorem
def nonnegative_losses_preserve_positive_populations_below_capacity():
    """Positive populations below shared capacity remain positive and below capacity.

    Each rate is a multiple of its own population, so the populations stay positive.
    The gap to capacity contracts with growth and increases with the two losses.
    """
    sensitive, resistant = unknown("S"), unknown("R")
    growth = unknown("growth", above=0)
    sensitive_loss, resistant_loss = unknown("loss_S"), unknown("loss_R")
    gap = 1 - (sensitive + resistant)
    rates = _population_rates(sensitive, resistant, growth * gap, sensitive_loss, resistant_loss)
    with given(
        sensitive_loss >= 0,
        resistant_loss >= 0,
        example=[sensitive_loss == 1, resistant_loss == 2],
    ):
        return lasts(
            rates,
            always=[sensitive > 0, resistant > 0, gap > 0],
            using=[sensitive * sensitive_loss >= 0, resistant * resistant_loss >= 0],
            example=[
                sensitive == 1 / 4,
                resistant == 1 / 4,
                growth == 1,
                sensitive_loss == 1,
                resistant_loss == 2,
            ],
        )


@theorem
def delaying_an_onset_reduces_exposure_within_the_observation_window():
    """An abstract signal stays on at a positive constant level from onset through observation.

    Moving its onset later, while both onsets precede the fixed observation time, reduces
    the time integral by the signal level times the delay.
    """
    time = unknown("t")
    earlier, later, observed = unknown("earlier"), unknown("later"), unknown("observed")
    level = unknown("level", above=0)
    with given(
        earlier >= 0,
        earlier < later,
        later <= observed,
        example=[earlier == 0, later == 1, observed == 2, level == 1],
    ):
        running = level * time
        early_exposure = integral(running, [(time, 1)], by=time, start=earlier, end=observed)
        late_exposure = integral(running, [(time, 1)], by=time, start=later, end=observed)
        return show(early_exposure - late_exposure == level * (later - earlier)) and show(
            level * (later - earlier) > 0
        )


def mixed_medium_rates(
    sensitive, resistant, substrate, feed, uptake, death, dilution, sensitive_loss, resistant_loss
):
    """Return the two biomass rates and the shared substrate rate in normalized resource units.

    Both populations have the same linear uptake, basal death and washout. Treatment adds a
    constant mortality to each population. All deaths recycle biomass to the same substrate.
    """
    _counting.no_truth_values(
        sensitive=sensitive,
        resistant=resistant,
        substrate=substrate,
        feed=feed,
        uptake=uptake,
        death=death,
        dilution=dilution,
        sensitive_loss=sensitive_loss,
        resistant_loss=resistant_loss,
    )
    if not (sensitive >= 0 and resistant >= 0 and substrate >= 0 and feed > 0):
        raise ChemError("mixed medium rates need nonnegative pools and positive feed")
    if not (uptake > 0 and death >= 0 and dilution > 0):
        raise ChemError(
            "mixed medium rates need positive uptake and dilution and nonnegative death"
        )
    if not (sensitive_loss >= 0 and resistant_loss >= 0):
        raise ChemError("treatment losses must be nonnegative")
    return _mixed_medium_rates(
        sensitive,
        resistant,
        substrate,
        feed,
        uptake,
        death,
        dilution,
        sensitive_loss,
        resistant_loss,
    )


def _mixed_medium_rates(
    sensitive, resistant, substrate, feed, uptake, death, dilution, sensitive_loss, resistant_loss
):
    division = uptake * substrate
    (_, sensitive_rate), (_, resistant_rate) = _population_rates(
        sensitive, resistant, division - death - dilution, sensitive_loss, resistant_loss
    )
    recycled = sensitive * (death + sensitive_loss) + resistant * (death + resistant_loss)
    substrate_rate = dilution * (feed - substrate) - (sensitive + resistant) * division + recycled
    return sensitive_rate, resistant_rate, substrate_rate


_sensitive = unknown("sensitive", role="state")
_resistant = unknown("resistant", role="state")
_substrate = unknown("substrate", role="state")
_feed = unknown("feed", above=0)
_uptake = unknown("uptake", above=0)
_death = unknown("basal death")
_dilution = unknown("dilution", above=0)
_capacity = unknown("untreated capacity", above=0)
_sensitive_loss = unknown("sensitive loss")
_resistant_loss = unknown("resistant loss")
_total = _sensitive + _resistant
_difference = _feed - _substrate - _total
_gap = _capacity - _total
_states = [_sensitive, _resistant, _substrate]
_break_even = _uptake * (_feed - _capacity) == _death + _dilution
_vessel_example = [_feed == 6, _uptake == 1, _death == 1, _dilution == 1, _capacity == 4]
_start_example = [_sensitive == 1, _resistant == 1, _substrate == 4]


def _mixed_motion(sensitive_loss, resistant_loss):
    rates = _mixed_medium_rates(
        *_states, _feed, _uptake, _death, _dilution, sensitive_loss, resistant_loss
    )
    return list(zip(_states, rates, strict=True))


@theorem
def the_resistant_share_never_falls_under_treatment():
    """With positive populations and ordered nonnegative added losses, the resistant share
    never falls in the well-mixed vessel, whatever the shared substrate does.
    """
    rates = _mixed_motion(_sensitive_loss, _resistant_loss)
    with given(
        _total > 0,
        _sensitive_loss >= _resistant_loss,
        _resistant_loss >= 0,
        example=[*_start_example, _sensitive_loss == 2, _resistant_loss == 1],
    ):
        share = _resistant / _total
        derivative = _share_derivative(_sensitive, _resistant, _sensitive_loss, _resistant_loss)
        return lasts(
            rates,
            always=[_sensitive > 0, _resistant > 0],
            never_falls=[share >= 0],
            using=[
                _sensitive * _resistant >= 0,
                change(share, rates) == derivative,
            ],
            example=[*_vessel_example, *_start_example, _sensitive_loss == 2, _resistant_loss == 1],
        )


@theorem
def the_mixed_medium_preserves_the_feed_total():
    """If both biomass pools and substrate initially sum to feed, the sum stays fixed."""
    return lasts(
        _mixed_motion(_sensitive_loss, _resistant_loss),
        always=[],
        never_falls=[-(_difference**2) >= 0],
        using=[_difference**2 >= 0, 2 * _dilution * _difference**2 >= 0],
        so=[_difference == 0],
        example=[*_vessel_example, *_start_example, _sensitive_loss == 2, _resistant_loss == 1],
    )


@theorem
def treatment_preserves_the_deficit_from_untreated_capacity():
    """A balanced, positive mixture starting below its untreated equilibrium stays below it."""
    rates = _mixed_motion(_sensitive_loss, _resistant_loss)
    with given(
        _death >= 0,
        _break_even,
        _sensitive_loss >= 0,
        _resistant_loss >= 0,
        example=[*_vessel_example, _sensitive_loss == 2, _resistant_loss == 1],
    ):
        return lasts(
            rates,
            always=[_sensitive > 0, _resistant > 0, _gap > 0],
            throughout=[_difference == 0],
            using=[
                _sensitive * _sensitive_loss >= 0,
                _resistant * _resistant_loss >= 0,
            ],
            so=[_substrate > 0],
            example=[*_vessel_example, *_start_example, _sensitive_loss == 2, _resistant_loss == 1],
        )


@theorem
def the_treatment_phase_preserves_the_recovery_start():
    """Every switch from a balanced, positive, sub-capacity mixture retains those bounds."""
    with given(
        _death >= 0,
        _break_even,
        _sensitive_loss >= 0,
        _resistant_loss >= 0,
        example=[*_vessel_example, _sensitive_loss == 2, _resistant_loss == 1],
    ):
        return joined(
            [
                the_mixed_medium_preserves_the_feed_total,
                treatment_preserves_the_deficit_from_untreated_capacity,
            ],
            _mixed_motion(_sensitive_loss, _resistant_loss),
            start=[_difference == 0, _sensitive > 0, _resistant > 0, _gap > 0],
            always=[_difference == 0, _sensitive > 0, _resistant > 0, _gap > 0, _substrate > 0],
            example=[*_vessel_example, *_start_example, _sensitive_loss == 2, _resistant_loss == 1],
        )


@theorem
def untreated_mixed_biomass_follows_the_logistic_equation_on_the_balanced_medium():
    """For positive balanced biomass, the untreated total is logistic and its share stays fixed."""
    with given(
        _death >= 0,
        _break_even,
        _difference == 0,
        _total > 0,
        example=[*_vessel_example, *_start_example],
    ):
        rates = _mixed_motion(0, 0)
        rate = _uptake * _total * _gap
        return (
            show(change(_total, rates) == rate)
            and show(change(_substrate, rates) == -rate)
            and show(change(_resistant / _total, rates) == 0)
        )


_biomass = unknown("total biomass", role="state")
_share = unknown("resistant share", between=(0, 1))
_floor = unknown("positive floor", above=0)
_ceiling = unknown("biomass ceiling", above=0)
_margin = unknown("margin", above=0)
_recovery_motion = [(_biomass, _uptake * _biomass * (_capacity - _biomass))]


@theorem
def untreated_recovery_coordinates_give_the_full_mixed_motion():
    """Reconstruct sensitive and resistant biomass and substrate from recovery coordinates.

    For every positive starting total, use its resistant share as the fixed share. The
    three reconstructed pools start at the actual switch state and follow the full rates.
    """
    sensitive = (1 - _share) * _biomass
    resistant = _share * _biomass
    substrate = _feed - _biomass
    rates = _mixed_medium_rates(
        sensitive, resistant, substrate, _feed, _uptake, _death, _dilution, 0, 0
    )
    with given(_break_even, example=_vessel_example):
        return all(
            show(change(pool, _recovery_motion) == rate)
            for pool, rate in zip((sensitive, resistant, substrate), rates, strict=True)
        )


@theorem
def the_population_returns_after_treatment_stops():
    """The balanced, positive biomass at the switch approaches untreated capacity.

    Switching off added deaths leaves the state unchanged. Along the recovering motion, the
    fixed share at the switch and the conserved feed total reconstruct all three pools.
    Choose a floor below both the switch total and capacity and a ceiling above both.
    The logistic total and thus the reconstructed vessel motion continue for all time.
    """
    with given(
        _floor < _capacity,
        _capacity < _ceiling,
        example=[_floor == 1, _capacity == 4, _ceiling == 6],
    ):
        return settles_at(
            _biomass,
            _recovery_motion,
            at=[(_biomass, _capacity)],
            within=_margin,
            lyapunov=(_biomass - _capacity) ** 2,
            box=[(_biomass, _floor, _ceiling)],
            always=[_biomass - _floor > 0, _ceiling - _biomass > 0],
            example=[
                _floor == 1,
                _biomass == 2,
                _capacity == 4,
                _ceiling == 6,
                _uptake == 1,
                _margin == 1,
            ],
        )
