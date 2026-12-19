"""A two-population mathematical toy model, with no patient or treatment parameters.

Each population is positive. Both have the same net density-limited proliferation, so that part
cancels from the change in their share. During one abstract phase, the less affected population
has a constant loss no greater than the other's. Under those assumptions its share cannot fall.

With losses absent, each population grows at the same per-cell rate growth * (1 - N),
where N is the total divided by capacity. Their normalized total follows the logistic
equation. The return claim starts below capacity and applies while that equation holds.
"""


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
