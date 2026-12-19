"""Division, death and washout in a well-mixed vessel with one shared substrate.

Biomass and substrate are measured in the same normalized resource units. Division takes one
unit of substrate per unit of new biomass. Death returns its biomass immediately to the substrate.
The feed is cell-free and dilution removes substrate and biomass at the same rate. The initial
sum of biomass and substrate equals the feed concentration. That sum stays fixed, leaving a
scalar equation for biomass.

For positive uptake and dilution coefficients and nonnegative death, write the break-even
substrate as (death + dilution) / uptake. A seeded population settles at feed minus break even
when feed exceeds break-even. At or below break-even it washes out. An unseeded vessel stays
cell-free even when the feed could support growth. These are exact model claims.
"""

_growth = use("cells_growth")
_populations = use("populations")


def medium_rates(biomass, substrate, feed, uptake, death, dilution):
    """Return biomass and substrate rates in normalized resource units per unit time."""
    if not (biomass >= 0 and substrate >= 0 and feed > 0):
        raise ChemError("medium rates need nonnegative biomass and substrate and positive feed")
    if not (uptake > 0 and death >= 0 and dilution > 0):
        raise ChemError("medium rates need positive uptake and dilution and nonnegative death")
    return _medium_rates(biomass, substrate, feed, uptake, death, dilution)


def _medium_rates(biomass, substrate, feed, uptake, death, dilution):
    division = uptake * substrate
    return (
        _growth.biomass_change(biomass, division - death, dilution),
        dilution * (feed - substrate) - biomass * (division - death),
    )


_biomass = unknown("biomass", role="state")
_substrate = unknown("substrate", role="state")
_feed = unknown("feed", above=0)
_uptake = unknown("uptake", above=0)
_death = unknown("death")
_dilution = unknown("dilution", above=0)
_capacity = unknown("feed minus break even")
_rates = list(
    zip(
        [_biomass, _substrate],
        _medium_rates(_biomass, _substrate, _feed, _uptake, _death, _dilution),
        strict=True,
    )
)
_reduced = [(_biomass, _populations.logistic_rate(_biomass, _capacity, _uptake))]


@theorem
def the_feed_total_is_preserved():
    """If biomass and substrate initially sum to the feed, they still sum to it at every time."""
    difference = _feed - _biomass - _substrate
    return lasts(
        _rates,
        always=[],
        never_falls=[-(difference**2) >= 0],
        using=[difference**2 >= 0, 2 * _dilution * difference**2 >= 0],
        so=[difference == 0],
        example=[_biomass == 1, _substrate == 1, _feed == 2],
    )


@theorem
def the_balanced_medium_gives_the_scalar_equation():
    """On the conserved total, the substrate rate is the negative of the logistic biomass rate."""
    balance = _uptake * (_feed - _capacity) == _death + _dilution
    with given(
        _death >= 0,
        balance,
        _substrate == _feed - _biomass,
        example=[
            _death == 1,
            _dilution == 1,
            _uptake == 2,
            _feed == 3,
            _capacity == 2,
            _biomass == 1,
            _substrate == 2,
        ],
    ):
        rate = _reduced[0][1]
        return (
            show(_capacity < _feed)
            and show(change(_biomass, _rates) == rate)
            and show(change(_substrate, _rates) == -rate)
        )


@theorem
def zero_biomass_stays_zero():
    """An initially unseeded vessel on the conserved total remains at zero biomass."""
    factor = unknown("integrating factor", role="state")
    net_growth = _uptake * _substrate - _death - _dilution
    # The factor starts positive and cancels the net growth of biomass in the product.
    product = factor * _biomass
    difference = _feed - _biomass - _substrate
    return lasts(
        [*_rates, (factor, -net_growth * factor)],
        always=[factor > 0],
        never_falls=[product >= 0, product <= 0, -(difference**2) >= 0],
        using=[difference**2 >= 0, 2 * _dilution * difference**2 >= 0],
        so=[_biomass == 0, _substrate == _feed],
        example=[factor == 1, _biomass == 0, _substrate == 1, _feed == 1],
    )


@theorem
def a_seeded_population_stays_positive():
    """The biomass rate is a smooth multiple of biomass in the full vessel equations."""
    return lasts(_rates, always=[_biomass > 0])


@theorem
def a_population_on_a_bounded_medium_stays_bounded():
    """Both pools stay nonnegative, and biomass never exceeds the conserved feed total."""
    biomass_factor = unknown("biomass factor", role="state")
    substrate_factor = unknown("substrate factor", role="state")
    net_growth = _uptake * _substrate - _death - _dilution
    substrate_loss = _dilution + _uptake * _biomass
    difference = _feed - _biomass - _substrate
    # The factors can start at one along every motion. The weighted biomass is constant,
    # and the weighted substrate gains the nonnegative feed and recycling terms.
    with given(_death >= 0):
        return lasts(
            [
                *_rates,
                (biomass_factor, -biomass_factor * net_growth),
                (substrate_factor, substrate_factor * substrate_loss),
            ],
            always=[biomass_factor > 0, substrate_factor > 0],
            never_falls=[
                biomass_factor * _biomass >= 0,
                substrate_factor * _substrate >= 0,
                -(difference**2) >= 0,
            ],
            using=[difference**2 >= 0, 2 * _dilution * difference**2 >= 0],
            so=[_biomass >= 0, _substrate >= 0, _biomass <= _feed],
            example=[
                biomass_factor == 1,
                substrate_factor == 1,
                _biomass == 1,
                _substrate == 1,
                _feed == 2,
                _uptake == 1,
                _dilution == 1,
                _death == 0,
            ],
        )


@theorem
def a_seeded_population_settles_above_the_threshold():
    """For positive capacity choose a positive floor below both initial biomass and capacity."""
    lower = unknown("positive floor", above=0)
    upper = unknown("upper bound", above=0)
    margin = unknown("margin", above=0)
    with given(lower < _capacity, _capacity < upper):
        return settles_at(
            _biomass,
            _reduced,
            at=[(_biomass, _capacity)],
            within=margin,
            lyapunov=(_biomass - _capacity) ** 2,
            box=[(_biomass, lower, upper)],
            always=[_biomass - lower > 0, upper - _biomass > 0],
            example=[lower == 1, _capacity == 2, upper == 4, _biomass == 3, _uptake == 1],
        )


@theorem
def a_population_washes_out_at_or_below_the_threshold():
    """With feed at or below break-even, every positive initial biomass approaches zero."""
    upper = unknown("upper bound", above=0)
    margin = unknown("margin", above=0)
    with given(_capacity <= 0):
        return settles_at(
            _biomass,
            _reduced,
            at=[(_biomass, 0)],
            within=margin,
            lyapunov=_biomass**2,
            box=[(_biomass, 0, upper)],
            always=[_biomass > 0],
            never_falls=[_biomass <= upper],
            example=[_capacity == 0, upper == 2, _biomass == 1, _uptake == 1],
        )


# The table records the fixed initial volume and the published medians from Table 4.
# The zero-width inputs evaluate the printed nominal curves. The coefficients of
# variation describe differences between animals and are listed in the docstrings.
use("sources")
_tumour_data = read_csv_table("tumour_growth_parameters.csv", "benzekry-2014-breast-growth")
_tumour = _tumour_data.rows[0]
_initial_volume = _tumour["initial volume"]
_first_day = quantity("18 day")
_last_day = quantity("38 day")


def _check_tumour_time(time):
    if not _first_day <= time <= _last_day:
        raise ChemError("breast tumour fits take times from day 18 to day 38 after implantation")


@fit(using=(_initial_volume, _tumour["Gompertz a"], _tumour["Gompertz beta"]))
def gompertz_tumour_volume(time):
    """Empirical Gompertz curve for LM2-4 breast carcinoma xenografts in female SCID mice.

    Time is day 18 through day 38 after implantation, the span of the breast data.
    Benzekry et al. (2014), equation 4 and Table 4, fix day-zero volume at
    1 mm³ and report median Gompertz parameters a = 0.56 and beta = 0.0719 per day.
    Their inter-animal coefficients of variation are 18.4% and 26.4%, respectively.
    The curve describes the measurements empirically, with no prediction error bound.
    """
    _check_tumour_time(time)
    a, beta = _tumour["Gompertz a"], _tumour["Gompertz beta"]
    return _initial_volume * exp(a / beta * (1 - exp(-beta * time)))


@fit(using=(_initial_volume, _tumour["logistic capacity"], _tumour["logistic growth"]))
def logistic_tumour_volume(time):
    """Empirical logistic curve for LM2-4 breast carcinoma xenografts in female SCID mice.

    Time is day 18 through day 38 after implantation, the span of the breast data.
    Benzekry et al. (2014), equation 2 and Table 4, fix day-zero volume at
    1 mm³ and report median capacity 1221 mm³ and growth coefficient 0.305 per day.
    Their inter-animal coefficients of variation are 31.4% and 10.2%, respectively.
    The logistic model fit these data poorly and the authors excluded it from
    forecasting. The curve has no prediction error bound.
    """
    _check_tumour_time(time)
    capacity, rate = _tumour["logistic capacity"], _tumour["logistic growth"]
    return capacity / (1 + (capacity / _initial_volume - 1) * exp(-rate * time))
