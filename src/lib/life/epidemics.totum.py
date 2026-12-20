"""The closed, homogeneously mixed susceptible-infectious-removed (SIR) model.

S, I, and R are dimensionless population counts in a common scale. Positive constant beta
and gamma are rates per unit time. New infections move from S to I at beta S I, and
removals move from I to R at gamma I. There are no births or returns to susceptibility.
The equations follow Kermack and McKendrick (1927), doi:10.1098/rspa.1927.0118.
"""

_counting = use("counting")


def sir_rates(susceptible, infectious, transmission, removal):
    """Return the rates of susceptible, infectious, and removed counts, in that order."""
    _counting.no_truth_values(
        susceptible=susceptible, infectious=infectious, transmission=transmission, removal=removal
    )
    infections = transmission * susceptible * infectious
    removals = removal * infectious
    return -infections, infections - removals, removals


def _sir_range(rate, susceptible, infectious, transmission, removal):
    """Nonnegative counts S and I and positive inverse-time transmission and removal rates."""
    _counting.no_truth_values(
        rate=rate,
        susceptible=susceptible,
        infectious=infectious,
        transmission=transmission,
        removal=removal,
    )
    per_time = quantity("0 s^-1")
    return (
        all(
            isinstance(value, Quantity | Unknown) and value.dimension == per_time.dimension
            for value in (transmission, removal)
        )
        and susceptible >= 0
        and infectious >= 0
        and transmission > per_time
        and removal > per_time
    )


_KERMACK_MCKENDRICK = (
    "Kermack and McKendrick, Proc. R. Soc. A 115:700 (1927), doi:10.1098/rspa.1927.0118"
)


@law(when=_sir_range, source=_KERMACK_MCKENDRICK)
def sir_susceptible_rate(rate, susceptible, infectious, transmission, removal):
    """Susceptibles decrease at the rate of new infections, beta S I."""
    return rate == sir_rates(susceptible, infectious, transmission, removal)[0]


@law(when=_sir_range, source=_KERMACK_MCKENDRICK)
def sir_infectious_rate(rate, susceptible, infectious, transmission, removal):
    """Infectious counts gain new infections and lose removals, so I' = beta S I - gamma I."""
    return rate == sir_rates(susceptible, infectious, transmission, removal)[1]


@law(when=_sir_range, source=_KERMACK_MCKENDRICK)
def sir_removed_rate(rate, susceptible, infectious, transmission, removal):
    """Removed counts increase at the rate gamma I."""
    return rate == sir_rates(susceptible, infectious, transmission, removal)[2]


@theorem
def sir_rate_laws_check_the_model_range():
    """Check all three rates at one state, and refuse a state with a negative count."""
    one = quantity("1 s^-1")
    return (
        sir_susceptible_rate(-2 * one, 2, 1, one, one)
        and sir_infectious_rate(one, 2, 1, one, one)
        and sir_removed_rate(one, 2, 1, one, one)
        and not sir_susceptible_rate.applies(one, 1, -1, one, one)
        and not sir_infectious_rate.applies(one, 1, -1, one, one)
        and not sir_removed_rate.applies(one, 1, -1, one, one)
    )


_s = unknown("S", role="state", description="susceptible count")
_i = unknown("I", role="state", description="infectious count")
_r = unknown("R", role="state", description="removed count")
_beta = unknown("beta", "s^-1", above=0, description="transmission coefficient")
_gamma = unknown("gamma", "s^-1", above=0, description="removal rate per infectious individual")
_s_rate, _i_rate, _r_rate = sir_rates(_s, _i, _beta, _gamma)
_sir_motion = motion([(_s, _s_rate), (_i, _i_rate), (_r, _r_rate)])


@theorem
def sir_infections_rise_above_threshold():
    """When I is positive and beta S exceeds gamma, I has a positive instantaneous rate."""
    with given(_i > 0, _beta * _s > _gamma):
        return show(_i_rate > 0, using=[_i * (_beta * _s - _gamma) > 0])


@theorem
def sir_infections_do_not_rise_at_or_below_threshold():
    """When I is positive and beta S is at most gamma, I has a nonpositive instantaneous rate."""
    with given(_i > 0, _beta * _s <= _gamma):
        return show(_i_rate <= 0, using=[_i * (_gamma - _beta * _s) >= 0])


@theorem
def sir_keeps_its_logarithmic_quantity():
    """S + I - (gamma / beta) log S keeps its initial value whenever S starts positive."""
    initial = unknown("initial", description="value of the conserved quantity at the start")
    with given(_s > 0):
        conserved = _s + _i - (_gamma / _beta) * log(_s)
    return lasts(
        _sir_motion,
        always=[_s > 0],
        never_falls=[conserved >= initial, conserved <= initial],
        example=[
            _s == 1,
            _i == 1,
            _r == 0,
            _beta == quantity("1 s^-1"),
            _gamma == quantity("1 s^-1"),
            initial == 2,
        ],
    )
