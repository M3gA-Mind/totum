"""What the walker helpers refuse."""

import pytest

from totum import ChemError, agrees, exact, quantity, use


def test_walkers_need_a_spring_an_interval_and_a_kind_of_end() -> None:
    fluct = use("fluctuations")
    um, d = quantity("1 um"), quantity("1 um^2/s")
    with pytest.raises(ChemError, match="the damping must be above zero"):
        fluct.ou_variance(quantity("1 s"), quantity("0 s^-1"), d)
    with pytest.raises(ChemError, match="start inside the interval"):
        fluct.mean_first_passage(5 * um, 4 * um, d)
    with pytest.raises(ChemError, match="fold, pitchfork or transcritical"):
        fluct.recovery_rate(exact(1), "hopf")


def test_a_record_sampled_twice_as_often_is_twice_as_correlated_in_log() -> None:
    """exp(-gamma dt): halving dt halves the log of the lag-one autocorrelation; a recovery rate
    or interval of zero is refused by the law and by the function, with a message, and the law
    takes a rate and interval in units only when gamma dt has none."""
    fluctuations = use("fluctuations")
    law = fluctuations.slowing_down_raises_autocorrelation
    gamma, dt = exact("1/50"), exact(2)
    alpha = fluctuations.lag_correlation(gamma, dt)
    half = fluctuations.lag_correlation(gamma, dt / 2)
    assert agrees(half**2, alpha)
    assert law(alpha, gamma, dt)
    assert not law(half, gamma, dt)
    assert not law.applies(alpha, 0 * gamma, dt)
    with pytest.raises(ChemError, match="rate must be above zero"):
        fluctuations.lag_correlation(0 * gamma, dt)
    assert not law.applies(alpha, gamma, 0 * dt)
    with pytest.raises(ChemError, match="interval must be above zero"):
        fluctuations.lag_correlation(gamma, 0 * dt)
    assert law.applies(alpha, quantity("0.02 s^-1"), quantity("2 s"))
    assert not law.applies(alpha, quantity("0.02 m"), quantity("2 s"))
