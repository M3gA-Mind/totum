"""What the walker helpers refuse."""

import pytest

from totum import ChemError, exact, quantity, use


def test_walkers_need_a_spring_an_interval_and_a_kind_of_end() -> None:
    fluct = use("fluctuations")
    um, d = quantity("1 um"), quantity("1 um^2/s")
    with pytest.raises(ChemError, match="the damping must be above zero"):
        fluct.ou_variance(quantity("1 s"), quantity("0 s^-1"), d)
    with pytest.raises(ChemError, match="start inside the interval"):
        fluct.mean_first_passage(5 * um, 4 * um, d)
    with pytest.raises(ChemError, match="fold, pitchfork or transcritical"):
        fluct.recovery_rate(exact(1), "hopf")
