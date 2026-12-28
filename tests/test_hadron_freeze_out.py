"""Thermal yields of hadrons and antihadrons at chemical freeze-out."""

import pytest

from totum import ChemError, exact, use


@pytest.mark.library_program("particles/hadrons")
def test_an_antihadron_trails_by_the_square_of_its_fugacity() -> None:
    hadrons = use("hadrons")
    omega = hadrons.hadron(3334)
    # Three strange quarks: B = 1 and S = -3, so the fugacity is 2 / 3^3.
    assert hadrons.thermal_fugacity(omega, 2, 1, 3, 1) == exact("2/27")
    assert hadrons.antiparticles_freeze_out_by_the_square_of_the_fugacity(3334, 2, 1, 3, 1)
    assert hadrons.antiparticles_freeze_out_by_the_square_of_the_fugacity(411, 1, 2, 1, 5)
    assert not hadrons.antiparticles_freeze_out_by_the_square_of_the_fugacity.applies(1, 2, 1, 1, 1)
    with pytest.raises(ChemError, match="exact number above zero"):
        hadrons.thermal_fugacity(omega, exact("-1"), 1, 1, 1)
    with pytest.raises(ChemError, match="must be a number"):
        hadrons.thermal_fugacity(omega, True, 1, 1, 1)
