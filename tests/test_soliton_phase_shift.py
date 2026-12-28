"""Two KdV solitons that pass through each other."""

import pytest

from totum import ChemError, exact, use


@pytest.mark.library_program("motion/nonlinear_waves")
def test_the_faster_soliton_jumps_ahead_and_the_slower_falls_back() -> None:
    waves = use("nonlinear_waves")
    assert waves.two_soliton_coefficient(3, 1) == exact("1/4")
    ahead, behind = waves.soliton_phase_shifts(3, 1)
    assert ahead > 0 > behind
    assert waves.solitons_pass_through_with_a_phase_shift(5, exact("1/5"))
    assert not waves.solitons_pass_through_with_a_phase_shift.applies(1, 3)
    assert not waves.solitons_pass_through_with_a_phase_shift.applies(True, 0)
    with pytest.raises(ChemError, match="k1 > k2 > 0"):
        waves.two_soliton_coefficient(2, 2)
