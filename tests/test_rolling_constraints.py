"""What the Chaplygin sleigh refuses, and what its laws say for a few bodies."""

import pytest

from totum import ChemError, exact, quantity, use


@pytest.mark.library_program("motion/rolling_constraints")
def test_a_sleigh_needs_a_body_that_can_turn() -> None:
    sleigh = use("rolling_constraints")
    m, still, spin = quantity("1 kg"), quantity("0 m/s"), quantity("1 s^-1")
    with pytest.raises(ChemError, match="the mass must be above zero"):
        sleigh.sleigh_rates(quantity("0 kg"), quantity("1 kg m^2"), quantity("1 m"), still, spin)
    with pytest.raises(ChemError, match="no turning inertia"):
        sleigh.sleigh_rates(m, quantity("0 kg m^2"), quantity("0 m"), still, spin)
    with pytest.raises(ChemError, match="the turn rate must have the unit"):
        sleigh.sleigh_rates(m, quantity("1 kg m^2"), quantity("1 m"), still, quantity("1 m"))
    with pytest.raises(ChemError, match="`stretch` must be a number"):
        sleigh.sleigh_rolls_out(m, quantity("1 kg m^2"), quantity("1 m"), quantity("1 m/s"), True)


@pytest.mark.library_program("motion/rolling_constraints")
def test_the_sleigh_ends_with_its_centre_of_mass_ahead() -> None:
    sleigh = use("rolling_constraints")
    m, inertia, spin = quantity("2 kg"), quantity("1 kg m^2"), quantity("2 s^-1")
    behind = sleigh.sleigh_final_speed(
        m, inertia, exact("-1/2") * quantity("1 m"), quantity("1 m/s"), spin
    )
    # J + m a² = 3/2 kg m², so V² = 1 + (3/2)(4)/2 = 4 m²/s².
    assert behind == quantity("-2 m/s")
    none, back, ahead = quantity("0 s^-1"), quantity("-1 m/s"), quantity("1 m/s")
    for offset, speed in ((quantity("1 m"), back), (quantity("-1 m"), ahead)):
        assert sleigh.sleigh_final_speed(m, inertia, offset, speed, none) == speed
    with pytest.raises(ChemError, match="circles for ever"):
        sleigh.sleigh_final_speed(m, inertia, quantity("0 m"), quantity("0 m/s"), spin)
    assert sleigh.blade_constraint_cannot_be_integrated(exact("-5/13"), exact("12/13"))
