"""What Julliere's magnetoresistance refuses."""

import pytest

from totum import ChemError, exact, use


@pytest.mark.library_program("bulk/spin_transport")
def test_a_tunnel_junction_needs_states_and_a_current() -> None:
    spins = use("spin_transport")
    with pytest.raises(ChemError, match="cannot be below zero"):
        spins.spin_polarization(-1, 2)
    with pytest.raises(ChemError, match="no states at the Fermi level"):
        spins.spin_polarization(0, 0)
    with pytest.raises(ChemError, match="TMR is infinite"):
        spins.julliere_tmr(1, 1)
    with pytest.raises(ChemError, match="between -1 and 1"):
        spins.julliere_tmr(exact("3/2"), 0)
    with pytest.raises(ChemError, match="`majority` must be a number"):
        spins.spin_polarization(True, 1)


@pytest.mark.library_program("bulk/spin_transport")
def test_a_half_metal_doubles_what_its_partner_gives() -> None:
    spins = use("spin_transport")
    # P1 = 1 and P2 = 3/5 give 2 (3/5) / (2/5) = 3: the resistance quadruples.
    assert spins.julliere_tmr(1, exact("3/5")) == 3
    assert spins.julliere(1, 0, 4, 1)
