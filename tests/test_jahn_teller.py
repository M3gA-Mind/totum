"""What the Jahn-Teller law in molecular_orbitals refuses, and where the bent molecule rests."""

import pytest

from totum import ChemError, exact, use


@pytest.mark.library_program("chemistry/molecular_orbitals")
def test_a_degenerate_pair_rests_at_coupling_over_stiffness() -> None:
    orbitals = use("molecular_orbitals")
    coupling, stiffness = exact("3/100"), exact("3/10")
    # The bottom is at |F| / K = 1/10 bohr and F² / (2 K) = 3/2000 hartree down.
    assert orbitals.jahn_teller_energy(coupling, stiffness) == exact("3/2000")
    lower, upper = orbitals.jahn_teller_levels(coupling, stiffness, exact("1/10"))
    assert (lower, upper) == (exact("-3/2000"), exact("9/2000"))
    assert orbitals.jahn_teller(-coupling, stiffness, exact("1/10"), exact("5/13"), exact("12/13"))
    assert not orbitals.jahn_teller.applies(coupling, stiffness, exact("1/10"), 1, 1)
    with pytest.raises(ChemError, match="stiffness above zero"):
        orbitals.jahn_teller_energy(coupling, 0)
    with pytest.raises(ChemError, match="not below zero"):
        orbitals.jahn_teller_levels(coupling, stiffness, exact("-1/10"))
