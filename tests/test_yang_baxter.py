"""What the six-vertex helpers refuse."""

import pytest

from totum import ChemError, exact, use


def test_six_vertex_needs_a_delta_and_a_ring() -> None:
    chains = use("spin_chains")
    with pytest.raises(ChemError, match="a and b both nonzero"):
        chains.anisotropy(exact(1), exact(0), exact(1))
    with pytest.raises(ChemError, match="whole number of spins"):
        chains.transfer_matrix((exact(2), exact(1), exact(1)), 0)
    assert not chains.transfer_matrices_commute.applies(
        (exact(2), exact(0), exact(1)), (exact(2), exact(1), exact(1)), 4
    )
