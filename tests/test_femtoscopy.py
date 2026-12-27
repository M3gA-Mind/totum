"""Correlations of identical pairs from a small source."""

import pytest

from totum import ChemError, exact, quantity, use


@pytest.mark.library_program("quantum/identical_particles")
def test_pairs_of_identical_particles_bunch_or_avoid_by_their_spin() -> None:
    identical = use("identical_particles")
    constants = use("constants")
    fermi = quantity("2 fm")
    momentum = constants.reduced_planck / fermi
    assert identical.pair_correlation(1, 1, fermi, 0 * momentum) == exact("4/3")
    assert identical.femtoscopy(1, exact("1/3"), fermi, momentum)
    assert identical.pair_correlation(exact("1/2"), 1, fermi, momentum) < 1
    assert not identical.femtoscopy.applies(exact("1/3"), 1, fermi, momentum)
    assert not identical.femtoscopy.applies(0, 1, fermi, quantity("1 m"))
    with pytest.raises(ChemError, match="chaoticity"):
        identical.pair_correlation(0, exact("3/2"), fermi, momentum)
