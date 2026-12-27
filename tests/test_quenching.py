"""What the Lindhard quenching of `stopping` refuses, on a crystal its theorems do not try."""

import pytest

from totum import ChemError, exact, quantity, use


def test_silicon_recoils_are_quenched_as_lindhard_says_and_bad_inputs_are_refused() -> None:
    """For silicon, Z = 14 and A = 28.09, k = 0.133 * 14^(2/3) / sqrt(28.09), about 0.146; at
    10 keV, eps is 0.243 and q is about 0.30. The law refuses a recoil of 200 keV and an atomic
    number of 0, and the reduced energy refuses a recoil that is not an energy."""
    stopping = use("stopping")
    law = stopping.lindhard_quenching_factor
    k = stopping.lindhard_k(14, exact("28.09"))
    recoil = quantity("10 keV")
    q = stopping.lindhard_quenching(recoil, 14, k)
    assert exact("0.145") < k < exact("0.147")
    assert exact("0.29") < q < exact("0.31")
    assert law(q, recoil, 14, k)
    assert not law(q / 2, recoil, 14, k)
    assert not law.applies(q, quantity("200 keV"), 14, k)
    assert not law.applies(q, recoil, 0, k)
    with pytest.raises(ChemError, match="the recoil must be an energy"):
        stopping.reduced_recoil_energy(quantity("10 m"), 14)
