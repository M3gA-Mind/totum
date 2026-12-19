"""The geometry accepted by the D3 dispersion program."""

import pytest

from totum import H, He, ChemError, use


def test_d3_requires_an_element_and_three_exact_coordinates() -> None:
    energy = use("d3_dispersion").energy
    with pytest.raises(ChemError, match="give each D3"):
        energy([(H, (0, 0, 0)), (H, (0, 0, 0))], "pbe")
    with pytest.raises(ChemError, match="uses atoms of H, C, N, and O"):
        energy([(He, (0, 0, 0))], "pbe")
    with pytest.raises(ChemError, match="three exact coordinates"):
        energy([(H, (True, 0, 0))], "pbe")
    with pytest.raises(ChemError, match="give an element and a position"):
        energy([(H, 0)], "pbe")
    with pytest.raises(ChemError, match="give 'pbe' or 'pbe0'"):
        energy([(H, (0, 0, 0))], "local")
