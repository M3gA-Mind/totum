"""Luttinger's theorem: the sphere of filled waves counts every electron."""

import pytest

from totum import ChemError, agrees, quantity, use


def test_the_fermi_sphere_counts_the_electrons_of_sodium() -> None:
    gas = use("electron_gas")
    density = quantity("2.65e28 m^-3")
    k = gas.fermi_wavenumber(density)
    # Sodium's free-electron Fermi wave number is about 0.92 per angstrom.
    assert quantity("0.91e10 m^-1") < k < quantity("0.93e10 m^-1")
    assert gas.luttinger_volume(density, k)
    assert not gas.luttinger_volume(2 * density, k)


def test_equal_spins_fill_one_wider_sphere() -> None:
    gas = use("electron_gas")
    density = quantity("1e28 m^-3")
    paired, equal = gas.fermi_wavenumber(density), gas.fermi_wavenumber(density, 1)
    assert agrees(equal**3, 2 * paired**3)
    assert gas.luttinger_volume(density, equal, 1)


def test_the_count_refuses_what_has_no_meaning() -> None:
    gas = use("electron_gas")
    with pytest.raises(ChemError, match="must be above zero"):
        gas.fermi_wavenumber(quantity("0 m^-3"))
    with pytest.raises(ChemError, match="one or two spheres"):
        gas.fermi_wavenumber(quantity("1e28 m^-3"), 3)
    density = quantity("1e28 m^-3")
    k = gas.fermi_wavenumber(density)
    for case in ((0 * density, k), (density, 0 * k), (density, k, 3)):
        with pytest.raises(ChemError, match="does not cover this case"):
            gas.luttinger_volume(*case)
