import pytest

from totum import ChemError, agrees, amplitude, exact, measured, pi, quantity, source, use

REFERENCE = source("test-wavelength-calibration", "Illustrative wavelength calibration")


def test_a_measured_wavelength_carries_its_bound_through_prism_optics() -> None:
    optics = use("optics")
    wavelength = measured("550.0(2) nm", REFERENCE)
    index = optics.fused_silica_index(wavelength)
    after = optics.sine_after(1, pi / 6, index)
    deviation = optics.minimum_deviation(index, pi / 3)
    assert all(
        REFERENCE in value.sources and value.error > exact("1e-7")
        for value in (index, after, deviation)
    )
    assert optics.prism_minimum_deviation(index, pi / 3, deviation)
    assert agrees(after * index, exact("1/2"))


def test_lorentz_permittivity_supplies_the_displacement_in_maxwell() -> None:
    dielectric, maxwell = use("dielectrics"), use("maxwell")
    omega = quantity("1 s^-1")
    permittivity = dielectric.lorentz_permittivity(omega, 2 * omega, omega, 10 * omega**2)
    zero = (0, 0, 0)
    d_electric = ((0, 0, amplitude(0, 2)), zero, zero)
    d_magnetic = (zero, (0, 0, amplitude(0, 4)), zero)
    assert maxwell.matter_maxwell(
        1, (1, 0, 0), (0, 2, 0), d_electric, d_magnetic, permittivity, 0, (-1, 0, 0)
    )


def test_fused_silica_rejects_a_wavelength_bound_outside_the_fit() -> None:
    optics = use("optics")
    for wavelength in (quantity("200 nm"), measured("210(1) nm", REFERENCE)):
        with pytest.raises(ChemError, match=r"needs a wavelength from 0\.21 to 3\.71 um"):
            optics.fused_silica_index(wavelength)


def test_fused_silica_accepts_the_endpoints_of_the_fit() -> None:
    optics = use("optics")
    for wavelength in (quantity("210 nm"), quantity("3710 nm")):
        assert optics.fused_silica_index(wavelength) > 1


def test_fused_silica_requires_a_length() -> None:
    optics = use("optics")
    with pytest.raises(ChemError, match="the fused silica wavelength must be a length"):
        optics.fused_silica_index(quantity("1 s"))
