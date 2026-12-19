from totum import agrees, amplitude, exact, measured, pi, quantity, use


def test_a_measured_wavelength_carries_its_bound_through_prism_optics() -> None:
    optics = use("optics")
    wavelength = measured("550.0(2) nm", "test wavelength calibration")
    index = optics.fused_silica_index(wavelength)
    after = optics.sine_after(1, pi / 6, index)
    deviation = optics.minimum_deviation(index, pi / 3)
    assert all(
        value.measured and value.error > exact("1e-7") for value in (index, after, deviation)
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
