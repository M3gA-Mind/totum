"""Bounded optical models and the ranges of their laws."""

import pytest

from totum import ChemError, agrees, amplitude, exact, measured, pi, quantity, sqrt, use


def test_a_prism_accepts_a_bounded_index() -> None:
    optics = use("optics")
    index = sqrt(exact(2))
    apex = pi / 3
    deviation = optics.minimum_deviation(index, apex)
    assert agrees(deviation, pi / 6)
    assert optics.prism_minimum_deviation(index, apex, deviation)
    assert not optics.prism_minimum_deviation(index, apex, pi / 8)


def test_a_prism_refuses_total_reflection_and_the_wrong_angle_branch() -> None:
    optics = use("optics")
    with pytest.raises(ChemError, match="symmetric ray must pass below grazing incidence"):
        optics.minimum_deviation(exact(3), pi / 3)
    with pytest.raises(ChemError, match="external angle below grazing"):
        optics.prism_minimum_deviation(sqrt(exact(2)), pi / 3, pi)


def test_lorentz_response_is_complex_and_refuses_an_undamped_pole() -> None:
    dielectrics = use("dielectrics")
    omega, resonance = quantity("2 s^-1"), quantity("3 s^-1")
    damping, strength = quantity("1 s^-1"), quantity("29 s^-2")
    response = dielectrics.lorentz_permittivity(omega, resonance, damping, strength)
    assert response == amplitude(6, 2)
    uncertain = measured("3.0(1) s^-1", "synthetic frequency centered on resonance")
    for at_pole in (resonance, uncertain):
        with pytest.raises(ChemError, match="exclude an undamped resonance"):
            dielectrics.lorentz_permittivity(at_pole, resonance, 0 * damping, strength)


def test_sellmeier_accepts_a_bounded_wavelength_and_refuses_a_pole() -> None:
    dielectrics = use("dielectrics")
    uv = quantity("300 nm")
    bands = ((1, uv),)
    wavelength = measured("600(1) nm", "synthetic wavelength for bound propagation")
    index = dielectrics.sellmeier_index(wavelength, bands)
    assert index.error > 0
    assert agrees(index, sqrt(exact("7/3")))
    for at_pole in (uv, measured("300(1) nm", "synthetic wavelength centered on the pole")):
        with pytest.raises(ChemError, match="exclude a Sellmeier pole"):
            dielectrics.sellmeier_index(at_pole, bands)


def test_the_derived_dielectric_laws_use_their_named_core_premises() -> None:
    dielectrics = use("dielectrics")
    cases = (
        (dielectrics.clausius_mossotti, (exact("3/2"), 4), (3, 4)),
        (dielectrics.lorentz_lorenz, (exact("3/2"), 4, 2), (3, 4, 2)),
        (dielectrics.sellmeier_band, (2, 1, 3, 4), (1, 1, 3, 4)),
        (
            dielectrics.sellmeier_normal_dispersion,
            (2, 3, 1, 1, exact("4/3"), exact("9/8")),
            (2, 3, exact("5/2"), 1, 0, 0),
        ),
        (dielectrics.ac_drude_real, (1, 2, -2, 2), (0, 2, -2, 2)),
        (dielectrics.ac_drude_imaginary, (1, 2, -2, 2), (0, 2, -2, 2)),
    )
    for law, valid, outside in cases:
        assert law.declaration.proof is not None
        assert law.declaration.applications
        assert law(*valid)
        assert not law.applies(*outside)


def test_drude_uses_the_electron_plasma_frequency_without_the_dc_limit() -> None:
    dielectrics = use("dielectrics")
    density = quantity("1e25 m^-3")
    omega = use("plasma").plasma_frequency(density)
    time = 2 / omega
    response = dielectrics.drude_permittivity(omega, density, time)
    assert agrees(response.re, exact("1/5"))
    assert agrees(response.im, exact("2/5"))
    with pytest.raises(ChemError, match="angular frequency and collision time must be positive"):
        dielectrics.drude_permittivity(0 * omega, density, time)


def test_kramers_kronig_checks_the_static_integral_of_a_critically_damped_oscillator() -> None:
    dielectrics = use("dielectrics")
    # In inverse seconds, omega0=1, gamma=2 and strength=1 give
    # Im chi(u)/u = 2/(1 + u^2)^2. An antiderivative is atan(u) + u/(1 + u^2).
    case = (quantity("0 s^-1"), quantity("1 s^-1"), quantity("2 s^-1"), quantity("1 s^-2"))
    assert dielectrics.kramers_kronig(*case, pi / 2)
    assert not dielectrics.kramers_kronig(*case, pi / 3)
    assert not dielectrics.kramers_kronig.applies(*case[:2], 0 * case[2], case[3], pi / 2)


def test_debye_relaxation_resolves_static_response_and_loss() -> None:
    dielectrics = use("dielectrics")
    time = quantity("1 s")
    assert dielectrics.debye_permittivity(quantity("0 s^-1"), time, 5, 1) == amplitude(5)
    assert dielectrics.debye_permittivity(quantity("2 s^-1"), time, 5, 1) == amplitude(
        exact("9/5"), exact("8/5")
    )
    with pytest.raises(ChemError, match="static at least fast and fast positive"):
        dielectrics.debye_permittivity(quantity("1 s^-1"), time, 1, 5)
