"""Check the continuum wave models and replay their named derivations."""

from fractions import Fraction

import pytest

from totum import ChemError, agrees, certificates, quantity
from totum.library import LIBRARY, check_once
from totum.witness import Book


def test_linear_wave_and_interface_derivations_replay() -> None:
    result = check_once(LIBRARY / "motion" / "waves.totum.py")
    assert result.ok, result.problems
    book = Book()
    laws = {law.name: law for law in result.laws}
    for name in ("linear_dispersion", "interface_reflection", "interface_transmission"):
        assert laws[name].standing == "derived"
        book.add_law(laws[name])
    for theorem in result.theorems:
        if theorem.name == "a_plane_wave_has_the_wave_equation_residual":
            assert book.add(theorem)
    data = book.data()
    assert len(data["theorems"]) == 1
    assert not certificates.check(data).problems


def test_wave_speeds_and_interface_conventions() -> None:
    waves = check_once(LIBRARY / "motion" / "waves.totum.py").public
    speed = quantity("3 m/s")
    k = quantity("2 m^-1")
    omega = quantity("6 Hz")
    assert waves.linear_dispersion(omega, k, speed)
    assert not waves.linear_dispersion(2 * omega, k, speed)
    assert not waves.linear_dispersion.applies(omega, 0 * k, speed)
    assert waves.phase_velocity(omega, k) == speed
    with pytest.raises(ChemError, match="wavenumber must be above zero"):
        waves.phase_velocity(omega, 0 * k)
    assert waves.d_alembert(lambda x: x**2, lambda x: x, 3, 2, 1) == 6

    first, second = quantity("1 kg/s"), quantity("3 kg/s")
    assert waves.interface_coefficients(first, second) == (
        Fraction(-1, 2),
        Fraction(1, 2),
        Fraction(1, 4),
        Fraction(3, 4),
    )
    assert waves.interface_coefficients(first, first) == (0, 1, 0, 1)
    with pytest.raises(ChemError, match="admittance must be above zero"):
        waves.interface_coefficients(first, 0 * second)
    sound = waves.sound_impedance(quantity("2 kg/m^3"), speed)
    assert sound == quantity("6 Pa s/m")
    assert waves.sound_intensity(quantity("6 W/m^2"), quantity("6 Pa"), sound)
    assert agrees(waves.sound_level(quantity("0.001 W/m^2")).level, 90)
