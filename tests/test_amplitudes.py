import operator

import pytest

from chemlean import Amplitude, ChemError, agrees, amplitude, angle, phase, pi, quantity, sqrt

I_UNIT = amplitude(0, 1)


def test_amplitudes_follow_complex_arithmetic() -> None:
    a, b = amplitude(1, 2), amplitude(3, -1)
    assert a + b == amplitude(4, 1)
    assert a - b == amplitude(-2, 3)
    assert 1 - a == amplitude(0, -2)
    assert a * b == amplitude(5, 5)
    assert 2 * a / 4 == amplitude(1, 2) / 2
    assert I_UNIT * I_UNIT == -1
    assert a.conjugate == amplitude(1, -2)
    assert sum([a, b]) == a + b
    assert a != b
    assert hash(a) == hash(amplitude(1, 2))
    assert str(a) == "(1) + i (2)"


def test_probability_is_the_squared_size() -> None:
    assert amplitude(3, 4).probability == 25
    assert agrees(phase(7).probability, 1)


def test_opposite_phases_cancel() -> None:
    assert agrees((phase(0) + phase(pi)).probability, 0)
    assert agrees((phase(0) + phase(0)).probability, 4)


def test_amplitudes_may_have_units() -> None:
    root = sqrt(quantity("4 m^-2"))
    assert amplitude(root).probability == quantity("4 m^-2")
    with pytest.raises(ChemError, match="need the same unit"):
        amplitude(quantity("1 m"), quantity("1 s"))


def test_rejects_floats() -> None:
    with pytest.raises(ChemError, match="write two exact numbers"):
        amplitude(0.5)  # type: ignore[arg-type]
    with pytest.raises(ChemError, match="cannot compare"):
        assert I_UNIT == 0.5
    for action in (operator.add, operator.sub, operator.mul, operator.truediv):
        with pytest.raises(TypeError):
            action(I_UNIT, 0.5)


def test_is_exported_as_a_type() -> None:
    assert isinstance(I_UNIT, Amplitude)


def test_a_quantity_may_come_before_an_amplitude() -> None:
    half = quantity("0.5 m")
    path = amplitude(quantity("1 m"), quantity("2 m"))
    assert half + path == path + half == amplitude(quantity("1.5 m"), quantity("2 m"))
    assert half - path == amplitude(quantity("-0.5 m"), quantity("-2 m"))
    with pytest.raises(ChemError, match="cannot add"):
        half + 0.5
    with pytest.raises(ChemError, match="cannot subtract"):
        half - "1 m"


def test_a_quantity_is_an_amplitude_without_an_imaginary_part() -> None:
    real = quantity("-3 m")
    assert (real.re, real.im, real.conjugate) == (real, quantity("0 m"), real)
    assert real.probability == amplitude(real).probability == quantity("9 m^2")


def test_an_amplitude_without_an_imaginary_part_hashes_like_the_number_it_equals() -> None:
    metre = quantity("2 m")
    assert amplitude(2) == 2 and hash(amplitude(2)) == hash(2)
    assert amplitude(metre) == metre and hash(amplitude(metre)) == hash(metre)
    assert len({amplitude(1, 2), amplitude(1, -2), amplitude(1)}) == 3


def test_a_phase_is_of_a_number_of_radians_and_not_of_a_symbolic_angle() -> None:
    """`sin` and `cos` of an unknown angle are exact formulas, and no part of an amplitude."""
    with pytest.raises(ChemError, match="`phase` takes an angle in radians that is a number"):
        phase(angle("u"))
