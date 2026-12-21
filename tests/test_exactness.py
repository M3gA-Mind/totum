"""Integer-only helpers used where Python's math functions would accept rounded values."""

from collections.abc import Iterator
from fractions import Fraction

import pytest

from totum import ChemError
from totum.numbers.exactness import integer_product, integer_sumprod, power


class _IndexOnly:
    """An integer-like input with the exact protocol, but no numeric fallback."""

    def __init__(self, number: int) -> None:
        self.number = number

    def __index__(self) -> int:
        return self.number


class _IntOnly:
    """A numeric fallback that must not be accepted as an exact integer."""

    def __int__(self) -> int:
        return 3


def _numbers() -> Iterator[int]:
    yield 2
    yield -3


def test_integer_product_uses_only_index_inputs_and_keeps_empty_product() -> None:
    assert integer_product([2, _IndexOnly(3), -4]) == -24
    assert integer_product(_numbers()) == -6
    assert integer_product([]) == 1


def test_integer_product_rejects_float_and_int_fallback() -> None:
    with pytest.raises(TypeError, match="'float' object cannot be interpreted as an integer"):
        integer_product([1, 2.0])  # type: ignore[list-item]
    with pytest.raises(TypeError, match=r"_IntOnly.*cannot be interpreted as an integer"):
        integer_product([_IntOnly()])  # type: ignore[list-item]


def test_integer_sumprod_uses_only_index_inputs_and_requires_equal_lengths() -> None:
    assert integer_sumprod([2, _IndexOnly(-3)], [4, 5]) == -7
    assert integer_sumprod([], []) == 0
    with pytest.raises(ValueError, match="same length"):
        integer_sumprod([1, 2], [3])


def test_integer_sumprod_rejects_float_and_int_fallback() -> None:
    with pytest.raises(TypeError, match="'float' object cannot be interpreted as an integer"):
        integer_sumprod([1.0], [2])  # type: ignore[list-item]
    with pytest.raises(TypeError, match=r"_IntOnly.*cannot be interpreted as an integer"):
        integer_sumprod([_IntOnly()], [2])  # type: ignore[list-item]


def test_oversized_fraction_power_is_refused_before_exponentiation(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def must_not_raise_to_power(base: Fraction, exponent: int) -> Fraction:
        pytest.fail("the size check must run before exponentiation")

    monkeypatch.setattr(Fraction, "__pow__", must_not_raise_to_power)
    with pytest.raises(ChemError, match="exact result exceeds 2000000 bits"):
        power(Fraction(1, 2), 2_700_000)


def test_exact_power_can_keep_the_binomial_library_denominator() -> None:
    result = power(Fraction(99_997, 100_000), 99_998)
    assert result.denominator.bit_length() == 1_660_931
