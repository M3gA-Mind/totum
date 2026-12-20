from fractions import Fraction

import pytest

from totum import ChemError, certificates
from totum.checking.library import LIBRARY, check_once
from totum.prover.witness.book import Book


def test_normal_shock_certificates_replay_from_euler_and_gas_laws() -> None:
    result = check_once(LIBRARY / "bulk" / "normal_shocks.totum.py")
    assert result.ok, result.problems
    laws = {item.name: item for item in result.laws}
    book = Book()
    for name in (
        "normal_shock_velocity",
        "normal_shock_pressure",
        "normal_shock_density",
        "normal_shock_temperature",
        "normal_shock_mach",
    ):
        jump = laws[name]
        assert jump.standing == "derived"
        book.add_law(jump)
    for name in (
        "entropy_slope_on_the_nontrivial_branch",
        "entropy_slope_is_strict_away_from_sonic",
        "the_finite_jump_converges_to_the_cold_front",
    ):
        assert book.add(next(theorem for theorem in result.theorems if theorem.name == name))
    assert not certificates.check(book.data()).problems


def test_normal_shock_at_mach_two_and_at_the_strong_limit() -> None:
    result = check_once(LIBRARY / "bulk" / "normal_shocks.totum.py")
    assert result.ok, result.problems
    laws = {item.name: item for item in result.laws}
    velocity, pressure = laws["normal_shock_velocity"], laws["normal_shock_pressure"]
    gamma = Fraction(7, 5)
    # Density is measured in upstream densities, speed in upstream speeds,
    # and pressure in upstream density times upstream speed squared.
    case = (gamma, Fraction(5, 28), Fraction(8, 3), Fraction(3, 8), Fraction(45, 56))
    assert velocity(*case) and pressure(*case)
    assert not velocity(*case[:3], Fraction(1, 2), case[-1])
    assert not pressure(*case[:-1], 1)
    assert laws["normal_shock_density"](*case)
    assert laws["normal_shock_temperature"](*case, Fraction(27, 16))
    assert laws["normal_shock_mach"](*case, Fraction(1, 3))
    cold = (gamma, 0, 6, Fraction(1, 6), Fraction(5, 6))
    assert velocity(*cold) and pressure(*cold)
    with pytest.raises(ChemError, match="does not cover this case"):
        velocity(gamma, Fraction(5, 7), 1, 1, Fraction(5, 7))


def test_shock_entropy_selects_compression_arbitrarily_close_to_sonic_flow() -> None:
    result = check_once(LIBRARY / "bulk" / "normal_shocks.totum.py")
    assert result.ok, result.problems
    entropy = result.public.normal_shock_entropy_rises
    gamma = Fraction(7, 5)
    tiny = Fraction(1, 10**100)
    assert entropy(gamma, 1 + tiny)
    assert not entropy(gamma, 1 - tiny)
    assert not entropy(gamma, 1)
    with pytest.raises(ChemError, match="does not cover this case"):
        entropy(gamma, Fraction(1, 10))
