"""The Komar mass of `einstein_equations` on a metric its theorems do not try, and its range."""

from typing import Any

from totum import agrees, exact, use


def test_a_cosmological_constant_takes_komar_mass_away_with_distance() -> None:
    """Around a mass M = 1 in a space with a constant L = 3/10000, A = F = 1 - 2/r - L r^2/3,
    and the Komar mass inside r is M - L r^3/3: 9/10 at r = 10. The law refuses a sphere inside
    the horizon and one beyond the cosmological horizon."""
    gravity = use("einstein_equations")
    stretch = exact("3/10000")

    def f(r: Any) -> Any:
        return 1 - 2 / r - stretch * r**2 / 3

    assert agrees(gravity.komar_mass_at(f, f, exact(10)), exact("9/10"))
    assert gravity.komar_mass(exact("9/10"), f, f, exact(10))
    assert not gravity.komar_mass(1, f, f, exact(10))
    assert not gravity.komar_mass.applies(1, f, f, exact(1))
    assert not gravity.komar_mass.applies(1, f, f, exact(200))
