"""Power fractions at a boundary of transparent dielectrics."""

from totum import exact, use


def test_grazing_limits_keep_the_finite_power_ratios() -> None:
    optics = use("polarization")
    assert optics.reflected(1, 2, 0, exact("4/5")) == (1, 1)
    assert optics.reflected(2, 1, exact("4/5"), 0) == (1, 1)
