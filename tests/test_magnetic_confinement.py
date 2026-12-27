import pytest

from totum import ChemError, agrees, exact, quantity, use


def test_greenwald_density_scales_with_current_density() -> None:
    tokamak = use("magnetic_confinement")
    current, radius = quantity("1 MA"), quantity("1 m")
    n_g = tokamak.greenwald_density(current, radius)
    # 1 MA over pi square metres: 1e20 / pi per m^3.
    assert quantity("3.18e19 m^-3") < n_g < quantity("3.19e19 m^-3")
    assert tokamak.greenwald_limit(n_g, current, radius)
    assert agrees(tokamak.greenwald_density(2 * current, radius), 2 * n_g)
    assert agrees(tokamak.greenwald_density(current, 2 * radius), n_g / 4)
    assert not tokamak.greenwald_limit(2 * n_g, current, radius)


def test_greenwald_fraction_tells_which_side_of_the_limit() -> None:
    tokamak = use("magnetic_confinement")
    current, radius = quantity("15 MA"), quantity("2.0 m")
    n_g = tokamak.greenwald_density(current, radius)
    assert agrees(tokamak.greenwald_fraction(exact("0.85") * n_g, current, radius), exact("0.85"))
    assert tokamak.below_greenwald(exact("0.85") * n_g, current, radius)
    assert not tokamak.below_greenwald(exact("1.5") * n_g, current, radius)


def test_greenwald_limit_refuses_a_column_without_current_or_size() -> None:
    law = use("magnetic_confinement").greenwald_limit
    density = quantity("1e20 m^-3")
    assert not law.applies(density, quantity("0 MA"), quantity("2 m"))
    assert not law.applies(density, quantity("-1 MA"), quantity("2 m"))
    assert not law.applies(density, quantity("15 MA"), quantity("0 m"))
    with pytest.raises(ChemError, match="does not cover this case"):
        law(density, quantity("0 MA"), quantity("2 m"))
