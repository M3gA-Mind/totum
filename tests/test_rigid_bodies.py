from typing import Any

import pytest

from totum import ChemError, exact, quantity, use


@pytest.fixture
def rigid() -> Any:
    return use("rigid_bodies")


def test_inertia_tensor_includes_products_of_inertia(rigid: Any) -> None:
    mass = quantity("2 kg")
    point = (quantity("1 m"), quantity("-2 m"), quantity("3 m"))
    inertia = quantity("1 kg m^2")
    assert rigid.inertia_tensor([(mass, point)]).rows == (
        (26 * inertia, 4 * inertia, -6 * inertia),
        (4 * inertia, 20 * inertia, 12 * inertia),
        (-6 * inertia, 12 * inertia, 10 * inertia),
    )


def test_free_euler_rates_keep_energy_and_angular_momentum(rigid: Any) -> None:
    moments = tuple(quantity(f"{i} kg m^2") for i in (2, 3, 4))
    spin = tuple(quantity(f"{i} s^-1") for i in (2, 3, 5))
    rates = tuple(exact(a) * quantity("1 s^-2") for a in ("-15/2", "20/3", "-3/2"))
    args = (*moments, *spin, *rates)
    i, j, k = moments
    x, y, z = spin
    a, b, c = rates
    assert rigid.euler_axis(i, j, k, y, z, a)
    assert rigid.euler_axis(j, k, i, z, x, b)
    assert rigid.euler_axis(k, i, j, x, y, c)
    assert rigid.rotational_energy_is_constant(*args)
    assert rigid.spatial_angular_momentum_is_constant(i, j, k, y, z, a)
    assert rigid.spatial_angular_momentum_is_constant(j, k, i, z, x, b)
    assert rigid.spatial_angular_momentum_is_constant(k, i, j, x, y, c)
    assert not rigid.euler_axis(i, j, k, y, z, -a)
    with pytest.raises(ChemError, match="does not cover this case"):
        rigid.euler_axis(0 * i, j, k, y, z, a)


def test_intermediate_axis_is_unstable_with_an_irrational_growth_rate(rigid: Any) -> None:
    moments = tuple(quantity(f"{i} kg m^2") for i in (2, 3, 4))
    spin = quantity("1 s^-1")
    for direction in (spin, -spin):
        growth_squared = rigid.intermediate_axis_growth_squared(*moments, direction)
        assert growth_squared == quantity("1 s^-2") / 8
        first_slope = -direction * spin / 2
        third_slope = -direction * spin / 4
        assert rigid.intermediate_axis_is_unstable(*moments, direction, first_slope, third_slope)
    slope = 0 * spin**2
    assert not rigid.intermediate_axis_is_unstable.applies(*moments, 0 * spin, slope, slope)
    assert not rigid.intermediate_axis_is_unstable.applies(
        moments[1], *moments[1:], spin, slope, slope
    )
