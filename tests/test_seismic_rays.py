"""What seismic_rays refuses."""

import pytest

from totum import ChemError, quantity, use


def test_a_ray_needs_a_speed_and_must_leave_the_surface() -> None:
    rays = use("seismic_rays")
    speed, gradient = quantity("5 km/s"), quantity("0.02 s^-1")
    with pytest.raises(ChemError, match="the speed must be above zero"):
        rays.ray_parameter(1, 0 * speed)
    with pytest.raises(ChemError, match="never leaves the surface"):
        rays.return_distance(quantity("0.2 s/km"), speed, gradient)
    with pytest.raises(ChemError, match="never leaves the surface"):
        rays.wiechert_herglotz_distance(quantity("0.2 s/km"), speed, gradient)
    with pytest.raises(ChemError, match="the gradient must be above zero"):
        rays.return_distance(quantity("0.1 s/km"), speed, 0 * gradient)


def test_the_inversion_reads_a_steeper_gradient_from_its_own_travel_times() -> None:
    """For v = 6 km/s + 0.05 s^-1 z, the ray of p = 1/9 s/km turns at 60 km, where v = 9 km/s;
    a ray that never leaves the surface is refused with a message."""
    rays = use("seismic_rays")
    v0, g = quantity("6 km/s"), quantity("0.05 s^-1")
    ray = 1 / quantity("9 km/s")
    depth = rays.wiechert_herglotz_depth(ray, v0, g)
    assert abs(depth - quantity("60 km")) < quantity("1 m")
    assert rays.wiechert_herglotz_inversion(quantity("60 km"), ray, v0, g)
    assert not rays.wiechert_herglotz_inversion(quantity("50 km"), ray, v0, g)
    with pytest.raises(ChemError, match="never leaves the surface"):
        rays.wiechert_herglotz_depth(1 / quantity("5 km/s"), v0, g)


def test_attenuation_takes_more_from_high_frequencies_and_refuses_an_empty_ray() -> None:
    rays = use("seismic_rays")
    legs = [(quantity("50 km"), quantity("5 km/s"), 250)]
    t_star = rays.attenuation_time(legs)
    assert t_star == quantity("0.04 s")
    low = rays.amplitude_left(quantity("1 Hz"), t_star)
    high = rays.amplitude_left(quantity("5 Hz"), t_star)
    assert high < low < 1
    assert rays.seismic_attenuation(high, quantity("5 Hz"), legs)
    with pytest.raises(ChemError, match="at least one leg"):
        rays.attenuation_time([])
    with pytest.raises(ChemError, match="quality factor"):
        rays.attenuation_time([(quantity("50 km"), quantity("5 km/s"), -1)])
