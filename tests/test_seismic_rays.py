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
