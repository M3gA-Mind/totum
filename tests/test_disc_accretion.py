"""What the disc helpers refuse."""

import pytest

from totum import ChemError, exact, quantity, use


def test_a_disc_needs_turbulence_and_a_star_a_field() -> None:
    disc = use("accretion")
    with pytest.raises(ChemError, match="the alpha must be above zero"):
        disc.alpha_viscosity(exact(0), quantity("1 km/s"), quantity("1e9 m"))
    with pytest.raises(ChemError, match="the field must be above zero"):
        disc.magnetospheric_radius(
            quantity("0 T"), quantity("1e9 m"), quantity("2e30 kg"), quantity("1e15 kg/s")
        )
