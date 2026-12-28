"""What the Bethe level density of `nuclear_reactions` refuses, on a nucleus of its own."""

import pytest

from totum import ChemError, quantity, use


def test_a_heavy_nucleus_has_denser_levels_and_the_law_refuses_a_cold_one() -> None:
    """For A = 200, a = 25 per MeV, at 6 MeV: S = 2 sqrt(150), about 24.5, and the levels are
    under a millielectronvolt apart. The law refuses a nucleus with a E* of 10, and the density
    refuses an excitation that is not an energy."""
    reactions = use("nuclear_reactions")
    a, energy = quantity("25 MeV^-1"), quantity("6 MeV")
    density = reactions.level_density(energy, a)
    assert 24 < reactions.nuclear_entropy(energy, a) < 25
    assert 1 / density < quantity("0.001 eV")
    assert reactions.bethe_level_density(density, energy, a)
    assert not reactions.bethe_level_density(density / 2, energy, a)
    assert not reactions.bethe_level_density.applies(density, quantity("0.4 MeV"), a)
    with pytest.raises(ChemError, match="must be an energy above zero"):
        reactions.level_density(quantity("6 m"), a)
