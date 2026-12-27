"""Which frequencies a discrete breather can have on a chain of atoms in wells."""

import pytest

from totum import ChemError, exact, quantity, use


@pytest.mark.library_program("bulk/waves_of_atoms")
def test_a_breather_needs_every_harmonic_outside_the_phonon_band() -> None:
    waves = use("waves_of_atoms")
    v2, phi2, rate = quantity("1 s^-2"), quantity("0.25 s^-2"), quantity("1 s^-1")
    # The band of squared frequencies is 1 to 2 s^-2, so 1 to 1.414 s^-1.
    assert waves.resonant_harmonics(v2, phi2, exact("3/4") * rate) == []
    assert waves.resonant_harmonics(v2, phi2, exact("2/3") * rate) == [2]
    assert waves.resonant_harmonics(v2, phi2, exact("6/5") * rate) == [1]
    assert waves.breather_harmonics_miss_every_phonon(v2, phi2, exact("3/4") * rate, 0)
    assert not waves.breather_harmonics_miss_every_phonon.applies(v2, phi2, exact("2/3") * rate, 0)
    assert not waves.breather_harmonics_miss_every_phonon.applies(v2, phi2, rate, 2)
    assert not waves.breather_harmonics_miss_every_phonon.applies(v2, phi2, quantity("1 m"), 0)
    with pytest.raises(ChemError, match="must be above zero"):
        waves.phonon_band(v2, quantity("0 s^-2"))
