"""Vortex pairs in a sheet of spins that turn in the plane, and where they come apart."""

import pytest

from totum import ChemError, agrees, exact, quantity, use


def test_the_unbinding_point_scales_with_the_stiffness() -> None:
    spins = use("lined_up_spins")
    stiff, soft = quantity("20 meV"), quantity("10 meV")
    assert agrees(spins.unbinding_temperature(stiff), 2 * spins.unbinding_temperature(soft))
    # 10 meV over 2/pi is about 182 K.
    point = spins.unbinding_temperature(soft)
    assert quantity("181 K") < point < quantity("183 K")
    assert spins.kosterlitz_thouless_point(soft, point)
    assert not spins.kosterlitz_thouless_point(soft, point * exact("0.9"))


def test_a_lone_vortex_costs_nothing_at_the_point_in_any_sheet() -> None:
    spins = use("lined_up_spins")
    coupling = quantity("10 meV")
    point = spins.unbinding_temperature(coupling)
    for size in (10, 1000):
        cold = spins.vortex_free_energy(coupling, point * exact("0.99"), size)
        hot = spins.vortex_free_energy(coupling, point * exact("1.01"), size)
        assert cold > 0 * coupling > hot


def test_the_vortex_programs_refuse_what_has_no_meaning() -> None:
    spins = use("lined_up_spins")
    coupling, hot = quantity("10 meV"), quantity("100 K")
    with pytest.raises(ChemError):
        spins.unbinding_temperature(0 * coupling)
    with pytest.raises(ChemError):
        spins.vortex_free_energy(coupling, 0 * hot, 100)
    with pytest.raises(ChemError):
        spins.vortex_free_energy(coupling, hot, 1)
    assert not spins.kosterlitz_thouless_point.applies(-coupling, hot)
