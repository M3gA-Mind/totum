"""What superconducting_contacts refuses."""

import pytest

from totum import ChemError, agrees, exact, pi, quantity, use


def test_a_contact_needs_a_gap_a_barrier_and_an_energy_from_the_fermi_level() -> None:
    contacts = use("superconducting_contacts")
    gap = quantity("1 meV")
    with pytest.raises(ChemError, match="the gap must be above zero"):
        contacts.reflections(gap, 0 * gap, 0)
    with pytest.raises(ChemError, match="not below zero"):
        contacts.reflections(-gap, gap, 0)
    with pytest.raises(ChemError, match="the barrier strength Z is not below zero"):
        contacts.conductance_ratio(gap, gap, -1)
    with pytest.raises(ChemError, match="`barrier` must be a number, not True"):
        contacts.conductance_ratio(gap, gap, True)


def test_an_andreev_level_needs_a_gap_and_a_transparency_that_is_a_chance() -> None:
    contacts = use("superconducting_contacts")
    gap = quantity("1 meV")
    with pytest.raises(ChemError, match="the gap must be above zero"):
        contacts.andreev_level_squared(0 * gap, exact("1/2"), pi)
    with pytest.raises(ChemError, match="a transparency is a chance"):
        contacts.andreev_level_squared(gap, 2, pi)
    with pytest.raises(ChemError, match="a transparency is a chance"):
        contacts.andreev_level_squared(gap, exact("-1/10"), pi)
    with pytest.raises(ChemError, match="`transparency` must be a number, not True"):
        contacts.andreev_level_squared(gap, True, pi)


def test_a_reach_needs_a_length_a_diffusion_constant_an_energy_and_a_temperature() -> None:
    contacts = use("superconducting_contacts")
    diffusion = quantity("30 cm^2/s")
    with pytest.raises(ChemError, match="the length must be above zero"):
        contacts.thouless_energy(quantity("0 m"), diffusion)
    with pytest.raises(ChemError, match="the diffusion constant must be above zero"):
        contacts.thouless_energy(quantity("1 um"), 0 * diffusion)
    with pytest.raises(ChemError, match="the diffusion constant must be above zero"):
        contacts.pair_reach_squared(0 * diffusion, quantity("1 ueV"))
    with pytest.raises(ChemError, match="the energy must be above zero"):
        contacts.pair_reach_squared(diffusion, quantity("0 J"))
    with pytest.raises(ChemError, match="the temperature must be above zero"):
        contacts.thermal_energy(quantity("0 K"))


def test_the_andreev_level_runs_from_the_gap_edge_down_to_the_fermi_level() -> None:
    """A shut channel sits at the gap at every phase; a fully open one reaches zero at pi."""
    contacts = use("superconducting_contacts")
    gap = quantity("1 meV")
    assert contacts.andreev_level_squared(gap, 0, pi) == gap**2
    assert contacts.andreev_level_squared(gap, 1, exact(0)) == gap**2
    assert contacts.andreev_level_squared(gap, 1, pi) < gap**2 * exact("1e-30")
    half = contacts.andreev_level_squared(gap, exact("1/2"), pi)
    assert agrees(half, gap**2 / 2)
    assert half < contacts.andreev_level_squared(gap, exact("1/4"), pi)


def test_the_level_is_periodic_in_the_phase_and_even_about_it() -> None:
    """The spectrum repeats every 2 pi and does not care which way the phase runs."""
    contacts = use("superconducting_contacts")
    gap, tau = quantity("1 meV"), exact("3/4")
    for phase in (pi / 3, pi / 2, 5 * pi / 6):
        assert agrees(
            contacts.andreev_level_squared(gap, tau, phase),
            contacts.andreev_level_squared(gap, tau, phase + 2 * pi),
        )
        assert agrees(
            contacts.andreev_level_squared(gap, tau, phase),
            contacts.andreev_level_squared(gap, tau, -phase),
        )


def test_the_reach_shrinks_as_the_square_root_of_the_temperature() -> None:
    """Four times the temperature halves the thermal length, so quarters its square."""
    contacts = use("superconducting_contacts")
    diffusion = quantity("30 cm^2/s")
    warm = contacts.pair_reach_squared(diffusion, contacts.thermal_energy(quantity("4 K")))
    cold = contacts.pair_reach_squared(diffusion, contacts.thermal_energy(quantity("1 K")))
    assert agrees(cold, 4 * warm)
    assert agrees(
        contacts.pair_reach_squared(
            diffusion, contacts.thouless_energy(quantity("1 um"), diffusion)
        ),
        quantity("1 um") ** 2,
    )


def test_a_ballistic_contact_is_outside_the_dirty_limit() -> None:
    """The law covers a metal whose pairs reach farther than an electron flies between
    collisions; when the mean free path is the longer of the two it is refused."""
    contacts = use("superconducting_contacts")
    law = contacts.pairs_reach_the_thermal_length_in_a_dirty_metal
    diffusion, kelvin = quantity("30 cm^2/s"), quantity("1 K")
    assert law.applies(quantity("100 nm"), diffusion, kelvin, quantity("16 nm"))
    assert not law.applies(quantity("10 nm"), diffusion, kelvin, quantity("16 nm"))
    assert not law.applies(quantity("100 nm"), diffusion, kelvin, quantity("0 nm"))


def test_a_long_junction_is_outside_the_short_junction_law() -> None:
    """The short-junction spectrum needs a gap far below the correlation energy."""
    contacts = use("superconducting_contacts")
    law = contacts.a_short_junction_holds_one_andreev_level_for_each_channel
    gap = quantity("1 meV")
    assert law.applies(gap, gap, exact("1/2"), pi, 1000 * gap)
    assert not law.applies(gap, gap, exact("1/2"), pi, gap)
    assert not law.applies(gap, gap, exact("1/2"), pi, 99 * gap)
