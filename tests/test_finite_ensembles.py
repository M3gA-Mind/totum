"""Checks at the boundary of the finite ensemble model."""

import pytest

from totum import ChemError, agrees, log, measured, quantity, source, use


def test_canonical_probabilities_do_not_depend_on_the_energy_origin() -> None:
    ensemble = use("canonical_ensemble")
    t = quantity("300 K")
    step = use("constants").boltzmann * t
    states = [0 * step, step]
    shifted = [e - 2 * step for e in states]
    assert agrees(ensemble.mean_energy(shifted, t), ensemble.mean_energy(states, t) - 2 * step)
    assert agrees(ensemble.helmholtz(shifted, t), ensemble.helmholtz(states, t) - 2 * step)
    assert agrees(ensemble.entropy(shifted, t), ensemble.entropy(states, t))


def test_finite_ensembles_refuse_nonphysical_states() -> None:
    ensemble = use("canonical_ensemble")
    t, energy = quantity("1 K"), quantity("1 J")
    with pytest.raises(ChemError, match="at least one microstate"):
        ensemble.partition([], t)
    with pytest.raises(ChemError, match="positive absolute temperature"):
        ensemble.partition([energy], 0 * t)
    for count in (-1, True):
        with pytest.raises(ChemError, match=r"nonnegative whole particle count|True"):
            ensemble.grand_partition([(energy, count)], t, energy)


def test_canonical_pressure_uses_each_states_volume_slope() -> None:
    ensemble = use("canonical_ensemble")
    temperature, zero = quantity("300 K"), quantity("0 J")
    k_t = use("constants").boltzmann * temperature
    states = [(zero, quantity("-4 Pa")), (k_t * log(2), quantity("2 Pa"))]
    assert agrees(ensemble.pressure(iter(states), temperature), quantity("2 Pa"))
    assert ensemble.canonical_pressure(quantity("2 Pa"), states, temperature)
    assert not ensemble.canonical_pressure.applies(quantity("2 Pa"), iter(()), temperature)
    with pytest.raises(ChemError, match="positive absolute temperature"):
        ensemble.pressure(states, quantity("0 K"))
    with pytest.raises(ChemError, match="energy and a volume slope in pressure units"):
        ensemble.pressure([(zero, zero)], temperature)


def test_canonical_normalized_observables_handle_large_energy_offsets() -> None:
    ensemble = use("canonical_ensemble")
    states, temperature = [quantity("1 J")], quantity("300 K")
    assert ensemble.mean_energy(states, temperature) == states[0]
    assert ensemble.helmholtz(states, temperature) == states[0]
    assert ensemble.entropy(states, temperature) == quantity("0 J/K")


def test_canonical_normalization_explains_unresolved_weights() -> None:
    ensemble = use("canonical_ensemble")
    energy = measured(
        "1.000(1) J",
        source("illustrative-broad-energy-uncertainty", "Illustrative broad energy uncertainty"),
    )
    with pytest.raises(ChemError, match="state energies and temperature need tighter bounds"):
        ensemble.mean_energy([energy], quantity("300 K"))
