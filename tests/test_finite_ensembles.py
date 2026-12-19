"""Checks at the boundary of the finite ensemble model."""

import pytest

from totum import ChemError, agrees, quantity, use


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
