"""The low-temperature two-spin bound from the square-box Ising Hamiltonian."""

from fractions import Fraction
from itertools import combinations_with_replacement, product

import pytest

from totum import ChemError, quantity, use


@pytest.mark.parametrize("side", [2, 3])
def test_the_bound_covers_every_pair_in_a_plus_boundary_box(side: int) -> None:
    law = use("statistical_mechanics").ising_low_temp_correlation
    coupling, temperature = quantity("10 meV"), quantity("140 K")
    # u = 1/5 weights a warmer box than this concrete law call. Check the law on
    # weights from the Hamiltonian at the same J and T using bounded arithmetic.
    stats = use("statistical_mechanics")
    u = stats.boltzmann_ratio(2 * coupling, temperature)
    assert u < Fraction(1, 5)
    sites = list(product(range(side), repeat=2))
    bonds = [
        ((x, y), (x + dx, y + dy))
        for x, y in product(range(-1, side), repeat=2)
        for dx, dy in ((1, 0), (0, 1))
        if (x, y) in sites or (x + dx, y + dy) in sites
    ]
    pairs = list(combinations_with_replacement(sites, 2))
    # Collect integer coefficients before evaluating the Boltzmann weights.
    counts = [0] * (len(bonds) + 1)
    same = {pair: counts.copy() for pair in pairs}
    for state in product((-1, 1), repeat=len(sites)):
        spins = dict(zip(sites, state, strict=True))
        energy_in_j = -sum(spins.get(a, 1) * spins.get(b, 1) for a, b in bonds)
        # Each disagreement raises the energy by 2J from the all-plus energy.
        exponent = (energy_in_j + len(bonds)) // 2
        counts[exponent] += 1
        for a, b in pairs:
            same[a, b][exponent] += spins[a] == spins[b]
    weights = [u**exponent for exponent in range(len(counts))]
    partition = sum(n * weight for n, weight in zip(counts, weights, strict=True))
    for pair in pairs:
        same_weight = sum(
            n * weight for n, weight in zip(same[pair], weights, strict=True)
        )
        assert law(2 * same_weight / partition - 1, coupling, temperature)


def test_the_bound_accepts_one_half_and_refuses_a_warmer_sheet() -> None:
    law = use("statistical_mechanics").ising_low_temp_correlation
    coupling = quantity("10 meV")
    cold, warm = quantity("140 K"), quantity("145 K")
    assert law(Fraction(1, 2), coupling, cold)
    assert not law(Fraction(49, 100), coupling, cold)
    for j, t in ((coupling, warm), (-coupling, cold), (coupling, 0 * cold)):
        assert not law.applies(Fraction(1, 2), j, t)
        with pytest.raises(ChemError, match="does not cover this case"):
            law(Fraction(1, 2), j, t)
