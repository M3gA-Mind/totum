"""What the three-dimensional hole and the Euclidean route refuse."""

import pytest

from totum import ChemError, agrees, exact, pi, sqrt, use


def test_a_three_dimensional_hole_needs_a_mass_a_length_and_a_constant() -> None:
    quanta = use("hawking_quanta")
    one = exact(1)
    with pytest.raises(ChemError, match="the curvature radius must be above zero"):
        quanta.btz_lapse_squared(exact(5), exact(3), one, exact(0), one)
    with pytest.raises(ChemError, match="Newton's constant must be above zero"):
        quanta.btz_lapse_squared(exact(5), exact(3), one, one, exact(0))
    with pytest.raises(ChemError, match="the mass must be above zero"):
        quanta.btz_lapse_squared(exact(0), exact(0), one, one, one)
    with pytest.raises(ChemError, match="the radius must be above zero"):
        quanta.btz_lapse_squared(exact(5), exact(3), exact(0), one, one)


def test_a_hole_cannot_turn_faster_than_its_mass_allows() -> None:
    """Beyond |J| = M l the lapse never vanishes, so there is no horizon and no hole."""
    quanta = use("hawking_quanta")
    one = exact(1)
    with pytest.raises(ChemError, match="turns no faster"):
        quanta.btz_lapse_squared(exact(5), exact(6), one, one, one)
    with pytest.raises(ChemError, match="turns no faster"):
        quanta.btz_horizon_squares(exact(5), exact(-6), one, one)
    with pytest.raises(ChemError, match="`spin` must be a number, not True"):
        quanta.btz_horizon_squares(exact(5), True, one, one)
    quanta.btz_horizon_squares(exact(5), exact(5), one, one)


def test_an_entropy_a_charge_and_a_level_are_all_checked() -> None:
    quanta = use("hawking_quanta")
    one = exact(1)
    with pytest.raises(ChemError, match="the horizon radius must be above zero"):
        quanta.btz_entropy(exact(0), one)
    with pytest.raises(ChemError, match="Newton's constant must be above zero"):
        quanta.btz_entropy(one, exact(0))
    with pytest.raises(ChemError, match="the curvature radius must be above zero"):
        quanta.brown_henneaux_charge(exact(0), one)
    with pytest.raises(ChemError, match="the curvature radius must be above zero"):
        quanta.virasoro_levels(exact(4), exact(0), exact(0))
    with pytest.raises(ChemError, match="the central charge must be above zero"):
        quanta.cardy_entropy(exact(0), one, one)
    with pytest.raises(ChemError, match="a Virasoro level is not below zero"):
        quanta.cardy_entropy(one, -one, one)
    with pytest.raises(ChemError, match="the pull must be above zero"):
        quanta.euclidean_period(exact(0), pi)


def test_the_cardy_count_matches_the_horizon_entropy_exactly() -> None:
    """A hole of mass a^2 + b^2 and turn a^2 - b^2 at l = G = 1 has both entropies pi (a + b),
    with no square root that is not a perfect square anywhere in the chain."""
    quanta = use("hawking_quanta")
    one = exact(1)
    for a, b in ((2, 1), (3, 2), (5, 3), (1, 1)):
        mass_, spin = a**2 + b**2, a**2 - b**2
        outer, inner = quanta.btz_horizon_squares(mass_, spin, one, one)
        assert outer == 4 * (a + b) ** 2
        assert inner == 4 * (a - b) ** 2
        right, left = quanta.virasoro_levels(mass_, spin, one)
        assert (right, left) == (a**2, b**2)
        charge = quanta.brown_henneaux_charge(one, one)
        assert charge == exact("3/2")
        assert sqrt(charge * right / 6) == exact(a) / 2
        counted = quanta.cardy_entropy(charge, right, left)
        assert agrees(counted, pi * (a + b))
        assert agrees(counted, quanta.btz_entropy(2 * (a + b), one))


def test_the_euclidean_period_inverts_the_mixing_temperature() -> None:
    quanta = use("hawking_quanta")
    for pull in (exact(1), exact("1/2"), exact(7)):
        period = quanta.euclidean_period(pull, pi)
        assert agrees(period * quanta.hawking_temperature(pull, pi), exact(1))
        assert agrees(quanta.conical_deficit(period, pull, pi), 0 * pi)
        assert quanta.conical_deficit(period / 2, pull, pi) > 0
        assert quanta.conical_deficit(2 * period, pull, pi) < 0


def test_an_over_spinning_solution_is_outside_the_three_dimensional_laws() -> None:
    """Both three-dimensional laws cover the subextremal family only; past |J| = M l there is no
    horizon to describe, and an extremal hole is still inside."""
    quanta = use("hawking_quanta")
    one = exact(1)
    lapse = quanta.a_three_dimensional_hole_has_the_lapse_banados_teitelboim_and_zanelli_found
    cardy = quanta.cardy_counts_the_entropy_the_horizon_carries
    assert lapse.applies(0 * pi, exact(5), exact(3), exact(6), one, one)
    assert not lapse.applies(0 * pi, exact(5), exact(6), exact(6), one, one)
    assert not lapse.applies(0 * pi, exact(0), exact(0), exact(6), one, one)
    assert cardy.applies(pi * 3, exact(5), exact(3), one, one)
    assert cardy.applies(pi * 2, exact(4), exact(4), one, one)
    assert not cardy.applies(pi * 3, exact(5), exact(6), one, one)


def test_an_extremal_horizon_has_no_euclidean_period() -> None:
    """With no pull there is no cone to remove, so the smoothness condition fixes nothing."""
    quanta = use("hawking_quanta")
    law = quanta.a_smooth_euclidean_section_fixes_the_period_of_imaginary_time
    assert law.applies(quanta.euclidean_period(exact(1), pi), exact(1), pi)
    assert not law.applies(exact(1), exact(0), pi)
    assert not law.applies(exact(1), exact(1), exact(2))
