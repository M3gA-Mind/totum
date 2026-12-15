"""What the program on ion pairs, soaps, and the water dimer refuses."""

import pytest

from totum import ChemError, exact, quantity, use

p = use("ion_pairs")


def test_ions_of_one_sign_have_no_bjerrum_distance() -> None:
    with pytest.raises(ChemError, match="opposite charge"):
        p.bjerrum_distance(2, 2)


def test_a_contact_past_the_bjerrum_distance_is_refused_with_the_distance() -> None:
    with pytest.raises(ChemError, match=r"closer than the Bjerrum distance 1\.4295"):
        p.association_constant(2, -2, quantity("1.5 nm"))


def test_a_contact_of_zero_is_refused() -> None:
    with pytest.raises(ChemError, match="contact must be above zero"):
        p.association_constant(2, -2, quantity("0 nm"))


def test_the_integral_must_start_below_its_top() -> None:
    with pytest.raises(ChemError, match="its top must be above 2"):
        p.pair_integral(exact(2))


def test_a_salt_of_nothing_is_refused() -> None:
    with pytest.raises(ChemError, match="molality must be above zero"):
        p.free_between(quantity("0 mol/kg"), p.magnesium_sulfate_constant, 2)


def test_the_pairing_law_is_silent_outside_its_span() -> None:
    gamma = exact("0.1")
    k = p.magnesium_sulfate_constant
    assert p.ion_pairing.applies(gamma, quantity("0.3 mol/kg"), k, 2)
    assert not p.ion_pairing.applies(gamma, quantity("0.2 mol/kg"), k, 2)
    assert not p.ion_pairing.applies(gamma, quantity("0.6 mol/kg"), k, 2)
    assert not p.ion_pairing.applies(gamma, quantity("0.3 mol/kg"), k, 1)


def test_klevens_rule_is_silent_for_odd_and_far_chains() -> None:
    cmc = quantity("0.01 mol/L")
    assert p.klevens.applies(cmc, 12)
    assert not p.klevens.applies(cmc, 11)
    assert not p.klevens.applies(cmc, 16)
    assert not p.klevens.applies(cmc, 6)
