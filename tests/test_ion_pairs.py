"""What the program on ion pairs, soaps, and the water dimer refuses."""

from types import SimpleNamespace

import pytest

from totum import ChemError, exact, quantity, use


@pytest.fixture(scope="module")
def pairs() -> SimpleNamespace:
    return use("ion_pairs")


def test_ions_of_one_sign_have_no_bjerrum_distance(pairs: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="opposite charge"):
        pairs.bjerrum_distance(2, 2)


def test_a_contact_past_the_bjerrum_distance_is_refused_with_the_distance(
    pairs: SimpleNamespace,
) -> None:
    with pytest.raises(ChemError, match=r"closer than the Bjerrum distance 1\.4295"):
        pairs.association_constant(2, -2, quantity("1.5 nm"))


def test_a_contact_of_zero_is_refused(pairs: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="contact must be above zero"):
        pairs.association_constant(2, -2, quantity("0 nm"))


def test_the_integral_must_start_below_its_top(pairs: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="its top must be above 2"):
        pairs.pair_integral(exact(2))


def test_a_salt_of_nothing_is_refused(pairs: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="molality must be above zero"):
        pairs.free_between(quantity("0 mol/kg"), pairs.magnesium_sulfate_constant, 2)


def test_the_pairing_law_is_silent_outside_its_span(pairs: SimpleNamespace) -> None:
    gamma = exact("0.1")
    k = pairs.magnesium_sulfate_constant
    assert pairs.ion_pairing.applies(gamma, quantity("0.3 mol/kg"), k, 2)
    assert not pairs.ion_pairing.applies(gamma, quantity("0.2 mol/kg"), k, 2)
    assert not pairs.ion_pairing.applies(gamma, quantity("0.6 mol/kg"), k, 2)
    assert not pairs.ion_pairing.applies(gamma, quantity("0.3 mol/kg"), k, 1)


def test_klevens_rule_is_silent_for_odd_and_far_chains(pairs: SimpleNamespace) -> None:
    cmc = quantity("0.01 mol/L")
    assert pairs.klevens.applies(cmc, 12)
    assert not pairs.klevens.applies(cmc, 11)
    assert not pairs.klevens.applies(cmc, 16)
    assert not pairs.klevens.applies(cmc, 6)
