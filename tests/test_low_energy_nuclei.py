import pytest

from totum import ChemError, certificates, quantity, use
from totum.checking.library import LIBRARY, check_once
from totum.prover.witness.book import Book


def test_low_energy_nuclear_laws_replay_from_their_named_premises() -> None:
    result = check_once(LIBRARY / "nuclei/fission.totum.py")
    assert not result.problems
    laws = {law.name: law for law in result.laws}
    book = Book()
    names = {"quadrupole_stiffness", "inverse_speed_capture"}
    for name in sorted(names):
        book.add_law(laws[name])
    checked = certificates.check(book.data())
    assert not checked.problems
    standing = dict(checked.laws)
    assert {name: standing[name] for name in names} == dict.fromkeys(names, "derived")


def test_a_deformation_needs_an_even_even_nucleus_and_a_strength() -> None:
    gamma = use("gamma_decay")
    strength = quantity("3.46e4 fm^4")
    with pytest.raises(ChemError, match="63 protons in 152 nucleons"):
        gamma.deformation(strength, 63, 152)
    with pytest.raises(ChemError, match="the strength must be above zero"):
        gamma.deformation(0 * strength, 62, 152)
    with pytest.raises(ChemError, match="the energy and strength must be above zero"):
        gamma.first_2_gamma_lifetime(quantity("0 keV"), strength)


@pytest.mark.library_program("nuclei/binding")
def test_the_three_point_gap_refuses_nuclei_that_are_not_one_chain() -> None:
    """The second difference means nothing unless the three sit next to each other."""
    binding = use("binding")
    isotopes = use("isotopes")
    tin = [isotopes.nucleus(50, n) for n in (109, 110, 111)]
    lead = isotopes.nucleus(82, 208)
    with pytest.raises(ChemError, match="must have the same number of protons"):
        binding.three_point_gap(tin[0], tin[1], lead)
    with pytest.raises(ChemError, match="must be consecutive and in order"):
        binding.three_point_gap(tin[2], tin[1], tin[0])
    with pytest.raises(ChemError, match="must be consecutive and in order"):
        binding.three_point_gap(tin[0], tin[1], isotopes.nucleus(50, 112))


@pytest.mark.library_program("nuclei/binding")
def test_the_estimated_gap_refuses_truth_values_and_an_empty_nucleus() -> None:
    binding = use("binding")
    with pytest.raises(ChemError, match="must be at least 1"):
        binding.pairing_gap_estimate(0)
    with pytest.raises(ChemError, match="mass_number"):
        binding.pairing_gap_estimate(True)


@pytest.mark.library_program("nuclei/binding")
def test_the_staggering_holds_on_both_sides_of_its_range() -> None:
    """Tin-110 is inside the range; vanadium-46, odd-odd with N = Z, is outside it."""
    binding = use("binding")
    isotopes = use("isotopes")
    tin = [isotopes.nucleus(50, n) for n in (109, 110, 111)]
    vanadium = [isotopes.nucleus(23, n) for n in (45, 46, 47)]
    light = [isotopes.nucleus(8, n) for n in (13, 14, 15)]
    assert binding.odd_even_staggering.applies(*tin)
    assert binding.odd_even_staggering(*tin)
    assert not binding.odd_even_staggering.applies(*vanadium)
    assert not binding.odd_even_staggering.applies(*light)
    assert (binding.three_point_gap(*vanadium) / quantity("1 MeV")).most < 0
