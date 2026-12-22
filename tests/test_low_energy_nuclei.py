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
