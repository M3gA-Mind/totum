"""Exact stoichiometry, connectivity, and conserved pools of formal species."""

import json
from copy import deepcopy

import pytest

from totum import ChemError, certificates, network, unknown
from totum.checker import check
from totum.witness import Book


def test_a_formal_species_can_be_created_by_a_reaction() -> None:
    model = network([({"A": 1}, {"A": 1, "C": 1})])
    assert model.species == ("A", "C")
    assert model.stoichiometry == ((0,), (1,))


def test_deficiency_of_a_simple_network() -> None:
    left, right = {"A": 1}, {"B": 1}
    reversible = network([(left, right), (right, left)])
    assert reversible.deficiency == 0
    assert reversible.weakly_reversible
    assert not network([(left, right)]).weakly_reversible


def test_network_certificate_replays_structure_and_all_conservation_forms() -> None:
    model = network([({"A": 1, "B": 1}, {"C": 1}), ({"C": 1}, {"A": 1, "B": 1})])
    certificate = model.certificate
    serialized = json.loads(json.dumps(certificate))
    certificates.check_network_certificate(serialized)

    corruptions = []
    matrix = deepcopy(certificate)
    matrix["stoichiometry"][0][0] += 1
    corruptions.append(matrix)
    form = deepcopy(certificate)
    form["conservation"][0][0][0] += 1
    corruptions.append(form)
    omitted_form = deepcopy(certificate)
    omitted_form["conservation"].pop()
    corruptions.append(omitted_form)
    deficiency = deepcopy(certificate)
    deficiency["deficiency"] += 1
    corruptions.append(deficiency)
    reversibility = deepcopy(certificate)
    reversibility["weakly_reversible"] = False
    corruptions.append(reversibility)
    missing = deepcopy(certificate)
    del missing["deficiency"]
    corruptions.append(missing)
    unused_species = deepcopy(certificate)
    unused_species["species"].append("unused")
    for pair in unused_species["reactions"]:
        pair[0].append(0)
        pair[1].append(0)
    unused_species["stoichiometry"].append([0] * len(unused_species["reactions"]))
    unused_species["conservation"].append([[0, 1], [0, 1], [1, 1]])
    corruptions.append(unused_species)

    for changed in corruptions:
        with pytest.raises(certificates.Refused):
            certificates.check_network_certificate(changed)


def test_deficiency_zero_checks_structural_and_positive_rate_hypotheses() -> None:
    left, right = {"A": 1}, {"B": 1}
    reversible = network([(left, right), (right, left)])
    irreversible = network([(left, right)])
    assert reversible.deficiency_zero_applies([1, 2])
    assert not reversible.deficiency_zero_applies([0, 2])
    assert not reversible.deficiency_zero_applies([unknown("possibly_a_state", above=0), 2])
    assert not irreversible.deficiency_zero_applies([1])
    with pytest.raises(ChemError, match="one rate constant"):
        reversible.deficiency_zero_applies([1])


def test_conservation_law_of_a_formal_network_for_every_rate() -> None:
    result = check(
        """
A, B, C = unknown("A"), unknown("B"), unknown("C")
k, r = unknown("k"), unknown("r")
model = network([({"A": 1, "B": 1}, {"C": 1}), ({"C": 1}, {"A": 1, "B": 1})])
rates = model.rates({"A": A, "B": B, "C": C}, [k, r])

@theorem
def the_two_pools_are_kept():
    return show(change(A + C, rates) == 0) and show(change(B + C, rates) == 0)
"""
    )
    assert result.ok, result.problems
    assert result.names["model"].conservation == ((-1, 1, 0), (1, 0, 1))
    [theorem] = result.theorems
    book = Book()
    assert book.add(theorem)
    assert not certificates.check(book.data()).problems


def test_rejects_noninteger_stoichiometric_coefficients() -> None:
    with pytest.raises(ChemError, match="positive whole number"):
        network([({"A": True}, {"B": 1})])
