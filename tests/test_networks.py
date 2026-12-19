"""Exact stoichiometry, connectivity, and conserved pools of formal species."""

import json
import re
from copy import deepcopy
from fractions import Fraction

import pytest

from totum import (
    ChemError,
    certificates,
    consistent,
    exchange,
    medium,
    network,
    quantity,
    reaction,
    unknown,
    water,
)
from totum.checker import check
from totum.chemistry import Mixture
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


def test_an_exchange_reaction_is_refused_outside_a_network() -> None:
    result = check('reaction(exchange("A", taken_up=quantity("1 mol/s")))')
    assert not result.ok
    assert "exchange belongs in a network" in str(result.problems)
    with pytest.raises(ChemError, match="not balanced"):
        reaction(water >> Mixture.of([]))


def test_a_species_that_is_only_consumed_and_never_exchanged_is_refused() -> None:
    result = check(
        """
model = network(
    [({"feed": 1}, {"product": 1}), exchange("product", given_off=quantity("1 mol/s"))],
    composition={"feed": water, "product": water},
)
"""
    )
    assert not result.ok
    assert "feed is only consumed" in str(result.problems)


def test_a_medium_bounds_what_the_network_may_take_up() -> None:
    result = check(
        """
bath = medium("water bath", [
    exchange("feed", taken_up=quantity("2 mmol/s")),
    exchange("out", given_off=quantity("3 mmol/s")),
])
model = network(
    [({"feed": 1}, {"inside": 1}), ({"inside": 1}, {"out": 1})],
    medium=bath,
    composition={"feed": water, "inside": water, "out": water},
)

@theorem
def the_feed_is_bounded():
    return model.medium.allows("feed", quantity("-0.002 mol/s")) and not (
        model.medium.allows("feed", quantity("-3 mmol/s"))
    )
"""
    )
    assert result.ok, result.problems
    model = result.names["model"]
    assert model.medium.name == "water bath"
    assert model.internal_species == ("inside",)
    assert model.boundary_species == ("feed", "out")
    assert model.stoichiometry == ((-1, 0, -1, 0), (1, -1, 0, 0), (0, 1, 0, -1))
    assert [(i, item.species) for i, item in model.exchange_columns] == [(2, "feed"), (3, "out")]
    assert "Only exchange columns cross the boundary" in str(model)
    certificates.check_network_certificate(model.certificate)


@pytest.mark.parametrize(
    ("source", "message"),
    [
        ('exchange("A", taken_up=quantity("-1 mol/s"))', "non-negative"),
        ('exchange("A", taken_up=quantity("1 mol"))', "exact exchange flux"),
        ('exchange("A")', "give taken_up or given_off"),
        (
            'exchange("A", taken_up=quantity("1 mol/s"), given_off=quantity("1 mol/kg/s"))',
            "compatible units",
        ),
        (
            'network([exchange("A", taken_up=quantity("1 mol/s")), ({"A": 1}, {"B": 1})])',
            "give composition",
        ),
        (
            'network([exchange("A", taken_up=quantity("1 mol/s")), ({"A": 1}, {"B": 1})], '
            'composition={"A": water, "B": oxygen})',
            "internal reaction 2 is not balanced",
        ),
        (
            'network([exchange("A", taken_up=quantity("1 mol/s")), ({"A": 1}, {"B": 1})], '
            'composition={"A": molecule(Na), "B": ion(Na, 1)})',
            "charge: 0 on the left, 1 on the right",
        ),
        (
            'network([exchange("A", taken_up=quantity("1 mol/s")), ({"A": 1}, {})], '
            'composition={"A": water})',
            "only exchange() may give a one-sided reaction",
        ),
        (
            'network([exchange("A", taken_up=quantity("1 mol/s"))], '
            'composition={"A": water, "B": water})',
            "neither used nor exchanged",
        ),
    ],
)
def test_exchange_networks_refuse_invalid_bounds_and_internal_reactions(
    source: str, message: str
) -> None:
    result = check(source)
    assert not result.ok
    assert message in str(result.problems)


def test_exchanges_do_not_supply_mass_action_rates() -> None:
    model = network([exchange("A", taken_up=quantity("1 mol/s"))])
    assert not model.deficiency_zero_applies([1])
    with pytest.raises(ChemError, match="mass-action rates need ordinary reactions"):
        model.rates({"A": unknown("A")}, [1])


def test_a_medium_has_one_bound_per_species() -> None:
    uptake = exchange("A", taken_up=quantity("1 mol/kg/s"))
    secretion = exchange("A", given_off=quantity("1 mol/kg/s"))
    with pytest.raises(ChemError, match="just one exchange for 'A'"):
        medium("bath", [uptake, secretion])
    model = network([uptake, ({"A": 1}, {"B": 1})], composition={"A": water, "B": water})
    assert model.exchange_columns == ((0, uptake),)
    assert not uptake.allows(quantity("1 mol/kg/s"))
    with pytest.raises(ChemError, match="units compatible with its limits"):
        uptake.allows(quantity("1 mol/s"))


def test_atom_balance_accepts_drawn_and_formula_only_species_in_one_complex() -> None:
    result = check(
        """
model = network(
    [({"a": 1, "b": 1}, {"c": 2})],
    composition={"a": molecule(H - O - H), "b": molecule(H * 2 + O), "c": water},
    medium=medium("bath", [
        exchange("a", taken_up=quantity("1 mol/s")),
        exchange("b", taken_up=quantity("1 mol/s")),
    ]),
)
"""
    )
    assert result.ok, result.problems


def test_stoichiometric_consistency_needs_no_chemical_formulas() -> None:
    result = check('assert consistent(network([({"A": 2}, {"B": 1})])) == (1, 2)')
    assert result.ok, result.problems


def test_a_positive_conservation_vector_cannot_hide_a_created_species() -> None:
    result = check('consistent(network([({"A": 1}, {"A": 1, "C": 1})]))')
    assert not result.ok
    assert "no strictly positive conserved weights" in str(result.problems)


@pytest.mark.parametrize(
    ("composition", "missing"),
    [('{"A": water}', "formula"), ('{"A": water, "B": H * 2 + O}', "charge")],
)
def test_a_species_with_no_formula_gives_undecided_not_balanced(
    composition: str, missing: str
) -> None:
    result = check(f'check_balance(network([({{"A": 1}}, {{"B": 1}})]), {composition})')
    assert not result.ok
    assert f"balance cannot be decided: missing {missing} for 'B'" in str(result.problems)


_ATP = """
composition = {
    "ATP": ion(C * 10 + H * 12 + N * 5 + O * 13 + P * 3, -4),
    "ADP": ion(C * 10 + H * 12 + N * 5 + O * 10 + P * 2, -3),
    "Pi": ion(H + O * 4 + P, -2),
    "H+": ion(H, 1),
    "water": water,
}
charged = {"ATP": 1, "water": 1}
discharged = {"ADP": 1, "Pi": 1, "H+": 1}
"""


def test_a_network_that_makes_atp_from_nothing_is_refused() -> None:
    result = check(
        _ATP
        + """
model = network([
    ({name: 2 for name in discharged}, {name: 2 for name in charged}),
])
no_atp_cycle(model, "ATP", "ADP", "Pi", "H+", "water", composition=composition)
"""
    )
    assert not result.ok
    assert "ATP-generating cycle with every exchange closed" in str(result.problems)
    [problem] = result.problems
    witness = re.search(r"hydrolysis flux ([^;]+); reaction 1: ([^)]+)", problem.message)
    assert witness is not None
    hydrolysis_flux, reaction_flux = map(Fraction, witness.groups())
    assert hydrolysis_flux == 1 and reaction_flux == Fraction(1, 2)
    model = result.names["model"]
    probe = {"ATP": -1, "water": -1, "ADP": 1, "Pi": 1, "H+": 1}
    for name, (change,) in zip(model.species, model.stoichiometry, strict=True):
        assert change * reaction_flux + probe[name] * hydrolysis_flux == 0


def test_the_core_network_is_stoichiometrically_consistent() -> None:
    result = check(
        _ATP
        + """
model = network(
    [(charged, discharged)],
    medium=medium("bath", [
        *[exchange(name, taken_up=quantity("1 mol/s")) for name in charged],
        *[exchange(name, given_off=quantity("1 mol/s")) for name in discharged],
    ]),
    composition=composition,
)
assert check_balance(model) == "Internal reactions are balanced."

@theorem
def conservation():
    return all(weight > 0 for weight in consistent(model)) and no_atp_cycle(
        model, "ATP", "ADP", "Pi", "H+", "water"
    )
"""
    )
    assert result.ok, result.problems
    [theorem] = result.theorems
    book = Book()
    assert book.add(theorem)
    assert not certificates.check(book.data()).problems
    model = result.names["model"]
    weights = consistent(model)
    assert all(weight > 0 for weight in weights)
    exchanges = {index for index, _ in model.exchange_columns}
    for index, column in enumerate(zip(*model.stoichiometry, strict=True)):
        if index not in exchanges:
            assert sum(weight * entry for weight, entry in zip(weights, column, strict=True)) == 0
