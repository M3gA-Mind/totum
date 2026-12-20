"""Exact stoichiometry, connectivity, and conserved pools of formal species."""

import json
import re
from copy import deepcopy
from fractions import Fraction
from typing import Any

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
from totum.checking.checker import check, check_file
from totum.checking.library import LIBRARY
from totum.chemistry.species import Mixture
from totum.prover.witness.book import Book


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


def _production_proof(reactions: str, claim: str, exchanges: str = "") -> dict[str, Any]:
    result = check(
        f"""
model = network({reactions})
bath = medium("test bath", [{exchanges}])

@theorem
def production_claim():
    return {claim}
"""
    )
    assert result.ok, result.problems
    book = Book()
    assert book.add(result.theorems[0])
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    replayed = certificates.check(data)
    assert not replayed.problems
    return data


_CARBON_TO_BIOMASS = '[({"carbon": 1}, {"biomass": 1})]'
_BIOMASS_EXPORT = 'exchange("biomass", given_off=quantity("1 mol/s"))'
_CARBON_FEED = 'exchange("carbon", taken_up=quantity("1 mol/s"))'


def test_a_cell_without_a_carbon_source_cannot_make_biomass() -> None:
    data = _production_proof(
        _CARBON_TO_BIOMASS, 'cannot_make(model, bath, "biomass")', _BIOMASS_EXPORT
    )
    [statement] = data["statements"]
    assert statement["production"]["kind"] == "conservation"
    reason = certificates.check(data).theorems[0][1][0][-1]
    assert "conservation" in reason and "biomass" in reason


def test_the_zero_flux_solution_is_feasible_so_this_is_not_infeasibility() -> None:
    data = _production_proof(
        '[({"biomass": 1}, {"carbon": 1})]',
        'cannot_make(model, bath, "biomass")',
        f"{_CARBON_FEED}, {_BIOMASS_EXPORT}",
    )
    [statement] = data["statements"]
    proof = statement["production"]
    assert proof["kind"] == "optimum"
    assert set(proof["program"]["primal"]) == {"0"}
    assert "primal and dual" in certificates.check(data).theorems[0][1][0][-1]


def test_a_maintenance_lower_bound_makes_the_system_genuinely_infeasible() -> None:
    data = _production_proof(
        '[({"carbon": 1}, {"biomass": 1}), ({"ATP": 1}, {"ADP": 1})]',
        'cannot_make(model, bath, "biomass", flux_bounds={1: (quantity("1 mol/s") / 3, None)})',
        _BIOMASS_EXPORT,
    )
    [statement] = data["statements"]
    proof = statement["production"]
    assert proof["kind"] == "infeasible"
    assert any(weight != "0" for weight in proof["program"]["ray"])
    reason = certificates.check(data).theorems[0][1][0][-1]
    assert "Farkas" in reason and "reaction 2" in reason and "1/3 mol/s" in reason


def test_weak_producibility_is_unchanged_when_the_biomass_coefficients_are_rescaled() -> None:
    for a, b in ((1, 1), (2, 1), (1, 5)):
        reactions = f'[({{"a": {a}, "b": {b}}}, {{"biomass": 1}})]'
        positive = _production_proof(reactions, 'weakly_producible(model, ["a", "b"], "biomass")')
        negative = _production_proof(reactions, 'not weakly_producible(model, ["a"], "biomass")')
        assert positive["statements"][0]["production"]["kind"] == "weak_flux"
        assert negative["statements"][0]["production"]["kind"] == "conservation"


@pytest.mark.parametrize("kind", ["conservation", "optimum", "infeasible", "weak_flux"])
def test_a_forged_certificate_is_refused(kind: str) -> None:
    if kind == "weak_flux":
        data = _production_proof(
            _CARBON_TO_BIOMASS, 'weakly_producible(model, ["carbon"], "biomass")'
        )
    elif kind == "optimum":
        data = _production_proof(
            '[({"biomass": 1}, {"carbon": 1})]',
            'cannot_make(model, bath, "biomass")',
            f"{_CARBON_FEED}, {_BIOMASS_EXPORT}",
        )
    else:
        bounds = ', flux_bounds={0: (quantity("1 mol/s"), None)}' if kind == "infeasible" else ""
        data = _production_proof(
            _CARBON_TO_BIOMASS, f'cannot_make(model, bath, "biomass"{bounds})', _BIOMASS_EXPORT
        )
    proof = data["statements"][0]["production"]
    assert proof["kind"] == kind
    if kind in ("conservation", "weak_flux"):
        proof["witness"] = ["0"] * len(proof["witness"])
    else:
        program = proof["program"]
        field = "dual" if kind == "optimum" else "ray"
        program[field] = ["0"] * len(program[field])
    assert certificates.check(data).problems


def test_a_valid_lp_cannot_be_attached_to_a_different_target_or_row_map() -> None:
    data = _production_proof(
        '[({"biomass": 1}, {"carbon": 1})]',
        'cannot_make(model, bath, "biomass", flux_bounds={0: (quantity("0 mol/s"), None)})',
        f"{_CARBON_FEED}, {_BIOMASS_EXPORT}",
    )
    proof = data["statements"][0]["production"]
    assert certificates.check_linear_program_certificate(proof["program"])
    changed_target = deepcopy(data)
    changed_target["statements"][0]["production"]["target"] = "carbon"
    assert "target's signed net export" in certificates.check(changed_target).problems[0]
    next(row for row in proof["rows"] if row[0] == "lower")[1] = 1
    assert "reaction provenance" in certificates.check(data).problems[0]


def test_claims_about_two_networks_in_one_file_say_which_network_each_is_about() -> None:
    """One file once held "reaction 1 carries at most 1 mol/s" and "at most 0 mol/s" in the same
    medium, and "'B' is weakly producible from 'A'" and "is not", all accepted. The networks were
    replayed and left out of the words, so the claims seemed to contradict each other."""
    feed = (
        'exchange("A", taken_up=quantity("1 mol/s")), exchange("B", given_off=quantity("1 mol/s"))'
    )
    carries = _production_proof(
        '[({"A": 1}, {"B": 1})]', 'at_most(model, bath, {0: 1}) == quantity("1 mol/s")', feed
    )
    blocked = _production_proof(
        '[({"B": 1}, {"A": 1})]', 'at_most(model, bath, {0: 1}) == quantity("0 mol/s")', feed
    )
    made = _production_proof('[({"A": 1}, {"B": 1})]', 'weakly_producible(model, ["A"], "B")')
    not_made = deepcopy(made)
    # By hand: a network whose one reaction does nothing, so that B is a conserved pool.
    not_made["statements"][0]["production"].update(
        kind="conservation", matrix=[[0], [0]], witness=["0", "1"]
    )
    merged: dict[str, Any] = {"format": made["format"], "theorems": [], "statements": []}
    parts = {"carries": carries, "blocked": blocked, "made": made, "not": not_made}
    for name, part in parts.items():
        shows = [len(merged["statements"]) + n for n in part["theorems"][0]["shows"]]
        merged["statements"] += part["statements"]
        merged["theorems"].append({"name": name, "file": "", "shows": shows})
    checked = certificates.check(merged)
    assert not checked.problems
    said = {name: lines for name, [lines] in checked.theorems}
    assert "reaction 1: 'A' -> 'B', runs forward" in said["carries"]
    assert "reaction 1: 'B' -> 'A', runs forward" in said["blocked"]
    assert "reaction 1: 'A' -> 'B'" in said["made"]
    assert "reaction 1: nothing -> nothing" in said["not"]


def test_a_conserved_pool_can_require_combining_left_kernel_basis_vectors() -> None:
    _production_proof(
        '[({"A": 1, "B": 1}, {"C": 1})]',
        'not weakly_producible(model, ["A"], "B")',
    )


def test_positive_production_is_possible_with_or_without_an_explicit_outlet() -> None:
    for exchanges in (_CARBON_FEED, f"{_CARBON_FEED}, {_BIOMASS_EXPORT}"):
        result = check(
            f"""
model = network({_CARBON_TO_BIOMASS})
bath = medium("test bath", [{exchanges}])
assert not cannot_make(model, bath, "biomass")
"""
        )
        assert result.ok, result.problems


def test_passing_a_different_medium_replaces_the_original_exchange_limits() -> None:
    result = check(
        """
fed = medium("fed", [exchange("feed", taken_up=quantity("1 mol/s"))])
model = network(
    [({"feed": 1}, {"product": 1})],
    medium=fed,
    composition={"feed": water, "product": water},
)
assert weakly_producible(model, ["feed"], "product")
assert not cannot_make(model, fed, "product")

@theorem
def no_product_without_feed():
    return cannot_make(model, medium("empty", []), "product")
"""
    )
    assert result.ok, result.problems
    book = Book()
    assert book.add(result.theorems[0])
    assert not certificates.check(book.data()).problems


@pytest.mark.parametrize(
    ("bounds", "message"),
    [
        ('{1: (quantity("0 mol/s"), None)}', "zero-based indices"),
        ('{0: (quantity("-1 mol/s"), None)}', "ordered nonnegative"),
        ('{0: (quantity("2 mol/s"), quantity("1 mol/s"))}', "ordered nonnegative"),
        ('{0: (quantity("1 mol/kg/s"), None)}', "compatible flux units"),
    ],
)
def test_refuses_bad_ordinary_reaction_bounds(bounds: str, message: str) -> None:
    result = check(
        f"""
model = network({_CARBON_TO_BIOMASS})
bath = medium("test bath", [{_CARBON_FEED}])
cannot_make(model, bath, "biomass", flux_bounds={bounds})
"""
    )
    assert not result.ok
    assert message in str(result.problems)


def test_unbounded_positive_production_does_not_certify_impossibility() -> None:
    result = check(
        """
model = network([({"A": 1}, {"A": 1, "product": 1})])
assert not cannot_make(model, medium("empty", []), "product")
"""
    )
    assert result.ok, result.problems


def test_feasible_required_flux_can_force_net_uptake_of_the_target() -> None:
    data = _production_proof(
        '[({"biomass": 1}, {"waste": 1})]',
        'cannot_make(model, bath, "biomass", flux_bounds={0: (quantity("2 mmol/s"), None)})',
        'exchange("biomass", taken_up=quantity("3 mmol/s")), '
        'exchange("waste", given_off=quantity("3 mmol/s"))',
    )
    [statement] = data["statements"]
    assert statement["production"]["kind"] == "optimum"
    assert "above by -1/500 mol/s" in certificates.check(data).theorems[0][1][0][-1]


def test_atp_per_glucose_has_a_certified_ceiling() -> None:
    result = check_file(LIBRARY / "cells" / "cells_metabolism.totum.py")
    assert result.ok, result.problems
    [ceiling] = [
        theorem
        for theorem in result.theorems
        if theorem.name == "atp_per_glucose_has_a_certified_ceiling"
    ]
    book = Book()
    assert book.add(ceiling)
    replayed = certificates.check(book.data())
    assert not replayed.problems
    assert [name for name, _ in replayed.theorems] == [ceiling.name]
    yield_check = check(
        """
model = use("cells_metabolism")
fermentation = model.fermentation_network
hydrolysis = model.atp_hydrolysis_index
ceiling = at_most(fermentation, fermentation.medium, {hydrolysis: 1, "glucose": 2})
assert ceiling == quantity("0 mol/s")
assert at_most(fermentation, fermentation.medium, {hydrolysis: 1}) == quantity("2 mmol/s")
"""
    )
    assert yield_check.ok, yield_check.problems


def test_a_blocked_reaction_is_certified_and_a_carrying_one_is_not() -> None:
    reactions = '[({"feed": 1}, {"product": 1}), ({"product": 1}, {"trapped": 1})]'
    exchanges = (
        'exchange("feed", taken_up=quantity("1 mol/s")), '
        'exchange("product", given_off=quantity("1 mol/s"))'
    )
    data = _production_proof(reactions, "blocked(model, 1, medium=bath)", exchanges)
    proofs = [statement["production"] for statement in data["statements"]]
    assert len(proofs) == 2
    assert {tuple(tuple(term) for term in proof["formula"]) for proof in proofs} == {
        ((1, "1"),),
        ((1, "-1"),),
    }
    result = check(
        f"""
model = network({reactions})
bath = medium("test bath", [{exchanges}])
assert not blocked(model, 0, medium=bath)
assert not blocked(model, "feed", medium=bath)
assert blocked(model, 0)
assert not coupled(model, "feed", 0, -2, medium=bath)
"""
    )
    assert result.ok, result.problems


def test_a_signed_flux_ratio_is_certified_in_both_directions() -> None:
    data = _production_proof(
        '[({"feed": 2}, {"product": 1})]',
        'coupled(model, "feed", 0, -2, medium=bath)',
        'exchange("feed", taken_up=quantity("1 mol/s")), '
        'exchange("product", given_off=quantity("1 mol/s"))',
    )
    proofs = [statement["production"] for statement in data["statements"]]
    assert len(proofs) == 2
    assert all(proof["kind"] == "flux_bound" for proof in proofs)
    assert {frozenset(dict(proof["formula"]).items()) for proof in proofs} == {
        frozenset({0: "2", "feed": "1"}.items()),
        frozenset({0: "-2", "feed": "-1"}.items()),
    }


def test_a_linear_flux_ceiling_respects_exact_coefficients_bounds_and_units() -> None:
    data = _production_proof(
        '[({"feed": 1}, {"product": 1})]',
        'at_most(model, bath, {0: 1 / 2, "feed": 2}, '
        'flux_bounds={0: (quantity("2 mmol/kg/s"), None)}) == quantity("-3 mmol/kg/s")',
        'exchange("feed", taken_up=quantity("4 mmol/kg/s")), '
        'exchange("product", given_off=quantity("4 mmol/kg/s"))',
    )

    [statement] = data["statements"]
    proof = statement["production"]
    assert proof["kind"] == "flux_bound"
    assert certificates.check_linear_program_certificate(proof["program"])

    changed_formula = deepcopy(data)
    changed_formula["statements"][0]["production"]["formula"][0][1] = "100"
    assert certificates.check(changed_formula).problems

    dual = proof["program"]["dual"]
    proof["program"]["dual"] = ["0"] * len(dual)
    assert certificates.check(data).problems


@pytest.mark.parametrize(
    "program",
    [
        """
model = network([({"A": 1}, {"B": 1}), ({"B": 1}, {"A": 1})])
at_most(model, medium("closed", []), {0: 1})
""",
        """
model = network([({"A": 1}, {"B": 1})])
at_most(model, medium("closed", []), {0: 1}, flux_bounds={0: (quantity("1 mol/s"), None)})
""",
    ],
)
def test_an_unbounded_or_infeasible_flux_program_has_no_finite_maximum(program: str) -> None:
    result = check(program)
    assert not result.ok
    assert "no finite steady-state flux maximum" in str(result.problems)


def test_a_gene_whose_reaction_has_an_alternative_route_is_not_essential() -> None:
    from totum import OptimumCertificate, essential, without

    feed = medium(
        "feed",
        [exchange("A", taken_up=quantity("1 mol/s")), exchange("B", given_off=quantity("1 mol/s"))],
    )
    model = network(
        [({"A": 1}, {"B": 1})],
        gene_rules={0: (("a", "partner"), ("b",))},
        objective={0: 1},
    )
    assert without(model, "a").stoichiometry == model.stoichiometry
    assert not essential(model, feed, "a")
    with pytest.raises(ChemError, match="intact network needs a positive objective"):
        essential(model, medium("closed", []), "a")
    inexact: Any = [0.0] * 5
    with pytest.raises(ValueError, match="primal point is not exact"):
        essential(model, feed, "a", intact_witness=OptimumCertificate(inexact, [0] * 8))
    assert essential(without(model, "a"), feed, "b")
    assert not essential(without(model, "a"), feed, "partner")
    empty = without(without(model, "a"), "b")
    assert empty.stoichiometry == ((), ())
    assert empty.deficiency == 0
    certificates.check_network_certificate(empty.certificate)

    parallel = network(
        [({"A": 1}, {"B": 1}), ({"A": 1}, {"C": 1}), ({"C": 1}, {"B": 1})],
        gene_rules={0: (("a",),), 1: (("b",),)},
        objective={"B": 1},
    )
    assert len(without(parallel, "a").reactions) == 2
    assert not essential(parallel, feed, "a")


@pytest.mark.parametrize("forced", [False, True])
def test_essentiality_is_certified_in_both_directions(forced: bool) -> None:
    result = check(
        f"""
u = quantity("1 mol/s")
feed = medium("feed", [exchange("A", taken_up=u), exchange("B", given_off=u)])
model = network(
    [({{"A": 1}}, {{"C": 1}}), ({{"C": 1}}, {{"B": 1}})],
    gene_rules={{0: (("a",),)}}, objective={{1: 1}},
)
@theorem
def a_is_essential():
    return essential(model, feed, "a", flux_bounds={{1: (u, u)}} if {forced} else None)
"""
    )
    assert not result.problems
    [claim] = result.theorems
    book = Book()
    assert book.add(claim)
    data = book.data()
    assert not certificates.check(data).problems
    [proof] = [
        step["production"]
        for step in data["statements"]
        if step.get("rule") == "network_production"
    ]
    assert proof["intact"]["program"]["kind"] == "optimum"
    assert proof["knockout"]["program"]["kind"] == ("infeasible" if forced else "optimum")
    proof["rules"][0][1].append(["surviving_gene"])
    proof["genes"].append("surviving_gene")
    assert certificates.check(data).problems


@pytest.mark.parametrize(
    ("alternatives", "written"),
    [
        ('(("a", "b"), ("b", "a"))', [["a", "b"]]),
        ('(("a",), ("a",))', [["a"]]),
        ('(("a", "a"), ("a",))', [["a"]]),
        ('(("b", "a"), ("a",))', [["a"], ["a", "b"]]),
    ],
)
def test_alternatives_that_repeat_one_another_are_written_once(
    alternatives: str, written: list[list[str]]
) -> None:
    """A rule that lists the same alternative twice has the meaning of listing it once."""
    result = check(
        f"""
u = quantity("1 mol/s")
feed = medium("feed", [exchange("A", taken_up=u), exchange("B", given_off=u)])
model = network([({{"A": 1}}, {{"B": 1}})], gene_rules={{0: {alternatives}}}, objective={{0: 1}})
@theorem
def a_is_essential():
    return essential(model, feed, "a")
"""
    )
    assert not result.problems
    [claim] = result.theorems
    book = Book()
    assert book.add(claim)
    data = book.data()
    assert not certificates.check(data).problems
    [proof] = [
        step["production"]
        for step in data["statements"]
        if step.get("rule") == "network_production"
    ]
    assert proof["rules"] == [[0, written]]


_ESSENTIALITY = """
u = quantity("1 mol/s")
feed = medium("feed", [exchange("A", taken_up=u), exchange("B", given_off=u)])
model = network(
    [({"A": 1}, {"B": 1}), ({"A": 1}, {"B": 1}), ({"A": 1}, {"C": 1}), ({"C": 1}, {"B": 1})],
    gene_rules={0: (("a",),), 1: (("b",),), 2: (("c", "d"), ("c", "e"))},
    objective={"B": OBJECTIVE},
)
@theorem
def claim():
    return CLAIM
"""


def _essentiality(claim: str, objective: int = 1) -> dict[str, Any]:
    """Return the written proof of a claim about the genes of a small network."""
    source = _ESSENTIALITY.replace("CLAIM", claim).replace("OBJECTIVE", str(objective))
    result = check(source)
    assert not result.problems
    [theorem] = result.theorems
    book = Book()
    assert book.add(theorem)
    data = book.data()
    assert not certificates.check(data).problems
    return data


def _proof(data: dict[str, Any]) -> dict[str, Any]:
    [proof] = [
        step["production"]
        for step in data["statements"]
        if step.get("rule") == "network_production"
    ]
    assert isinstance(proof, dict)
    return proof


def _refusals(data: dict[str, Any]) -> str:
    return " ".join(str(problem) for problem in certificates.check(data).problems)


FORCED_A = 'essential(model, feed, "a", flux_bounds={0: (u, u)})'


def test_a_gene_whose_reaction_must_carry_flux_is_essential_despite_a_parallel_route() -> None:
    """Deleting a column also drops its bounds, which once made the gene look dispensable."""
    data = _essentiality(FORCED_A)
    assert _proof(data)["knockout"] == {"kind": "flux_forced", "reaction": 0}
    words = certificates.network_production._production_words(_proof(data))
    assert "reaction 1 is deleted but must carry at least 1 mol/s" in words[-1]
    assert check(
        _ESSENTIALITY.replace("CLAIM", f"not {FORCED_A}").replace("OBJECTIVE", "1")
    ).problems


def test_refuses_a_knockout_that_forgets_the_forced_flux_of_a_deleted_reaction() -> None:
    # An honest intact optimum in which reaction 1 must run at 1 mol/s.
    forced = _essentiality("at_most(model, feed, {'B': 1}, flux_bounds={0: (u, u)}) == u")
    free = _essentiality('not essential(model, feed, "a")')
    forged = deepcopy(free)
    _proof(forged)["intact"] = _proof(forced)
    assert "positive lower bound" in _refusals(forged)


def test_refuses_a_forced_knockout_that_names_the_wrong_reaction() -> None:
    wrong = _essentiality(FORCED_A)
    _proof(wrong)["knockout"]["reaction"] = 1
    assert "a forced knockout names" in _refusals(wrong)
    unforced = _essentiality('not essential(model, feed, "a")')
    _proof(unforced)["knockout"] = {"kind": "flux_forced", "reaction": 0}
    assert "a forced knockout names" in _refusals(unforced)


def test_refuses_a_knockout_that_differs_from_the_intact_network_without_the_deleted_columns() -> (
    None
):
    """Each donor is a valid knockout of another network, so only the comparison can refuse it."""
    claim = 'not essential(model, feed, "a"'
    donors = {
        "remove exactly the disabled": [
            _essentiality(claim.replace('"a"', '"c"') + ")"),
            _essentiality(claim + ", flux_bounds={1: (u / 2, u)})"),
        ],
        "retain the intact objective": [_essentiality(claim + ")", objective=2)],
    }
    for message, proofs in donors.items():
        for donor in proofs:
            data = _essentiality(claim + ")")
            _proof(data)["knockout"] = _proof(donor)["knockout"]
            assert message in _refusals(data)


@pytest.mark.parametrize(
    ("fake", "message"),
    [
        (lambda ray: ["0"] * len(ray), "does not contradict the bounds"),
        (lambda ray: [str(-Fraction(weight)) for weight in ray], "weight is negative"),
        (lambda ray: [str(Fraction(ray[0]) + 1), *ray[1:]], "negative coefficient"),
    ],
    ids=["zeros", "negated", "grown"],
)
def test_refuses_a_fake_farkas_ray_for_a_knockout(fake: Any, message: str) -> None:
    data = _essentiality('essential(model, feed, "c", flux_bounds={3: (u, u)})')
    program = _proof(data)["knockout"]["program"]
    assert program["kind"] == "infeasible"
    program["ray"] = fake(program["ray"])
    assert message in _refusals(data)


@pytest.mark.parametrize(
    "mutation",
    [
        lambda rules: rules.reverse(),
        lambda rules: rules[2][1].reverse(),
        lambda rules: rules[2][1].append(rules[2][1][0]),
        lambda rules: rules[2][1][0].reverse(),
        lambda rules: rules[2][1][0].append(rules[2][1][0][0]),
    ],
    ids=["entries", "alternatives", "repeated alternative", "genes", "repeated gene"],
)
def test_refuses_rules_that_are_not_canonical(mutation: Any) -> None:
    data = _essentiality('essential(model, feed, "c", flux_bounds={3: (u, u)})')
    rules = _proof(data)["rules"]
    assert rules[2] == [2, [["c", "d"], ["c", "e"]]]
    mutation(rules)
    assert "must be listed in increasing order" in _refusals(
        data
    ) or "sorted, without repeats" in _refusals(data)


@pytest.mark.parametrize(
    "declared",
    [None, [], ["A"], ["B", "A"], ["A", "B", "Z"]],
    ids=["missing", "empty", "partial", "unsorted", "extra"],
)
def test_refuses_a_wrong_ambient_species_declaration(declared: list[str] | None) -> None:
    from totum import without

    model = network([({"A": 1}, {"B": 1})], gene_rules={0: (("a",),)}, objective={0: 1})
    certificate = deepcopy(without(model, "a").certificate)
    certificates.check_network_certificate(certificate)
    assert certificate["ambient_species"] == ["A", "B"]
    if declared is None:
        del certificate["ambient_species"]
    else:
        certificate["ambient_species"] = declared
    with pytest.raises(certificates.Refused):
        certificates.check_network_certificate(certificate)
