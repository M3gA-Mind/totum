"""What the programs on biochemistry refuse, and sums they must get right beyond their theorems."""

import pytest

from chemlean import ChemError, exact, quantity, use

metabolites = use("metabolites")
pathways = use("pathways")
energy = use("bioenergetics")


def test_a_drawing_with_another_charge_than_the_textbook_is_refused() -> None:
    with pytest.raises(ChemError, match="pyruvate is drawn with charge 0, not -1"):
        metabolites.drawn("CC(=O)C(=O)O", -1, "pyruvate")


def test_a_pathway_that_cancels_out_has_no_net_reaction() -> None:
    step = pathways.enolase
    with pytest.raises(ChemError, match="makes nothing, or uses nothing"):
        pathways.net([(step, 2), (step.reverse(), 2)])


def test_what_a_pathway_uses_counts_as_less_than_nothing() -> None:
    assert pathways.made(metabolites.glucose, pathways.glycolysis) == -1
    assert pathways.made(metabolites.pyruvate, pathways.glycolysis) == 2
    assert pathways.made(metabolites.water, pathways.glycolysis) == 2


def test_a_step_that_runs_twice_counts_twice() -> None:
    once = pathways.net([(pathways.pyruvate_kinase, 1)])
    twice = pathways.net([(pathways.pyruvate_kinase, 2)])
    assert once != twice
    assert pathways.made(metabolites.atp, [(pathways.pyruvate_kinase, 2)]) == 2


def test_an_unbalanced_step_fails_the_law_of_pathways() -> None:
    lopsided = metabolites.glucose >> metabolites.glucose_6_phosphate
    assert not pathways.each_step_balances([(lopsided, 1)])


def test_a_reaction_that_climbs_does_not_run() -> None:
    assert not energy.runs_downhill(quantity("1 kJ/mol"))
    assert not energy.runs_downhill(quantity("0 kJ/mol"))
    assert energy.runs_downhill(quantity("-1 kJ/mol"))


def test_more_product_makes_a_reaction_fall_less() -> None:
    assert energy.at_concentrations(energy.atp_split, 10) > energy.atp_split


@pytest.mark.parametrize("times", [exact("1/2"), 0, -1, True, "2"])
def test_a_step_runs_a_whole_number_of_times(times: object) -> None:
    with pytest.raises(ChemError, match="a step runs a whole number of times, 1 or more"):
        pathways.net([(pathways.enolase, times)])
    with pytest.raises(ChemError, match="a step runs a whole number of times, 1 or more"):
        pathways.made(metabolites.pyruvate, [(pathways.enolase, times)])


def test_a_step_is_a_reaction() -> None:
    with pytest.raises(ChemError, match="each step of a pathway is a reaction with how many times"):
        pathways.net([pathways.enolase])
