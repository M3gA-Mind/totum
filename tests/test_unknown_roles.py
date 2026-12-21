"""Roles and descriptions that keep the meaning of unknowns beside their proofs."""

from pathlib import Path

import pytest

from totum import ChemError, unknown
from totum.checking.checker import check
from totum.cli import main


def test_a_derived_unknown_is_put_in_for_its_formula_and_not_given() -> None:
    x = unknown("x", description="a freely chosen number")
    twice = unknown(
        "twice x",
        role="derived",
        description="twice the chosen number",
        definition=2 * x,
    )
    assert twice == 2 * x
    with pytest.raises(ChemError, match="derived unknown needs definition"):
        unknown("missing", role="derived", description="missing formula")


def test_evidence_groups_unknowns_by_role_with_their_meaning(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program = tmp_path / "roles.totum.py"
    program.write_text(
        "from totum import *\n"
        'x = unknown("x", role="parameter", description="chosen length")\n'
        'twice = unknown("twice x", role="derived", description="double the length", '
        "definition=2 * x)\n"
        "@theorem\n"
        "def x_is_nonnegative():\n"
        "    return twice ** 2 >= 0\n"
    )

    assert main(["--evidence", str(program)]) == 0
    output = capsys.readouterr().out
    assert "    parameter: x (chosen length)" in output
    assert "    derived: twice x (double the length)" in output


def test_unknown_refuses_an_unknown_role() -> None:
    with pytest.raises(ChemError, match="'role' has to be"):
        unknown("x", role="random")


def test_evidence_points_out_an_unknown_fixed_by_a_given_equation(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program = tmp_path / "fixed.totum.py"
    program.write_text(
        "from totum import *\n"
        'x = unknown("x", description="a freely chosen number")\n'
        "@theorem\n"
        "def positive_when_fixed():\n"
        "    with given(x == 2):\n"
        "        return show(x > 0)\n"
    )

    assert main(["--evidence", str(program)]) == 0
    output = capsys.readouterr().out
    assert "fixed by a given equation; consider deriving it" in output


def test_an_unknown_is_a_state_only_in_the_theorem_that_moves_it() -> None:
    result = check(
        """
x = unknown("x", description="the position")

@theorem
def it_moves():
    return lasts([(x, 1)], always=[x > 0])

@theorem
def its_square_is_nonnegative():
    return show(x**2 >= 0)
"""
    )
    assert result.ok, result.problems
    moving, still = result.theorems
    assert [(one.name, one.role) for one in moving.evidence.unknowns] == [("x", "state")]
    assert [(one.name, one.role) for one in still.evidence.unknowns] == [("x", "parameter")]


def test_derived_alias_keeps_its_own_description() -> None:
    result = check(
        """
x = unknown("x", description="a free value")
y = unknown("y", role="derived", description="its alias", definition=x)

@theorem
def original():
    return show(x**2 >= 0)

@theorem
def alias():
    return show(y**2 >= 0)
"""
    )
    assert result.ok, result.problems
    original, alias = result.theorems
    assert {one.name for one in original.evidence.unknowns} == {"x"}
    assert {one.name for one in alias.evidence.unknowns} == {"x", "y"}


def test_evidence_reports_local_unknowns_unused_in_a_number_claim() -> None:
    result = check(
        """
@theorem
def square_is_nonnegative():
    x = unknown("x", description="the value being squared")
    spare = unknown("spare", description="a leftover declaration")
    return show(x**2 >= 0)
"""
    )
    assert result.ok, result.problems
    [theorem] = result.theorems
    assert [(one.name, one.unused) for one in theorem.evidence.unknowns] == [
        ("x", False),
        ("spare", True),
    ]
