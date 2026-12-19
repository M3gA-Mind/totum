"""Roles and descriptions that keep the meaning of unknowns beside their proofs."""

from pathlib import Path

import pytest

from totum import ChemError, unknown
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
