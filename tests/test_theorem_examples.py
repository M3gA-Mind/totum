"""Examples check exact cases of a theorem without standing in for its proof."""

from pathlib import Path

import pytest

from totum import (
    ChemError,
    TheoremError,
    encloses,
    exact,
    given,
    reaches,
    show,
    stated,
    theorem,
    unknown,
)
from totum.checker import check
from totum.cli import main


def test_an_instance_that_breaks_a_given_is_refused() -> None:
    x = unknown("x")

    with pytest.raises(ChemError, match=r"theorem example .* does not meet"):

        @theorem(example=[x == 0])
        def positive_x() -> bool:
            with given(x > 0):
                return show(x > 0)


def test_an_instance_at_which_the_goal_is_false_reports_a_counterexample() -> None:
    x = unknown("x")

    with pytest.raises(TheoremError, match=r"fails at its example: the example x = 0"):

        @theorem(example=[x == 0])
        def x_is_positive() -> bool:
            with stated("x is positive"):
                return show(x > 0)


def test_an_unproved_theorem_with_a_checked_instance_counts_as_checked() -> None:
    x = unknown("x")

    @theorem(example=[x == 2])
    def x_is_positive() -> bool:
        with stated("x is positive"):
            return show(x > 0)

    assert x_is_positive.evidence.sorry
    assert x_is_positive.shown


def test_an_unproved_theorem_about_unknowns_needs_a_checked_instance() -> None:
    x = unknown("x")

    with pytest.raises(ChemError, match="has no checked instance"):

        @theorem
        def x_is_positive() -> bool:
            with stated("x is positive"):
                return show(x > 0)


def test_a_goal_helper_called_by_an_example_theorem_is_reached() -> None:
    result = check(
        "from totum import *\n"
        "x = unknown('x')\n"
        "def positive_goal():\n"
        "    return x > 0\n"
        "@theorem(example=[x == 2])\n"
        "def x_is_positive():\n"
        "    with stated('x is positive'):\n"
        "        return show(positive_goal())\n"
    )

    assert result.problems == []


def test_an_exact_example_can_reuse_a_verified_motion_tube() -> None:
    x = unknown("x")

    @theorem(example=[x == 1])
    def stays_above_zero() -> bool:
        return encloses([(x, 0)], start=[x == 1], time=1, always=[x >= 0])

    assert stays_above_zero.shown


def test_an_exact_example_can_reuse_a_verified_reaching_path() -> None:
    x = unknown("x")

    @theorem(example=[x == exact("1/2")])
    def reaches_one() -> bool:
        return reaches([(x, 1)], start=[x >= 0, x <= 1], goal=[x >= 1], within=2)

    assert reaches_one.shown


def test_a_reaching_path_example_must_meet_its_starting_box() -> None:
    x = unknown("x")

    with pytest.raises(ChemError, match=r"theorem example .* does not meet"):

        @theorem(example=[x == 2])
        def reaches_one() -> bool:
            return reaches([(x, 1)], start=[x >= 0, x <= 1], goal=[x >= 1], within=2)


def test_an_unproved_theorem_with_an_example_checks_a_program(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program = tmp_path / "example.totum.py"
    program.write_text(
        "from totum import *\n"
        "x = unknown('x')\n"
        "@theorem(example=[x == 2])\n"
        "def x_is_positive():\n"
        "    with stated('x is positive'):\n"
        "        return show(x > 0)\n"
    )

    assert main([str(program)]) == 0
    output = capsys.readouterr().out
    assert "not finished (1 theorems; resting 1 on sorry)" in output
    assert "this program checks no claim" not in output
