"""The decisions of the "Cut a release" workflow, which cannot run here, checked offline."""

import importlib.util
import sys
from dataclasses import replace
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest

SCRIPT = Path(__file__).parent.parent / ".github" / "scripts" / "cut_release.py"


def load() -> ModuleType:
    """Load the script, which lives with the workflow and is not part of the package."""
    spec = importlib.util.spec_from_file_location("cut_release", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["cut_release"] = module
    spec.loader.exec_module(module)
    return module


cr: Any = load()

ORDINARY = cr.Bump("Add hydrates to the notation", "dev@example.com", frozenset({"a.py"}), "0.2.0")
CUT = cr.Bump(
    "Set the version to 0.2.1",
    cr.BOT_EMAIL,
    frozenset({"pyproject.toml", "uv.lock"}),
    "0.2.1",
)


def fresh() -> Any:
    """A normal start: CI passed on an ordinary last commit."""
    return cr.State("patch", True, ORDINARY, True, None, 0)


def left_behind(**changes: Any) -> Any:
    """A run that stopped after pushing: the version commit is last, and has no CI of its own."""
    return replace(fresh(), head_passed=False, last=CUT, **changes)


def test_cuts_when_ci_passed_on_the_last_commit() -> None:
    assert cr.plan(fresh()).steps == ("bump", "release")


def test_refuses_to_cut_before_ci_passed_on_the_last_commit() -> None:
    plan = cr.plan(replace(fresh(), head_passed=False))
    assert plan.steps == () and "CI has not passed on the last commit" in plan.refuse


def test_refuses_a_bump_that_is_not_patch_minor_or_major() -> None:
    plan = cr.plan(replace(fresh(), bump="0.9.9; rm -rf"))
    assert "Use one of: patch, minor, major" in plan.refuse


def test_starts_the_release_again_after_it_failed_to_start_once_pushed() -> None:
    plan = cr.plan(left_behind(before_last_passed=True, tag_at_last=True))
    assert plan.steps == ("release",)


def test_makes_the_missing_tag_and_starts_the_release_when_only_the_commit_was_pushed() -> None:
    plan = cr.plan(left_behind(before_last_passed=True, tag_at_last=None))
    assert plan.steps == ("tag", "release")


def test_does_nothing_once_the_release_has_run_on_the_tag() -> None:
    plan = cr.plan(left_behind(before_last_passed=True, tag_at_last=True, release_runs=1))
    assert plan.steps == () and plan.refuse == ""


def test_never_bumps_again_over_a_version_commit_that_was_left_behind() -> None:
    for tag_at_last in (None, True):
        for runs in (0, 1):
            plan = cr.plan(
                left_behind(before_last_passed=True, tag_at_last=tag_at_last, release_runs=runs)
            )
            assert "bump" not in plan.steps


def test_refuses_to_release_a_version_commit_whose_parent_never_passed_ci() -> None:
    plan = cr.plan(left_behind(before_last_passed=False, tag_at_last=True))
    assert plan.steps == () and "commit before it" in plan.refuse


def test_refuses_a_tag_that_points_elsewhere() -> None:
    plan = cr.plan(left_behind(before_last_passed=True, tag_at_last=False))
    assert plan.steps == () and "a tag is never moved" in plan.refuse


@pytest.mark.parametrize(
    "commit",
    [
        replace(CUT, email="dev@example.com"),
        replace(CUT, files=frozenset({"pyproject.toml", "src/totum/chemistry/solver.py"})),
        replace(CUT, files=frozenset()),
        replace(CUT, version="0.3.0"),
        replace(CUT, subject="Set the version to 0.2.1 and more"),
    ],
)
def test_does_not_mistake_another_commit_for_a_version_commit(commit: Any) -> None:
    assert cr.version_commit(commit) is None
    # So it is held to the ordinary rule, and needs CI on itself.
    assert cr.plan(replace(fresh(), head_passed=False, last=commit)).refuse
