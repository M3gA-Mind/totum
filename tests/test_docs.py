"""The programs in the documentation must do what the text around them says."""

import re
from pathlib import Path

import pytest

import chemlean
from chemlean.checker import check, run
from chemlean.cli import main

DOCS = Path(__file__).parent.parent / "docs"
README = (DOCS.parent / "README.md").read_text(encoding="utf-8")
LEARN = (DOCS / "learn.md").read_text(encoding="utf-8")
# The title of each section, whether its program is marked as failing, and the program.
PROGRAMS = re.findall(
    r"^## ([^\n]+)\n(?:(?!^## ).)*?^```python( fails)?\n(.*?)^```", LEARN, re.M | re.S
)


README_PROGRAMS = re.findall(r"^```python\n(.*?)^```", README, re.M | re.S)


def test_every_word_of_the_language_is_in_the_reference() -> None:
    reference = (DOCS / "specs/language.md").read_text(encoding="utf-8")
    code = " ".join(re.findall(r"`[^`\n]+`", reference))
    # The elements are named by their symbols. Names of classes are what the words give back.
    words = [word for word in chemlean.__all__ if word[0].islower()]
    assert not [word for word in words if not re.search(rf"\b{word}\b", code)]


def test_every_program_is_found() -> None:
    assert len(PROGRAMS) == LEARN.count("```python")


@pytest.mark.parametrize(
    ("fails", "source"),
    [(bool(fails), source) for _, fails, source in PROGRAMS],
    ids=[title for title, _, _ in PROGRAMS],
)
def test_the_programs_to_learn_from_pass_or_fail_as_marked(fails: bool, source: str) -> None:
    result = check(source)
    problems = result.problems or run(result)
    assert bool(problems) is fails, problems


# What the text tells the reader to change in each program that fails.
REPAIRS = {
    "Balance a reaction": [("+ oxygen", "+ 2 * oxygen"), ("+ water", "+ 2 * water")],
    "Claim something": [("mass(ethanol) < mass(water)", "mass(ethanol) > mass(water)")],
    "Respect the limits of a law": [("100000 km/s", "100 km/s")],
}


def test_the_repairs_in_the_text_work() -> None:
    failing = {title: source for title, fails, source in PROGRAMS if fails}
    assert failing.keys() == REPAIRS.keys()
    for title, source in failing.items():
        for wrong, right in REPAIRS[title]:
            assert wrong in source
            source = source.replace(wrong, right)
        result = check(source)
        assert not result.problems, title
        assert not run(result), title


def test_the_program_that_specifies_mechanisms_proves_its_theorem() -> None:
    page = (DOCS / "specs/mechanisms.md").read_text(encoding="utf-8")
    (source,) = re.findall(r"^```python\n(.*?)^```", page, re.M | re.S)
    result = check(source)
    assert not result.problems, result.problems
    assert len(result.theorems) == 1


def test_the_programs_that_specify_intervals_pass() -> None:
    page = (DOCS / "specs/intervals.md").read_text(encoding="utf-8")
    sources = re.findall(r"^```python\n(.*?)^```", page, re.M | re.S)
    assert len(sources) == 3
    for source in sources:
        result = check(source)
        assert not result.problems, result.problems
        assert len(result.theorems) == 1


def test_the_programs_that_specify_integrals_pass() -> None:
    page = (DOCS / "specs/integrals.md").read_text(encoding="utf-8")
    sources = re.findall(r"^```python\n(.*?)^```", page, re.M | re.S)
    assert sources
    for source in sources:
        result = check(source)
        assert not result.problems, result.problems
        assert not run(result)


def test_the_programs_that_specify_exp_and_log_pass() -> None:
    page = (DOCS / "specs/exp-log.md").read_text(encoding="utf-8")
    sources = re.findall(r"^```python\n(.*?)^```", page, re.M | re.S)
    assert sources
    for source in sources:
        result = check(source)
        assert not result.problems, result.problems
        assert not run(result)


@pytest.mark.parametrize("source", README_PROGRAMS)
def test_each_program_in_the_readme_works_on_its_own(
    source: str, capsys: pytest.CaptureFixture[str]
) -> None:
    """If it prints something, the program says so in a comment."""
    result = check(source, "burn.chem.py")
    assert not result.problems, result.problems
    assert not run(result)
    for line in capsys.readouterr().out.splitlines():
        assert line in source


def test_the_readme_shows_what_the_checker_says(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """The first program, as it is and with the mistake that the text describes."""
    monkeypatch.chdir(tmp_path)
    right = "burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)"
    wrong = "burn = reaction(methane + oxygen >> carbon_dioxide + water)"
    source = README_PROGRAMS[0]
    assert right in source
    assert f"`{wrong}`" in README
    for text, code in ((source, 0), (source.replace(right, wrong), 1)):
        Path("burn.chem.py").write_text(text, encoding="utf-8")
        assert main(["burn.chem.py"]) == code
        printed = capsys.readouterr()
        assert f"```text\n{(printed.out + printed.err).rstrip()}\n```" in README
