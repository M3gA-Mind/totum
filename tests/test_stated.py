"""Statements that are stated and not yet shown, and what rests on them: `stated`."""

import copy
import json
from pathlib import Path
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import Result, check
from totum.cli import main as totum
from totum.prover.witness.book import Book

# The slide of `test_methods.py`, split in two: the fast side is stated, the slow side is shown.
COMMON = """
x, w, a = unknown("x"), unknown("w"), unknown("a")
N, R = unknown("N"), unknown("R")
slide = [(x, w)]
gets_away = ending("it goes past every mark", says(once=[x > N], always=[x > N], for_each=[N]))
stays = ending("it stays behind a mark", says(always=[x <= R]), some=[R])
BOTH = [gets_away, stays]


@theorem
def it_stays_behind():
    with given(w <= 0):
        return lasts(slide, always=[], never_falls=[x <= R])


@theorem
def for_a_slow_one():
    with given(w <= 0):
        return tells(slide, [x == a], [stays], answers(stays, [it_stays_behind], some=[(R, a)]))
"""
FAST_STATED = """

@theorem
def for_a_fast_one():
    with stated("a fast one goes past every mark"):
        with given(w > 0):
            return tells(slide, [x == a], [gets_away])
"""
FAST_SHOWN = """

@theorem
def it_gets_past():
    with given(w > 0):
        return happens(x > N, slide, counts_down=N + 1 - x, by=w)


@theorem
def and_stays_past():
    with given(w > 0):
        return lasts(slide, always=[x > N])


@theorem
def for_a_fast_one():
    with given(w > 0):
        away = answers(gets_away, [it_gets_past, and_stays_past])
        return tells(slide, [x == a], [gets_away], away)
"""
TOGETHER = """

@theorem
def it():
    split = asks(w > 0, goes_by(for_a_fast_one), goes_by(for_a_slow_one))
    return tells(slide, [x == a], BOTH, split)
"""
HEAD = COMMON + FAST_STATED + TOGETHER

# A claim about numbers, stated, and one more claim shown with it: the Motzkin form, which is true.
MOTZKIN = """
p, q = unknown("p"), unknown("q")


@theorem(example=[p == 1, q == 1])
def motzkin():
    with stated("the Motzkin form is not below zero"):
        return show(p**4 * q**2 + p**2 * q**4 - 3 * p**2 * q**2 + 1 >= 0)


@theorem(example=[p == 1, q == 1])
def and_one_more():
    return show(p**4 * q**2 + p**2 * q**4 - 3 * p**2 * q**2 + 2 >= 1, using=[motzkin])
"""


def ran(program: str) -> Result:
    return check(dedent(program), "plan.totum.py")


def written(result: Result) -> dict[str, Any]:
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        book.add(one)
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    return data


@pytest.fixture(scope="module")
def plan() -> dict[str, Any]:
    return written(ran(HEAD))


def problem(program: str) -> str:
    found = ran(program).problems
    assert found, "it was accepted"
    return found[0].message


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


# --- What a program says of a stated claim. ---


def test_a_stated_claim_is_a_gap_and_what_uses_it_waits_for_it() -> None:
    result = ran(HEAD)
    assert result.ok and not result.problems
    [gap] = result.unproved
    assert gap.claim == "theorem 'for_a_fast_one'"
    assert gap.why == "a fast one goes past every mark"
    waiting = {e.claim for e in result.evidence if gap in e.sorry}
    assert waiting == {"theorem 'for_a_fast_one'", "theorem 'it'"}


def test_a_stated_method_needs_no_checked_instance_that_nothing_could_give() -> None:
    """No exact instance follows a method through time, so only a claim about numbers needs one."""
    slow = ran(COMMON + FAST_STATED)
    assert slow.ok and not slow.problems
    assert "has no checked instance" in problem(
        """
p, q = unknown("p"), unknown("q")


@theorem
def motzkin():
    with stated("the Motzkin form is not below zero"):
        return show(p**4 * q**2 + p**2 * q**4 - 3 * p**2 * q**2 + 1 >= 0)
"""
    )


def test_a_stated_method_has_the_words_of_one_that_is_shown() -> None:
    """A piece that is stated, and later shown, has one text: the one an answer is judged by."""
    proved = dict(certificates.check(written(ran(COMMON + FAST_SHOWN + TOGETHER))).theorems)
    stated = {name: shown for name, shown, _ in certificates.check(written(ran(HEAD))).resting}
    assert stated["for_a_fast_one"] == proved["for_a_fast_one"]
    assert stated["it"] == proved["it"]


# --- What the second checker says of them. ---


def test_what_rests_on_a_stated_claim_is_not_among_the_theorems(plan: dict[str, Any]) -> None:
    checked = certificates.check(plan)
    assert checked.problems == []
    assert [name for name, _ in checked.theorems] == ["it_stays_behind", "for_a_slow_one"]
    # One flag for each theorem of the file, in its order: which list it is in.
    order = [one["name"] for one in plan["theorems"]]
    assert [name for name, rests in zip(order, checked.rests, strict=True) if not rests] == [
        name for name, _ in checked.theorems
    ]
    assert [name for name, rests in zip(order, checked.rests, strict=True) if rests] == [
        name for name, _, _ in checked.resting
    ]
    resting = {name: rests for name, _, rests in checked.resting}
    assert set(resting) == {"for_a_fast_one", "it"}
    [(stating, gap, words)] = resting["it"]
    assert (stating, gap) == ("for_a_fast_one", "a fast one goes past every mark")
    assert resting["for_a_fast_one"] == resting["it"]
    assert "the answer 'it goes past every mark' says that all of this is so" in words


def test_a_claim_shown_from_a_stated_one_rests_on_it() -> None:
    checked = certificates.check(written(ran(MOTZKIN)))
    assert checked.problems == []
    assert checked.theorems == []
    resting = {name: rests for name, _, rests in checked.resting}
    [(stating, gap, _)] = resting["and_one_more"]
    assert (stating, gap) == ("motzkin", "the Motzkin form is not below zero")
    assert resting["motzkin"] == resting["and_one_more"]


def test_the_second_checker_reads_what_a_proof_cites(plan: dict[str, Any]) -> None:
    """Only a statement that a proof reads counts: one beside it in the file does not."""
    data = copy.deepcopy(plan)
    # The slow side is shown, and cites nothing that is open.
    resting = {name for name, _, _ in certificates.check(data).resting}
    assert "for_a_slow_one" not in resting


def test_an_open_statement_has_no_proof(plan: dict[str, Any]) -> None:
    data = copy.deepcopy(plan)
    [opened] = [one for one in data["statements"] if "open" in one]
    opened["method"] = data["statements"][-1]["method"]
    assert "an open statement has no proof" in why(data)


def test_a_statement_that_is_not_open_needs_its_proof(plan: dict[str, Any]) -> None:
    data = copy.deepcopy(plan)
    [opened] = [one for one in data["statements"] if "open" in one]
    del opened["open"]
    assert certificates.check(data).problems


@pytest.mark.parametrize("value", ["", "  ", 3, None, ["x"]])
def test_an_open_statement_says_what_is_still_to_be_shown(
    plan: dict[str, Any], value: object
) -> None:
    data = copy.deepcopy(plan)
    [opened] = [one for one in data["statements"] if "open" in one]
    opened["open"] = value
    assert "an open statement says what is still to be shown" in why(data)


def test_only_a_claim_about_numbers_a_method_or_how_a_motion_goes_can_be_open(
    plan: dict[str, Any],
) -> None:
    data = copy.deepcopy(plan)
    [lasting] = [one for one in data["statements"] if one["rule"] == "lasts"]
    del lasting["proofs"]
    lasting["open"] = "it stays behind"
    assert (
        "only a claim about numbers, a method, how a motion goes, a question, or numbers the "
        "same for all of one of them, can be left open"
    ) in why(data)


def test_a_theorem_that_shows_an_open_statement_is_not_a_theorem(plan: dict[str, Any]) -> None:
    """A file written by hand cannot pass an open statement off as one that was shown."""
    data = copy.deepcopy(plan)
    opened = next(n for n, one in enumerate(data["statements"]) if "open" in one)
    data["theorems"].append({"name": "cheat", "file": "", "shows": [opened]})
    checked = certificates.check(data)
    assert "cheat" not in dict(checked.theorems)
    assert "cheat" in {name for name, _, _ in checked.resting}


# --- What the language refuses. ---

STATED = """
x, w, a, N = unknown("x"), unknown("w"), unknown("a"), unknown("N")
slide = [(x, w)]
away = ending("it goes past", says(once=[x > N], for_each=[N]))


@theorem
def it():
    {body}
"""


@pytest.mark.parametrize(
    ("body", "said"),
    [
        (
            'with stated("it goes past"):\n        return lasts(slide, always=[x > N])',
            "only `show`, `tells`, `goes`, and `whether`, and `same_for_all` around `show`, "
            "`tells`, or `goes`, can be stated without a proof",
        ),
        (
            'with stated("it goes past"):\n        '
            "return tells(slide, [x == a], [away], answers(away, []))",
            "a stated method has no method",
        ),
        (
            'with stated("it goes past"):\n        '
            "return tells(slide, [x == a], [away], keeps=[x > 0])",
            "a stated method has no method",
        ),
        ("return tells(slide, [x == a], [away])", "say how, in `method`"),
        ('with stated(""):\n        return show(x > 0)', "say what is still to be shown"),
        (
            'with stated("a"):\n        with stated("b"):\n            return show(x > 0)',
            "a claim is stated once",
        ),
        (
            'with stated("a"):\n        return show(x > 0, using=[x])',
            "a stated claim uses nothing",
        ),
    ],
)
def test_refuses_what_cannot_be_stated(body: str, said: str) -> None:
    assert said in problem(STATED.format(body=body))


def test_stated_is_written_in_a_claim() -> None:
    program = 'x = unknown("x")\nwith stated("no"):\n    pass\n'
    assert "inside a theorem or an assert" in problem(program)


def test_a_stated_claim_is_listed_as_still_to_be_shown() -> None:
    result = ran(MOTZKIN)
    assert [gap.why for gap in result.unproved] == ["the Motzkin form is not below zero"]


def test_the_command_writes_a_plan_and_says_what_rests_on_what_is_open(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program, proofs = tmp_path / "plan.totum.py", tmp_path / "proofs.json"
    program.write_text(dedent(HEAD), encoding="utf-8")
    assert totum(["--proofs", str(proofs), str(program)]) == 0
    printed = capsys.readouterr().out
    assert "not finished" in printed
    assert (
        "proofs.json: ok (2 theorems about every case, 2 resting on what is open, checked again)"
        in printed
    )
    assert certificates.main([str(proofs)]) == 0
    printed = capsys.readouterr().out
    assert "\nit, if what is open holds\n" in printed
    assert "  open, in for_a_fast_one: a fast one goes past every mark\n" in printed
    # A gap is still a gap: where nothing may be unfinished, a stated piece is refused.
    assert totum(["--no-sorry", str(program)]) == 1


# A stated claim about an unknown with a bound: a proof may take the bound, so whoever builds on it
# shows it.
BOUNDED = """
p, q = unknown("p"), unknown("q")
x = unknown("x", above=0)


@theorem(example=[p == 1, q == 1, x == 1])
def motzkin_and_more():
    with stated("the Motzkin form and a little more is above zero"):
        return show(p**4 * q**2 + p**2 * q**4 - 3 * p**2 * q**2 + 1 + x > 0)


@theorem(example=[p == 1, q == 1, x == 1])
def and_one():
    return show(p**4 * q**2 + p**2 * q**4 - 3 * p**2 * q**2 + 2 + x > 1, using=[motzkin_and_more])
"""


def test_whoever_builds_on_an_open_statement_shows_the_bounds_of_its_unknowns() -> None:
    data = written(ran(BOUNDED))
    checked = certificates.check(data)
    assert checked.problems == []
    assert [name for name, _, _ in checked.resting] == ["motzkin_and_more", "and_one"]
    # The same file, with the bound of x not shown where the open statement is used: x could then be
    # anything, and what is shown would not follow from what is open.
    for step in data["statements"][1]["proofs"][0]:
        if step[0] == "use":
            step[5] = []
    checked = certificates.check(data)
    assert any("a bound was used there, and is not shown here" in p for p in checked.problems)


@pytest.mark.parametrize("field", ["rates", "fixed", "start", "throughout", "goal"])
def test_an_open_claim_about_numbers_is_not_about_a_motion(field: str) -> None:
    data = written(ran(MOTZKIN))
    one = data["statements"][0]
    assert one["rule"] == "numbers" and "open" in one
    one[field] = {"fixed": [0]}.get(
        field, [[0, [["1", []]]]] if field == "rates" else [[">", [["1", []]]]]
    )
    checked = certificates.check(data)
    assert any("not about a motion" in p for p in checked.problems), checked.problems
    assert checked.theorems == [] and checked.resting == []


def test_stated_is_refused_in_a_generator() -> None:
    assert "a generator" in problem(
        """
y = unknown("y")


@theorem
def it():
    def steps():
        with stated("never"):
            yield show(y**2 >= 0)

    return all(steps())
"""
    )


def test_an_open_method_takes_the_bounds_of_the_start_and_not_of_what_moves() -> None:
    program = """
x = unknown("x", above=0)
a = unknown("a", above=0)
here = ending("it is where it is", says(always=[x == x]))


@theorem
def it():
    with stated("a method that says so"):
        return tells([(x, 1)], [x == a], [here])
"""
    data = written(ran(program))
    checked = certificates.check(data)
    assert checked.problems == []
    assert [name for name, _, _ in checked.resting] == ["it"]
    one = certificates.statement_reader._read_statement(data["statements"][0])
    certificates.witnesses._check_open(one)
    assert {one.atoms[n].name for n in one.bounds} == {"a"}
