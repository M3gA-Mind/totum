"""Whole numbers that never change, in motions (ADR 108).

A whole unknown may be a fixed number of `lasts`, `happens`, `hits`, `settles`, `eventually`,
`returns`, `joined`, `tells` and `goes`. It is fixed: it never changes, the words say so, and
every step that puts formulas in for what a statement speaks of leaves it where it is, or puts in a
whole formula.
The prover writes the step that only whole numbers have: from `P > 0`, `P - 1 >= 0`.
"""

import json
from textwrap import dedent
from typing import Any

from conftest import add_normalized_construction

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book


def written(program: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check("from totum import *\n" + dedent(program), "whole.totum.py")
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def said(data: dict[str, Any]) -> dict[str, list[str]]:
    """What the second checker prints for each theorem, which shows one statement."""
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    return {name: lines for name, [lines] in checked.theorems}


def why(data: dict[str, Any]) -> str:
    """Why the second checker refuses a file, without the name of the theorem in front."""
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    names = [one["name"] for one in data["theorems"]]
    found = problems[0]
    for name in names:
        found = found.removeprefix(f"{name}: ")
    return found


def shown(data: dict[str, Any], theorem: str) -> dict[str, Any]:
    """The statement that a theorem shows."""
    [entry] = [one for one in data["theorems"] if one["name"] == theorem]
    found: dict[str, Any] = data["statements"][entry["shows"][-1]]
    return found


def atom(statement: dict[str, Any], name: str) -> int:
    """The number of the atom that has this name, plain or whole."""
    [found] = [
        n
        for n, one in enumerate(statement["atoms"])
        if one.get("name") == name or one.get("whole") == name
    ]
    return found


MODES = """
n = unknown("n", whole=True)
x, y, r = unknown("x"), unknown("y"), unknown("r")


@theorem
def every_mode_keeps_its_size():
    return lasts([(x, n * y), (y, -n * x)], always=[], never_falls=[x**2 + y**2 - r >= 0])
"""


def test_a_whole_number_is_fixed_in_what_lasts() -> None:
    data = written(MODES)
    lines = said(data)["every_mode_keeps_its_size"]
    assert lines[0] == "n is a whole number"
    assert "n, r never change" in lines
    statement = shown(data, "every_mode_keeps_its_size")
    assert atom(statement, "n") in statement["fixed"]


FRACTIONS = """
a, q = unknown("a", whole=True), unknown("q", whole=True)
x, H = unknown("x"), unknown("H")
decay = [(x, -x)]


@theorem
def it_never_grows():
    return lasts(decay, always=[], never_falls=[H**2 - x**2 >= 0])


@theorem
def a_start_of_bounded_size_stays_within_it():
    \"\"\"From x = a/q, with whole a and q, q > 0 and a^2 <= H^2: q >= 1, so x^2 <= H^2.\"\"\"
    with given(q > 0, H**2 - a**2 >= 0):
        return joined([it_never_grows], decay, start=[q * x == a], always=[H**2 - x**2 >= 0])
"""


def test_a_start_of_bounded_size_uses_that_a_whole_number_above_zero_is_at_least_one() -> None:
    """The claim is false for q = 1/2, so the proof has to use that q is whole."""
    data = written(FRACTIONS)
    lines = said(data)["a_start_of_bounded_size_stays_within_it"]
    assert lines == [
        "a, q are whole numbers",
        "x changes at the rate -x",
        "a, q, H never change",
        "given: q > 0 and -a**2 + H**2 >= 0",
        "at first: x * q - a == 0",
        "so, from then on: -x**2 + H**2 >= 0",
    ]
    assert '["whole"' in json.dumps(data)


def test_the_prover_shows_that_a_whole_number_above_zero_is_at_least_one() -> None:
    data = written(
        """
        q = unknown("q", whole=True)


        @theorem
        def at_least_one():
            with given(q > 0):
                return show(q - 1 >= 0)
        """
    )
    assert said(data)["at_least_one"] == ["q is a whole number", "given: q > 0", "so: q - 1 >= 0"]


def test_a_real_number_above_zero_is_not_at_least_one() -> None:
    result = check(
        dedent(
            """
            from totum import *
            q = unknown("q")


            @theorem
            def at_least_one():
                with given(q > 0):
                    return show(q - 1 >= 0)
            """
        ),
        "real.totum.py",
    )
    [problem] = result.problems
    assert problem.message == "'- 1 + q >= 0' does not hold in every case: it fails for q = 1/5"


SPEEDS = """
x, a = unknown("x"), unknown("a")
n = unknown("n", whole=True)
N, R = unknown("N"), unknown("R")
slide = [(x, n)]
gets_away = ending("it goes past every mark", says(once=[x > N], always=[x > N], for_each=[N]))
stays = ending("it stays behind a mark", says(always=[x <= R]), some=[R])


@theorem
def it_gets_past():
    with given(n > 0):
        return happens(x > N, slide, counts_down=N + 1 - x, by=n)


@theorem
def and_stays_past():
    with given(n > 0):
        return lasts(slide, always=[x > N])


@theorem
def it_stays_behind():
    with given(n <= 0):
        return lasts(slide, always=[], never_falls=[x <= R])


@theorem
def for_a_fast_one():
    with given(n > 0):
        fast = answers(gets_away, [it_gets_past, and_stays_past])
        return tells(slide, [x == a], [gets_away], fast)


@theorem
def for_a_slow_one():
    with given(n <= 0):
        return tells(slide, [x == a], [stays], answers(stays, [it_stays_behind], some=[(R, a)]))


@theorem
def for_every_whole_speed():
    sides = asks(n > 0, goes_by(for_a_fast_one), goes_by(for_a_slow_one))
    return tells(slide, [x == a], [gets_away, stays], sides)
"""


def test_a_method_works_with_a_whole_number_of_the_start() -> None:
    data = written(SPEEDS)
    lines = said(data)["for_every_whole_speed"]
    assert lines[:3] == [
        "n is a whole number",
        "x changes at the rate n",
        "n, a are exact numbers, fractions such as 3/7, and never change",
    ]


def test_a_whole_number_of_the_start_stands_for_itself_in_another_method() -> None:
    """With n := 8, a method shown for n > 0 would answer for any whole n that this one is for."""
    data = written(SPEEDS)
    told = shown(data, "for_every_whole_speed")
    branch = told["method"]["tree"]["yes"]
    other = data["statements"][branch["statement"]]
    branch["into"][atom(other, "n")] = [["8", []]]
    assert why(data) == "an exact number of the start stands for another one"


JOINED_MODES = (
    MODES
    + """

@theorem
def from_any_size():
    rates = [(x, n * y), (y, -n * x)]
    return joined(
        [every_mode_keeps_its_size], rates, start=[x**2 + y**2 - r >= 0], always=[x**2 + y**2 >= r]
    )
"""
)


def test_a_whole_number_is_only_put_in_by_a_whole_formula_in_a_join() -> None:
    data = written(JOINED_MODES)
    assert said(data)["from_any_size"][0] == "n is a whole number"
    joined = shown(data, "from_any_size")
    [link] = joined["links"]
    lasting = data["statements"][link["statement"]]
    link["into"][atom(lasting, "n")] = [["1/2", [[atom(joined, "x"), 1]]]]
    assert why(data) == "a whole number is only for a whole number"


COUNT_UP = """
x, w, a = unknown("x"), unknown("w"), unknown("a")
N, R, c = unknown("N"), unknown("R"), unknown("c")
n = unknown("n", whole=True)
slide = [(x, w)]
gets_away = ending("it goes past every mark", says(once=[x > N], always=[x > N], for_each=[N]))
stays = ending("it stays behind a mark", says(always=[x <= R]), some=[R])


@theorem
def it_gets_past():
    with given(w > 0):
        return happens(x > N, slide, counts_down=N + 1 - x, by=w)


@theorem
def and_stays_past():
    with given(w > 0):
        return lasts(slide, always=[x > N])


@theorem
def it_stays_behind():
    with given(w <= 0):
        return lasts(slide, always=[], never_falls=[x <= R])


@theorem
def counting_up_to_a_whole_number():
    away = answers(gets_away, [it_gets_past, and_stays_past])
    near = answers(stays, [it_stays_behind], some=[(R, a)])
    with given(n >= 0):
        return tells(
            slide,
            start=[x == a],
            endings=[gets_away, stays],
            begins=[(c, 0)],
            keeps=[c >= 0, n - c >= 0],
            counts_down=n - c,
            by=1,
            method=asks(n - c >= 1, goes_on([(c, c + 1)]), asks(w > 0, away, near)),
        )
"""


def test_a_step_of_a_method_leaves_a_whole_number_of_the_start_where_it_is() -> None:
    """With n + 1 put in for n, `n - c >= 0` would seem kept by a step that never ends."""
    data = written(COUNT_UP)
    assert said(data)["counting_up_to_a_whole_number"][0] == "n is a whole number"
    told = shown(data, "counting_up_to_a_whole_number")
    step = told["method"]["tree"]["yes"]
    n = atom(told, "n")
    for proof in step["keeps"]:
        proof["into"][n] = [["1", [[n, 1]]], ["1", []]]
    assert why(data) == "a step is another one"


BOUNCES = """
n = unknown("n", whole=True)
x, v = unknown("x"), unknown("v")
g, top, e = unknown("g", above=0), unknown("top"), unknown("e")


@theorem
def it_never_gets_more_energy():
    fall = [(x, v), (v, -g)]
    with given(e >= 0, e <= 1):
        bounce = event([(v, -e * v)], when=[x == 0])
        return lasts(
            fall,
            [],
            never_falls=[v**2 + 2 * g * x <= 2 * g * n * top],
            throughout=[x >= 0],
            events=[bounce],
        )
"""


LATE = """
m = unknown("m", whole=True)
x, v = unknown("x"), unknown("v")
g, top, e = unknown("g", above=0), unknown("top"), unknown("e")


@theorem
def it_bounces_only_while_m_is_counted():
    fall = [(x, v), (v, -g)]
    with given(e >= 0, e <= 1):
        bounce = event([(v, -e * v)], when=[x == 0, m >= 0])
        return lasts(
            fall,
            [],
            never_falls=[v**2 + 2 * g * x <= 2 * g * top],
            throughout=[x >= 0],
            events=[bounce],
        )
"""


def test_a_whole_number_that_only_an_event_speaks_of_is_fixed() -> None:
    data = written(LATE)
    assert "g, m, top, e never change" in said(data)["it_bounces_only_while_m_is_counted"]
    statement = shown(data, "it_bounces_only_while_m_is_counted")
    statement["fixed"].remove(atom(statement, "m"))
    assert why(data) == "a whole number of a motion is fixed: it never changes"


def test_an_event_leaves_a_whole_number_where_it_is() -> None:
    data = written(BOUNCES)
    assert said(data)["it_never_gets_more_energy"][0] == "n is a whole number"
    statement = shown(data, "it_never_gets_more_energy")
    [jump] = statement["events"]
    [proof] = jump["proofs"]
    n = atom(statement, "n")
    proof["into"][n] = [["1", [[n, 1]]], ["1", []]]
    assert why(data) == "an event makes another state"


def by_hand(rule: str, **parts: Any) -> dict[str, Any]:
    """A file with one statement, for proofs that the prover would never write."""
    theorem = {"name": "it", "file": "", "shows": [0]}
    return add_normalized_construction(
        {"format": 2, "theorems": [theorem], "statements": [{"rule": rule, **parts}]}
    )


WHOLE = [{"whole": "n"}, {"name": "x"}]
N = [["1", [[0, 1]]]]
X = [["1", [[1, 1]]]]


def test_a_whole_number_never_moves() -> None:
    data = by_hand("lasts", atoms=WHOLE, always=[], rates=[[0, [["1", []]]]], fixed=[], proofs=[])
    assert why(data) == "a whole number never changes: only an unknown has a rate"


def test_only_an_unknown_or_a_whole_number_is_fixed() -> None:
    atoms = [{"name": "x"}, {"root": [["1", [[0, 1]]]]}]
    data = by_hand("lasts", atoms=atoms, always=[], rates=[[0, [["1", []]]]], fixed=[1], proofs=[])
    assert why(data) == "only an unknown or a whole number is fixed by itself"


def test_a_whole_number_that_a_motion_speaks_of_is_fixed() -> None:
    data = written(MODES)
    statement = shown(data, "every_mode_keeps_its_size")
    statement["fixed"].remove(atom(statement, "n"))
    assert why(data) == "a whole number of a motion is fixed: it never changes"


def test_a_floor_is_in_no_motion() -> None:
    atoms = [{"name": "x"}, {"floor": [["1", [[0, 1]]]]}]
    data = by_hand("lasts", atoms=atoms, always=[], rates=[[0, [["1", []]]]], fixed=[], proofs=[])
    assert why(data) == "floors are only for what is about numbers: a floor of what moves jumps"


REFUSED = (
    "this rule takes no whole number. A whole number may be in a claim about numbers, and a "
    "fixed number of a motion by these rules: lasts, happens, hits, settles, eventually, returns, "
    "joined, tells, goes"
)


def test_a_whole_number_is_in_no_motion_of_other_rules() -> None:
    """These follow numbers in boxes, step, or read what they take in ways of their own."""
    motions = ("reaches", "periodic_orbit", "settles_at", "comes_back", "encloses", "emerges")
    for rule in (*motions, "no_closed_orbit", "each_n", "handover"):
        data = by_hand(rule, atoms=WHOLE, always=[], rates=[[1, N]], fixed=[0])
        assert why(data) == REFUSED, rule
    for rule in ("repeats", "root"):
        data = by_hand(rule, atoms=WHOLE, always=[])
        assert why(data) == REFUSED, rule


# --- Whole numbers that only `first` speaks of (integration review B1) ---------------------------

FIRST = """
x = unknown("x")
k = unknown("k", whole=True)


@theorem
def it_meets():
    return joined([], [(x, 1)], once=[x + 1 >= 0], start=[x == -1], first=x - k**2 + 1 >= 0)
"""


def test_a_whole_number_of_the_first_moment_is_fixed_and_said_so() -> None:
    assert said(written(FIRST))["it_meets"] == [
        "k is a whole number",
        "x changes at the rate 1",
        "k never changes",
        "at first: x + 1 == 0",
        "so, if at some moment, at the start or later, x - k**2 + 1 >= 0, then at the first such "
        "moment: x + 1 >= 0",
    ]


def test_a_whole_number_of_the_first_moment_out_of_fixed_is_refused() -> None:
    data = written(FIRST)
    shown(data, "it_meets")["fixed"] = []
    assert why(data) == "a whole number of a motion is fixed: it never changes"


def test_a_plain_unknown_of_the_first_moment_out_of_fixed_is_refused() -> None:
    data = written(FIRST.replace('unknown("k", whole=True)', 'unknown("k")'))
    shown(data, "it_meets")["fixed"] = []
    assert why(data) == "an unknown has no rate, and is not said to be fixed"


JUMPS = """
x = unknown("x")
k = unknown("k", whole=True)


@theorem
def squares():
    if k**2 > 0:
        return show(k**4 - k**2 >= 0, using=[k**2 - 1 >= 0])
    return show(k**4 - k**2 >= 0)


@theorem
def at_the_first_moment():
    with given(k**4 - k**2 >= 0):
        return joined([], [(x, 1)], once=[x**2 - x >= 0], start=[x == 0], first=x - k**2 >= 0)
"""


def test_a_first_moment_that_needs_its_whole_number_fixed_is_refused_without_it() -> None:
    """The goal holds at the first moment only if k has no jump. With x = t, k = 1 before t = 1/2
    and 0 after, the first moment at which x - k**2 >= 0 is t = 1/2, and there x**2 - x = -1/4.
    The file takes the given away, uses `squares` instead, and takes k out of `fixed`."""
    data = written(JUMPS)
    names = {one["name"]: one["shows"][-1] for one in data["theorems"]}
    joined = data["statements"][names["at_the_first_moment"]]
    joined["given"], joined["witness"], joined["fixed"] = [], [], []
    joined["construction"] = [one for one in joined["construction"] if one[0] != "given"]
    proof = joined["proofs"][0]
    at = next(n for n, step in enumerate(proof) if step[0] == "given" and step[1] == ">=")
    proof[at] = ["use", names["squares"], 0, [[["1", [[1, 1]]]]], [], []]
    assert why(data) == "a whole number of a motion is fixed: it never changes"


LINKED = """
x = unknown("x")
m = unknown("m")
n = unknown("n", whole=True)


@theorem
def it_shrinks():
    with given(m > 0):
        return lasts([(x, -x)], always=[], never_falls=[1 - x**2 >= 0])


@theorem
def it_stays_within_one():
    return joined(
        [it_shrinks.where([(m, n**2 + 1)])], [(x, -x)], start=[x == 0], always=[1 - x**2 >= 0]
    )
"""


def test_a_whole_number_that_only_a_link_is_put_in_with_is_fixed() -> None:
    """The join says nothing of n, but the fixed number of its link is put in as n**2 + 1, and the
    change of that is worked out as if n never changed. So n is held to be fixed, as a plain
    unknown there would be."""
    data = written(LINKED)
    assert said(data)["it_stays_within_one"] == [
        "n is a whole number",
        "x changes at the rate -x",
        "at first: x == 0",
        "so, from then on: -x**2 + 1 >= 0",
    ]
    statement = shown(data, "it_stays_within_one")
    statement["fixed"].remove(atom(statement, "n"))
    assert why(data) == "an unknown has no rate, and is not said to be fixed"


# --- In how a motion goes (`goes`) ---------------------------------------------------------------

BEHIND = """
x, w, a, R = unknown("x"), unknown("w"), unknown("a"), unknown("R")
n = unknown("n", whole=True)
slide = [(x, -(n**2) * w)]
stays = ending("it stays behind a mark", says(always=[x <= R]), some=[R])


@theorem
def it_stays_behind():
    with given(w >= 0):
        return lasts(slide, always=[], never_falls=[x <= R])


@theorem
def when_it_stays():
    with given(w >= 0):
        return goes(
            slide, [x == a], [stays], by=answers(stays, [it_stays_behind], some=[(R, a + n**2)])
        )
"""


def test_a_whole_number_is_fixed_in_how_a_motion_goes() -> None:
    data = written(BEHIND)
    assert said(data)["when_it_stays"] == [
        "n is a whole number",
        "x changes at the rate -w * n**2",
        "w, n, a never change",
        "given: w >= 0",
        "at first: x - a == 0",
        "for each motion from such a start, it goes one of these ways, which is then true of it:",
        "the way 'it stays behind a mark' says that there is a number R with which all of this is "
        "so",
        "from the start on: -x + R >= 0",
    ]
    statement = shown(data, "when_it_stays")
    statement["fixed"].remove(atom(statement, "n"))
    assert why(data) == "a whole number of a motion is fixed: it never changes"


def test_a_number_of_a_way_is_made_of_whole_numbers_that_are_fixed() -> None:
    """A whole m that the statement does not speak of need not be fixed, so it may be another
    number at each moment, and R would not be one number for the motion."""
    data = written(BEHIND)
    statement = shown(data, "when_it_stays")
    statement["atoms"].append({"whole": "m"})
    m = len(statement["atoms"]) - 1
    [[_, formula, _]] = statement["by"]["some"]
    statement["by"]["some"][0][1] = [
        [number, [[m if atom_ == atom(statement, "n") else atom_, power] for atom_, power in term]]
        for number, term in formula
    ]
    assert why(data) == "a number of an ending is chosen from what is not known by then"


def test_a_stated_goal_of_how_a_motion_goes_takes_a_whole_number() -> None:
    program = """
x, w = unknown("x"), unknown("w")
n = unknown("n", whole=True)
stays = ending("it stays", says(always=[x <= 1]))


@theorem
def st():
    with stated("todo"):
        return goes([(x, n * w)], [x == 0], [stays])
"""
    assert written(program) and certificates.check(written(program)).problems == []
    [lines] = [lines for _, [lines], _ in certificates.check(written(program)).resting]
    assert lines[:3] == ["n is a whole number", "x changes at the rate w * n", "w, n never change"]
