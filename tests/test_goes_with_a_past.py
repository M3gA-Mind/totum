"""Motions with a past: `goes(..., before=[...])` (ADR 141).

`before` says what each motion that `goes` speaks of was before its start: parts of the motion from
the start with each rate times minus one, as `assuming` says what it does from the start on. Only
the words, their reading, and the readers that compare them are here: no proof takes a fact from
the past yet. Each refusal is made by the prover, and by the second checker of a file that was
written and then changed.
"""

import copy
import json
import re
from collections.abc import Callable
from pathlib import Path
from textwrap import dedent
from typing import Any

import pytest
from test_derivatives_in_the_start import AROUND
from test_derivatives_in_the_start import written as written_with_tangent

from totum import certificates
from totum.certificates.lets import _LINE_WORDS
from totum.certificates.same_for_all import _CHOSEN_INSIDE
from totum.checking.checker import Result, check
from totum.errors import ChemError
from totum.prover.witness.book import Book

Data = dict[str, Any]

# x shrinks as e^(-t). Run back from its start, it grows past every size: "x^2 >= N from some
# moment on, for each N", of the motion from the start with each rate times minus one. The way is
# shown of every motion from the start, whatever its past: no proof reads the past yet.
PAST = """
x, c, a = unknown("x"), unknown("c"), unknown("a")
N, M, L, R, B = unknown("N"), unknown("M"), unknown("L"), unknown("R"), unknown("B")
decay = [(x, -x), (c, 1)]
back_for_ever = says(once=[-c - N > 0], for_each=[N], sure=True)
from_far = says(once=[x**2 - N >= 0], always=[x**2 - N >= 0], for_each=[N])
within = ending("it stays within a", says(always=[a**2 - x**2 >= 0]))


@theorem
def it_shrinks():
    return lasts(decay, always=[], never_falls=[a**2 - x**2 >= 0])
"""

ONE = """

@theorem
def it():
    return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, from_far],
                by=answers(within, [it_shrinks]))
"""

# The same, with what is assumed from the start on, and a past of which a number is said: the
# square of x run back settles at L, and the clock of the future passes every M.
SETTLES = """
settles = ending("it settles back", says(once=[(x**2 - L)**2 * (1 + N**2) <= 1],
                 always=[(x**2 - L)**2 * (1 + N**2) <= 1], for_each=[N]), some=[L])
for_ever = says(once=[c - M > 0], for_each=[M], sure=True)


@theorem
def it():
    return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, settles],
                assuming=[for_ever], by=answers(within, [it_shrinks]))
"""

# A split of the fixed numbers, each side with the same past.
SPLIT = """

@theorem
def when_up():
    with given(a > 0):
        return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, from_far],
                    by=answers(within, [it_shrinks]))


@theorem
def when_down():
    with given(a <= 0):
        return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, from_far],
                    by=answers(within, [it_shrinks]))


@theorem
def it():
    return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, from_far],
                by=either_fixed(a > 0, when_up, when_down))
"""

# The same split, with what is assumed from the start on in each statement.
NEAR = """
near = says(always=[4 - x**2 >= 0])
"""
ASSUMED_SPLIT = NEAR + SPLIT.replace(
    "before=[back_for_ever, from_far],\n", "before=[back_for_ever, from_far], assuming=[near],\n"
)

# A split by the whole life of a claim, each side with the same past and what the split makes.
EITHER = """
held = ending("held", says(always=[x <= R]), some=[R])
passes = says(once=[x > R], for_each=[R])


@theorem
def when_held():
    return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, settles],
                assuming=[held], by=answers(within, [it_shrinks]))


@theorem
def when_not():
    return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, settles],
                assuming=[passes], by=answers(within, [it_shrinks]))


@theorem
def it():
    return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, settles],
                by=either(x <= R, when_held, when_not, bounded=R))
"""
SETTLED = """
settles = ending("it settles back", says(once=[(x**2 - L)**2 * (1 + N**2) <= 1],
                 always=[(x**2 - L)**2 * (1 + N**2) <= 1], for_each=[N]), some=[L])
"""

# A way shown from a part of what is assumed from the start on.
TAKEN = """
near = says(always=[4 - x**2 >= 0])
close = ending("it stays within 2", says(always=[4 - x**2 >= 0]))


@theorem
def it():
    return goes(decay, [x == a, c == 0], [close], before=[back_for_ever, from_far],
                assuming=[near], by=answers(close, [near]))
"""

# A number the same for all, around a motion with a past.
SAME = """
x, c, k, C, N = unknown("x"), unknown("c"), unknown("k"), unknown("C"), unknown("N")
tick = [(x, k), (c, 1)]
near = ending("it is near", says(always=[x <= C]))


@theorem
def it():
    with given(k > 0, C > 0), stated("one number, for every such motion"):
        return same_for_all([C], of=[k], show=lambda: goes(
            tick, [x == 0, c == 0], [near], throughout=[x <= 1], before=[PAST]))
"""

# A question about motions with a past, open, and answered yes by a `goes` with the same past.
QUESTION = """

@theorem
def does_it_stay_within():
    with stated("asked of every motion that comes from far"):
        return whether(lambda by: goes(decay, [x == a, c == 0], [within],
                                       before=[back_for_ever, from_far], by=by))


@theorem
def it_stays_within():
    return whether(lambda by: goes(decay, [x == a, c == 0], [within],
                                   before=[back_for_ever, from_far], by=by),
                   yes=answers(within, [it_shrinks]))
"""

ASSUMED_QUESTION = NEAR + QUESTION.replace(
    "before=[back_for_ever, from_far], by=by",
    "before=[back_for_ever, from_far], assuming=[near], by=by",
)

HEADER = (
    "for each motion through such a start which, before the start, was as follows, said of the "
    "motion from that start with each rate times minus one, so that a later moment of that motion "
    "is a moment before the start:"
)


def ran(program: str) -> Result:
    return check("from totum import *\n" + dedent(program), "past.totum.py")


def refused(program: str) -> str:
    """Why the prover refuses a program: as it runs, or as it writes the file in the checker's
    words."""
    result = ran(program)
    if result.problems:
        return result.problems[0].message
    book = Book()
    with pytest.raises(ChemError) as refusal:
        for one in result.theorems:
            book.add(one)
    return str(refusal.value)


def written(program: str) -> Data:
    result = ran(program)
    assert result.ok, [problem.message for problem in result.problems]
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    data: Data = json.loads(json.dumps(book.data()))
    assert certificates.check(data).problems == []
    return data


def said(data: Data, name: str = "it") -> list[str]:
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    found = {one: lines for one, [lines] in checked.theorems}
    found |= {one: lines for one, [lines], _ in checked.resting}
    return found[name]


def why(data: Data) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0].split(": ", 1)[1]


def number_of(data: Data, name: str = "it") -> int:
    [number] = next(one["shows"] for one in data["theorems"] if one["name"] == name)
    found: int = number
    return found


def statement(data: Data, name: str = "it") -> Data:
    found: Data = data["statements"][number_of(data, name)]
    return found


def forged(data: Data, change: Callable[[Data], None], name: str = "it") -> str:
    """Why the checker refuses a copy of the file, in which the statement of a theorem changed."""
    data = copy.deepcopy(data)
    change(data["statements"][number_of(data, name)])
    return why(data)


def atom(told: Data, name: str) -> int:
    [found] = [n for n, one in enumerate(told["atoms"]) if one.get("name") == name]
    return found


def product(*atoms: int) -> list[Any]:
    return [["1", [[n, 1] for n in sorted(atoms)]]]


@pytest.fixture(scope="module")
def one() -> Data:
    return written(PAST + ONE)


@pytest.fixture(scope="module")
def settles() -> Data:
    return written(PAST + SETTLES)


@pytest.fixture(scope="module")
def split() -> Data:
    return written(PAST + SPLIT)


@pytest.fixture(scope="module")
def either() -> Data:
    return written(PAST + SETTLED + EITHER)


@pytest.fixture(scope="module")
def question() -> Data:
    return written(PAST + QUESTION)


# --- The words. ---


def test_a_past_is_said_before_the_ways(one: Data) -> None:
    assert said(one) == [
        "x changes at the rate -x",
        "c changes at the rate 1",
        "a never changes",
        "at the start: x - a == 0 and c == 0",
        HEADER,
        "before: all of this is so",
        "for each number N the motion gets to a moment, at the start or later, at which: "
        "-c - N > 0",
        "before: all of this is so",
        "for each number N there is a moment, at the start or later, unless the motion ends "
        "first: x**2 - N >= 0",
        "from that moment on, for that N: x**2 - N >= 0",
        "each such motion goes one of these ways, which is then true of it:",
        "the way 'it stays within a' says that all of this is so",
        "from the start on: -x**2 + a**2 >= 0",
    ]


def test_what_is_assumed_from_the_start_on_follows_the_past(settles: Data) -> None:
    lines = said(settles)
    assert lines[4] == HEADER
    assert lines[7] == "before: there is a number L with which all of this is so"
    at = lines.index("and which, from the start on, goes as follows:")
    assert lines[at + 1] == "assumed: all of this is so"
    assert lines[at + 2] == (
        "for each number M the motion gets to a moment, at the start or later, at which: c - M > 0"
    )
    assert lines[at + 3] == "each such motion goes one of these ways, which is then true of it:"


def test_the_words_of_a_past_are_words_that_no_name_may_be_already() -> None:
    """So no program that names a formula today is refused for a word that the past prints."""
    words = {*HEADER.replace(",", "").replace(":", "").split(), "and", "which", "goes", "as"}
    assert words <= _LINE_WORDS
    assert {"before", "assumed"} <= _LINE_WORDS


def test_a_motion_without_a_past_prints_as_before() -> None:
    data = written(PAST + ONE.replace("before=[back_for_ever, from_far],\n", ""))
    lines = said(data)
    assert "at first: x - a == 0 and c == 0" in lines
    assert (
        "for each motion from such a start, it goes one of these ways, which is then true of it:"
        in (lines)
    )
    assert "before" not in statement(data)


def test_a_fixed_number_named_only_in_the_past_is_said_to_never_change() -> None:
    data = written((PAST + ONE).replace("x**2 - N >= 0", "x**2 - N - B >= 0"))
    assert "a, B never change" in said(data)


# --- What is read. ---


def test_a_past_is_written_once_and_read_in_order(one: Data) -> None:
    told = statement(one)
    assert len(told["before"]) == 2
    assert forged(one, lambda s: s.update(before=[])) == (
        "nothing is said of what was before the start: leave `before` out"
    )
    assert forged(one, lambda s: s.update(before={})) == (
        "nothing is said of what was before the start: leave `before` out"
    )


def test_only_goes_has_a_past(one: Data) -> None:
    data = copy.deepcopy(one)
    data["statements"][number_of(one, "it_shrinks")]["before"] = statement(one)["before"]
    assert why(data) == "a statement has a field that its rule does not read"


@pytest.mark.parametrize("part", ["by=(c, 1)", "first=x - 2 >= 0"])
def test_a_part_of_the_past_says_no_moment_of_its_own(one: Data, part: str) -> None:
    program = PAST + ONE.replace(
        "before=[back_for_ever, from_far]", f"before=[says(once=[x**2 >= 0], {part}), from_far]"
    )
    assert refused(program) == "what was before the start has no `by` and no `first`, so far"
    x = atom(statement(one), "x")

    def first(told: Data) -> None:
        told["before"][1]["says"][0]["first"] = [">=", [["1", [[x, 1]]]]]

    assert forged(one, first) == (
        "what was before the start has no deadline and no first moment, so far"
    )


@pytest.mark.parametrize(
    ("before", "message"),
    [
        (
            "[says(once=[x**2 >= 0], then=[moment(once=[x**2 >= 1])]), from_far]",
            "what was before the start has no moments one after another, so far",
        ),
        (
            "[says(so=[x**2 >= 0], when=[x >= 0]), from_far]",
            "what was before the start says nothing only at the moments of `when`, so far: what a "
            "way takes for true of it is so at every moment from one on",
        ),
        ("[3]", "`before` takes what `says` makes, or an `ending` for some numbers, and not 3"),
    ],
)
def test_the_prover_refuses_a_part_of_the_past_it_cannot_take(before: str, message: str) -> None:
    program = PAST + ONE.replace("before=[back_for_ever, from_far]", f"before={before}")
    assert refused(program) == message


def test_the_prover_takes_the_past_as_a_list() -> None:
    program = PAST + ONE.replace("before=[back_for_ever, from_far]", "before=from_far")
    assert refused(program).startswith("`before` takes a list of parts of the past, and not ")


def test_the_prover_refuses_a_side_with_another_past() -> None:
    program = PAST + SPLIT.replace(
        """    with given(a > 0):
        return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, from_far],""",
        """    with given(a > 0):
        return goes(decay, [x == a, c == 0], [within], before=[back_for_ever],""",
    )
    assert refused(program) == (
        "theorem 'when_up' says something else of the past than this: a side has the same `before`"
    )


def test_the_checker_refuses_a_part_of_the_past_it_cannot_take(one: Data) -> None:
    x = atom(statement(one), "x")
    claim = [[">=", [["1", [[x, 1]]]]]]

    def chain(told: Data) -> None:
        told["before"][1]["says"][0]["moments"] = [{"goal": claim}]

    def so(told: Data) -> None:
        told["before"][1]["says"][0].update(so=claim, when=claim)

    def named(told: Data) -> None:
        told["before"][0]["name"] = "back"

    assert (
        forged(one, chain) == "what was before the start has no moments one after another, so far"
    )
    assert forged(one, so) == (
        "what was before the start says nothing only at the moments of `when`, so far"
    )
    assert forged(one, named) == "what was before the start has a field that is not read"


def test_a_part_of_the_past_says_something_of_its_own_numbers(one: Data, settles: Data) -> None:
    """`_ask_how_it_goes` asks of each part of the past what it asks of an assumption."""

    def free(told: Data) -> None:
        told["atoms"].append({"name": "Q"})
        told["before"][1]["says"][0]["always"].append(
            [">=", [["1", [[len(told["atoms"]) - 1, 1]]]]]
        )

    def empty(told: Data) -> None:
        told["before"][1]["says"] = [{"each": [], "goal": [], "always": []}]

    def each_as_some(told: Data) -> None:
        # The past's N, said for each of, as a number that the way says there is.
        told["ways"][0]["some"] = [atom(told, "N")]

    assert forged(one, free) == "an ending has a free unknown"
    assert forged(one, empty) == "an ending says nothing"
    assert forged(settles, each_as_some) == "an assumption and a way speak of one number"


def test_the_moments_of_the_past_count_towards_the_cap(one: Data) -> None:
    """They are counted before any part is read, as those of every other part (ADR 130)."""
    moment = {"goal": [[">=", [["1", [[atom(statement(one), "x"), 1]]]]]]}

    def many(told: Data) -> None:
        told["before"][1]["says"][0]["moments"] = [moment] * 17

    assert forged(one, many) == (
        "a statement has at most 16 moments one after another, in all its parts"
    )


def test_a_number_that_the_past_says_there_is_is_its_own(settles: Data) -> None:
    """A `some` of the past is no number of what is assumed from the start on, nor of a way: each
    may be another number for another motion. A `for_each` may be named again, as each part binds
    its own."""
    program = PAST + SETTLES.replace("c - M > 0], for_each=[M]", "c - L > 0], for_each=[L]")
    assert refused(program) == (
        "two assumptions speak of L. Give each its own, as each number that an assumption says "
        "there is may be another for another"
    )
    again = written(PAST + SETTLES.replace("c - M > 0], for_each=[M]", "c - N > 0], for_each=[N]"))
    assert (
        "for each number N the motion gets to a moment, at the start or later, at which: c - N > 0"
        in said(again)
    )

    def shared(told: Data) -> None:
        told["assuming"][0]["says"][0]["each"] = [atom(told, "L")]

    assert forged(settles, shared) == "two assumptions speak of one number"


def test_a_way_speaks_of_no_number_of_the_past(settles: Data) -> None:
    def way(told: Data) -> None:
        told["ways"][0]["some"] = [atom(told, "L")]

    assert forged(settles, way) == "an assumption and a way speak of one number"


def test_a_way_chooses_no_number_of_the_past(settles: Data) -> None:
    """A way's number is a formula of what is fixed and of what is assumed from the start on."""
    bounded = PAST + dedent("""
        settles = ending("it settles back", says(once=[(x**2 - L)**2 * (1 + N**2) <= 1],
                         always=[(x**2 - L)**2 * (1 + N**2) <= 1], for_each=[N]), some=[L])
        below = ending("it stays below B", says(always=[x**2 - a**2 - B <= 0]), some=[B])


        @theorem
        def it():
            return goes(decay, [x == a, c == 0], [below], before=[back_for_ever, settles],
                        by=answers(below, [it_shrinks], some=[(B, 0)]))
        """)
    data = written(bounded)

    def from_the_past(told: Data) -> None:
        told["by"]["some"][0][1] = [["1", [[atom(told, "L"), 1]]]]

    assert forged(data, from_the_past) == (
        "a number of an ending is chosen from what is not known by then"
    )


def test_an_assumed_link_takes_no_part_of_the_past() -> None:
    data = written(PAST + TAKEN)

    def reach(told: Data) -> None:
        link = next(
            link for part in told["by"]["says"] for link in part["links"] if "assumed" in link
        )
        link["assumed"] = [1, 0]

    assert forged(data, reach) == "there is no such assumption"


def test_a_name_over_a_number_of_the_past_is_refused(settles: Data) -> None:
    """`gap stands for ...` would come before the line that binds L and N (ADR 124)."""
    program = PAST + SETTLES.replace(
        "settles = ending(",
        'gap = let("gap", (x**2 - L)**2 * (1 + N**2))\nsettles = ending(',
    ).replace("once=[(x**2 - L)**2 * (1 + N**2) <= 1]", "once=[gap <= 1]")
    assert refused(program) == (
        "the name 'gap' stands for a formula of N, L, which the words bind after its line; write "
        "it out where it is bound"
    )
    told = statement(settles)
    for bound in ("L", "N"):
        data = copy.deepcopy(settles)
        data["statements"][number_of(settles)]["let"] = [
            ["A", product(atom(told, bound), atom(told, "x"))]
        ]
        assert why(data) == (
            f"the name 'A' stands for a formula of {bound}, which the words bind after its line; "
            "write it out where it is bound"
        )


def test_a_name_over_a_number_of_the_past_is_refused_in_a_question(question: Data) -> None:
    where = number_of(question, "does_it_stay_within")
    told = question["statements"][where]
    data = copy.deepcopy(question)
    data["statements"][where]["let"] = [["A", product(atom(told, "N"), atom(told, "x"))]]
    assert why(data) == (
        "the name 'A' stands for a formula of N, which the words bind after its line; write it "
        "out where it is bound"
    )


def test_a_whole_number_of_the_past_is_fixed() -> None:
    program = 'n = unknown("n", whole=True)\n' + (PAST + ONE).replace(
        "x**2 - N >= 0", "x**2 - N - n >= 0"
    )
    data = written(program)

    def loose(told: Data) -> None:
        [n] = [k for k, one in enumerate(told["atoms"]) if one.get("whole") == "n"]
        told["fixed"] = [one for one in told["fixed"] if one != n]

    assert forged(data, loose) == "a whole number of a motion is fixed: it never changes"


def test_a_number_that_a_motion_defines_is_not_in_the_past() -> None:
    program = PAST + dedent("""
        y, v, s, u1 = unknown("y"), unknown("v"), unknown("s"), unknown("u1")
        rise = follow("rise", [(y, v), (v, -1), (s, 1)], of=[u1], start=[(y, 0), (v, u1), (s, 0)],
                      clock=s, until=-v >= 0)


        @theorem
        def it():
            return goes(decay, [x == a, c == 0], [within],
                        before=[says(always=[rise.end(s)(a) >= 0])],
                        by=answers(within, [it_shrinks]))
        """)
    assert refused(program) == "a number that a motion defines is not in `before`, so far"
    # A way may say one (ADR 126): a file that says it of the past is refused where ADR 126 asks.
    stated = program.replace(
        "    return goes(decay, [x == a, c == 0], [within],\n"
        "                before=[says(always=[rise.end(s)(a) >= 0])],\n"
        "                by=answers(within, [it_shrinks]))",
        '    with stated("its height"):\n'
        "        return goes(decay, [x == a, c == 0],\n"
        '                    [ending("high", says(always=[rise.end(s)(a) >= 0]))])',
    )
    data = written(stated)
    told = statement(data)
    told["before"] = [{"some": [], "says": told["ways"][0]["says"]}]
    assert why(data) == (
        "a number that a motion defines is not in this part of what the rule goes says, so far"
    )


def test_a_motion_with_a_past_has_no_derivative_in_the_start() -> None:
    """Asked of the statement, which reads `tangent` as `in_start`: so either file form."""
    program = AROUND.replace(
        "[size], by=answers(size, [kept])",
        "[size], before=[says(always=[x**2 >= 0])], by=answers(size, [kept])",
    )
    assert refused(program) == "a motion with a past has no derivatives in the start, so far"
    data = written_with_tangent(AROUND)
    where = number_of(data, "how_it_goes")
    told = data["statements"][where]
    assert "tangent" in told or "in_start" in told
    told["before"] = [past_part(told)]
    assert why(data) == "a motion with a past has no derivatives in the start, so far"


def test_a_motion_with_a_past_takes_no_premise() -> None:
    program = (
        dedent("""
        q = unknown("q")
        F = field("F", "1", of=[q], order=1)
        """)
        + PAST
        + dedent("""
        @theorem
        def it():
            with everywhere([F(q) >= 0], at=[q], example=[(F, 0 * q)]):
                return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, from_far],
                            by=answers(within, [it_shrinks]))
        """)
    )
    assert refused(program) == (
        "a motion with a past takes no premise at every point, so far: leave out `before`, or the "
        "`everywhere` block"
    )
    data = written(program.replace("before=[back_for_ever, from_far],", ""))
    told = statement(data)
    told["before"] = [past_part(told)]
    assert why(data) == "a motion with a past takes no premise at every point, so far"


# A count that an event makes one more each time x gets to 1 (ADR 143), with a past of its own.
WITH_AN_EVENT = """
x, k, c, N = unknown("x"), unknown("k"), unknown("c"), unknown("N")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)
rates = [(x, 1), (k, 0), (c, 1)]
back = says(once=[-c - N > 0], for_each=[N], sure=True)
keeps_up = ending("the count keeps up with the clock", says(always=[k + 2 - c >= 0]))


@theorem
def counting():
    return lasts(
        rates, always=[], never_falls=[k >= 0, k + 1 + x - c >= 0], events=[tick], so=[x <= 1],
        example=[x == 0, k == 0, c == 0],
    )


@theorem
def it():
    return goes(rates, [x == 0, k == 0, c == 0], [keeps_up], events=[tick], before=[back],
                by=answers(keeps_up, [counting]))


@theorem
def does_it_keep_up():
    with stated("asked of every such count with a past"):
        return whether(lambda by: goes(rates, [x == 0, k == 0, c == 0], [keeps_up],
                                       events=[tick], before=[back], by=by))
"""

NO_EVENT = (
    "a motion with a past has no event, so far: its event comes at the first moment after the "
    "start, and the past would need each of its steps undone"
)


def test_a_motion_with_a_past_has_no_event() -> None:
    """ADR 143 and 141 combined: neither the words nor a reader of the past says what an event
    does before the start, so the prover and the second checker refuse the two together."""
    assert refused(WITH_AN_EVENT) == NO_EVENT
    asked = (
        WITH_AN_EVENT.split("\n\n@theorem\ndef it():")[0]
        + WITH_AN_EVENT.split("by=answers(keeps_up, [counting]))\n")[1]
    )
    assert refused(asked) == NO_EVENT
    # The files of the same motions without a past, each given one by hand.
    data = written(WITH_AN_EVENT.replace(" before=[back],", ""))
    told = statement(data)
    told["before"] = [past_part(told)]
    assert why(data) == NO_EVENT
    data = written(WITH_AN_EVENT.replace(" before=[back],", ""))
    told = statement(data, "does_it_keep_up")
    told["asked"]["before"] = [past_part(told)]
    assert why(data) == NO_EVENT


CHOSEN_POLYNOMIAL = """
x, c, N, q, y, k = (unknown(n) for n in ("x", "c", "N", "q", "y", "k"))
U = field("U", "1", of=[q], order=2)
back = says(once=[-c - N > 0], for_each=[N], sure=True)


@theorem
def it():
    with given(k > 0), stated("asked"):
        return same_for_all(
            [U], of=[k], polynomial=[U],
            show=lambda: claimed_everywhere(
                [partial(U(y), y) - k * y == 0], at=[y],
                show=lambda: goes([(x, -partial(U(x), x)), (c, 1)], [x == 1, c == 0],
                                  [ending("small", says(always=[1 - x**2 >= 0]))],
                                  before=[back]),
            ),
        )
"""
"""W5-F1: a field that same_for_all chooses, said to be a polynomial, in the rates of a motion with
a past. What is claimed of it is a premise at every point of the statement inside."""


def test_a_motion_with_a_past_takes_no_premise_of_a_chosen_field(monkeypatch: Any) -> None:
    from totum.motions import goes

    message = "a motion with a past takes no premise at every point, so far"
    assert refused(CHOSEN_POLYNOMIAL).startswith(message + ": leave out `before`")
    monkeypatch.setattr(goes, "_ask_its_past", lambda *args: None)
    assert refused(CHOSEN_POLYNOMIAL) == message


# A motion with a past whose rates hold a number of a definition that holds another's (ADR 145),
# or a field (ADR 146), shown by a `lasts` of the same rates (review m1).
HELD_IN_THE_RATES = """
cc, N, zz = unknown("cc"), unknown("N"), unknown("zz")
back = says(once=[-cc - N > 0], for_each=[N], sure=True)
pos = ending("e", says(always=[b > 0]))


@theorem
def stays():
    return lasts([(a, 0), (b, 0), (cc, 1), (zz, NUMBER)], always=[b > 0])


@theorem
def it():
    return goes([(a, 0), (b, 0), (cc, 1), (zz, NUMBER)], [b > 0, cc == 0, zz == 0],
                [pos], before=[back], by=answers(pos, [stays]))
"""


@pytest.mark.parametrize("held", ["nested", "a field"])
def test_the_rates_of_a_motion_with_a_past_may_hold_a_held_definition(held: str) -> None:
    """No proof reads the past, which only adds what is assumed: so the rates may hold such a
    number, as they do without a past (ADR 137), and the words print it."""
    from test_definitions_inside_rates import DRIFT, TOP
    from test_fields_inside_a_definition import TURN

    around, number = (
        (TOP + DRIFT, "drift.end(z)(a, b)") if held == "nested" else (TURN, "turn.end(m)(a, b)")
    )
    lines = said(written(around + HELD_IN_THE_RATES.replace("NUMBER", number)))
    printed = "drift.z(a, b)" if held == "nested" else "turn.m(a, b)"
    assert f"zz changes at the rate {printed}" in lines
    assert HEADER in lines and lines[-1] == "from the start on: b > 0"


def test_what_was_before_the_start_names_no_field() -> None:
    program = (
        dedent("""
        q = unknown("q")
        F = field("F", "1", of=[q], order=1)
        """)
        + PAST
        + dedent("""
        @theorem
        def it():
            return goes(decay, [x == a, c == 0], [within],
                        before=[back_for_ever, says(always=[F(x)**2 >= 0])],
                        by=answers(within, [it_shrinks]))
        """)
    )
    assert refused(program) == "what was before the start names no field, so far"
    # A file whose way names the field, and whose past names it too, written by hand.
    named = (
        program.replace("says(always=[F(x)**2 >= 0])", "from_far")
        .replace(
            "@theorem",
            'squares = ending("it squares F", says(always=[F(x)**2 >= 0]))\n\n\n@theorem',
        )
        .replace("[within],", "[squares],")
        .replace("answers(within, [it_shrinks])", "answers(squares, [])")
    )
    data = written(named)
    told = statement(data)
    [jet] = [n for n, one in enumerate(told["atoms"]) if "jet" in one]
    told["before"][1]["says"][0]["always"].append([">=", [["1", [[jet, 2]]]]])
    assert why(data) == "what was before the start names no field, so far"


# --- The readers that compare it. ---


def test_a_split_of_the_fixed_numbers_has_sides_with_the_same_past(split: Data) -> None:
    lines = said(split)
    assert HEADER in lines
    for side in ("when_up", "when_down"):

        def none(told: Data) -> None:
            del told["before"]

        assert forged(split, none, side) == "a side says something else of the past"

        def other(told: Data) -> None:
            told["before"] = told["before"][:1]

        assert forged(split, other, side) == "a side says something else of the past"


def test_a_side_that_says_more_of_the_past_is_refused(either: Data) -> None:
    """The direction that matters: a side that says more of the past speaks of fewer motions, and
    is no proof here. A part moved from what is assumed into the past, and one more part."""
    data = written(PAST + ASSUMED_SPLIT)
    for side in ("when_up", "when_down"):

        def into(told: Data) -> None:
            told["before"].append(told["assuming"].pop())

        def more(told: Data) -> None:
            told["before"].append(told["before"][0])

        assert forged(data, into, side) == "a side says something else of the past"
        assert forged(data, more, side) == "a side says something else of the past"
    for side in ("when_held", "when_not"):

        def moved(told: Data) -> None:
            told["before"].append(told["assuming"].pop())

        def added(told: Data) -> None:
            told["before"].append(told["before"][0])

        assert forged(either, moved, side) == "a side says something else of the past"
        assert forged(either, added, side) == "a side says something else of the past"


def test_a_part_of_the_past_moved_to_what_is_assumed_is_another_side(split: Data) -> None:
    """Two lists, compared each with its own: a past part is not a part from the start on."""

    def moved(told: Data) -> None:
        told["assuming"] = [told["before"].pop()]

    assert forged(split, moved, "when_up") == "a side says something else of the past"
    program = PAST + SPLIT.replace(
        """    with given(a > 0):
        return goes(decay, [x == a, c == 0], [within], before=[back_for_ever, from_far],""",
        """    with given(a > 0):
        return goes(decay, [x == a, c == 0], [within], before=[back_for_ever],
                    assuming=[from_far],""",
    )
    assert refused(program) == "theorem 'when_up' assumes something else than this side"


def test_a_split_by_the_whole_life_of_a_claim_has_sides_with_the_same_past(either: Data) -> None:
    assert HEADER in said(either)

    def moved(told: Data) -> None:
        told["assuming"].append(told["before"].pop())

    assert forged(either, moved, "when_held") == "a side says something else of the past"

    def gone(told: Data) -> None:
        del told["before"]

    assert forged(either, gone, "when_not") == "a side says something else of the past"


def test_the_number_of_a_split_is_no_number_of_the_past(either: Data) -> None:
    def spoken(told: Data) -> None:
        told["by"]["number"] = atom(told, "L")

    assert forged(either, spoken) == "the number of a split is spoken of here"


def test_a_side_yes_of_a_question_has_the_same_past(question: Data) -> None:
    lines = said(question, "it_stays_within")
    assert HEADER in lines and lines[-1] == "answer: yes, all of it is so"
    assert HEADER in said(question, "does_it_stay_within")
    yes = question["statements"][number_of(question, "it_stays_within")]["answer"]["statement"]

    def change(data: Data, how: Callable[[Data], None]) -> str:
        data = copy.deepcopy(data)
        how(data["statements"][yes])
        return why(data)

    def gone(told: Data) -> None:
        del told["before"]

    def moved(told: Data) -> None:
        told["assuming"] = [told["before"].pop()]

    assert change(question, gone) == (
        "a side yes says another thing: it says something else of the past"
    )
    assert change(question, moved).startswith("a side yes says another thing: it ")

    def more(told: Data) -> None:
        told["before"].append(told["before"][0])

    assert change(question, more) == (
        "a side yes says another thing: it says something else of the past"
    )
    # And with what is assumed from the start on: a part moved from it into the past.
    data = written(PAST + ASSUMED_QUESTION)
    yes = data["statements"][number_of(data, "it_stays_within")]["answer"]["statement"]

    def into(told: Data) -> None:
        told["before"].append(told["assuming"].pop())

    assert change(data, into).startswith("a side yes says another thing: it ")
    assert change(data, more) == "a side yes says another thing: it says something else of the past"


def test_a_question_with_a_past_has_no_answer_no_yet() -> None:
    """Its side no would need a motion of the rates times minus one from the point that meets the
    past, shown to go on long enough: not done. A file that asks it of a past is refused."""
    data = written(PUCK)
    where = number_of(data, "a_puck_crosses_the_mark")
    told = data["statements"][where]
    told["asked"]["before"] = [past_part(told)]
    assert why(data) == "a question about motions with a past has no answer no, so far"


def test_no_proof_takes_a_fact_from_the_past(one: Data) -> None:
    """`through`, a past that carries claims to the start, is not done (ADR 141): unknown as any
    other `by` is."""

    def through(told: Data) -> None:
        told["by"] = {"through": {"past": 0, "future": 0}}

    assert forged(one, through) == "it shows one way, or splits the motions in two"


# --- Numbers the same for all. ---


@pytest.mark.parametrize(
    ("past", "message"),
    [
        ("says(always=[C >= 1])", "names a number and nothing that moves"),
        ("says(once=[c >= C], sure=True)", "a moment that is assumed to come names no number"),
        ("says(always=[sqrt(C) + x >= 0])", "may have no value"),
    ],
)
def test_a_choice_cannot_leave_no_past(past: str, message: str) -> None:
    assert message in refused(SAME.replace("PAST", past))


def test_the_checker_asks_the_past_of_a_choice() -> None:
    """A file in which the past names the chosen number alone, written by hand."""
    data = written(SAME.replace("PAST", "says(always=[k * x >= -1])"))
    told = statement(data)
    k, cc = atom(told, "k"), atom(told, "C")
    part = told["inner"]["before"][0]["says"][0]
    del k
    part["always"] = [[">=", [["1", [[cc, 1]]]]]]
    assert "names a number and nothing that moves" in why(data)

    # A moment of the past that is assumed to come, put out of reach by the choice: c - C >= 0.
    data = written(SAME.replace("PAST", "says(once=[c - k >= 0], sure=True)"))
    told = statement(data)
    k, cc, c = atom(told, "k"), atom(told, "C"), atom(told, "c")
    part = told["inner"]["before"][0]["says"][0]
    assert part["sure"] is True
    part["goal"] = [[">=", [["1", [[c, 1]]], ["-1", [[cc, 1]]]]]]
    assert why(data) == (
        "a moment that is assumed to come names no number that is chosen: a choice could put it "
        "past the end of every motion, and the goal would say nothing"
    )

    # A root of the past made of the chosen number: sqrt(C), which a choice C < 0 leaves no value,
    # in what is so from the start on, and in the moment from which it is so.
    for part in ("always=[sqrt(k) + x**2 >= 0]", "once=[sqrt(k) + x**2 >= 0]"):
        data = written(SAME.replace("PAST", f"says({part})"))
        told = statement(data)
        k, cc = atom(told, "k"), atom(told, "C")
        for one in told["atoms"]:
            if "name" not in one:
                changed = json.loads(json.dumps(one).replace(f"[{k}, 1]", f"[{cc}, 1]"))
                one.clear()
                one.update(changed)
        assert why(data) == _CHOSEN_INSIDE


# --- A question whose motion from the point has a past. ---

PUCK = """
x, w, a, c = unknown("x"), unknown("w"), unknown("a"), unknown("c")
behind = ending("it stays behind the mark", says(always=[1 - x >= 0]))
failing = [fails("moment", claim=0, deadline=2)]
crossed = other_side([behind], failing, clock=c)


@theorem
def it_gets_past_one_and_a_half():
    with given(w == 1):
        return hits(x - 3 / 2, [(x, w), (c, 1)], rising_by=1, clock=c, deadline=2)


@theorem
def it_crosses():
    with given(w == 1, a == 0):
        return goes(
            [(x, w), (c, 1)],
            [x == 0, c == 0],
            [crossed],
            by=answers(crossed, [it_gets_past_one_and_a_half]),
        )


@theorem
def it_goes_on_until_two():
    with given(w == 1, a == 0):
        return lasts_for(
            2,
            [(x, w), (c, 1)],
            clock=c,
            box=[(x, 0, 2)],
            at_end=[c >= 2],
            never_falls=[x - c >= 0, c - x >= 0, c >= 0],
        )


@theorem
def a_puck_crosses_the_mark():
    with given(1 - a >= 0):
        return whether(
            lambda by: goes([(x, w)], [x == a], [behind], by=by),
            no=fails_at(
                [(w, 1), (a, 0), (x, 0)],
                clock=c,
                fails=failing,
                shown_by=it_crosses,
                lasting=it_goes_on_until_two,
            ),
        )
"""


def test_the_motion_from_the_point_has_no_past() -> None:
    """A past that no motion has would leave F about no motion: the answer no would be empty."""
    data = written(PUCK)

    data = copy.deepcopy(data)
    told = data["statements"][number_of(data, "it_crosses")]
    told["before"] = [past_part(told)]
    assert why(data) == (
        "the motion from the point assumes nothing, of its past or from the start on, takes no "
        "premise or derivatives in the start, and is not of fractions alone"
    )


def past_part(told: Data) -> Data:
    """A part of the past that no motion has: "x - 1 >= 0 and 1 - x >= 1", run back from the
    start of a statement whose x is an unknown."""
    x = atom(told, "x")
    always = [[">=", [["-1", []], ["1", [[x, 1]]]]], [">=", [["-1", [[x, 1]]]]]]
    return {"some": [], "says": [{"each": [], "goal": [], "always": always}]}


def test_the_program_on_the_page_prints_what_the_page_shows() -> None:
    page = (Path(__file__).parents[1] / "docs/specs/goes.md").read_text(encoding="utf-8")
    part = page.split("## A motion with a past\n", 1)[1].split("\n## ", 1)[0]
    [source] = re.findall(r"^```python\n(.*?)^```", part, re.M | re.S)
    [shown] = re.findall(r"^The checker prints:\n\n```text\n(.*?)^```", part, re.M | re.S)
    data = written(source)
    assert "\n".join(said(data, "each_motion_from_far_stays_within_its_start")) + "\n" == shown
