"""Two motions with other rates, the second going on from where the first ends: `handed_over`."""

import json
from textwrap import dedent
from typing import Any

from totum import certificates
from totum.checker import Result, check
from totum.witness import Book

HEAD = """
x, t, k = unknown("x"), unknown("t"), unknown("k")


@theorem
def it_cools_to_a_half():
    return reaches(
        [(x, -x), (t, 1)],
        start=[x >= 1, x <= exact("1.1"), t == 0],
        goal=[x == exact("0.5"), t >= exact("0.69"), t <= exact("0.79")],
        within=1,
    )
"""
SECOND = """
@theorem
def it_then_cools_faster():
    return reaches(
        [(x, -2 * x), (t, 1)],
        start=[x == exact("0.5"), t >= exact("0.6"), t <= exact("0.8")],
        goal=[x == exact("0.25"), t >= exact("0.94"), t <= exact("1.15")],
        within=1,
    )
"""
BOTH = """
@theorem
def it_cools_in_two_stages():
    return handed_over(it_cools_to_a_half, it_then_cools_faster)
"""


def ran(*parts: str) -> Result:
    return check("".join(dedent(one) for one in parts), "handover.totum.py")


def problem(*parts: str) -> str:
    [found] = ran(*parts).problems
    return found.message


def written(result: Result) -> dict[str, Any]:
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    return data


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def certificate() -> dict[str, Any]:
    data = written(ran(HEAD, SECOND, BOTH))
    assert not certificates.check(data).problems
    return data


def test_puts_two_motions_with_other_rates_together_and_says_so_in_words() -> None:
    result = certificates.check(certificate())
    words = dict(result.theorems)["it_cools_in_two_stages"][0]
    assert words == [
        "first, x changes at the rate -x",
        "first, t changes at the rate 1",
        "after the hand-over, x changes at the rate -2 * x",
        "after the hand-over, t changes at the rate 1",
        "at first: x - 1 >= 0 and -x + 11/10 >= 0 and t == 0",
        "so, after the hand-over, at a later moment: x - 1/4 == 0 and t - 47/50 >= 0 "
        "and -t + 23/20 >= 0",
    ]


def test_no_longer_assumes_what_the_second_motion_starts_from() -> None:
    result = ran(HEAD, SECOND, BOTH)
    assert result.ok, result.problems
    by_name = {one.name: one.evidence.assumed for one in result.theorems}
    assert "at the start: '- 1/2 + x == 0'" in by_name["it_then_cools_faster"]
    assert by_name["it_cools_in_two_stages"] == by_name["it_cools_to_a_half"]


def test_keeps_what_the_second_is_given_about_numbers_that_the_first_knows_nothing_of() -> None:
    second = """
    @theorem
    def it_then_cools_by_k():
        with given(k >= 2, k <= exact("2.1")):
            return reaches(
                [(x, -k * x), (t, 1)],
                start=[x == exact("0.5"), t >= exact("0.6"), t <= exact("0.8")],
                goal=[x == exact("0.25"), t >= exact("0.92"), t <= exact("1.16")],
                within=1,
            )

    @theorem
    def it_cools_in_two_stages():
        return handed_over(it_cools_to_a_half, it_then_cools_by_k)
    """
    result = ran(HEAD, second)
    assert result.ok, result.problems
    assumed = result.theorems[-1].evidence.assumed
    assert "given: '- 2 + k >= 0'" in assumed
    assert "taken as fixed, having no rate: k" in assumed
    given = written(result)["statements"][-1]["given"]
    assert len(given) == 2


def test_goes_on_through_three_motions_when_the_second_is_itself_a_hand_over() -> None:
    third = """
    @theorem
    def it_then_stops_cooling():
        return reaches(
            [(x, -3 * x), (t, 1)],
            start=[x == exact("0.25"), t >= exact("0.94"), t <= exact("1.15")],
            goal=[x == exact("0.125"), t >= exact("1.1"), t <= exact("1.4")],
            within=1,
        )

    @theorem
    def it_cools_in_two_stages_more():
        return handed_over(it_then_cools_faster, it_then_stops_cooling)

    @theorem
    def it_cools_in_three_stages():
        return handed_over(it_cools_to_a_half, it_cools_in_two_stages_more)
    """
    result = ran(HEAD, SECOND, third)
    assert result.ok, result.problems
    assert certificates.check(written(result)).problems == []


def test_refuses_a_second_motion_that_needs_a_tighter_start_than_the_first_gives() -> None:
    tight = SECOND.replace('t >= exact("0.6")', 't >= exact("0.7")')
    message = problem(HEAD, tight, BOTH)
    assert "the second motion needs '- 7/10 + t >= 0' at its start" in message
    assert "the first does not give that" in message


def test_refuses_a_first_motion_that_is_not_one_of_reaches() -> None:
    first = """
    @theorem
    def it_is_positive():
        with given(k > 0):
            return show(k > 0)

    @theorem
    def it_cools_in_two_stages():
        return handed_over(it_is_positive, it_then_cools_faster)
    """
    assert (
        "theorem 'it_is_positive' shows numbers, "
        "and `handed_over` takes `reaches` or `emerges` there" in (problem(HEAD, SECOND, first))
    )


def test_refuses_a_hand_over_as_the_first_motion() -> None:
    more = """
    @theorem
    def it_cools_in_two_stages():
        return handed_over(it_cools_to_a_half, it_then_cools_faster)

    @theorem
    def it_again():
        return handed_over(it_cools_in_two_stages, it_then_cools_faster)
    """
    assert "`handed_over` takes `reaches` or `emerges` there" in problem(HEAD, SECOND, more)


def test_refuses_theorems_that_followed_different_numbers_of_motions() -> None:
    two = """
    @theorem
    def it_then_cools_faster():
        for _ in range(2):
            reaches(
                [(x, -2 * x), (t, 1)],
                start=[x == exact("0.5"), t >= exact("0.6"), t <= exact("0.8")],
                goal=[x == exact("0.25"), t >= exact("0.94"), t <= exact("1.15")],
                within=1,
            )
        return True
    """
    assert "followed 1 motions and theorem 'it_then_cools_faster' 2" in problem(HEAD, two, BOTH)


def test_refuses_theorems_with_where_in_them() -> None:
    more = """
    @theorem
    def it_cools_in_two_stages():
        return handed_over(it_cools_to_a_half.where([(x, x)]), it_then_cools_faster)
    """
    assert "without `where`" in problem(HEAD, SECOND, more)


def test_the_certificate_is_read_again_from_a_file(tmp_path: Any) -> None:
    data = certificate()
    path = tmp_path / "handover.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert certificates.check_file(path) == certificates.check(data)


# --- A certificate that was altered, or written by something else. ---


def altered(change: Any) -> str:
    data = certificate()
    change(data["statements"][2])
    return why(data)


def test_rejects_the_two_motions_when_they_are_in_the_other_order() -> None:
    def swap(s: dict[str, Any]) -> None:
        s["links"].reverse()

    assert "nothing in the first gives" in altered(swap)


def test_rejects_a_link_to_a_statement_that_is_not_there_yet() -> None:
    def far(s: dict[str, Any]) -> None:
        s["links"][1]["statement"] = 2

    assert "no such statement yet" in altered(far)


def test_rejects_atoms_that_go_to_other_unknowns() -> None:
    def cross(s: dict[str, Any]) -> None:
        one = s["links"][1]["into"]
        one[0], one[1] = one[1], one[0]

    assert "not the same unknown" in altered(cross)


def test_rejects_two_atoms_that_go_to_one() -> None:
    def merge(s: dict[str, Any]) -> None:
        one = s["links"][0]["into"]
        one[1] = one[0]

    assert "two atoms of a statement go to one" in altered(merge)


def test_rejects_a_goal_that_is_not_that_of_the_second_motion() -> None:
    def other(s: dict[str, Any]) -> None:
        s["goal"][0][1] = [["1", [[0, 1]]]]

    assert "the goal is not that of the second" in why(_with(other))


def test_rejects_an_atom_mapping_that_changes_the_goal() -> None:
    """Send the second motion's x and t to each other: its goal then says something else."""

    def swap(s: dict[str, Any]) -> None:
        names = {one["name"]: i for i, one in enumerate(data["atoms"])}
        into = s["links"][1]["into"]
        a, b = names["x"], names["t"]
        into[a], into[b] = into[b], into[a]

    data = certificate()
    swap(data["statements"][2])
    assert "not the same unknown" in why(data)


def test_rejects_a_first_motion_that_is_not_reaches_or_emerges() -> None:
    first = """
    @theorem
    def it_is_positive():
        with given(k > 0):
            return show(k > 0)
    """
    data = written(ran(first, HEAD, SECOND, BOTH))
    [[hand]] = [[s] for s in data["statements"] if s["rule"] == "handover"]
    hand["links"][0]["statement"] = 0
    assert "a hand-over takes these motions, in this order only" in why(data)


def _with(change: Any) -> dict[str, Any]:
    data = certificate()
    change(data["statements"][2])
    return data


def test_rejects_a_start_that_is_not_that_of_the_first_motion() -> None:
    def other(s: dict[str, Any]) -> None:
        s["start"] = s["start"][:-1]

    assert certificates.check(_with(other)).problems


def test_rejects_a_hand_over_that_the_second_motion_cannot_start_from() -> None:
    # Statements 0 and 1 of a program whose second motion needs a tighter start, with the
    # hand-over of a program in which it did not: the checker alone has to refuse it.
    tight = SECOND.replace('t >= exact("0.6")', 't >= exact("0.7")')
    other = written(ran(HEAD, tight))
    data = certificate()
    data["statements"][1] = other["statements"][1]
    assert "needs a claim of its start that nothing in the first gives" in why(data)


def test_rejects_a_rule_with_a_field_that_it_does_not_read() -> None:
    def extra(s: dict[str, Any]) -> None:
        s["links"][0]["rates"] = []

    assert "has a field that is not read" in altered(extra)


def test_rejects_rates_of_its_own() -> None:
    def own(s: dict[str, Any]) -> None:
        s["rates"] = [[0, []]]

    assert why(_with(own)) == "it_cools_in_two_stages: not for this"


def test_refuses_two_unknowns_that_are_not_the_same_one_though_they_are_named_alike() -> None:
    other = """
    x = unknown("x", above=0)


    @theorem
    def it_then_cools_faster():
        return reaches(
            [(x, -2 * x), (t, 1)],
            start=[x == exact("0.5"), t >= exact("0.6"), t <= exact("0.8")],
            goal=[x == exact("0.25"), t >= exact("0.94"), t <= exact("1.15")],
            within=1,
        )
    """
    assert "the second motion needs" in problem(HEAD, other, BOTH)
