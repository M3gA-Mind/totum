"""Taking cases: a theorem that splits at an `if` on unknowns, and what such a split must refuse."""

from textwrap import dedent

import pytest

from totum import ChemError
from totum.prover.branches import PATHS, _all_ways, _Split
from totum.checking.checker import Result, check
from totum.prover import Shown

HEADER = "from totum import *\n\n"


def checked(body: str) -> Result:
    result = check(HEADER + dedent(body))
    assert result.problems == []
    return result


def messages(body: str) -> list[str]:
    return [problem.message for problem in check(HEADER + dedent(body)).problems]


def paths(result: Result, name: str) -> list[str]:
    [theorem] = [one for one in result.theorems if one.name == name]
    return theorem.evidence.paths


SIZE = """
    @theorem
    def it():
        x = unknown("x")
        if x > 0:
            return show(abs(x) == x)
        return show(abs(x) == -x)
"""


def test_each_side_of_an_if_is_proved_with_its_own_condition() -> None:
    result = checked(SIZE)
    assert paths(result, "it") == ["'x > 0'", "'- x >= 0'"]
    [theorem] = result.theorems
    assert theorem.evidence.assumed == []
    assert str(theorem.evidence) == (
        "theorem 'it': rests on nothing but its own numbers\n"
        "    path: 'x > 0'\n"
        "    path: '- x >= 0'"
    )


def test_a_theorem_that_does_not_split_has_no_paths() -> None:
    result = checked(
        """
        x = unknown("x")

        @theorem
        def it():
            if x**2 >= 0:
                return show(x**2 + 1 > 0)
            return False
        """
    )
    assert paths(result, "it") == []


def test_ifs_inside_each_other_give_a_path_for_each_way_through() -> None:
    result = checked(
        """
        x, y = unknown("x"), unknown("y")

        @theorem
        def a_product_of_like_signs():
            if x > 0:
                if y > 0:
                    return show(x * y > 0)
                return show(x * y <= 0)
            if y >= 0:
                return show(x * y <= 0)
            return show(x + y < 0)
        """
    )
    assert paths(result, "a_product_of_like_signs") == [
        "'x > 0' and 'y > 0'",
        "'x > 0' and '- y >= 0'",
        "'- x >= 0' and 'y >= 0'",
        "'- x >= 0' and '- y > 0'",
    ]


def test_a_force_in_pieces_never_does_work_against_its_spring() -> None:
    result = checked(
        """
        stiffness = unknown("k", "N/m", above=0)
        stretch = unknown("x", "m")

        @theorem
        def a_rope_only_pulls_back():
            if stretch > 0:
                force = -stiffness * stretch
            else:
                force = 0 * stiffness * stretch
            return show(force * stretch <= 0) and show(force <= 0)
        """
    )
    assert len(paths(result, "a_rope_only_pulls_back")) == 2


def test_the_larger_of_two_numbers_is_at_least_each() -> None:
    result = checked(
        """
        x, y = unknown("x"), unknown("y")

        @theorem
        def the_larger_is_at_least_both():
            larger = max(x, y)
            return show(larger >= x) and show(larger >= y)

        assert (x if x > 0 else -x) >= 0
        assert x > 0 or x <= 0
        """
    )
    assert len(paths(result, "the_larger_is_at_least_both")) == 2
    assert [evidence.paths for evidence in result.assertions] == [
        ["'x > 0'", "'- x >= 0'"],
        ["'x > 0'", "'- x >= 0'"],
    ]


def test_an_equation_splits_into_equal_and_not() -> None:
    result = checked(
        """
        x = unknown("x")

        @theorem
        def a_square_is_above_zero_or_zero():
            if x == 0:
                return show(x**2 == 0)
            return show(x / x == 1)
        """
    )
    assert paths(result, "a_square_is_above_zero_or_zero") == ["'x == 0'", "'x != 0'"]


def test_what_is_given_and_a_path_work_together() -> None:
    result = checked(
        """
        m, g = unknown("m", "kg"), unknown("g", "m s^-2", above=0)
        push = unknown("F", "N")

        @theorem
        def it_speeds_up_the_way_it_is_pushed():
            with given(m > 0):
                if push / m > g:
                    return show(push > m * g)
                return show(push <= m * g)
        """
    )
    [theorem] = result.theorems
    assert theorem.evidence.assumed == ["given: 'm > 0'"]
    assert len(theorem.evidence.paths) == 2


def test_a_path_goes_on_after_the_block_it_began_in() -> None:
    checked(
        """
        m, push = unknown("m", "kg"), unknown("F", "N")

        @theorem
        def the_sign_is_that_of_the_push():
            with given(m > 0):
                sign = 1 if push > 0 else -1
            return show(sign * push >= 0)
        """
    )


def test_a_condition_with_a_value_only_inside_a_block_ends_with_the_block() -> None:
    [message] = messages(
        """
        m, push = unknown("m", "kg"), unknown("F", "N")

        @theorem
        def it():
            with given(m > 0):
                sign = 1 if push / m > 0 else -1
            return show(sign * push >= 0)
        """
    )
    assert "does not hold in every case" in message
    assert "on the path where" in message


def test_what_a_path_showed_can_be_built_on() -> None:
    checked(
        """
        x, y = unknown("x"), unknown("y")

        @theorem
        def it():
            if x > 0:
                return show(abs(x) == x)
            return show(abs(x) == -x)

        @theorem
        def for_a_square():
            return show(abs(y**2 + 1) == y**2 + 1, using=[it.where([(x, y**2 + 1)])])
        """
    )


def test_a_split_on_how_a_motion_starts_is_like_what_is_given_about_it() -> None:
    result = checked(
        """
        far, speed = unknown("x", "m"), unknown("v", "m/s")
        push = unknown("a", "m s^-2", above=0)

        @theorem
        def what_starts_upwards_stays_upwards():
            if speed >= 0:
                return lasts([(far, speed), (speed, push)], always=[], never_falls=[speed >= 0])
            return True
        """
    )
    assert paths(result, "what_starts_upwards_stays_upwards") == [
        "'v >= 0'",
        "'- v > 0', where nothing was shown",
    ]


def test_a_split_on_what_is_fixed_is_given_to_a_motion() -> None:
    checked(
        """
        far, speed = unknown("x", "m"), unknown("v", "m/s")
        push = unknown("a", "m s^-2")

        @theorem
        def a_push_forwards_never_slows_it():
            if push >= 0:
                return lasts([(far, speed), (speed, push)], always=[], never_falls=[speed >= 0])
            return lasts([(far, speed), (speed, push)], always=[], never_falls=[-speed >= 0])
        """
    )


# --- By cases: one claim, shown on every path. ---


def shown_by(result: Result, name: str) -> list[tuple[str, list[str], str]]:
    [theorem] = [one for one in result.theorems if one.name == name]
    return [
        (one.rule, [str(claim) for claim in one.given], str(one.always[0]))
        for one in theorem.shown
        if isinstance(one, Shown)
    ]


FOURTH = """
    x, y = unknown("x"), unknown("y")

    @theorem
    def a_fourth_power():
        claim = x**3 * x >= 0
        if x >= 0:
            return show(claim)
        return show(claim)
"""


def test_a_claim_shown_on_both_sides_holds_without_either() -> None:
    result = checked(FOURTH)
    assert shown_by(result, "a_fourth_power") == [
        ("numbers", ["x >= 0"], "x^4 >= 0"),
        ("numbers", ["- x > 0"], "x^4 >= 0"),
        ("cases", [], "x^4 >= 0"),
    ]


def test_what_was_shown_by_cases_can_be_used_for_any_formula() -> None:
    checked(
        FOURTH
        + """
    @theorem
    def for_another_formula():
        return show((y - 1) ** 3 * (y - 1) >= 0, using=[a_fourth_power.where([(x, y - 1)])])
    """
    )


def test_what_does_not_fit_is_said_of_the_claim_with_no_side_given() -> None:
    [message] = messages(
        """
    x, y = unknown("x"), unknown("y")

    @theorem
    def a_product():
        claim = x**3 * x * y >= 0
        with given(y > 0):
            if x >= 0:
                return show(claim)
            return show(claim)

    @theorem
    def used_where_it_is_not_so():
        return show(x**4 * (y - 1) >= 0, using=[a_product.where([(y, y - 1)])])
    """
    )
    assert message == (
        "theorem 'a_product' does not fit here: cannot show '- 1 + y > 0' here, "
        "and it was given; it fails for y = -1000"
    )


def test_four_paths_that_show_one_claim_give_it_with_nothing_given() -> None:
    result = checked(
        """
        x, y = unknown("x"), unknown("y")

        @theorem
        def it():
            claim = (x * y) ** 2 >= 0
            if x >= 0:
                if y >= 0:
                    return show(claim)
                return show(claim)
            if y >= 0:
                return show(claim)
            return show(claim)
        """
    )
    shown = shown_by(result, "it")
    assert [rule for rule, _, _ in shown].count("cases") == 3
    assert shown[-1] == ("cases", [], "x^2 y^2 >= 0")


def test_what_else_is_given_stays_given_by_cases() -> None:
    result = checked(
        """
        x, m = unknown("x"), unknown("m")

        @theorem
        def it():
            with given(m > 0):
                claim = m * x**2 >= 0
                if x > 0:
                    return show(claim)
                return show(claim)
        """
    )
    assert shown_by(result, "it")[-1] == ("cases", ["m > 0"], "x^2 m >= 0")


def test_two_blocks_that_are_both_sides_join_too() -> None:
    result = checked(
        """
        x = unknown("x")

        @theorem
        def it():
            claim = x**3 * x >= 0
            with given(x > 0):
                first = show(claim)
            with given(x <= 0):
                return first and show(claim)
        """
    )
    assert shown_by(result, "it")[-1] == ("cases", [], "x^4 >= 0")


def test_sides_that_leave_a_case_out_do_not_join() -> None:
    result = checked(
        """
        x = unknown("x")

        @theorem
        def it():
            claim = x**3 * x >= 0
            with given(x > 0):
                first = show(claim)
            with given(x < 0):
                return first and show(claim)
        """
    )
    assert [rule for rule, _, _ in shown_by(result, "it")] == ["numbers", "numbers"]


def test_other_claims_on_each_side_do_not_join() -> None:
    result = checked(SIZE)
    assert [rule for rule, _, _ in shown_by(result, "it")] == ["numbers", "numbers"]


def test_a_side_with_a_value_only_where_more_is_given_does_not_join_without_it() -> None:
    result = checked(
        """
        x, m = unknown("x"), unknown("m")

        @theorem
        def it():
            claim = x**2 >= 0
            with given(m > 0):
                if x / m > 1:
                    return show(claim)
                return show(claim)
        """
    )
    assert shown_by(result, "it")[-1] == ("cases", ["m > 0"], "x^2 >= 0")


# --- What is false, or cannot be followed, is refused. ---


def test_a_false_side_is_refused_with_its_path_and_a_case() -> None:
    [message] = messages(
        """
        @theorem
        def it():
            x = unknown("x")
            if x > 0:
                return show(abs(x) == x)
            return show(abs(x) == x)
        """
    )
    assert "does not hold in every case: it fails for x = -" in message
    assert message.endswith("(on the path where '- x >= 0')")


def test_a_side_that_returns_false_is_refused_with_a_case_on_it() -> None:
    [message] = messages(
        """
        x = unknown("x")

        @theorem
        def it():
            return x > 0 and show(x**2 > 0)
        """
    )
    assert message.startswith("theorem 'it' is false on the path where '- x >= 0', as for x = ")


def test_an_assert_in_a_theorem_fails_on_the_side_that_it_rules_out() -> None:
    [message] = messages(
        """
        x = unknown("x")

        @theorem
        def it():
            assert x > 0
            return show(x**2 > 0)
        """
    )
    assert message == "AssertionError: (on the path where '- x >= 0')"


def test_the_claim_of_the_theorem_itself_is_not_split() -> None:
    [message] = messages(
        """
        x = unknown("x")

        @theorem
        def it():
            return x > 0
        """
    )
    assert message == "'x > 0' does not hold in every case: it fails for x = -1000"


def test_a_loop_that_turns_as_often_as_an_unknown_says_is_refused() -> None:
    [message] = messages(
        """
        x, step = unknown("x"), unknown("step", above=0)

        @theorem
        def it():
            left = x
            while left > 0:
                left = left - step
            return show(left <= 0)
        """
    )
    assert f"theorem 'it' takes more than {PATHS} paths" in message
    assert "line 9 was asked again on each turn of a loop" in message
    assert "`repeats`" in message


def test_too_many_paths_are_refused_even_if_the_theorem_catches_errors() -> None:
    [message] = messages(
        """
        xs = [unknown(f"x{n}") for n in range(6)]

        @theorem
        def it():
            try:
                return all([show(abs(x) == (x if x > 0 else -x)) for x in xs])
            except ChemError:
                return True
        """
    )
    assert f"theorem 'it' takes more than {PATHS} paths" in message
    assert "loop" not in message


def test_five_choices_are_still_followed() -> None:
    result = checked(
        """
        xs = [unknown(f"x{n}") for n in range(5)]

        @theorem
        def it():
            total = sum((x if x > 0 else -x) for x in xs)
            return show(total >= 0)
        """
    )
    assert len(paths(result, "it")) == PATHS == 32


def test_a_split_in_a_helper_is_refused() -> None:
    [message] = messages(
        """
        x = unknown("x")

        def size(value):
            return value if value > 0 else -value

        @theorem
        def it():
            return show(size(x) >= 0)
        """
    )
    assert "'x > 0' does not hold in every case" in message
    assert message.endswith(
        "Cases can be taken only in the theorem or assert itself, and not in 'size'"
    )


def test_a_generator_that_the_claim_itself_goes_through_can_take_cases() -> None:
    result = checked(
        """
        x = unknown("x")

        @theorem
        def it():
            above = (value for value in [x, -x] if value > 0)
            return show(sum(above) >= 0)
        """
    )
    assert paths(result, "it") == [
        "'x > 0'",
        "'- x >= 0' and '- x > 0'",
        "'- x >= 0' and 'x >= 0', where nothing was shown",
    ]


def test_a_generator_that_a_rule_goes_through_cannot_take_cases() -> None:
    [message] = messages(
        """
        far, speed = unknown("x", "m"), unknown("v", "m/s")
        push = unknown("a", "m s^-2")

        @theorem
        def it():
            kept = (claim for claim in [speed >= 0] if push > 0)
            return lasts([(far, speed), (speed, push)], always=[], never_falls=kept)
        """
    )
    assert message.endswith(
        "Cases can be taken only in the theorem or assert itself, and not where a rule takes the "
        "next value of a generator; hand it a list"
    )


def test_a_theorem_that_prints_cannot_take_cases() -> None:
    [message] = messages(
        """
        x = unknown("x")

        @theorem
        def it():
            print("checking")
            if x > 0:
                return show(abs(x) == x)
            return show(abs(x) == -x)
        """
    )
    assert message == (
        "theorem 'it' prints, and a theorem that takes cases is run once for each path, "
        "so print in @main instead"
    )


def test_a_theorem_that_sets_a_name_outside_it_cannot_take_cases() -> None:
    [message] = messages(
        """
        x = unknown("x")
        runs = 0

        @theorem
        def it():
            global runs
            runs += 1
            if x > 0:
                return show(abs(x) == x)
            return runs == 2
        """
    )
    assert message == (
        "theorem 'it' sets 'runs', which is outside it, and a theorem that takes cases is run "
        "once for each path, so keep what it changes inside it"
    )


def test_a_theorem_that_asks_something_else_when_run_again_is_refused() -> None:
    [message] = messages(
        """
        x, y = unknown("x"), unknown("y")
        runs = []

        @theorem
        def it():
            runs.append(1)
            first = x if len(runs) == 1 else y
            if first > 0:
                return show(abs(first) == first)
            return True
        """
    )
    assert message == (
        "theorem 'it' asked whether 'x > 0' on line 11, and when it was run again for the next "
        "path it asked whether 'y > 0' on line 11. A theorem that takes cases has to do the same "
        "each time: it must not depend on what it changed, on chance, or on what a helper "
        "remembers"
    )


def test_a_theorem_that_asks_less_when_run_again_is_refused() -> None:
    [message] = messages(
        """
        x = unknown("x")
        runs = []

        @theorem
        def it():
            runs.append(1)
            if len(runs) == 1 and x > 0:
                return show(abs(x) == x)
            return True
        """
    )
    assert "when it was run again for the next path it did not ask" in message


def test_a_side_with_no_case_found_says_so() -> None:
    # The side is true of the cube root of two alone, which no fraction is, so no case is found.
    [message] = messages(
        """
        x = unknown("x")

        @theorem
        def it():
            if x**3 == 2:
                return False
            return True
        """
    )
    assert message == (
        "theorem 'it' is false on the path where '- 2 + x^3 == 0'; no case was found on "
        "this path, so it may have none, and then the comparison is to be shown, and not asked "
        "in an `if`"
    )


def test_unknowns_made_in_a_theorem_are_the_same_on_every_path() -> None:
    result = checked(
        """
        @theorem
        def it():
            x, y = unknown("x"), unknown("y", above=0)
            if x > y:
                return show(x > 0)
            return show(x - y <= 0)
        """
    )
    [theorem] = result.theorems
    shown = [one for one in theorem.shown if isinstance(one, Shown)]
    assert [str(one.always[0]) for one in shown] == ["x > 0", "- x + y >= 0"]
    claims = [claim for one in shown for claim in (*one.given, *one.always)]
    numbers = {number for claim in claims for monomial in claim.of.top for number, _ in monomial}
    assert len(numbers) == 2


# --- The check of the walk, which does not share its logic. ---


def _way(*sides: tuple[str, bool]) -> tuple[_Split, ...]:
    return tuple(_Split(asked, "file", 1, yes) for asked, yes in sides)


def test_paths_that_leave_a_side_out_are_not_all_ways() -> None:
    assert _all_ways([()])
    assert _all_ways([_way(("a", True)), _way(("a", False))])
    assert _all_ways(
        [_way(("a", True), ("b", True)), _way(("a", True), ("b", False)), _way(("a", False))]
    )
    assert not _all_ways([_way(("a", True))])
    assert not _all_ways([_way(("a", True)), _way(("b", False))])
    assert not _all_ways([_way(("a", True), ("b", True)), _way(("a", False))])
    assert not _all_ways([_way(("a", True)), _way(("a", True)), _way(("a", False))])
    assert not _all_ways([])


def test_taking_cases_is_not_for_code_outside_a_claim() -> None:
    from totum import unknown

    x = unknown("x")
    with pytest.raises(ChemError, match="does not hold in every case"):
        bool(x > 0)
