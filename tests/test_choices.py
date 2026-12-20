"""Choices: a formula picked by what is given about something that moves, and why it is refused.

`max(0, -h)` asks whether `-h > 0`. Where `h > 0` is given, the answer is no, and the formula is
0. A motion leaves `h > 0`, and the formula stays 0. Each word about a motion asks such a choice
again, with nothing given about what moves, and refuses the motion if it is no longer shown.
"""

from pathlib import Path
from textwrap import dedent, indent

import pytest

from totum.checking.checker import Result, check

HEAD = """
from totum import *
x, v, t, h, k = unknown("x"), unknown("v"), unknown("t"), unknown("h"), unknown("k")
"""
FALLS = "reaches([(x, v), (v, -pull), (t, 1)], start=[x == 1, v == 0, t == 0], goal=[t == 6, x > exact('0.9')], within=7)"  # noqa: E501
"""v' = -|x| from x = 1 at rest falls for ever. With -x for -|x|, x is cos t, and above 0.9 at 6."""


def program(body: str, more: str = "") -> str:
    return dedent(HEAD) + dedent(more) + dedent(body)


def ran(body: str, more: str = "", filename: str = "choices.totum.py") -> Result:
    return check(program(body, more), filename)


def problem(body: str, more: str = "") -> str:
    result = ran(body, more)
    assert len(result.problems) == 1, result.problems
    return result.problems[0].message


def answered(no: str, body: str, more: str = "", yes: bool = False) -> str:
    """How a choice is named: what was asked, its answer, and the line marked `# chosen`."""
    lines = program(body, more).splitlines()
    line = next(n for n, text in enumerate(lines, 1) if "# chosen" in text)
    answer = "yes" if yes else "no"
    return (
        f"'{no}' was answered {answer} on line {line} of choices.totum.py, which may pick a formula"
    )


def holds(body: str, more: str = "") -> None:
    result = ran(body, more)
    assert result.ok, result.problems


def refused_for(said: str, about: str, word: str) -> str:
    """The start of what is said when a choice about what moves made a formula of the motion."""
    return (
        f"{said}. That came from what is given, or from what an unknown is `above`, and it is "
        f"about {about}, which `{word}` moves. So it may be true only at the start, and the motion "
        "may leave it. Do not let what moves choose a formula: write a formula with no choice in "
        "it, or one theorem for each side, joined where the motion crosses"
    )


def theorem(lines: str) -> str:
    return f"@theorem\ndef it():\n{indent(dedent(lines), '    ')}"


# --- The programs of the review, each of which was accepted, and each of which says what is false.


def test_a_floor_that_is_chosen_away_where_it_is_given_that_the_ball_is_above_it() -> None:
    """The ball is pushed up by 100 (how deep it is in). It never gets below -0.56, not to -50."""
    body = """
    @theorem
    def it_falls_through_the_floor():
        with given(h > 0):
            push = 100 * max(0, -h)  # chosen
        return reaches([(h, v), (v, push - 10)], start=[h == 1, v == 0], goal=h == -50, within=10)
    """
    assert problem(body) == refused_for(answered("- h > 0", body), "h", "reaches")


def test_max_of_a_number_and_its_opposite_is_refused_where_it_was_given_above_zero() -> None:
    body = theorem(f"with given(x > 0):\n    pull = max(x, -x)  # chosen\n    return {FALLS}\n")
    assert problem(body) == refused_for(answered("- 2 x > 0", body), "x", "reaches")


def test_an_if_in_a_helper_is_a_choice_too() -> None:
    more = """
    def size(a):
        return a if a >= 0 else -a  # chosen
    """
    body = theorem(f"with given(x > 0):\n    pull = size(x)\n    return {FALLS}\n")
    said = answered("x >= 0", body, more, yes=True)
    assert problem(body, more) == refused_for(said, "x", "reaches")


def test_what_an_unknown_is_above_chooses_too() -> None:
    more = 'x = unknown("x", above=0)\n'
    body = theorem(f"pull = max(x, -x)  # chosen\nreturn {FALLS}\n")
    said = answered("- 2 x > 0", body, more)
    assert problem(body, more) == refused_for(said, "x", "reaches")


def test_a_choice_at_the_top_of_a_program_counts_for_each_theorem_in_it() -> None:
    more = 'x = unknown("x", above=0)\npull = max(x, -x)  # chosen\n'
    body = theorem(f"return {FALLS}\n")
    said = answered("- 2 x > 0", body, more)
    assert problem(body, more) == refused_for(said, "x", "reaches")


def test_a_start_outside_of_what_was_given() -> None:
    """x' = |x| from -1 goes up towards 0, and never down to -2."""
    body = theorem("""
    with given(x > 0):
        size = max(x, -x)  # chosen
    return reaches([(x, size)], start=[x == -1], goal=x == -2, within=10)
    """)
    assert problem(body) == refused_for(answered("- 2 x > 0", body), "x", "reaches")


def test_encloses_with_a_choice_under_given_is_refused() -> None:
    body = theorem("""
    with given(x > 0):
        pull = max(x, -x)  # chosen
    return encloses([(x, v), (v, -pull)], start=[x == 1, v == 0], time=6, steps=600,
                    goal=[x > exact("0.9"), x < 1])
    """)
    assert problem(body) == refused_for(answered("- 2 x > 0", body), "x", "encloses")


def test_the_root_of_one_over_a_square_is_written_by_the_sign_that_was_given() -> None:
    """sqrt(1 / x^2) is 1 / |x|, so x goes up from -2. Written as 1 / x, it would go down."""
    body = theorem("""
    with given(x > 0):
        speed = sqrt(1 / x**2)  # chosen
    return reaches([(x, speed)], start=[x == -2], goal=x == -3, within=10)
    """)
    line = answered("", body).split(" on line ")[1].split(" of ")[0]
    said = f"the root of '(1) / (x)^2' on line {line} of choices.totum.py was written as it is "
    said += "where 'x > 0'"
    assert problem(body) == refused_for(said, "x", "reaches")


def test_lasts_with_what_is_given() -> None:
    """v' = -|x| does not keep x^2 + v^2 <= 1, as it falls for ever from (1, 0)."""
    body = theorem("""
    with given(x >= 0):
        pull = max(x, -x)  # chosen
        return lasts([(x, v), (v, -pull)], always=[], never_falls=[-(x**2) - v**2 >= -1])
    """)
    said = answered("- 2 x > 0", body)
    throughout = ". If nature keeps it so at every moment, say so in `throughout`"
    assert problem(body) == refused_for(said, "x", "lasts") + throughout


# --- Each word about a motion asks again. ---

CHOSEN = "with given(x > 0):\n    pull = max(x, -x)  # chosen\n    return {call}\n"
MORE = """
w, e, E, W = unknown("w"), unknown("e", above=0), unknown("E"), unknown("W")
X, Z, theta = unknown("X"), unknown("Z"), angle("theta")
"""
WORDS = {
    "lasts": "lasts([(x, -pull)], always=[], never_falls=[x >= 1])",
    "happens": "happens(x <= 0, [(x, -pull)], counts_down=x, by=1, throughout=[])",
    "hits": "hits(-x, [(x, -pull)], rising_by=1, throughout=[])",
    "settles": "settles(x, [(x, -pull)], at=w, within=e, never_below=0, throughout=[])",
    "gronwall": "gronwall(x, [(x, pull)], 1, 0, 2, E, W, throughout=[])",
    "lift_angle": "lift_angle(X, Z, [(X, -Z * pull), (Z, X * pull), (x, 0)], theta, throughout=[X**2 + Z**2 >= 1])",  # noqa: E501
    "joined": "joined([], [(x, -pull)], always=[x >= 0])",
    "repeats": "repeats(steps=[(x, pull)], start=[(x, 1)], keeps=[x >= 0])",
    "reaches": "reaches([(x, -pull)], start=[x == 1], goal=x == 0, within=2)",
    "arrival": "arrival([(x, -pull)], start=[x == 1], goal=x == 0, within=2)",
    "encloses": "encloses([(x, -pull)], start=[x == 1], time=1, goal=[x > 0])",
    "enclosure": "enclosure([(x, -pull)], start=[x == 1], time=1)",
}
TAKES_THROUGHOUT = {"lasts", "happens", "hits", "settles", "gronwall", "lift_angle", "joined"}


@pytest.mark.parametrize("word", WORDS)
def test_each_word_about_a_motion_asks_each_choice_again(word: str) -> None:
    body = theorem(CHOSEN.format(call=WORDS[word]))
    expected = refused_for(answered("- 2 x > 0", body, MORE), "x", word)
    if word in TAKES_THROUGHOUT:
        expected += ". If nature keeps it so at every moment, say so in `throughout`"
    assert problem(body, MORE) == expected


def test_comes_back_asks_too() -> None:
    more = """
    @theorem
    def spring():
        return lasts([(x, v), (v, -x), (t, 1)], always=[], never_falls=[-(x**2) - v**2 >= -1])
    """
    body = theorem(CHOSEN.format(call="comes_back(spring, [(x, v), (v, -pull), (t, 1)], t)"))
    said = answered("- 2 x > 0", body, more)
    assert problem(body, more) == refused_for(said, "x", "comes_back")


def test_a_program_that_is_used_brings_its_choices(tmp_path: Path) -> None:
    (tmp_path / "pulls.totum.py").write_text(
        'x = unknown("x", above=0)\npull = max(x, -x)\n', encoding="utf-8"
    )
    body = """
    pulls = use("pulls")
    x = pulls.x

    @theorem
    def it():
        return reaches([(x, v), (v, -pulls.pull)], start=[x == 1, v == 0], goal=x == 0, within=2)
    """
    result = ran(body, filename=str(tmp_path / "choices.totum.py"))
    [found] = result.problems
    said = "'- 2 x > 0' was answered no on line 2 of pulls.totum.py, which may pick a formula"
    assert found.message == refused_for(said, "x", "reaches")


def test_agrees_gives_its_answer_to_the_program() -> None:
    chosen = "pull = x if agrees(sqrt(x**2), x) else -x  # chosen"
    body = theorem(f"with given(x > 0):\n    {chosen}\n    return {FALLS}\n")
    message = problem(body)
    assert message.startswith(answered("- x + sqrt(x^2) == 0", body, yes=True))
    assert "which `reaches` moves" in message


def test_a_choice_on_a_path_rests_on_the_side_that_was_taken() -> None:
    body = theorem("""
    if x >= 0:
        pull = max(x, -x)  # chosen
        return lasts([(x, v), (v, -pull)], always=[], never_falls=[x**2 + v**2 <= 1])
    return show(x < 0)
    """)
    expected = refused_for(answered("- 2 x > 0", body), "x", "lasts")
    throughout = ". If nature keeps it so at every moment, say so in `throughout`"
    assert problem(body) == f"{expected}{throughout} (on the path where 'x >= 0')"


# --- Ways round it, which are refused too.

FLOOR = "reaches([(h, v), (v, push - 10)], start=[h == 1, v == 0], goal=h == -50, within=10)"


def test_an_assert_that_fails_and_is_caught_chooses() -> None:
    body = theorem(f"""
    with given(h > 0):
        try:
            assert not (h > 0)  # chosen
            push = -100 * h
        except AssertionError:
            push = 0
    return {FLOOR}
    """)
    said = answered("h > 0", body, yes=True)
    assert problem(body) == refused_for(said, "h", "reaches")


def test_an_assert_that_holds_inside_a_try_chooses() -> None:
    body = theorem(f"""
    with given(h > 0):
        try:
            assert h > 0  # chosen
            push = 0
        except AssertionError:
            push = -100 * h
    return {FLOOR}
    """)
    said = answered("h > 0", body, yes=True)
    assert problem(body) == refused_for(said, "h", "reaches")


def test_a_law_in_range_inside_a_try_chooses() -> None:
    more = """
    def inside(r):
        \"\"\"r is above zero.\"\"\"
        return bool(r > 0)  # chosen

    @law(when=inside)
    def above(r):
        \"\"\"It holds where r is above zero.\"\"\"
        return True
    """
    body = theorem(f"""
    with given(h > 0):
        try:
            above(h)
            push = 0
        except ChemError:
            push = -100 * h
    return {FLOOR}
    """)
    said = answered("h > 0", body, more, yes=True)
    assert problem(body, more) == refused_for(said, "h", "reaches")


def test_asking_whether_a_claim_holds_is_a_choice() -> None:
    body = theorem(f"""
    with given(h > 0):
        push = 0 if (h > 0).holds() else -100 * h  # chosen
    return {FLOOR}
    """)
    lines = program(body).splitlines()
    line = next(n for n, text in enumerate(lines, 1) if "# chosen" in text)
    said = f"'h > 0' was shown on line {line} of choices.totum.py, which may pick a formula"
    assert problem(body) == refused_for(said, "h", "reaches")


def test_show_inside_a_try_is_a_choice() -> None:
    body = theorem(f"""
    with given(h > 0):
        try:
            show(h > 0)  # chosen
            push = 0
        except ChemError:
            push = -100 * h
    return {FLOOR}
    """)
    lines = program(body).splitlines()
    line = next(n for n, text in enumerate(lines, 1) if "# chosen" in text)
    said = f"'h > 0' was shown on line {line} of choices.totum.py inside a `try`, which may pick a "
    said += "formula"
    assert problem(body) == refused_for(said, "h", "reaches")


def test_a_root_with_no_value_that_is_caught_chooses() -> None:
    body = theorem(f"""
    with given(h > 0):
        try:
            push = 100 * sqrt(-h) ** 2  # chosen
        except ChemError:
            push = 0
    return {FLOOR}
    """)
    assert problem(body) == refused_for(answered("- h >= 0", body), "h", "reaches")


def test_a_law_out_of_range_that_is_caught_chooses() -> None:
    more = """
    def inside(r):
        \"\"\"r is above zero.\"\"\"
        return bool(r > 0)  # chosen

    @law(when=inside)
    def pushes(r):
        \"\"\"It pushes where r is above zero.\"\"\"
        return True
    """
    body = theorem(f"""
    with given(h > 0):
        try:
            push = 100 * h if pushes(-h) else 0
        except ChemError:
            push = 0
    return {FLOOR}
    """)
    assert problem(body, more) == refused_for(answered("- h > 0", body, more), "h", "reaches")


def test_a_theorem_that_hands_a_chosen_formula_to_another_keeps_its_choices() -> None:
    """What `x` is `above` holds in every claim, but not where `x` moves. A choice made by it in one
    theorem that sets a name outside itself is kept for the program. With `given`, the theorem
    itself is refused: see `test_choices_stay_inside.py`."""
    more = """
    x = unknown("x", above=0)

    @theorem
    def it_is_its_size():
        global pull
        pull = max(x, -x)  # chosen
        return show(pull == x)
    """
    body = theorem(f"return {FALLS}\n")
    said = answered("- 2 x > 0", body, more)
    assert problem(body, more) == refused_for(said, "x", "reaches")


# --- What is not refused. ---


def test_a_force_with_no_choice_in_it() -> None:
    spring = "reaches([(x, v), (v, -x)], start=[x == 1, v == 0], goal=x == 0, within=2)"
    holds(theorem(f"with given(x > 0):\n    return {spring}\n"))


def test_a_choice_about_a_number_that_never_moves() -> None:
    holds(
        theorem("""
    with given(k > 0):
        pull = max(k, -k)
        return lasts([(x, v), (v, -pull * x)], always=[], never_falls=[-(k * x**2) - v**2 >= -k])
    """)
    )


def test_a_choice_that_holds_everywhere() -> None:
    holds(
        theorem("""
    with given(x > 0):
        pull = max(x**2, 0) + 1
    return lasts([(x, pull)], always=[], never_falls=[x >= 1])
    """)
    )


def test_a_size_is_a_root_and_no_choice() -> None:
    holds(
        theorem("""
    with given(x > 0):
        return lasts([(x, abs(x))], always=[], never_falls=[x >= 1])
    """)
    )


def test_an_assert_only_guards() -> None:
    holds(
        theorem("""
    with given(x > 0):
        assert x > 0
        assert x > 0 and x + 1 > 0, "it is above zero"
        assert not (-x > 0)
        return lasts([(x, -x)], always=[x > 0])
    """)
    )


def test_a_check_that_a_root_has_a_value_only_guards() -> None:
    """The root of x is asked whether x >= 0, which stops it if not, and chooses nothing."""
    holds(
        theorem("""
    with given(x > 0):
        speed = sqrt(x)
        return lasts([(x, speed)], always=[x > 0])
    """)
    )


def test_a_law_of_gravity_under_what_is_given() -> None:
    more = """
    pull, far, speed = unknown("G M", above=0), unknown("R"), unknown("v")
    start, slowest, spare = unknown("start", above=0), unknown("w", above=0), unknown("c")

    def gravity(r):
        return -pull / r**2
    """
    holds(
        theorem("""
    with given(spare > slowest**2, far > 0):
        return lasts(
            [(far, speed), (speed, gravity(far))],
            always=[speed > slowest, far > start / 2],
            never_falls=[far >= start, speed**2 - 2 * pull / far >= spare],
        )
    """),
        more,
    )


def test_the_range_of_a_law_only_guards() -> None:
    more = """
    def outside(r):
        \"\"\"r is above zero.\"\"\"
        return bool(r > 0)

    @law(when=outside)
    def pulled(r):
        \"\"\"It pulls where r is above zero.\"\"\"
        return True
    """
    holds(
        theorem("""
    with given(x > 0):
        assert pulled(x)
        return lasts([(x, -x)], always=[x > 0])
    """),
        more,
    )


def test_taking_cases_picks_one_formula_once_as_the_cases_page_says() -> None:
    """The sides of an `if` are taken, and not given: `docs/specs/cases.md` says what that means."""
    both = theorem(f"if x >= 0:\n    pull = x\nelse:\n    pull = -x\nreturn {FALLS}\n")
    # It starts at 1, so no motion starts on the other side, and nothing is shown of one.
    assert "no state was found at the start" in problem(both)
    holds(theorem(f"if x < 0:\n    return True\npull = x\nreturn {FALLS}\n"))
    holds(
        theorem(
            "if v > 0:\n    return lasts([(x, v), (v, 0)], always=[v > 0])\nreturn show(v <= 0)\n"
        )
    )


def test_a_floor_that_an_if_leaves_out_is_refused_with_the_path_below_it() -> None:
    """The ball starts above the floor. To skip the path below would let it fall through."""
    body = """
    @theorem
    def it_falls_through_the_floor():
        if h > 0:
            push = 0
        else:
            push = -100 * h
        return reaches([(h, v), (v, push - 10)], start=[h == 1, v == 0], goal=h == -50, within=10)
    """
    assert "no state was found at the start" in problem(body)


def test_what_is_said_where_things_move_may_choose() -> None:
    holds(
        theorem("""
    with given(x > 0):
        pull = max(x, -x)
    return lasts([(x, pull)], always=[], never_falls=[x >= 1], throughout=[x > 0])
    """)
    )


def test_a_choice_in_one_theorem_does_not_count_in_another() -> None:
    body = theorem("with given(x > 0):\n    return show(max(x, -x) == x)\n")
    body += "\n\n@theorem\ndef other():\n    return reaches([(x, v), (v, -x)], start=[x == 1, v == 0], goal=x == 0, within=2)\n"  # noqa: E501
    holds(body)


def test_a_choice_in_a_theorem_of_a_used_program_stays_there(tmp_path: Path) -> None:
    (tmp_path / "pulls.totum.py").write_text(
        dedent("""
        x = unknown("x", above=0)

        @theorem
        def it_is_its_size():
            return show(max(x, -x) == x)
        """),
        encoding="utf-8",
    )
    body = """
    x = use("pulls").x

    @theorem
    def it():
        return reaches([(x, v), (v, -x)], start=[x == 1, v == 0], goal=x == 0, within=2)
    """
    result = ran(body, filename=str(tmp_path / "choices.totum.py"))
    assert result.ok, result.problems
