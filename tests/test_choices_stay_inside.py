"""Choices stay in their claim: a formula picked by what is given in one theorem, used in another.

`max(0, -h)` is 0 where `h > 0` is given. The 0 carries no trace of that, and what is given ends
with the theorem. A theorem that puts the 0 where another can find it would let that one show
something false. So a claim that chose by what ends with it must change nothing outside itself.
"""

from pathlib import Path
from textwrap import dedent

from totum.checking.checker import Result, check, run

HEAD = """
from totum import *
h, x, v = unknown("h"), unknown("x"), unknown("v")
"""


def program(body: str) -> str:
    return dedent(HEAD) + dedent(body)


def ran(body: str, filename: str = "inside.totum.py") -> Result:
    return check(program(body), filename)


def chosen(asked: str, body: str, answer: str = "no", word: str = "answered") -> str:
    """How the choice on the line marked `# chosen` is named."""
    lines = program(body).splitlines()
    line = next(n for n, text in enumerate(lines, 1) if "# chosen" in text)
    return (
        f"'{asked}' was {word} {answer} on line {line} of inside.totum.py, which may pick a formula"
    )


def refused(what: str, changed: str, why: str) -> str:
    return (
        f"{what} changed {changed}, outside it, after {why}. That rests on what is given in it, or "
        "on a side that it took, and another claim has neither. Yet what was changed may hold a "
        "formula that it picked. Make each formula in the claim that uses it, and change nothing "
        "outside a claim that chooses so"
    )


def only_problem(body: str, filename: str = "inside.totum.py") -> str:
    result = ran(body, filename)
    assert len(result.problems) == 1, result.problems
    return result.problems[0].message


FIRST = "theorem 'first'"


# --- The programs of the review. Each was accepted, and the second theorem said what is false.


def test_a_list_that_a_theorem_appends_a_chosen_formula_to() -> None:
    body = """
    kept = []

    @theorem
    def first():
        with given(h > 0):
            kept.append(100 * max(0, -h))  # chosen
            return show(h > 0)

    @theorem
    def nothing_ever_pushes():
        return show(kept[0] == 0)
    """
    assert only_problem(body) == refused(FIRST, "kept[0]", chosen("- h > 0", body))


def test_a_name_that_a_theorem_sets_with_global() -> None:
    body = """
    kept = None

    @theorem
    def first():
        global kept
        with given(h > 0):
            kept = 100 * max(0, -h)  # chosen
            return show(h > 0)

    @theorem
    def nothing_ever_pushes():
        return show(kept == 0)
    """
    assert only_problem(body) == refused(FIRST, "kept", chosen("- h > 0", body))


CACHED = """
from functools import cache

@cache
def push_now():
    return 100 * max(0, -h)

@theorem
def first():
    with given(h > 0):
        return show(push_now() == 0)
"""


def test_a_cache_forgets_what_it_worked_out_in_a_theorem() -> None:
    """The second theorem works the push out again, with nothing given, and cannot pick 0."""
    body = (
        CACHED + "\n@theorem\ndef it_falls_through_the_floor():\n    return show(push_now() == 0)\n"
    )
    message = only_problem(body)
    assert message.startswith("'- h > 0' does not hold in every case")
    assert message.endswith(
        "Cases can be taken only in the theorem or assert itself, and not in 'push_now'"
    )


def test_a_cache_of_a_motion_forgets_too() -> None:
    body = CACHED + dedent("""
    @theorem
    def it_falls_through_the_floor():
        push = push_now()
        return reaches([(h, v), (v, push - 10)], start=[h == 1, v == 0], goal=h == -50, within=10)
    """)
    assert "not in 'push_now'" in only_problem(body)


# --- Every way out that a program has, by accident or not.


def way_out(setup: str, change: str, after: str = "") -> str:
    """A theorem that chooses by what is given, and then makes `change`."""
    return (
        dedent(setup)
        + dedent(f"""
    @theorem
    def first():
        with given(h > 0):
            push = 100 * max(0, -h)  # chosen
            {change}
            return show(h > 0)
    """)
        + dedent(after)
    )


def test_each_way_out_is_refused() -> None:
    ways = {
        "kept['push']": ("kept = {}", "kept['push'] = push"),
        "kept": ("kept = set()", "kept.add(push)"),
        "box.push": ("class Box:\n    pass\nbox = Box()", "box.push = push"),
        "Box.push": ("class Box:\n    pass", "Box.push = push"),
        "helper.push": ("def helper():\n    return 0", "helper.push = push"),
        "the defaults of keep[0][0]": (
            "def keep(into=[]):\n    return into",
            "keep().append(push)",
        ),
        "pairs[0][0]": ("pairs = [[]]", "pairs[0].append(push)"),
        "math.push": ("import math", "math.push = push"),
        "Slotted.one.where": (
            "class Slotted:\n    __slots__ = ('where',)\nSlotted.one = Slotted()",
            "Slotted.one.where = push",
        ),
        "counter": ("import itertools\ncounter = itertools.count()", "next(counter)"),
        "steps": ("steps = iter([1, 2, 3])", "next(steps)"),
        "numbers": ("def count():\n    yield 1\n    yield 2\nnumbers = count()", "next(numbers)"),
        "the defaults of add": (
            "def add(what, into=None):\n    into = into or []\n    return into\n",
            "add.__defaults__ = ([push],)",
        ),
    }
    for changed, (setup, change) in ways.items():
        body = way_out(setup, change)
        assert only_problem(body) == refused(FIRST, changed, chosen("- h > 0", body)), changed


def test_a_cell_that_a_helper_keeps() -> None:
    body = way_out(
        """
        def keeper():
            held = []
            def keep(what):
                nonlocal held
                held = [what]
            return keep
        keep = keeper()
        """,
        "keep(push)",
    )
    assert only_problem(body) == refused(FIRST, "held", chosen("- h > 0", body))


def test_a_theorem_inside_a_function_that_sets_a_name_of_it() -> None:
    body = """
    def make():
        kept = None

        @theorem
        def first():
            nonlocal kept
            with given(h > 0):
                kept = max(0, -h)  # chosen
                return show(h > 0)

        return kept

    zero = make()
    """
    assert only_problem(body) == refused(FIRST, "kept", chosen("- h > 0", body))


def test_a_program_that_catches_the_refusal_stays_refused() -> None:
    body = """
    kept = []

    def first():
        with given(h > 0):
            kept.append(max(0, -h))  # chosen
            return show(h > 0)

    try:
        theorem(first)
    except ChemError:
        pass

    @theorem
    def nothing_ever_pushes():
        return show(kept[0] == 0)
    """
    result = ran(body)
    # The refusal stays, and the theorem that used what was kept shows nothing, which is said too.
    said = [one.message for one in result.problems]
    assert len(said) == 2
    assert said[1] == refused(FIRST, "kept[0]", chosen("- h > 0", body))
    assert said[0].startswith("theorem 'nothing_ever_pushes' speaks of unknowns")
    assert result.theorems == []
    assert not result.ok


def test_main_does_not_run_after_a_refusal() -> None:
    body = way_out("kept = []", "kept.append(push)", "\n@main\ndef start():\n    print(kept)\n")
    result = ran(body)
    assert not result.ok
    assert run(result) == []


def test_a_used_program_that_keeps_a_formula_in_a_list_of_its_own(tmp_path: Path) -> None:
    (tmp_path / "pushes.totum.py").write_text(
        dedent("""
        pushed = []

        def push(depth):
            pushed.append(100 * max(0, -depth))
            return pushed[-1]
        """),
        encoding="utf-8",
    )
    body = """
    pushes = use("pushes")

    @theorem
    def first():
        with given(h > 0):
            return show(pushes.push(h) == 0)
    """
    said = "'- h > 0' was answered no on line 5 of pushes.totum.py, which may pick a formula"
    message = only_problem(body, str(tmp_path / "inside.totum.py"))
    assert message == refused(FIRST, "in pushes.totum.py: pushed[0]", said)


def test_a_program_used_inside_the_theorem_after_the_choice(tmp_path: Path) -> None:
    (tmp_path / "shelf.totum.py").write_text("kept = []\n", encoding="utf-8")
    body = """
    @theorem
    def first():
        with given(h > 0):
            push = max(0, -h)  # chosen
            use("shelf").kept.append(push)
            return show(h > 0)
    """
    message = only_problem(body, str(tmp_path / "inside.totum.py"))
    assert message.startswith(f'{FIRST} changed use("shelf").kept[0], outside it')


# --- Taking cases: each side is given on its path, and ends with it.


def test_a_theorem_that_takes_cases_and_appends_on_each_path() -> None:
    body = """
    seen = []

    @theorem
    def first():
        if x > 0:
            seen.append(x)
            return show(x > 0)
        seen.append(-x)
        return show(-x >= 0)
    """
    why = "it took the side 'x > 0' of an `if` that takes cases"
    assert only_problem(body) == refused(FIRST, "seen[0]", why)


def test_an_assert_at_the_top_that_takes_cases_and_changes_a_list() -> None:
    body = """
    sizes = []
    assert sizes.append(max(x, -x)) is None
    """
    why = "it took the side '- 2 x > 0' of an `if` that takes cases"
    assert only_problem(body) == refused(
        "'assert sizes.append(max(x, -x)) is None'", "sizes[0]", why
    )


# --- What stays as it was.


def test_a_theorem_that_changes_a_list_and_chooses_nothing() -> None:
    body = """
    seen = []

    @theorem
    def first():
        seen.append(h + 1)
        return show(h + 1 == 1 + h)
    """
    result = ran(body)
    assert result.ok, result.problems
    assert len(result.names["seen"]) == 1


def test_a_choice_that_holds_with_nothing_given() -> None:
    body = """
    seen = []

    @theorem
    def first():
        with given(h > 0):
            seen.append(max(h**2, -1))
            return show(h > 0)
    """
    assert ran(body).ok


def test_a_choice_that_changes_nothing_outside() -> None:
    body = way_out("", "push = push + 1")
    assert ran(body).ok


def test_a_cache_of_numbers_is_forgotten_and_no_more() -> None:
    body = """
    from functools import cache, lru_cache

    @cache
    def square(n):
        return n * n

    @lru_cache(maxsize=4)
    def cube(n):
        return n * n * n

    @theorem
    def first():
        with given(h > 0):
            return show(max(0, -h) * square(3) * cube(2) == 0)
    """
    result = ran(body)
    assert result.ok, result.problems
    assert result.names["square"].cache_info().currsize == 0
    assert result.names["cube"].cache_info().currsize == 0
    assert result.names["square"](4) == 16


def test_a_cached_property_is_forgotten() -> None:
    body = """
    from functools import cached_property

    class Floor:
        @cached_property
        def push(self):
            return 100 * max(0, -h)

    floor = Floor()

    @theorem
    def first():
        with given(h > 0):
            return show(floor.push == 0)
    """
    result = ran(body)
    assert result.ok, result.problems
    assert "push" not in vars(result.names["floor"])


def test_a_choice_after_the_given_block_keeps_what_was_given() -> None:
    body = """
    @theorem
    def first():
        with given(h > 0):
            push = 100 * max(0, -h)
        return show(push == 0)
    """
    result = ran(body)
    assert result.ok, result.problems
    assert result.theorems[0].evidence.assumed == ["given: 'h > 0'"]


def test_a_theorem_that_uses_another() -> None:
    body = """
    @theorem
    def first():
        with given(h > 0):
            return show(max(0, -h) == 0)

    @theorem
    def second():
        with given(h > 0):
            return first() and show(h > 0)
    """
    assert ran(body).ok
