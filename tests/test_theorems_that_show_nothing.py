"""A theorem that speaks of unknowns has to show something about them.

`return x is not y` is true in Python, as `x` and `y` are two objects, and says nothing of the
numbers. `all(show(q > 5) for q in [])` is true as nothing is in the list. Both passed, and their
evidence said that they rest on nothing but their own numbers.
"""

from textwrap import dedent, indent

import pytest

from totum.checking.checker import Result, check

HEAD = """
x, y = unknown("x"), unknown("y")
"""
NOTHING = "speaks of unknowns, or of a word that proves, but shows nothing"


def ran(body: str, more: str = "") -> Result:
    program = dedent(HEAD) + dedent(more) + "\n@theorem\ndef it():\n" + indent(dedent(body), "    ")
    return check(program, "nothing.totum.py")


@pytest.mark.parametrize(
    "body",
    [
        "return x is not y",
        "return all(show(q > 5) for q in [])",
        "return isinstance(x, Unknown)",
        "return [x > 0] != []",
        "return helper()",
        """
        if x > 0:
            return True
        return True
        """,
    ],
)
def test_a_theorem_that_speaks_of_unknowns_and_shows_nothing_is_refused(body: str) -> None:
    more = """
    def helper():
        return x is not y
    """
    [problem] = ran(body, more).problems
    assert problem.message == (
        f"theorem 'it' {NOTHING}: no claim about unknowns was shown on any way through it. Show "
        "one, as in `return show(x != y)`, or say it with numbers"
    )


@pytest.mark.parametrize(
    "body",
    [
        "return exact(2) + 2 == 4",
        "return show(x**2 >= 0)",
        "return x - x == 0",
        """
        if x > 0:
            return show(abs(x) == x)
        return True
        """,
        "return len([1, 2]) == 2",
        "return lemma()",
        "return local() == 1",
    ],
)
def test_a_theorem_that_shows_something_or_has_no_unknowns_passes(body: str) -> None:
    more = """
    @theorem
    def lemma():
        return show(x**2 >= 0)


    def local():
        def joined(a):
            return a + 1

        return sum(joined(a) for a in [0])
    """
    result = ran(body, more)
    assert result.ok, result.problems
