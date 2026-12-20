"""Two proofs of one statement print the same text, whatever the proofs use and in what order.

A reader, or a judge, can then compare what two programs show by comparing the text.
"""

import json
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

NUMBERS = 'x, y, z = unknown("x"), unknown("y"), unknown("z")\n'
HEAT = 'a, t, c = unknown("a", above=0), unknown("t", above=0), unknown("c", above=0)\n'
MOTION = """
x, y, t = unknown("x"), unknown("y"), unknown("t")
k, m = unknown("k", above=0), unknown("m", above=0)
"""


def written(program: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check("from totum import *\n" + dedent(program), "text.totum.py")
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def said(program: str) -> str:
    """What the checker prints for the theorem `it`, once its proof holds."""
    checked = certificates.check(written(program))
    assert not checked.problems, checked.problems
    [shown] = [shown for name, shown in checked.theorems if name == "it"]
    return "\n\n".join("\n".join(lines) for lines in shown)


def theorem(show: str, given: str = "", name: str = "it") -> str:
    """A theorem that returns one word of the language, with something given or not."""
    if not given:
        return f"@theorem\ndef {name}():\n    return {show}\n"
    return f"@theorem\ndef {name}():\n    with given({given}):\n        return {show}\n"


def test_the_order_of_the_terms_does_not_follow_the_proof() -> None:
    """A direct proof comes to `y` first. One that uses a helper comes to what that was given."""
    given, claim = "x * y == 1, y > 0, z == x + y", "z >= 2"
    helper = theorem(f"show({claim})", "z == x + y, y > 0, x * y == 1", "helper")
    texts = {
        said(NUMBERS + theorem(f"show({claim})", given)),
        said(NUMBERS + theorem(f"show({claim}, using=[(x - y) ** 2 >= 0])", given)),
        said(NUMBERS + helper + theorem(f"show({claim}, using=[helper])", given)),
    }
    assert texts == {"given: x * y - 1 == 0 and y > 0 and -x - y + z == 0\nso: z - 2 >= 0"}


def test_a_bound_is_said_whether_or_not_the_proof_used_it() -> None:
    """`2 a c < a^2 + c^2` is a square alone, or follows from `a (a - c) > c (a - c)`."""
    given, claim = "t > c, a > t", "2 * (a**2 - a * c) > a**2 - c**2"
    texts = {
        said(HEAT + theorem(f"show({claim})", given)),
        said(HEAT + theorem(f"show({claim}, using=[(a - c) ** 2 > 0])", given)),
        said(HEAT + theorem(f"show({claim}, using=[a * (a - c) > 0, c * t > 0])", given)),
        said(
            HEAT
            + theorem(f"show({claim})", given, "helper")
            + theorem(f"show({claim}, using=[helper])", given)
        ),
    }
    assert texts == {
        "given: t - c > 0 and -t + a > 0 and t > 0 and c > 0 and a > 0\n"
        "so: -2 * c * a + c**2 + a**2 > 0"
    }


@pytest.mark.parametrize(
    ("claim", "earlier"),
    [
        ("sqrt(x**2 + y**2) >= 0", "sqrt(y**2 + x**2) >= y"),
        ("exp(x + y) > 0", "exp(y + x) >= 0"),
        ("exp(x + y) + exp(x - z) > 0", "exp(-z + x) + exp(y + x) >= 0"),
        ("sqrt(x**2 + sqrt(y**2 + z**2)) >= 0", "sqrt(z**2 + y**2) >= 0"),
    ],
)
def test_an_earlier_theorem_does_not_change_how_a_formula_is_written(
    claim: str, earlier: str
) -> None:
    """A root is made once, as the first formula that had it wrote it."""
    alone = said(NUMBERS + theorem(f"show({claim})"))
    after = said(NUMBERS + theorem(f"show({earlier})", name="helper") + theorem(f"show({claim})"))
    assert after == alone


def test_what_is_divided_by_does_not_depend_on_an_earlier_theorem() -> None:
    claim = theorem("show(1 / (x + y) + 1 / (x + z) > 0)", "x + y > 0, x + z > 0")
    earlier = theorem("show(1 / (z + x) + 1 / (y + x) > 0)", "z + x > 0, y + x > 0", "helper")
    assert said(NUMBERS + earlier + claim) == said(NUMBERS + claim)


def test_two_unknowns_of_one_name_keep_their_numbers() -> None:
    """The second one prints as `s #2`, also where the proof comes to it first."""
    names, given, claim = 'p, q = unknown("s"), unknown("s")\n', "p > 1, q > p", "q > 1"
    helper = theorem(f"show({claim})", "q > p, p > 1", "helper")
    assert (
        said(names + theorem(f"show({claim})", given))
        == said(names + helper + theorem(f"show({claim}, using=[helper])", given))
        == "given: s - 1 > 0 and -s + (s #2) > 0\nso: (s #2) - 1 > 0"
    )


def test_what_counts_down_does_not_change_what_happens() -> None:
    """The first count uses that `k` is above 0, and the second that `m` is, too."""
    rates = "[(x, k), (y, -k * y)]"
    texts = {
        said(MOTION + theorem(f"happens(x >= m, {rates}, counts_down={count}, by={by})"))
        for count, by in (("m - x", "k"), ("m * (m - x)", "m * k"), ("(m - x) / k", "1"))
    }
    [text] = texts
    assert "k, m never change\ngiven: k > 0 and m > 0\n" in text


def test_a_hint_does_not_change_what_lasts() -> None:
    lasts = "lasts([(x, k), (y, -k * y)], always=[y > 0], so=[y + m > 0]{})"
    assert said(MOTION + theorem(lasts.format(""))) == said(
        MOTION + theorem(lasts.format(", using=[m + k > 0, m * k + y**2 > 0]"))
    )


def test_a_bound_on_what_moves_is_not_said() -> None:
    """It is about the start, and what is given is said of every moment. No proof may use it."""
    text = said(
        'h, g = unknown("h", above=0), unknown("g", above=0)\n'
        + theorem("happens(h <= -1, [(h, -g)], counts_down=h + 1, by=g)")
    )
    assert "given: g > 0\n" in text
    assert "h > 0" not in text


def test_a_bound_that_is_said_need_not_be_shown_again() -> None:
    """The words say more than this proof used. A theorem that builds on it shows what it used."""
    data = written(HEAT + theorem("show((a - c) ** 2 >= 0)"))
    assert data["statements"][0]["proofs"][0][0][0] != "above"
    [(_, [lines])] = certificates.check(data).theorems
    assert lines[0] == "given: a > 0 and c > 0"


def test_a_bound_is_said_of_what_is_new_at_each_step() -> None:
    """Each new number is above its bound, so a proof may use it, and the words have it."""
    text = said(
        's, e = unknown("s"), unknown("e", above=0)\n'
        + theorem("repeats([(s, s + e**2)], start=[(s, 1)], keeps=[s > 0], new=[e])")
    )
    assert "each step has another e\ngiven: e > 0\n" in text


def test_a_bound_is_said_of_what_changes_with_n() -> None:
    """The count is above 0 for each n, whether or not a hint makes the proof use that."""
    names = 'G, c, n = unknown("G"), unknown("c", above=0), unknown("n", above=0)\n'
    show = "for_each_n(n, G <= 1, each=[G * n <= n + c], large=[(G - 1) * n - 2 * c >= 0]{})"
    texts = {
        said(names + theorem(show.format(hint), "G > 1"))
        for hint in ("", ", using=[n * c > 0, n > 0]")
    }
    [text] = texts
    assert "c > 0" in text
    assert "n > 0" in text
