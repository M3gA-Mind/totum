"""Products of three or more given facts: what is shown, what is refused, what is checked."""

import itertools
import json
from collections.abc import Iterator
from fractions import Fraction
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import check
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.witness.book import Book


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    """`given` is refused outside a claim, so each test is the body of one."""
    with gather("a test", request.function.__code__), nothing_given():
        yield


HEAD = """
from totum import *
a, b, c, d, e, f, g, h = (unknown(n) for n in "abcdefgh")
X, Y = unknown("X", above=0), unknown("Y", above=0)
"""


def program(claim: str, known: str) -> str:
    """A theorem that shows the claim from what is given."""
    return (
        dedent(HEAD)
        + f"@theorem\ndef it():\n    with given({known}):\n        return show({claim})\n"
    )


def checked(claim: str, known: str) -> list[str]:
    """What is wrong with the program, to the checker or to the second checker of its proofs."""
    result = check(program(claim, known), "products.totum.py")
    if not result.ok:
        return [problem.message for problem in result.problems]
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    return certificates.check(json.loads(json.dumps(book.data()))).problems


SHOWN = [
    ("(a - b) ** 2 * (c - d) >= 0", "a >= b, c >= d"),
    ("(a - b) ** 3 >= 0", "a >= b"),
    ("(a - b) * (c - d) * (e - f) >= 0", "a >= b, c >= d, e >= f"),
    ("(a - b) * (c - d) * (e - f) > 0", "a > b, c > d, e > f"),
    ("(a - b) * (c - d) * (e - f) * (g - h) >= 0", "a >= b, c >= d, e >= f, g >= h"),
    ("(a - b) * (c - d) * (e - f) * (a - b) >= 0", "a >= b, c >= d, e >= f"),
    ("(a - b) * (b - c) * (c - d) * (a - d) >= 0", "a >= b, b >= c, c >= d"),
    ("(a - b) ** 3 * (c - d) >= 0", "a >= b, c >= d"),
    ("a * c * e >= b * d * f", "a >= b, b >= 0, c >= d, d >= 0, e >= f, f >= 0"),
    ("(a - b) * (c - d) * (e - f) <= 0", "a >= b, c >= d, e <= f"),
]


@pytest.mark.parametrize(("claim", "known"), SHOWN)
def test_a_product_of_given_facts_is_shown_and_its_proof_is_checked(claim: str, known: str) -> None:
    assert checked(claim, known) == []


# What follows is false, or does not follow. Each is refused, and none is shown by accident.
REFUSED = [
    ("(a - b) ** 3 >= 0", ""),
    ("(a - b) ** 3 > 0", "a >= b"),
    ("(a - b) * (c - d) * (e - f) >= 0", "a >= b, c >= d"),
    ("(a - b) * (c - d) * (e - f) >= 0", "a >= b, c >= d, e <= f"),
    ("(a - b) * (c - d) * (e - f) > 0", "a >= b, c > d, e > f"),
    ("(a - b) ** 2 * (c - d) > 0", "a >= b, c > d"),
    ("(a - b) ** 2 * (c - d) >= 0", "a >= b"),
    ("(a - b) * (c - d) * (e - f) * (g - h) >= 0", "a >= b, c >= d, e >= f"),
    ("(a - b) * (c - d) * (e - f) * (g - h) >= 0", "a >= b, c >= d, e >= f, g <= h"),
    ("(a - b) ** 3 * (c - d) >= 0", "a >= b, c <= d"),
    ("a * c * e >= b * d * f", "a >= b, c >= d, e >= f"),
    ("(a - b) * (b - c) * (c - d) >= 0", "a >= b, b >= c"),
    ("X * (a - b) ** 3 >= 0", "a <= b"),
    ("(a - b) * (c - d) * (e - f) >= 1", "a >= b, c >= d, e >= f"),
]


@pytest.mark.parametrize(("claim", "known"), REFUSED)
def test_what_does_not_follow_from_the_facts_is_refused(claim: str, known: str) -> None:
    problems = checked(claim, known)
    assert problems and all("cannot show" in p or "fails for" in p for p in problems), problems


def test_no_claim_of_the_grid_that_is_false_is_shown() -> None:
    """Of every claim in a small family, each shown one is true in every case of a grid."""
    grid = [Fraction(n) for n in range(-2, 3)]
    names = "abcdef"
    facts = ["a >= b", "c >= d", "e >= f", "a > b", "c > d", "b >= 0", "d >= 0", "f >= 0"]
    products = [
        "(a - b) * (c - d) * (e - f)",
        "(a - b) ** 2 * (c - d)",
        "(a - b) ** 3",
        "a * c * e - b * d * f",
        "(a - b) * (c - d) * (a - b) * (e - f)",
    ]
    shown = 0
    for known in itertools.chain.from_iterable(itertools.combinations(facts, k) for k in (2, 3)):
        for product, kind in itertools.product(products, (">=", ">")):
            claim = f"{product} {kind} 0"
            if checked(claim, ", ".join(known)):
                continue
            shown += 1
            for values in itertools.product(grid, repeat=len(names)):
                case = dict(zip(names, values, strict=True))
                if all(eval(k, {}, case) for k in known):
                    assert eval(claim, {}, case), (claim, known, case)
    assert shown > 10


# --- The written proof is checked by a program that does not search. Break it, and it refuses. ---


def written(claim: str, known: str) -> dict[str, Any]:
    """The proof of the claim, as it is written down."""
    result = check(program(claim, known), "products.totum.py")
    book = Book()
    assert result.ok
    for one in result.theorems:
        assert book.add(one)
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    assert not certificates.check(data).problems
    return data


HOWS = ["number twice", "a number added", "a term turned", "a fact dropped", "a fact for another",
        "a square put in"]  # fmt: skip


def broken(how: str, step: list[Any], steps: list[list[Any]]) -> bool:
    """Put one thing wrong in a `sum` step. False if this cannot be done to this step."""
    part = step[3][0]
    facts: list[int] = part[1]
    if how == "number twice":
        part[0] = str(2 * Fraction(part[0]))
    elif how == "a number added":
        step[2].append(["1/7", [[0, 1]]])
    elif how == "a term turned":
        step[2][0][0] = str(-Fraction(step[2][0][0]))
    elif how == "a fact dropped" and facts:
        part[1] = facts[:-1]
    elif how == "a fact for another" and facts:
        # Another fact is a real change only if it says something else than the one it replaces.
        other = [m for m in range(steps.index(step)) if steps[m][2] != steps[facts[-1]][2]]
        if not other:
            return False
        part[1] = [*facts[:-1], other[0]]
    elif how == "a square put in":
        part[2] = [[["1", [[0, 1]]]]]
    else:
        return False
    return True


def breaks(data: dict[str, Any]) -> Iterator[tuple[str, dict[str, Any]]]:
    """Copies of the proof, each with one thing wrong in one `sum` step."""
    steps = data["statements"][0]["proofs"][0]
    for n, step in enumerate(steps):
        if step[0] != "sum" or not step[3]:
            continue
        for how in HOWS:
            copy: dict[str, Any] = json.loads(json.dumps(data))
            copied = copy["statements"][0]["proofs"][0]
            if broken(how, copied[n], copied):
                yield f"step {n}: {how}", copy


def test_a_written_proof_with_a_product_in_it_is_refused_when_it_is_broken() -> None:
    tried = refused = 0
    for claim, known in SHOWN[:8]:
        for how, copy in breaks(written(claim, known)):
            tried += 1
            refused += bool(certificates.check(copy).problems)
            assert certificates.check(copy).problems, (claim, how)
    assert tried > 60 and refused == tried
