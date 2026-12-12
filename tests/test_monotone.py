"""Bigger term by term: what the search adds when a claim is larger part by part."""

import copy
import json
from collections.abc import Iterator
from textwrap import dedent
from typing import Any

import pytest

from chemlean import certificates, given, show, unknown
from chemlean.checker import check
from chemlean.evidence import gather
from chemlean.prover import nothing_given
from chemlean.witness import Book


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    """`given` is refused outside a claim, so each test is the body of one."""
    with gather("a test", request.function.__code__), nothing_given():
        yield


HEAD = """
from chemlean import *
a, b, c, d, e, f = (unknown(n) for n in "abcdef")
"""
UP = "a >= 0, a <= b, c >= 0, c <= d, e >= 0, e <= f"


def proofs(known: str, claim: str) -> dict[str, Any]:
    """The written proofs of a program with one theorem, after the checker has taken them."""
    source = f"@theorem\ndef it():\n    with given({known}):\n        return {claim}\n"
    result = check(dedent(HEAD) + source, "monotone.chem.py")
    assert result.ok, [problem.message for problem in result.problems]
    book = Book()
    assert book.add(result.theorems[0])
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    assert not certificates.check(data).problems
    return data


# --- What is found, and checked again by the second checker. ---


@pytest.mark.parametrize(
    "claim",
    [
        "show((a + c) ** 2 * (c + e) ** 2 * (e + a) ** 2 <= (b + d) ** 2 * (d + f) ** 2 * (f + b) ** 2)",
        "show((a + c) ** 3 * (e + c) ** 3 <= (b + d) ** 3 * (f + d) ** 3)",
    ],
)
def test_a_product_of_powers_of_sums_is_larger_when_each_sum_is(claim: str) -> None:
    """Refused on main before this step: the search stops at two facts multiplied, or at four."""
    proofs(UP, claim)


@pytest.mark.parametrize(
    "claim",
    [
        "show((a + c) * (c + e) * (e + a) <= (b + d) * (d + f) * (f + b))",
        "show((a + c) ** 2 * (c + e) <= (b + d) ** 2 * (d + f))",
    ],
)
def test_a_product_of_sums_is_larger_when_each_sum_is(claim: str) -> None:
    """Shown by the search for products of given facts as well. The step is shown to agree."""
    proofs(UP, claim)


def test_a_power_of_a_sum_of_three_is_larger_when_the_sum_is() -> None:
    proofs(UP, "show((a + c + e) ** 6 <= (b + d + f) ** 6)")


def test_the_same_steps_are_taken_for_strict_claims() -> None:
    known = "a >= 0, a < b, c >= 0, c <= d, e >= 0, e <= f"
    proofs(known, "show((a + c + 1) * (c + e + 1) < (b + d + 1) * (d + f + 1))")


def test_a_quotient_of_sums_is_larger_when_its_top_is_and_its_bottom_is_smaller() -> None:
    known = "a >= 0, a <= b, c > 0, c <= d, e > 0, e <= f"
    proofs(known, "show((a + c) * (c + e) / (f + 1) ** 2 <= (b + d) * (d + f) / (e + 1) ** 2)")


def test_the_steps_are_given_to_the_proof_and_not_kept_after_it() -> None:
    a, b, c, d, e, f = (unknown(n) for n in "abcdef")
    with given(a >= 0, a <= b, c >= 0, c <= d, e >= 0, e <= f):
        before = len(prover_given())
        assert show((a + c) * (c + e) * (e + a) <= (b + d) * (d + f) * (f + b))
        assert len(prover_given()) == before


def prover_given() -> list[object]:
    from chemlean import prover

    return list(prover._now.given)


def test_a_proof_that_was_found_without_the_steps_does_not_have_them() -> None:
    data = proofs("a >= 0, a <= b", "show(a**2 <= b**2)")
    [statement] = data["statements"]
    assert len(statement["given"]) == 2


# --- No false claim is shown. ---

FALSE = [
    # Two signs are missing.
    ("a <= b, c <= d", "a * c <= b * d"),
    ("a <= b", "a**2 <= b**2"),
    ("a >= -5, a <= b", "a**4 <= b**4"),
    ("a >= 0, a <= b, c <= d", "(a + c) ** 2 <= (b + d) ** 2"),
    ("a >= 0, a <= b, c >= 0, c <= d, e <= f", "a * c * e <= b * d * f"),
    ("a >= 0, a <= b, c <= d", "a**2 * c <= b**2 * d"),
    # The way is the other one.
    ("a > 0, a <= b", "1 / a <= 1 / b"),
    ("a >= 0, a < b", "sqrt(b) <= sqrt(a)"),
    ("a >= 0, a <= b, c > 0, c <= d", "a / c <= b / d"),
    ("a >= 0, a <= b, c >= 0, c <= d", "(b + d) * (d + 1) <= (a + c) * (c + 1)"),
    # Not strict.
    ("a <= b, c <= d", "a + c < b + d"),
    ("a >= 0, a <= b, c >= 0, c <= d", "a * c < b * d"),
    # What is given is less.
    ("a <= b, c <= d + 1", "a + c <= b + d"),
    (
        "a >= 0, a <= b, c >= 0, c <= d, e >= 0, e <= f + 1",
        "(a + c) * (c + e) <= (b + d) * (d + f)",
    ),
    ("a >= 0, a <= b + 1, c >= 0, c <= d", "(a + c) ** 3 <= (b + d) ** 3"),
]


@pytest.mark.parametrize(("known", "claim"), FALSE)
def test_a_claim_that_is_not_larger_part_by_part_is_refused(known: str, claim: str) -> None:
    source = f"@theorem\ndef it():\n    with given({known}):\n        return show({claim})\n"
    result = check(dedent(HEAD) + source, "monotone.chem.py")
    assert not result.ok
    assert "does not hold in every case" in result.problems[0].message or (
        "cannot show" in result.problems[0].message
    )


# --- A written proof that is broken is refused. ---


def _broken(data: dict[str, Any], change: object) -> list[str]:
    broken = copy.deepcopy(data)
    change(broken["statements"][0])  # type: ignore[operator]
    return certificates.check(broken).problems


@pytest.fixture
def written() -> dict[str, Any]:
    return proofs(UP, "show((a + c) * (c + e) * (e + a) <= (b + d) * (d + f) * (f + b))")


def test_a_step_that_was_left_out_is_refused(written: dict[str, Any]) -> None:
    def change(statement: dict[str, Any]) -> None:
        del statement["proofs"][0][0]

    assert _broken(written, change)


def test_a_step_that_says_something_else_is_refused(written: dict[str, Any]) -> None:
    def change(statement: dict[str, Any]) -> None:
        for step in statement["proofs"][0]:
            if step[0] == "given":
                step[2] = [["1", [[0, 1]]], ["-1", [[2, 1]]], ["1", []]]
                return

    assert _broken(written, change)


def test_a_part_with_another_number_is_refused(written: dict[str, Any]) -> None:
    def change(statement: dict[str, Any]) -> None:
        last = [step for step in statement["proofs"][0] if step[0] == "sum"][-1]
        last[3][0][0] = "2"

    assert _broken(written, change)


def test_a_claim_turned_round_is_refused(written: dict[str, Any]) -> None:
    def change(statement: dict[str, Any]) -> None:
        statement["always"] = [
            [kind, [[f"-{c}" if c[0] != "-" else c[1:], m] for c, m in p]]
            for kind, p in statement["always"]
        ]

    assert _broken(written, change)


def test_a_given_that_was_dropped_is_refused(written: dict[str, Any]) -> None:
    def change(statement: dict[str, Any]) -> None:
        statement["given"] = []

    assert _broken(written, change)
