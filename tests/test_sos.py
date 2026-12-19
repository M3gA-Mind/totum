"""Exact replay of supplied polynomial sum-of-squares decompositions."""

import json
from textwrap import dedent
from typing import Any

from totum import certificates
from totum.checker import check
from totum.witness import Book

PROGRAM = """
from totum import *
x, y = unknown("x"), unknown("y")
"""


def checked(body: str) -> tuple[list[str], dict[str, Any] | None]:
    """Run a theorem and, if accepted, check its ordinary proof file independently."""
    result = check(dedent(PROGRAM) + dedent(body), "sos.totum.py")
    if not result.ok:
        return [problem.message for problem in result.problems], None
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem)
    data = json.loads(json.dumps(book.data()))
    return certificates.check(data).problems, data


def test_an_offline_sos_decomposition_is_replayed_by_the_standard_checker() -> None:
    problems, data = checked(
        """
        @theorem
        def quartic_is_nonnegative():
            return show(
                x**4 + x**2 * y**2 + y**4 >= 0,
                sos=[(1, x**2), (1, x * y), (1, y**2)],
            )
        """
    )

    assert problems == []
    assert data is not None
    [statement] = data["statements"]
    [proof] = statement["proofs"]
    assert proof[0][0] == "sum"
    assert len(proof[0][3]) == 3


def test_a_wrong_supplied_sos_decomposition_is_refused() -> None:
    problems, data = checked(
        """
        @theorem
        def false_decomposition():
            return show(x**4 + y**4 >= 0, sos=[(1, x**2 + y**2)])
        """
    )

    assert data is None
    assert problems == ["the supplied `sos` squares do not add up to the claim"]


def test_the_independent_checker_rejects_a_changed_sos_weight() -> None:
    problems, data = checked(
        """
        @theorem
        def quartic_is_nonnegative():
            return show(x**4 + y**4 >= 0, sos=[(1, x**2), (1, y**2)])
        """
    )

    assert problems == []
    assert data is not None
    [proof] = data["statements"][0]["proofs"]
    proof[0][3][0][0] = "2"
    assert certificates.check(data).problems == [
        "quartic_is_nonnegative: the parts do not add up to the goal"
    ]


def test_sos_requires_positive_exact_weights() -> None:
    problems, _ = checked(
        """
        @theorem
        def negative_weight():
            return show(x**2 >= 0, sos=[(-1, x)])
        """
    )
    assert problems == ["each `sos` weight has to be a positive exact number"]


def test_sos_cannot_prove_a_strict_claim() -> None:
    problems, _ = checked(
        """
        @theorem
        def square_may_be_zero():
            return show(x**2 > 0, sos=[(1, x)])
        """
    )
    assert problems == ["`sos` proves only a polynomial claim of the kind >="]


def test_sos_cannot_certify_a_cancelled_root_outside_its_domain() -> None:
    problems, _ = checked(
        """
        @theorem
        def negative_root_may_be_undefined():
            with given(y >= 0):
                gap = sqrt(y)**2 - y + x**2
            return show(gap >= 0, sos=[(1, x)])
        """
    )
    assert problems == ["the `sos` claim must have a value in every case here"]


def test_sos_requires_each_square_to_have_the_claim_unit() -> None:
    result = check(
        dedent(PROGRAM)
        + 'z = unknown("z", "m")\n'
        + dedent(
            """
            @theorem
            def wrong_unit():
                return show(x**2 >= 0, sos=[(1, z)])
            """
        ),
        "sos.totum.py",
    )
    assert [problem.message for problem in result.problems] == [
        "an `sos` square has a different unit from the claim"
    ]
