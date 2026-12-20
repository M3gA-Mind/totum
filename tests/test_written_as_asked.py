"""What the prover accepts, the second checker accepts too: the two ask for the same things."""

import json
from textwrap import dedent, indent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

HEAD = """
x = unknown("x")
"""


def checked(body: str) -> list[str]:
    """What the second checker says of what a program wrote, once the prover passed it."""
    program = dedent(HEAD) + "\n@theorem\ndef it():\n" + indent(dedent(body), "    ")
    result = check(program, "asked.totum.py")
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    return certificates.check(data).problems


@pytest.mark.parametrize("count", ["1 / x", "3 / x**2"])
def test_a_count_with_a_division_is_written_with_its_value_for_each_proof(count: str) -> None:
    """The checker asks in each of the three proofs of `happens` that the count has a value."""
    assert not checked(f"""
    with given(x > 0):
        count = {count}
    return happens(x >= 4, [(x, x**2)], counts_down=count, by=1, throughout=[x > 0])
    """)
