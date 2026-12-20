"""TODO."""

from typing import Any
from fractions import Fraction
from collections.abc import Iterable




Monomial = tuple[tuple[int, int], ...]


Polynomial = dict[Monomial, Fraction]


Claim = tuple[str, Polynomial]


Json = Any
"""What `json` gives. Each part is checked where it is read, and whatever else fails is refused."""


FORMAT = 2


_KINDS = (">", ">=", "==", "!=")


_UNIVERSAL_NUMBERS = ("numbers", "cases", "partials")


_NUMBERS = (*_UNIVERSAL_NUMBERS, "there_is", "there_is_by", "refutes")


_OPPOSITE = {">": ">=", ">=": ">"}


_MOTIONS = ("lasts", "happens", "hits", "settles", "settles_at", "joined", "reaches", "eventually")


class Refused(Exception):
    """A proof that does not show what it says, or that cannot be read."""


def _ask(true: bool, why: str) -> None:
    if not true:
        raise Refused(why)


def _only(data: Json, fields: Iterable[str], why: str) -> None:
    """Refuse a field that nothing reads: a reader would take it to have been checked."""
    _ask(not isinstance(data, dict) or set(data) <= set(fields), why)


_MOST_POWER = 64


Interval = tuple[Fraction, Fraction]
