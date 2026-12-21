"""Claims that a search proposes: small comparisons between numbers, and never code.

A program that looks for something may write its guesses in any way it likes, and some are written
by machines that are rewarded for passing. So a guess must not be able to do anything but be true
or false. It may hold names, whole numbers, `+`, `-`, `*`, `/` by a number, powers, and one
comparison. Anything else is refused before it is looked at.

Each claim also has one way to write it. `a + a <= 2 * b` and `b >= a` say the same, so they are
the same claim, and a record counts them once.
"""

import ast
from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm

from totum.errors import ChemError
from totum.numbers.units import Quantity

_LONGEST = 500
"""How many characters a claim may have. One that needs more says nothing that people can read."""
_HIGHEST = 12
"""The highest power in a claim."""
_MOST_TERMS = 200
_MOST_BITS = 512
"""How long the numbers may get, so that a short claim cannot ask for endless work."""

Powers = tuple[tuple[str, int], ...]
"""A product of names, each with its power, in the order of the alphabet. Empty for a number."""
Sum = dict[Powers, Fraction]

_RELATIONS: dict[type[ast.cmpop], tuple[str, int]] = {
    ast.LtE: ("<=", 1),
    ast.Lt: ("<", 1),
    ast.GtE: ("<=", -1),
    ast.Gt: ("<", -1),
    ast.Eq: ("==", 1),
}


@dataclass(frozen=True)
class Claim:
    """That a sum of products is at least zero, above zero, or zero, for `<=`, `<`, and `==`."""

    terms: tuple[tuple[Powers, int], ...]
    """Whole numbers without a common factor, so that each claim is written in one way."""
    relation: str

    @property
    def names(self) -> frozenset[str]:
        """The numbers that the claim is about."""
        return frozenset(name for powers, _ in self.terms for name, _ in powers)

    def difference(self, case: Mapping[str, Quantity]) -> Quantity:
        """The right side less the left one, in one case. It is an error if units do not fit."""
        total: Quantity | None = None
        for powers, share in self.terms:
            product = Quantity(Fraction(share))
            for name, power in powers:
                product = product * case[name] ** power
            total = product if total is None else total + product
        assert total is not None  # `read_claim` refuses a claim without names.
        return total

    def holds(self, difference: Quantity) -> bool | None:
        """Whether this makes the claim true, or `None` if its bounds cannot tell."""
        least, most = difference.least, difference.most
        if self.relation == "==":
            return (True if least == most else None) if least <= 0 <= most else False
        if least > 0 or (least == 0 and self.relation == "<="):
            return True
        return False if most < 0 or (most == 0 and self.relation == "<") else None

    def __str__(self) -> str:
        left = [(powers, -share) for powers, share in self.terms if share < 0]
        right = [(powers, share) for powers, share in self.terms if share > 0]
        return f"{_written(left)} {self.relation} {_written(right)}"


def _written(terms: list[tuple[Powers, int]]) -> str:
    return " + ".join(_product_written(*term) for term in terms) or "0"


def _product_written(powers: Powers, share: int) -> str:
    names = [name if power == 1 else f"{name}**{power}" for name, power in powers]
    return " * ".join([str(share)] * (share != 1 or not names) + names)


def read_claim(text: str) -> Claim:
    """Read a claim such as `energy >= -3/2 * atoms`. Nothing in the text is ever run."""
    if len(text) > _LONGEST:
        raise ChemError(f"a claim has at most {_LONGEST} characters, and this one {len(text)}")
    try:
        tree = ast.parse(text.strip(), mode="eval").body
    except (SyntaxError, ValueError, RecursionError, MemoryError) as error:
        raise ChemError(f"cannot read the claim {text!r}") from error
    if not isinstance(tree, ast.Compare) or len(tree.ops) != 1:
        raise ChemError(f"a claim compares two sides once, as in `a <= 2 * b`, unlike {text!r}")
    found = _RELATIONS.get(type(tree.ops[0]))
    if found is None:
        raise ChemError(f"a claim uses <=, <, >=, >, or ==, unlike {text!r}")
    relation, sign = found
    try:
        total = _add(_read(tree.comparators[0], text), _read(tree.left, text), -1)
    except RecursionError as error:
        raise ChemError(f"cannot read the claim {text!r}, which is nested too deeply") from error
    if not any(total):
        raise ChemError(f"{text!r} says nothing, as it is the same for every case")
    # One common factor takes out every fraction, and what the whole numbers share.
    bottom = lcm(*(share.denominator for share in total.values()))
    shared = gcd(*(int(share * bottom) for share in total.values())) * sign
    terms = sorted((powers, int(share * bottom) // shared) for powers, share in total.items())
    if relation == "==" and terms[0][1] < 0:  # Both sides may be swapped, so fix which is which.
        terms = [(powers, -share) for powers, share in terms]
    _checked({powers: Fraction(share) for powers, share in terms})
    claim = Claim(tuple(terms), relation)
    if len(str(claim)) > _LONGEST:  # What is written to a record must be readable again.
        raise ChemError(f"{text!r} has more than {_LONGEST} characters once it is multiplied out")
    return claim


def _read(node: ast.expr, text: str) -> Sum:
    """One side of a claim as a sum of products. Whatever is not listed here is refused."""
    match node:
        # A `bool` is an `int` to Python, and a float is rounded, so look at the type itself.
        case ast.Constant(value=value) if type(value) is int:
            return _checked({(): Fraction(value)} if value else {})
        case ast.Constant(value=float()):
            shown = ast.unparse(node)
            raise ChemError(f"{shown} in {text!r} is a rounded float; write a fraction, as 3/2")
        case ast.Name(id=name):
            return {((name, 1),): Fraction(1)}
        case ast.UnaryOp(op=ast.USub(), operand=operand):
            return _add({}, _read(operand, text), -1)
        case ast.BinOp(op=ast.Add(), left=left, right=right):
            return _add(_read(left, text), _read(right, text), 1)
        case ast.BinOp(op=ast.Sub(), left=left, right=right):
            return _add(_read(left, text), _read(right, text), -1)
        case ast.BinOp(op=ast.Mult(), left=left, right=right):
            return _multiply(_read(left, text), _read(right, text))
        case ast.BinOp(op=ast.Div(), left=left, right=right):
            below = _read(right, text)
            if any(below):
                raise ChemError(
                    f"{text!r} divides by {ast.unparse(right)}, which could be zero or negative; "
                    "multiply both sides by it instead"
                )
            if not below:
                raise ChemError(f"{text!r} divides by zero")
            return _multiply(_read(left, text), {(): 1 / below[()]})
        case ast.BinOp(op=ast.Pow(), left=left, right=ast.Constant(value=power)) if (
            type(power) is int and 0 <= power <= _HIGHEST
        ):
            base = _read(left, text)
            result: Sum = {(): Fraction(1)}
            for _ in range(power):
                result = _multiply(result, base)
            return result
        case ast.BinOp(op=ast.Pow()):
            raise ChemError(f"a power in a claim is a whole number from 0 to {_HIGHEST}: {text!r}")
    raise ChemError(
        f"a claim holds names, whole numbers, and + - * / **, but {text!r} has {ast.unparse(node)}"
    )


def _add(one: Sum, other: Sum, sign: int) -> Sum:
    result = dict(one)
    for powers, share in other.items():
        result[powers] = result.get(powers, Fraction(0)) + sign * share
    return _checked({powers: share for powers, share in result.items() if share})


def _multiply(one: Sum, other: Sum) -> Sum:
    result: Sum = {}
    for a, x in one.items():
        for b, y in other.items():
            powers = dict(a)
            for name, power in b:
                powers[name] = powers.get(name, 0) + power
            key = tuple(sorted(powers.items()))
            result[key] = result.get(key, Fraction(0)) + x * y
    return _checked({powers: share for powers, share in result.items() if share})


def _checked(total: Sum) -> Sum:
    """Refuse a sum that has grown out of hand while it was worked out."""
    longest = max(
        (max(x.numerator.bit_length(), x.denominator.bit_length()) for x in total.values()),
        default=0,
    )
    highest = max((sum(power for _, power in powers) for powers in total), default=0)
    if len(total) > _MOST_TERMS or highest > _HIGHEST or longest > _MOST_BITS:
        raise ChemError(
            f"this claim is too large: at most {_MOST_TERMS} terms, powers up to {_HIGHEST}, "
            f"and numbers of {_MOST_BITS} bits"
        )
    return total
