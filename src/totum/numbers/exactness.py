"""Keeping rounded floats out of a program, however they are made.

Python rounds `1 / 10` and `10 ** -1` to floats, which can make a false claim pass and a
true one fail. So before a program runs, its divisions and powers are replaced with exact
ones, and everything it compares is checked. Code outside the program, such as Python's
`math` module, can still make a float, and it may be printed but never compared.
"""

import ast
from collections.abc import Iterable
from fractions import Fraction
from math import gcd
from math import prod as _product
from math import sumprod as _sum_products
from operator import index as _index
from typing import Any, SupportsIndex, cast

from totum.errors import ChemError
from totum.numbers.exact_limits import check_power_size, checked_exact
from totum.numbers.units import Quantity
from totum.numbers.fast_fractions import _coprime

_ROUNDED = (float, complex)
"""A tuple, because `isinstance` is much slower with `float | complex`, and runs very often."""
_NUMBERS = (int, Fraction, float, complex)
"""What Python itself raises a fraction to."""
_PLAIN = {int, bool, str, Fraction, Quantity, type(None)}
"""What most values in a comparison are. Nothing in here can be a float or hold one."""
_COLLECTIONS = {list, tuple, set, frozenset, dict}


def integer_product(numbers: Iterable[SupportsIndex], /) -> int:
    """Multiply exact integer-like inputs, rejecting floats and numeric fallbacks."""
    return cast(int, _product(map(_index, numbers)))


def integer_sumprod(left: Iterable[SupportsIndex], right: Iterable[SupportsIndex], /) -> int:
    """Add products of exact integer-like inputs, rejecting floats and numeric fallbacks."""
    return cast(int, _sum_products(map(_index, left), map(_index, right)))


def divide(a: Any, b: Any) -> Any:
    """`a / b`, as a fraction if both are whole numbers."""
    kind = type(a)
    if kind is Quantity:
        return a / b
    if kind is int and type(b) is int:
        if b == 0:
            raise ChemError("division by zero")
        # What `Fraction(a, b)` does, without its checks of what kind of number each is.
        common = gcd(a, b)
        if b < 0:
            common = -common
        return checked_exact(_coprime(a // common, b // common))
    if isinstance(a, int) and isinstance(b, int):
        if b == 0:
            raise ChemError("division by zero")
        return checked_exact(Fraction(a, b))
    result = a / b
    return checked_exact(result) if type(result) is Fraction else result


def power(a: Any, b: Any) -> Any:
    """`a ** b`, as a fraction if `a` is a whole number and `b` is a negative one."""
    kind = type(a)
    if kind is Quantity and type(b) is int:
        return a**b
    if kind in (int, bool, Fraction):
        if type(b) in (int, bool):
            check_power_size(a, b)
        elif type(b) is Fraction and b.denominator == 1:
            check_power_size(a, b.numerator)
    if isinstance(a, int) and isinstance(b, int) and b < 0:
        if a == 0:
            raise ChemError("division by zero")
        return checked_exact(Fraction(a) ** b)
    if type(a) is Fraction and not isinstance(b, _NUMBERS):
        # Python 3.11 makes the fraction a float before the power sees it.
        raised = getattr(type(b), "__rpow__", None)
        found = NotImplemented if raised is None else raised(b, a)
        if found is not NotImplemented:
            return found
    result = a**b
    if isinstance(result, _ROUNDED) and not isinstance(a, _ROUNDED):
        raise ChemError(
            f"{a} to the power {b} is not exact; use sqrt(x), or exp(y * log(x)) for x ** y"
        )
    return checked_exact(result) if type(result) in (int, Fraction) else result


def comparable(value: Any) -> Any:
    """Return `value`, raising `ChemError` if it is a float or a collection that holds one."""
    kind = type(value)
    if kind in _PLAIN:
        return value
    if kind in _COLLECTIONS:
        for item in value:
            if type(item) not in _PLAIN:
                comparable(item)
        if kind is dict:
            comparable(list(value.values()))
    elif isinstance(value, _ROUNDED):
        raise ChemError(
            f"{value!r} is a rounded float, so it cannot be compared; "
            "use exact(...), or the functions that come with Totum"
        )
    return value


def searchable(value: Any) -> Any:
    """Return what `in` looks through, checking it only if `in` would look at every item."""
    return comparable(value) if type(value) in (list, tuple) else value


# These are the names that a rewritten program calls the functions above by.
FUNCTIONS = {
    "__divide__": divide,
    "__power__": power,
    "__comparable__": comparable,
    "__searchable__": searchable,
}
_OPERATORS: dict[type[ast.operator], str] = {ast.Div: "__divide__", ast.Pow: "__power__"}


def _call(name: str, arguments: list[ast.expr], at: ast.expr | ast.stmt) -> ast.Call:
    call = ast.Call(ast.Name(name, ast.Load()), arguments, [])
    return ast.fix_missing_locations(ast.copy_location(call, at))


def _checked(value: ast.expr, name: str = "__comparable__") -> ast.expr:
    """An operand of a comparison. The checker already refused constants that are floats."""
    return value if isinstance(value, ast.Constant) else _call(name, [value], value)


class _Exact(ast.NodeTransformer):
    """Replaces what could make a float, or compare one, with a call to a function above."""

    def visit_BinOp(self, node: ast.BinOp) -> ast.expr:
        """Turn `a / b` and `a ** b` into calls that stay exact; leave other operators alone."""
        self.generic_visit(node)
        name = _OPERATORS.get(type(node.op))
        return _call(name, [node.left, node.right], node) if name else node

    def visit_AugAssign(self, node: ast.AugAssign) -> ast.stmt:
        """Turn `x /= y` into `x = __divide__(x, y)` and `x **= y` into `x = __power__(x, y)`.

        Raises `SyntaxError` if the target is not a plain name, since it would be evaluated twice.
        """
        self.generic_visit(node)
        name = _OPERATORS.get(type(node.op))
        if name is None:
            return node
        if not isinstance(node.target, ast.Name):
            sign = "/" if isinstance(node.op, ast.Div) else "**"
            raise SyntaxError(
                f"write x = x {sign} y in full, because {sign}= works only on a plain name",
                ("", node.lineno, None, None),
            )
        before = ast.copy_location(ast.Name(node.target.id, ast.Load()), node.target)
        after = ast.Assign([node.target], _call(name, [before, node.value], node))
        return ast.copy_location(after, node)

    def visit_Compare(self, node: ast.Compare) -> ast.expr:
        """Wrap each non-constant operand of a comparison so that no float is compared."""
        self.generic_visit(node)
        # `x is None` asks which object x is and not how large, so rounding cannot change it.
        match node:
            case ast.Compare(ops=[ast.Is() | ast.IsNot()], comparators=[ast.Constant()]):
                return node
        node.left = _checked(node.left)
        node.comparators = [
            _checked(
                x, "__searchable__" if isinstance(op, ast.In | ast.NotIn) else "__comparable__"
            )
            for op, x in zip(node.ops, node.comparators, strict=True)
        ]
        return node


def without_floats(statement: ast.stmt) -> ast.stmt:
    """Rewrite part of a program, in place, to stay exact. It needs `FUNCTIONS` to run."""
    try:
        result = _Exact().visit(statement)
    except RecursionError as error:
        message = "this is nested too deeply to check; split it into shorter steps"
        raise SyntaxError(message, ("", statement.lineno, None, None)) from error
    assert isinstance(result, ast.stmt)
    return result
