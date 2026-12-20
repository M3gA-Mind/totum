"""Keep truth values out of library arguments that do not take them.

`True` and `False` are `int` in Python and would pass as numbers. This reads the annotations of
a public library function, and guards each argument that is not declared Boolean.
"""

import ast
from collections.abc import Callable
from inspect import Parameter, signature
from types import FunctionType
from typing import get_args

from totum.errors import ChemError


def check_numbers(**numbers: object) -> None:
    """Refuse Boolean numbers before arithmetic or comparisons can use them."""
    for name, value in numbers.items():
        if isinstance(value, bool):
            raise ChemError(f"`{name}` must be a number, not {value!r}")


def allows_truth(parameter: Parameter) -> bool:
    """Whether a parameter declares a Boolean, a Boolean default, or any object."""
    annotation = parameter.annotation
    return (
        annotation is bool
        or annotation is object
        or bool in get_args(annotation)
        or isinstance(parameter.default, bool)
    )


def check_case(function: Callable[..., object], case: tuple[object, ...]) -> None:
    """Refuse Boolean numbers before a library range or frozen formula runs."""
    if (bad := boolean_number(function, case)) is not None:
        name, value = bad
        check_numbers(**{name: value})


def boolean_number(
    function: Callable[..., object], case: tuple[object, ...]
) -> tuple[str, bool] | None:
    """Find the first Boolean supplied to a positional library parameter that forbids it."""
    if not any(isinstance(value, bool) for value in case):
        return None
    if not isinstance(function, FunctionType) or "__library_numbers__" not in function.__globals__:
        return None
    for position, (parameter, value) in enumerate(
        zip(signature(function).parameters.values(), case, strict=False)
    ):
        if parameter.kind is Parameter.VAR_POSITIONAL:
            if not allows_truth(parameter):
                for item in case[position:]:
                    if isinstance(item, bool):
                        return parameter.name, item
            break
        if parameter.kind not in (Parameter.POSITIONAL_ONLY, Parameter.POSITIONAL_OR_KEYWORD):
            break
        if isinstance(value, bool) and not allows_truth(parameter):
            return parameter.name, value
    return None


def guard_arguments(function: ast.FunctionDef) -> None:
    """Insert a guard after the docstring without replacing the function or its signature."""
    args = function.args
    positional = [*args.posonlyargs, *args.args]
    defaults = [None] * (len(positional) - len(args.defaults)) + args.defaults + args.kw_defaults
    keywords = [
        ast.keyword(arg=arg.arg, value=ast.Name(id=arg.arg, ctx=ast.Load()))
        for arg, default in zip([*positional, *args.kwonlyargs], defaults, strict=True)
        if not _allows_truth(arg.annotation, default)
    ]
    if keywords:
        guard = ast.Expr(
            value=ast.Call(
                func=ast.Name(id="__library_numbers__", ctx=ast.Load()), args=[], keywords=keywords
            )
        )
        after_docstring = int(ast.get_docstring(function) is not None)
        function.body.insert(
            after_docstring, ast.fix_missing_locations(ast.copy_location(guard, function))
        )


def _allows_truth(annotation: ast.expr | None, default: ast.expr | None) -> bool:
    match annotation:
        case ast.Name(id="bool" | "object"):
            return True
        case ast.BinOp(left=left, op=ast.BitOr(), right=right):
            return _allows_truth(left, default) or _allows_truth(right, default)
    return isinstance(default, ast.Constant) and isinstance(default.value, bool)
