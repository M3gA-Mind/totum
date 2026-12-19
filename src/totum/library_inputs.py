"""Keep truth values out of library arguments that do not take them."""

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
    """Check library law arguments before an independent range or frozen formula runs."""
    if not any(isinstance(value, bool) for value in case):
        return
    if not isinstance(function, FunctionType) or "__library_numbers__" not in function.__globals__:
        return
    parameters = signature(function).parameters.values()
    position = 0
    for parameter in parameters:
        if position == len(case):
            break
        if parameter.kind is Parameter.VAR_POSITIONAL:
            if not allows_truth(parameter):
                for value in case[position:]:
                    check_numbers(**{parameter.name: value})
            break
        if parameter.kind not in (Parameter.POSITIONAL_ONLY, Parameter.POSITIONAL_OR_KEYWORD):
            break
        if isinstance(case[position], bool) and not allows_truth(parameter):
            check_numbers(**{parameter.name: case[position]})
        position += 1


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
