"""Prove closed forms for prefixes by replaying ordinary induction."""

import sys
from collections.abc import Sequence
from types import CodeType

from totum.errors import ChemError
from totum.prover import _PLAIN, Unknown, _alone, _is_ordinary_name, _repeats, unknown_like
from totum.series import _example, _mine


def sum_prefix(
    term: object,
    *,
    by: Unknown,
    closed: object,
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that adding the terms with indices `0` through `n - 1` gives `closed` for every n."""
    return _prefix(sys._getframe(1).f_code, term, by, closed, using, example, product=False)


def product_prefix(
    factor: object,
    *,
    by: Unknown,
    closed: object,
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show that multiplying the factors with indices `0` through `n - 1` gives `closed`."""
    return _prefix(sys._getframe(1).f_code, factor, by, closed, using, example, product=True)


def _prefix(
    caller: CodeType,
    term: object,
    index: Unknown,
    closed: object,
    using: Sequence[object],
    example: Sequence[object],
    *,
    product: bool,
) -> bool:
    name = _alone(index) if isinstance(index, Unknown) else None
    if name is None or index.dimension != _PLAIN or not _is_ordinary_name(name):
        raise ChemError("a prefix index must be a dimensionless unknown")
    operation = "product_prefix" if product else "sum_prefix"
    next_term = _mine(operation, term)
    if product and next_term.dimension != _PLAIN:
        raise ChemError("each factor in a product prefix must be dimensionless")
    formula = _mine(operation, closed)
    total = unknown_like("product_so_far" if product else "sum_so_far", next_term)
    first = _mine(operation, 1) if product else total * 0
    next_total = total * next_term if product else total + next_term
    start = [(index, _mine(operation, 0)), (total, first)]
    return _repeats(
        caller,
        [(index, index + 1), (total, next_total)],
        start,
        [index >= 0, total == formula],
        using=using,
        example=_example(example, start),
    )
