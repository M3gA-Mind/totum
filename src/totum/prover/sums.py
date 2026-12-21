"""Prove identities of indexed sums and products by replaying ordinary induction."""

import sys
from collections.abc import Callable, Sequence
from types import CodeType

from totum.errors import ChemError
from totum.numbers.unit_parsing import parse_unit
from totum.prover.core.constructors import _plain_name_or_refuse, unknown_like
from totum.prover.core.given import _as_claims
from totum.prover.core.repeats import _repeats
from totum.prover.core.state import _PLAIN
from totum.prover.core.unknowns import (
    Unknown,
    _all_names_in,
    _alone,
    _is_ordinary_name,
    _names_in,
    _parts_of,
)
from totum.prover.series import _example, _mine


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


class Index:
    """The position, families, and prefix operations in one indexed proof."""

    def __init__(self, position: Unknown) -> None:
        """Open the range whose length is the current position."""
        self._position = position
        self._open = True
        self._scope = object()
        self._families: dict[str, tuple[Unknown, Unknown, Unknown]] = {}
        self._folds: dict[tuple[object, ...], tuple[str, Unknown, Unknown]] = {}
        self._totals: set[int] = set()

    def _require_open(self) -> None:
        if not self._open:
            raise ChemError("use an index only inside its indexed proof")

    def _new(self, text: str, like: Unknown) -> Unknown:
        result = unknown_like(text, like)
        name = _alone(result)
        assert name is not None
        name.index_scope = self._scope
        return result

    def _require_local(self, formula: Unknown) -> None:
        if any(
            name.index_scope is not None and name.index_scope is not self._scope
            for name in _all_names_in(*_parts_of(formula))
        ):
            raise ChemError("an indexed formula cannot use values from another indexed proof")

    @property
    def position(self) -> Unknown:
        """The first index outside the prefix, and the length of the prefix."""
        self._require_open()
        return self._position

    def family(self, name: str, unit: str = "") -> Unknown:
        """Give the value of the named family at the current index."""
        self._require_open()
        _plain_name_or_refuse(name, 'give the indexed family a name, as in i.family("x")')
        if not isinstance(unit, str):
            raise ChemError("give the indexed family a unit as text, as in i.family('x', 'm')")
        size = parse_unit(unit)
        known = self._families.get(name)
        if known is not None:
            if known[0].dimension != size.dimension:
                raise ChemError(f"the indexed family {name} already has another unit")
            return known[0]
        current = self._new(f"{name} at index", Unknown({}, {}, size.dimension))
        self._families[name] = (
            current,
            self._new(f"{name} first", current),
            self._new(f"{name} next", current),
        )
        return current

    def sum(self, term: object, *, through: bool = False) -> Unknown:
        """Add the terms before this index, or include this index with through=True."""
        return self._fold("sum", term, through)

    def product(self, factor: object, *, through: bool = False) -> Unknown:
        """Multiply dimensionless factors before this index, or include this index."""
        return self._fold("product", factor, through)

    def _fold(self, kind: str, value: object, through: bool) -> Unknown:
        self._require_open()
        if type(through) is not bool:
            raise ChemError("through has to be True or False")
        term = _mine(f"indexed {kind}", value)
        if kind == "product" and term.dimension != _PLAIN:
            raise ChemError("each factor in an indexed product must be dimensionless")
        self._require_local(term)
        names = _names_in(term.top)
        if term.below or term.needs or any(not _is_ordinary_name(name) for name in names):
            raise ChemError("an indexed term must be a polynomial in ordinary unknowns")
        if any(name.number in self._totals for name in names):
            raise ChemError("an indexed term cannot contain an indexed sum or product")
        key = (kind, term.dimension, frozenset(term.top.items()))
        if key not in self._folds:
            total = self._new(f"{kind} {len(self._folds) + 1}", term)
            name = _alone(total)
            assert name is not None
            self._totals.add(name.number)
            self._folds[key] = kind, total, term
        _, total, term = self._folds[key]
        return _extend(kind, total, term) if through else total


def _extend(kind: str, total: Unknown, term: Unknown) -> Unknown:
    """Append one term to a prefix."""
    return total + term if kind == "sum" else total * term


def indexed(
    length: Unknown,
    invariant: Callable[[Index], object],
    *,
    using: Sequence[object] = (),
    example: Sequence[object] = (),
) -> bool:
    """Show an invariant of indexed prefixes for every nonnegative integer length."""
    name = _alone(length) if isinstance(length, Unknown) else None
    if name is None or length.dimension != _PLAIN or not _is_ordinary_name(name):
        raise ChemError("an indexed length must be a dimensionless ordinary unknown")
    if name.above is not None or name.below is not None or name.between is not None:
        raise ChemError("an indexed length must be declared without a bound")
    if not callable(invariant):
        raise ChemError("indexed takes a function from an index to one or more comparisons")

    index = Index(length)
    index._require_local(length)
    try:
        claims = invariant(index)
    finally:
        index._open = False
    kept = _as_claims(claims if isinstance(claims, list | tuple) else [claims], "indexed")
    for claim in kept:
        index._require_local(claim.of)
    if not index._folds or not kept:
        raise ChemError("indexed needs at least one sum or product and one comparison to keep")

    zero, one = _mine("indexed", 0), _mine("indexed", 1)
    start = [(length, zero)]
    step = [(length, length + 1)]
    fresh = []
    families = tuple(index._families.values())
    folds = tuple(index._folds.values())
    for current, first, after in families:
        start.append((current, first))
        step.append((current, after))
        fresh.append(after)
    for kind, total, term in folds:
        start.append((total, total * 0 if kind == "sum" else one))
        step.append((total, _extend(kind, total, term)))
    # Family values are arbitrary. Zero in an example supplies only a start witness.
    examples = [*example, *(first == 0 for _, first, _ in families)] if example else []
    return _repeats(
        sys._getframe(1).f_code,
        step,
        start,
        [length >= 0, *kept],
        new=fresh,
        using=using,
        example=_example(examples, start),
        indexed=(length, families, folds),
    )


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
