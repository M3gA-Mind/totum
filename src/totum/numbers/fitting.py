"""Mark an already fitted formula with the measurements that chose it."""

from collections.abc import Callable, Iterable
from functools import wraps

from totum.errors import ChemError
from totum.numbers.tables import Table
from totum.numbers.units import DataIdentity, Quantity, _with_fit_data, as_quantity


def fit(
    *, using: Table | Iterable[object]
) -> Callable[[Callable[..., object]], Callable[..., Quantity]]:
    """Record the measured table cells used to choose a formula.

    The caller supplies the fitting procedure and its result; `fit` does not choose coefficients.
    Its wrapper marks every prediction with the exact cells supplied in `using`, so a theorem
    cannot compare that prediction with those same cells. Distinct rows remain distinct even when
    they cite the same source.

        @fit(using=(points["x"].cells[0], points["y"].cells[0]))
        def line(x):
            return 2 * x

    Pass a `Table` to record every numeric cell, or an iterable of quantities to record selected
    cells only. Cells must come from `read_csv_table`.
    """
    quantities = (
        (cell for column in using.columns for cell in column.cells if isinstance(cell, Quantity))
        if isinstance(using, Table)
        else iter(using)
    )
    identities: set[DataIdentity] = set()
    for value in quantities:
        if not isinstance(value, Quantity) or not value._data:
            raise ChemError("`fit` needs data cells from `read_csv_table`")
        identities.update(value._data)
    if not identities:
        raise ChemError("`fit` needs at least one numeric data cell")
    used = frozenset(identities)

    def mark(formula: Callable[..., object]) -> Callable[..., Quantity]:
        """Mark the formula's predictions with the cells used to fit it."""
        if not (formula.__doc__ or "").strip():
            raise ChemError(f"fit '{formula.__name__}' needs a docstring saying what it claims")

        @wraps(formula)
        def fitted(*args: object, **kwargs: object) -> Quantity:
            result = as_quantity(formula(*args, **kwargs))
            if result is None:
                raise ChemError(f"fit '{formula.__name__}' must return a number")
            return _with_fit_data(result, used)

        return fitted

    return mark
