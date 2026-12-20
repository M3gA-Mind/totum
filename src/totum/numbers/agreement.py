"""Whether two bounded numbers could be equal: `agrees`.

Agreement is weaker than equality, so two errors that together are over a tenth of the larger
value are refused unless the program says how wide an error it allows.
"""

from fractions import Fraction

from totum.checking.evidence import note
from totum.errors import ChemError
from totum.numbers.units import OwnArithmetic, Quantity, as_quantity


_WIDEST = Fraction(1, 10)
"""The errors of two numbers that agree, as a share of the larger one, unless told otherwise."""


def agrees(a: object, b: object, *, within: object = None) -> bool:
    """Whether two quantities could be equal, given their errors.

    This is weaker than equality: it says only that no difference was found. A large error
    would make that easy to pass, so the two errors together may be at most a tenth of the
    larger value, or else `agrees` raises `ChemError`. To allow more, or to set a limit when
    comparing with zero, give the most that the errors may add up to as `within`.
    """
    for one, other in ((a, b), (b, a)):
        if isinstance(one, OwnArithmetic):
            settled = one.agrees(other)
            if settled is not None:
                return settled
    left = as_quantity(a)
    if left is None:
        raise ChemError(f"cannot compare: {a!r} is not an exact number or quantity")
    right = left._matching(b, "compare")
    most, least = left._gaps(right)
    if most < 0 or least > 0:
        return False
    if left._ball is None and right._ball is None:
        return True
    note(agreement=True)
    errors = left.error + right.error
    if within is not None:
        limit = left._matching(within, "use `within`")
        if errors > limit.least:
            raise _too_wide(left, right, errors, f"`within` allows only {limit}")
    elif _is_zero(left) or _is_zero(right):
        pass  # Nothing here says how small is small.
    elif errors > max(abs(left.value), abs(right.value)) * _WIDEST:
        raise _too_wide(left, right, errors, "that is over a tenth of the larger one")
    return True


def _is_zero(x: Quantity) -> bool:
    return x._ball is None and not x._exact


def _too_wide(a: Quantity, b: Quantity, errors: Fraction, why: str) -> ChemError:
    total = Quantity(errors, a.dimension)
    return ChemError(
        f"{a} and {b} are too uncertain to show that they agree: their errors add up to "
        f"{total}, and {why}; if that is close enough, say so with agrees(a, b, within=...)"
    )
