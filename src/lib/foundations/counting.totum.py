"""What counts as a number of things: 0 and 1 do, and `False` and `True` do not.

Python takes `True` for 1 and `False` for 0, so a formula with a count in it answers for them too.
Such an answer looks right, and hides a slip: `energy(n == 1)` was meant to be `energy(1)`.
The library checks scalar arguments on entry. Use `no_truth_values` when unpacking counts, indices,
charges, or quantum numbers from a collection.

It looks for nothing else. How large a count may be, and whether it has to be a whole number, is for
each program to say.
"""

from totum.checking.library_inputs import check_numbers as _check_numbers


def no_truth_values(**numbers):
    """Refuse `True` and `False` among these numbers, and name the one that was wrong.

    For example, after unpacking a tuple: `_counting.no_truth_values(n=n, protons=protons)`.
    Everything else passes, also a quantity and the unknown number of a proof.
    """
    _check_numbers(**numbers)


def _refuses(**numbers):
    """Whether these numbers are refused."""
    try:
        no_truth_values(**numbers)
    except ChemError:
        return True
    return False


@theorem
def true_is_not_one_and_false_is_not_zero():
    """Both are refused wherever they stand, though Python says that they equal 1 and 0."""
    return (
        _refuses(n=True)
        and _refuses(n=False)
        and _refuses(protons=1, charge=False)
        and not _refuses(protons=1, charge=0)
    )


@theorem
def every_other_number_passes():
    """Fractions, quantities, and numbers below zero: whether they fit is not asked here."""
    return not _refuses(whole=2, below=-1, part=exact("1/2"), size=quantity("1 nm"))
