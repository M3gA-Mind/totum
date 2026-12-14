"""Exact polynomials with rational coefficients, and the linear programs that search for proofs.

A polynomial maps each product of powers to its coefficient. The names in it are whole numbers, and
what those stand for is the business of `prover.py`.
"""

from collections.abc import Mapping
from fractions import Fraction
from math import gcd, lcm

Monomial = tuple[tuple[int, int], ...]
"""The power of each name, in the order of the names. No power is zero."""

Polynomial = Mapping[Monomial, Fraction]
ONE: Monomial = ()


def constant(number: Fraction | int) -> Polynomial:
    """A polynomial that is one number."""
    return {ONE: Fraction(number)} if number else {}


def times(a: Monomial, b: Monomial) -> Monomial:
    """The product of two products of powers."""
    powers = dict(a)
    for name, power in b:
        powers[name] = powers.get(name, 0) + power
    return tuple(sorted(powers.items()))


def over(a: Monomial, b: Monomial) -> Monomial | None:
    """`a` divided by `b`, or `None` if that leaves a power below zero."""
    powers = dict(a)
    for name, power in b:
        powers[name] = powers.get(name, 0) - power
    if any(power < 0 for power in powers.values()):
        return None
    return tuple(sorted((name, power) for name, power in powers.items() if power))


def take_out(a: Monomial, part: Monomial) -> Monomial:
    """`a` divided by a part that it is known to have."""
    rest = over(a, part)
    if rest is None:
        raise ArithmeticError(f"{part} is not a part of {a}")
    return rest


def add(a: Polynomial, b: Polynomial, scale: Fraction | int = 1) -> Polynomial:
    """`a + scale * b`."""
    total = dict(a)
    for monomial, number in b.items():
        found = total.get(monomial, Fraction(0)) + scale * number
        if found:
            total[monomial] = found
        else:
            total.pop(monomial, None)
    return total


def divided(a: Polynomial, by: Polynomial) -> tuple[Polynomial, Polynomial]:
    """What `a` is in terms of `by`: `a = first * by + second`.

    No term of the second can be divided by the largest term of `by`, in the order of a dictionary.
    """
    names = sorted({name for part in (a, by) for monomial in part for name, _ in monomial})

    def size(monomial: Monomial) -> tuple[int, ...]:
        powers = dict(monomial)
        return tuple(powers.get(name, 0) for name in names)

    largest = max(by, key=size)
    first: Polynomial = {}
    second: Polynomial = {}
    while a:
        top = max(a, key=size)
        share = over(top, largest)
        if share is None:
            second = add(second, {top: a[top]})
            a = add(a, {top: a[top]}, -1)
            continue
        number = a[top] / by[largest]
        first = add(first, {share: number})
        a = add(a, {times(share, monomial): number * n for monomial, n in by.items()}, -1)
    return first, second


def solve_nonnegative(
    columns: list[Polynomial], target: Polynomial, preferred: list[bool]
) -> list[Fraction] | None:
    """Numbers, none below zero, with which the columns add up to the target, or `None`.

    If it can, it gives a share to a `preferred` column. This is the simplex method, with the rule
    of Bland, which never goes in circles. Nobody has to trust it: whoever asks can add up the
    columns.

    Each row of the table is kept in whole numbers: it is the row of the textbook, times a number
    above zero that nobody needs to know. So no fraction is brought to its lowest terms on the way.
    `gains` says how much the total would gain by each column, and is kept up to date like a row.
    """
    rows = sorted(set(target).union(*columns))
    if set(target) - set().union(*columns):
        return None
    width = len(columns)
    table: list[list[int]] = []
    total = [Fraction(0)] * (width + 1)
    for row in rows:
        goal = target.get(row, Fraction(0))
        sign = -1 if goal < 0 else 1
        exact = [sign * column.get(row, Fraction(0)) for column in columns] + [sign * goal]
        total = [sum_ + number for sum_, number in zip(total, exact, strict=True)]
        table.append(_whole(exact))
    # Each row starts with a column of its own, which is not written down. Those have to go.
    basis = [width + i for i in range(len(rows))]
    gains = _whole(total)

    def pivot(at: int, entering: int) -> None:
        nonlocal gains
        row = table[at]
        for i, line in enumerate(table):
            if i != at and line[entering]:
                table[i] = _without(line, row, entering)
        if gains[entering]:
            gains = _without(gains, row, entering)
        basis[at] = entering

    def improve() -> None:
        """Raise the total gain as far as it goes."""
        while True:
            entering = next((j for j in range(width) if gains[j] > 0), None)
            if entering is None:
                return
            at = -1
            for i, line in enumerate(table):
                if line[entering] <= 0:
                    continue
                if at >= 0:
                    # The row gives way first for which line[-1] / line[entering] is the least.
                    here, there = line[-1] * table[at][entering], table[at][-1] * line[entering]
                    if here > there or (here == there and basis[i] > basis[at]):
                        continue
                at = i
            if at < 0:
                return
            pivot(at, entering)

    improve()
    if any(b >= width and line[-1] for b, line in zip(basis, table, strict=True)):
        return None
    gains = [0] * (width + 1)
    for i in range(len(basis)):
        if basis[i] >= width:
            entering = next((j for j in range(width) if table[i][j] and j not in basis), None)
            if entering is not None:
                if table[i][entering] < 0:  # The row says that nothing is nothing, either way.
                    table[i] = [-number for number in table[i]]
                pivot(i, entering)
    kept = [i for i, b in enumerate(basis) if b < width]  # The rest say that nothing is nothing.
    table[:], basis[:] = [table[i] for i in kept], [basis[i] for i in kept]
    if any(preferred):
        wanted = [Fraction(int(p)) for p in preferred] + [Fraction(0)]
        for b, line in zip(basis, table, strict=True):
            if preferred[b]:
                wanted = [w - Fraction(x, line[b]) for w, x in zip(wanted, line, strict=True)]
        gains = _whole(wanted)
        improve()
    found = [Fraction(0)] * width
    for b, line in zip(basis, table, strict=True):
        found[b] = Fraction(line[-1], line[b])
    return found


def _whole(line: list[Fraction]) -> list[int]:
    """The same row times a number above zero, in whole numbers with no common factor."""
    by = lcm(*(number.denominator for number in line))
    return _lowest([number.numerator * (by // number.denominator) for number in line])


def _without(line: list[int], row: list[int], column: int) -> list[int]:
    """The line with as much of the row taken out as leaves nothing of it in one column.

    It is times `row[column]`, which is above zero, so it still stands for the same line.
    """
    share, by = row[column], line[column]
    return _lowest([share * x - by * y if y else share * x for x, y in zip(line, row, strict=True)])


def _lowest(line: list[int]) -> list[int]:
    shared = gcd(*line)
    return [number // shared for number in line] if shared > 1 else line
