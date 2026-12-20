"""Writing the rates of a motion with the gaps between its unknowns, such as x - y.

Two bodies that pass close by each other have a small gap, between places that are not small. A
rate is kept as a polynomial, where (x - y)^2 is x^2 - 2 x y + y^2. What is off in each of these
three is as large as if x and y were far apart, and then adds up. With the gap as a number of its
own, g^2, it is as small as the gap is.

This is a search for gaps that make formulas shorter. Nothing rests on it: the checker puts each gap
back, and asks that this gives the formula it knows.
"""

from __future__ import annotations

from collections.abc import Collection, Sequence
from dataclasses import dataclass, field
from fractions import Fraction

from totum.certificates import Monomial, Polynomial
from totum.certificates.polynomials import _add, _atom, _number, _put_atoms, _times


@dataclass
class _Found:
    """The gaps that were found, each a sum of unknowns. They are numbered after all atoms."""

    atoms: int
    unknowns: frozenset[int]
    each: list[Polynomial] = field(default_factory=list)

    def written(self, a: Polynomial) -> Polynomial:
        """The same formula, with a gap wherever that makes it shorter.

        Terms with the same roots and divisions belong together: 1 / r^3 times x - y, and not
        x / r^3 of one body with y / s^3 of another.
        """
        parts: dict[Monomial, Polynomial] = {}
        for monomial, number in a.items():
            ours = tuple(pair for pair in monomial if pair[0] in self.unknowns)
            others = tuple(pair for pair in monomial if pair[0] not in self.unknowns)
            parts.setdefault(others, {})[ours] = number
        total: Polynomial = {}
        for others, part in parts.items():
            total = _add(total, _times({others: Fraction(1)}, self._shortest(part)))
        return total

    def _shortest(self, a: Polynomial) -> Polynomial:
        while len(a) > 1:
            best, sort = a, None
            for atom, other, times in _pairs(a):
                # The gap is atom + times * other, so the atom is the gap - times * other.
                found, scale = self._known(atom, other, times)
                gap = len(self.each) if found is None else found
                alone: Monomial = () if other is None else ((other, 1),)
                less: Polynomial = {alone: -times}
                instead = _add({((self.atoms + gap, 1),): 1 / scale}, less)
                shorter = _put_atoms(a, {atom: instead}, keep=True)
                if len(shorter) < len(best):
                    best, sort = shorter, (found, atom, other, times)
            if sort is None:
                return a
            if sort[0] is None:
                self.each.append(self._made(*sort[1:])[0])
            a = best
        return a

    def _made(self, atom: int, other: int | None, times: Fraction) -> tuple[Polynomial, Fraction]:
        """A gap in unknowns alone, with 1 before the first, and what it was multiplied by."""
        of = _add(self._plain(atom), self._plain(other), times)
        first = next((of[m] for m in sorted(of) if m), Fraction(1))
        return {monomial: number / first for monomial, number in of.items()}, 1 / first

    def _plain(self, atom: int | None) -> Polynomial:
        if atom is None:
            return _number(1)
        return _atom(atom) if atom < self.atoms else self.each[atom - self.atoms]

    def _known(self, atom: int, other: int | None, times: Fraction) -> tuple[int | None, Fraction]:
        made, scale = self._made(atom, other, times)
        return (self.each.index(made) if made in self.each else None), scale


def _pairs(a: Polynomial) -> list[tuple[int, int | None, Fraction]]:
    """What may be a gap: two terms that are the same but for one atom, or for an atom that is gone.

    They are looked for in the formula, and in how fast it changes with each atom, as that is where
    x - y can be seen in x^2 - 2 x y + y^2.
    """
    found: dict[tuple[int, int | None, Fraction], None] = {}
    atoms = sorted({atom for monomial in a for atom, _ in monomial})
    for one in [a, *(_by_atom(a, each) for each in atoms)]:
        alike: dict[Monomial, dict[int | None, Fraction]] = {}
        for monomial, number in one.items():
            alike.setdefault(monomial, {})[None] = number
            for each, _ in monomial:
                alike.setdefault(_without(monomial, each), {})[each] = number
        for numbers in alike.values():
            for atom, number in numbers.items():
                for other, more in numbers.items():
                    if atom is not None and atom != other:
                        found[atom, other, more / number] = None
    return list(found)


def _without(monomial: Monomial, atom: int) -> Monomial:
    """A term with one power less of an atom."""
    return tuple((one, p - (one == atom)) for one, p in monomial if one != atom or p > 1)


def _by_atom(a: Polynomial, atom: int) -> Polynomial:
    """How fast a polynomial changes with one atom."""
    return {
        _without(monomial, atom): number * dict(monomial)[atom]
        for monomial, number in a.items()
        if atom in dict(monomial)
    }


def write_with_gaps(
    atoms: int, unknowns: Collection[int], formulas: Sequence[Polynomial]
) -> tuple[list[Polynomial], list[Polynomial]]:
    """The gaps, and each formula with them."""
    gaps = _Found(atoms, frozenset(unknowns))
    written = [gaps.written(one) for one in formulas]
    return gaps.each, written
