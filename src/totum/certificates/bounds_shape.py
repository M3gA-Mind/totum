"""The one shape of a claim that holds a bound on partial derivatives: B less that bound (ADR 147).

A bound on partial derivatives is an atom (`atoms.Bound`): the largest size of some partial
derivatives. A claim holds it only as `B - P >= 0`, with P once, at the power 1 and the number -1,
and B free of any such atom. `_bound_split` reads that shape; `bounded_partials` asks for it, and
the words print such a claim as its sentence (`printing._claims_in_words`).

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

from collections.abc import Sequence

from .atoms import Atom
from .core import Polynomial

_BOUND = "partials"
"""The kind of the atom that is a bound on partial derivatives."""


def _bound_split(atoms: Sequence[Atom], of: Polynomial) -> tuple[int, Polynomial] | None:
    """If a formula is B - P, with P a bound on partial derivatives once, at the power 1 and the
    number -1, and the rest B free of any, the atom P and B; and else None."""
    found = [
        (monomial, number)
        for monomial, number in of.items()
        if any(atoms[atom].kind == _BOUND for atom, _ in monomial)
    ]
    if len(found) != 1:
        return None
    [(monomial, number)] = found
    if number != -1 or len(monomial) != 1 or monomial[0][1] != 1:
        return None
    rest = {term: value for term, value in of.items() if term != monomial}
    return monomial[0][0], rest


def _holds_a_bound(atoms: Sequence[Atom], of: Polynomial) -> bool:
    """Whether a formula holds a bound on partial derivatives as one of its own atoms."""
    return any(atoms[atom].kind == _BOUND for monomial in of for atom, _ in monomial)
