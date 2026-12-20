"""The chemical objects the language talks about: species, mixtures, and reactions.

`Structure` is a formula, `Species` a particle with a charge and, if drawn, its bonds, `Mixture`
whole amounts of species, and `Reaction` two mixtures. A reaction says what it fails to conserve.
"""

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction
from functools import cached_property

from totum.chemistry.bonding import Fragment, Link, Order, Turn, centre
from totum.chemistry.elements import ELEMENTS, Element
from totum.chemistry.graphs import Graph, match
from totum.errors import ChemError


def _whole(count: int, what: str) -> int:
    if isinstance(count, bool):
        raise ChemError(f"{what} must be a whole number above 0, not {count}")
    if count <= 0:
        raise ChemError(f"{what} must be positive, not {count}")
    return count


@dataclass(frozen=True, eq=False)
class Structure:
    """A formula: the atoms in one particle, such as `H * 2 + O`, but not how they are joined.

    Adding puts in more atoms, and multiplying repeats a group, so calcium hydroxide is
    `Ca + (O + H) * 2`. Each part is an element or a group, with how often it appears. Two
    formulas are equal when they hold the same atoms, however they are grouped or ordered.

    To say how atoms are joined, draw bonds between them: `H - O - H`, or `O(H * 2)`.

    A structure is not yet a substance: `molecule` or `ion` makes it one. Until then it
    cannot react, because `H * 2 + O * 2` could not be told from hydrogen and oxygen.
    """

    parts: tuple[tuple[Element | Structure, int], ...]

    @cached_property
    def atoms(self) -> Mapping[Element, int]:
        """The number of atoms of each element."""
        atoms: Counter[Element] = Counter()
        for part, count in self.parts:
            inside = {part: 1} if isinstance(part, Element) else part.atoms
            for element, n in inside.items():
                atoms[element] += n * count
        return atoms

    def _drawn(self, why: str) -> list[Fragment]:
        """One fragment for each atom, if they are all of one element, such as `H * 3`."""
        (element, count), *others = self.parts
        if others or not isinstance(element, Element):
            raise ChemError(f"cannot {why} {self}: it does not say how its atoms are joined")
        return [centre(element, [])] * count

    def _drawn_once(self) -> Fragment:
        found = self._drawn("join")
        if len(found) > 1:
            raise ChemError(
                f"cannot join {self} with `-`, which joins one atom to one atom; "
                f"hang them all from an atom instead, as in C({self.parts[0][0]} * {len(found)})"
            )
        return found[0]

    def __call__(
        self,
        *branches: Structure | Fragment | Link,
        charge: int = 0,
        unpaired: int = 0,
        turn: Turn | None = None,
        isotope: int | None = None,
    ) -> Fragment:
        """This atom with others hanging from it by bonds, such as `C(H * 3)`."""
        for name, number in (("charge", charge), ("unpaired", unpaired)):
            if isinstance(number, bool):
                raise ChemError(f"{name} must be a whole number, not {number}")
        (element, count), *others = self.parts
        if others or count != 1 or not isinstance(element, Element):
            raise ChemError(f"only a single atom can have others hanging from it, not {self}")
        hanging: list[Fragment | Link] = []
        for branch in branches:
            if isinstance(branch, Structure):
                hanging += branch._drawn(f"hang from {self}")
            elif isinstance(branch, Fragment | Link):
                hanging.append(branch)
            else:
                raise ChemError(
                    f"cannot hang {branch!r} from {self}; "
                    f"hang atoms, groups, or a bond(), as in C(H * 3, double - O)"
                )
        if isotope is not None:
            element = element.of_mass(isotope)
        return centre(element, hanging, charge, unpaired, turn)

    def __sub__(self, other: Structure | Fragment | Order) -> Fragment:
        if isinstance(other, Structure):
            return self._drawn_once() - other._drawn_once()
        return self._drawn_once() - other

    def __rsub__(self, other: Fragment | Order) -> Fragment:
        if not isinstance(other, Fragment | Order):
            return NotImplemented
        return other - self._drawn_once()

    def __add__(self, other: Structure) -> Structure:
        if isinstance(other, Species | Mixture):
            raise _unfinished(self)
        if isinstance(other, Fragment):
            raise ChemError(
                f"{self} is a formula and {other} has bonds; join them with `-` instead"
            )
        if not isinstance(other, Structure):
            return NotImplemented
        left, right = self.parts, other.parts
        if left and right and left[-1][0] == right[0][0]:
            joined = (left[-1][0], left[-1][1] + right[0][1])
            return Structure((*left[:-1], joined, *right[1:]))
        return Structure(left + right)

    def __mul__(self, count: int) -> Structure:
        if not isinstance(count, int):
            return NotImplemented
        _whole(count, "the number of atoms")
        if len(self.parts) == 1 and self.parts[0][1] == 1:
            return Structure(((self.parts[0][0], count),))
        return self if count == 1 else Structure(((self, count),))

    __rmul__ = __mul__

    def __rshift__(self, products: object) -> Reaction:
        raise _unfinished(self)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Species | Fragment):
            return Species(self) == other
        return isinstance(other, Structure) and self.atoms == other.atoms

    def __hash__(self) -> int:
        return hash(Species(self))

    def __str__(self) -> str:
        return "".join(
            (f"({part})" if isinstance(part, Structure) else str(part))
            + (str(count) if count > 1 else "")
            for part, count in self.parts
        )


def _unfinished(atoms: Structure | Fragment) -> ChemError:
    return ChemError(
        f"{atoms} is a group of atoms, not a substance yet; "
        "wrap it in molecule(...) or ion(...) before it reacts"
    )


def atom(symbol: str) -> Structure:
    """One atom of an element, ready to build with."""
    return Structure(((ELEMENTS[symbol], 1),))


@dataclass(frozen=True, eq=False)
class Species:
    """A molecule, atom, ion, or electron, known by its formula or by its bonds.

    Two drawn with bonds are equal when they are the same molecule, however each was drawn.
    Two known only by a formula are equal when that and their charges agree. A formula cannot
    tell isomers apart, so asking whether it equals a drawing with the same atoms is an error.
    """

    structure: Structure
    charge: int = 0
    graph: Graph | None = None
    """How its atoms are joined, if that is known."""

    @classmethod
    def drawn(cls, graph: Graph) -> Species:
        """The substance in a drawing."""
        formula = Structure(tuple(graph.elements.items()))
        # One atom has no bonds to know, so it is the same either way.
        alone = len(graph.atoms) == 1 and not graph.unpaired
        return cls(formula, graph.charge, None if alone else graph)

    @property
    def atoms(self) -> Mapping[Element, int]:
        """The number of atoms of each element."""
        return self.structure.atoms

    @property
    def mass(self) -> Fraction:
        """Molar mass in g/mol. The electrons an ion gains or loses are neglected."""
        total = Fraction(0)
        for element, count in self.atoms.items():
            if element.weight is None:
                raise ChemError(
                    f"{element} has no standard atomic weight"
                    + ("; look its mass up in `isotopes`" if element.isotope else "")
                )
            total += element.weight * count
        return total

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Structure):
            other = Species(other)
        if isinstance(other, Fragment):
            other = Species.drawn(other.graph())
        if not isinstance(other, Species):
            return False
        if self is other:
            return True
        if self.charge != other.charge or self.atoms != other.atoms:
            return False
        if self.graph is not None and other.graph is not None:
            return match(self.graph, other.graph) is not None
        if self.graph is other.graph:
            return True
        raise ChemError(
            f"cannot tell whether these are the same: one is the formula {self}, and the other is "
            "drawn with bonds, and several molecules can share a formula; "
            "compare formula(...) of both, or draw both"
        )

    @cached_property
    def _hash(self) -> int:
        return hash((frozenset(self.atoms.items()), self.charge))

    def __hash__(self) -> int:
        # Isomers share this, as does their formula, so that keeping both in one mixture or
        # dictionary compares them, and is an error if they cannot be told apart.
        return self._hash

    def __str__(self) -> str:
        formula = str(self.structure) or "e"
        if self.charge == 0:
            return formula
        size = "" if abs(self.charge) == 1 else abs(self.charge)
        return f"{formula}^{size}{'+' if self.charge > 0 else '-'}"

    def __add__(self, other: Species | Mixture) -> Mixture:
        return _as_mixture(self) + other

    def __mul__(self, amount: int) -> Mixture:
        return _as_mixture(self) * amount

    __rmul__ = __mul__

    def __rshift__(self, products: Species | Mixture) -> Reaction:
        return _as_mixture(self) >> products


electron = Species(Structure(()), -1)
"""The electron, as it appears in half-reactions."""


@dataclass(frozen=True)
class Mixture:
    """Whole, positive amounts of species. The order they are listed in is irrelevant."""

    amounts: Mapping[Species, int]

    @classmethod
    def of(cls, entries: Iterable[tuple[Species, int]]) -> Mixture:
        """Build a mixture, merging repeated species and dropping zero amounts."""
        amounts: dict[Species, int] = {}
        for species, amount in entries:
            amounts[species] = amounts.get(species, 0) + amount
        if any(amount < 0 for amount in amounts.values()):
            raise ValueError("a mixture cannot hold a negative amount")
        return cls({species: amount for species, amount in amounts.items() if amount})

    @property
    def atoms(self) -> Counter[Element]:
        """The number of atoms of each element."""
        atoms: Counter[Element] = Counter()
        for species, amount in self.amounts.items():
            for element, count in species.atoms.items():
                atoms[element] += amount * count
        return atoms

    @property
    def charge(self) -> int:
        """The net charge."""
        return sum(amount * species.charge for species, amount in self.amounts.items())

    @property
    def mass(self) -> Fraction:
        """The mass in grams, reading amounts as moles."""
        return sum((amount * s.mass for s, amount in self.amounts.items()), Fraction(0))

    def __add__(self, other: Species | Mixture) -> Mixture:
        if isinstance(other, Structure | Fragment):
            raise _unfinished(other)
        if not isinstance(other, Species | Mixture):
            return NotImplemented
        return Mixture.of([*self.amounts.items(), *_as_mixture(other).amounts.items()])

    def __mul__(self, amount: int) -> Mixture:
        if not isinstance(amount, int):
            return NotImplemented
        _whole(amount, "a coefficient")
        return Mixture({species: amount * n for species, n in self.amounts.items()})

    __rmul__ = __mul__

    def __rshift__(self, products: Species | Mixture) -> Reaction:
        if isinstance(products, Structure | Fragment):
            raise _unfinished(products)
        if not isinstance(products, Species | Mixture):
            return NotImplemented
        return Reaction(self, _as_mixture(products))

    def __str__(self) -> str:
        terms = (f"{n} {s}" if n > 1 else str(s) for s, n in self.amounts.items())
        return " + ".join(terms) or "nothing"


def _as_mixture(value: Species | Mixture) -> Mixture:
    return value if isinstance(value, Mixture) else Mixture({value: 1})


def differences(left: Mixture, right: Mixture) -> list[str]:
    """Describe each element, and the charge, that differs between two mixtures."""
    a, b = left.atoms, right.atoms
    found = [f"{e}: {a[e]} on the left, {b[e]} on the right" for e in a | b if a[e] != b[e]]
    if left.charge != right.charge:
        found.append(f"charge: {left.charge} on the left, {right.charge} on the right")
    return found


@dataclass(frozen=True)
class Reaction:
    """A reaction with whole coefficients. It need not be balanced."""

    reactants: Mixture
    products: Mixture

    @property
    def imbalances(self) -> list[str]:
        """What the reaction fails to conserve. Empty exactly when it is balanced."""
        return differences(self.reactants, self.products)

    def reverse(self) -> Reaction:
        """Swap the two sides."""
        return Reaction(self.products, self.reactants)

    def fire(self, mixture: Mixture) -> Mixture | None:
        """Run the reaction once, or return `None` if a reactant is short."""
        needed = self.reactants.amounts
        if any(mixture.amounts.get(species, 0) < n for species, n in needed.items()):
            return None
        used = ((species, -n) for species, n in needed.items())
        return Mixture.of([*mixture.amounts.items(), *used, *self.products.amounts.items()])

    def __str__(self) -> str:
        return f"{self.reactants} -> {self.products}"
