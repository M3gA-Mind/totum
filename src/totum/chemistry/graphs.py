"""Molecules as graphs: which atoms are joined to which, and when two are the same.

Two drawings show the same molecule if their atoms can be paired up so that the same ones are
joined, and if they have the same charge, unpaired electrons, and handedness. Single and double
bonds are left out of this on purpose. They say how a drawing shares out electrons, and one
molecule often has several drawings: benzene has two, and a nitro group has three in use.

`match` finds such a pairing by search, and `holds` checks it. A wrong pairing can therefore
never make two molecules equal, whatever mistake the search might make.
"""

from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, replace
from functools import cached_property
from itertools import combinations

from totum.chemistry.elements import Element
from totum.errors import ChemError, UnstatedError

Ends = frozenset[int]
"""The two atoms of a bond, as positions in `Graph.atoms`."""


@dataclass(frozen=True)
class Atom:
    """An atom as it is drawn in a molecule."""

    element: Element
    charge: int = 0
    unpaired: int = 0
    """Electrons that are in neither a bond nor a lone pair."""


@dataclass(frozen=True, eq=False)
class Graph:
    """Atoms and the bonds between them. Only `match` says whether two are the same."""

    atoms: tuple[Atom, ...]
    neighbours: tuple[tuple[int, ...], ...]
    """For each atom, the atoms joined to it, in the order they were written."""
    orders: Mapping[Ends, int]
    """How many pairs of electrons each bond shares."""
    turns: tuple[int, ...]
    """Seen from the first neighbour of an atom, the others turn clockwise (1) or
    anticlockwise (-1) in the order they were written. Zero if the drawing does not say."""
    sides: Mapping[Ends, tuple[int, int, bool]]
    """For a double bond that says so: a neighbour of each end, and if they share a side."""

    @cached_property
    def elements(self) -> Mapping[Element, int]:
        """How many atoms there are of each element, in the order formulas list them."""
        counts = Counter(atom.element for atom in self.atoms)
        return {element: counts[element] for element in sorted(counts, key=_order_in(counts))}

    @cached_property
    def charge(self) -> int:
        """The net charge."""
        return sum(atom.charge for atom in self.atoms)

    @cached_property
    def unpaired(self) -> int:
        """The number of unpaired electrons."""
        return sum(atom.unpaired for atom in self.atoms)

    @property
    def is_handed(self) -> bool:
        """Whether the drawing says anything about handedness, or the sides of double bonds."""
        return any(self.turns) or bool(self.sides)

    @cached_property
    def marked(self) -> frozenset[int]:
        """The atoms whose handedness or side is stated."""
        turned = (i for i, turn in enumerate(self.turns) if turn)
        return frozenset(turned).union(*self.sides)


# Without carbon, formulas follow this order, but hydrogen comes first if there is oxygen.
_USUAL = ["Si", "C", "Sb", "As", "P", "N", "H", "Te", "Se", "S", "At", "I", "Br", "Cl", "O", "F"]


def _order_in(found: Iterable[Element]) -> Callable[[Element], tuple[int, int | str, int]]:
    symbols = {element.symbol for element in found}
    first = ["C", "H"] if "C" in symbols else ["H"] if "O" in symbols else []

    def key(element: Element) -> tuple[int, int | str, int]:
        """Where `element` sorts in a formula: group, then position within it, then isotope."""
        symbol, isotope = element.symbol, element.isotope or 0
        if symbol in first:
            return 0, first.index(symbol), isotope
        if first == ["C", "H"]:
            return 3, symbol, isotope
        if symbol in _USUAL:
            return 2, _USUAL.index(symbol), isotope
        return 1, element.number, isotope

    return key


# How much of the handedness a search takes into account.
_IGNORED, _MARKED, _FULL = range(3)
_UNSETTLED = 2
Colours = list[int]


def match(a: Graph, b: Graph) -> tuple[int, ...] | None:
    """For each atom of `a`, the atom of `b` it becomes if they are the same molecule.

    Returns `None` if they differ, and raises `ChemError` if only one drawing says which hand
    or side an atom has, because then they may or may not be the same.
    """
    if a.charge != b.charge or a.unpaired != b.unpaired or a.elements != b.elements:
        return None
    if not a.is_handed and not b.is_handed:
        return _search(a, b, _IGNORED)
    found = _search(a, b, _FULL)
    # Same bonds, but no pairing agrees on the marks: it matters whether the drawings say the
    # same thing, so a plain "different" would be wrong when one of them is silent.
    if found is None and _search(a, b, _IGNORED) and not _search(a, b, _MARKED):
        raise UnstatedError(
            "cannot tell whether these are the same molecule: their atoms are joined alike, "
            "but one says which way round some of them are, and the other does not; "
            "say it for both, or compare them with same_bonds"
        )
    return found


def without_marks(graph: Graph) -> Graph:
    """The same drawing, saying nothing about handedness or the sides of double bonds."""
    return replace(graph, turns=(0,) * len(graph.atoms), sides={})


def meaningless_mark(graph: Graph) -> int | None:
    """An atom whose stated hand or side makes no difference to the molecule, if any."""
    if not graph.is_handed:
        return None
    colours = [_start(graph, _FULL)]
    _refine([graph], colours, _FULL)
    for i, turn in enumerate(graph.turns):
        if turn and _hand(graph, colours[0], i)[0] == _UNSETTLED:
            turns = tuple(-t if j == i else t for j, t in enumerate(graph.turns))
            if _search(graph, replace(graph, turns=turns), _FULL):
                return i
    for ends, (x, y, same) in graph.sides.items():
        if _side(graph, colours[0], ends) == _UNSETTLED:
            sides = {**graph.sides, ends: (x, y, not same)}
            if _search(graph, replace(graph, sides=sides), _FULL):
                return min(ends)
    return None


def _search(a: Graph, b: Graph, mode: int) -> tuple[int, ...] | None:
    """Pair up the atoms by giving those that look alike the same colour.

    The colour of an atom comes from its element and the colours of its neighbours, so atoms
    that could be paired always have the same one. When several share a colour, one of them is
    picked out, and each choice for its partner is tried in turn.
    """
    if len(a.atoms) != len(b.atoms):
        return None
    graphs, colours = [a, b], [_start(a, mode), _start(b, mode)]
    if not _refine(graphs, colours, mode):
        return None
    _split_twins(graphs, colours)
    dead_ends = _MOST_DEAD_ENDS
    # What is left to try: which atom was picked out, its possible partners, and the colours then.
    waiting: list[tuple[int, Iterator[int], Colours, Colours]] = []
    left, right = colours
    changed: Sequence[Iterable[int]] | None = None
    while True:
        cell = None
        if _refine(graphs, [left, right], mode, changed):
            cell = _widest_choice(a, left, mode)
            if not cell:
                partner = {colour: j for j, colour in enumerate(right)}
                found = tuple(partner[colour] for colour in left)
                if holds(a, b, found, mode):
                    return found
        if cell:
            colour = left[cell[0]]
            partners = iter([j for j, c in enumerate(right) if c == colour])
            waiting.append((cell[0], partners, left, right))
        else:
            # A choice that led nowhere. Highly symmetric graphs could try forever, so give up.
            dead_ends -= 1
            if not dead_ends:
                raise ChemError("these molecules are too symmetric to compare")
        while waiting:
            first, partners, left, right = waiting[-1]
            j = next(partners, None)
            if j is not None:
                break
            waiting.pop()
        else:
            return None
        # Copy, because the saved colours must stay as they were for the next partner to try.
        left, right = left.copy(), right.copy()
        # Giving the pair a colour of their own makes `_refine` treat them as already matched.
        left[first] = right[j] = max(left) + 1
        changed = [(first,), (j,)]


_MOST_DEAD_ENDS = 2_000


def _start(graph: Graph, mode: int) -> Colours:
    """Colours from each atom alone. They are whole numbers that any two graphs can share."""
    # Numbers rather than tuples, so that colours of different graphs compare and sort alike.
    return [
        ((atom.element.number * 1000 + (atom.element.isotope or 0)) * 100 + len(joined)) * 2
        + (mode != _IGNORED and i in graph.marked)
        for i, (atom, joined) in enumerate(zip(graph.atoms, graph.neighbours, strict=True))
    ]


def _refine(
    graphs: Sequence[Graph],
    colours: list[Colours],
    mode: int,
    changed: Sequence[Iterable[int]] | None = None,
) -> bool:
    """Split colours by those of the neighbours until nothing changes, in place.

    Returns whether the graphs still have as many atoms of each colour as each other. Only the
    atoms beside a `changed` one can look different, so the rest are not looked at again. Which
    ones those are depends on how atoms are joined and not on how they are listed, so atoms that
    could be paired are always treated alike.
    """
    cells: dict[int, list[set[int]]] = {}
    for n, own in enumerate(colours):
        for i, colour in enumerate(own):
            cells.setdefault(colour, [set() for _ in graphs])[n].add(i)
    # Atoms of a colour that one graph has more of cannot be paired, so stop before refining.
    if any(len(members) != len(cell[0]) for cell in cells.values() for members in cell):
        return False
    fresh = max(cells, default=0) + 1
    if changed is None:
        stale = [set(range(len(graph.atoms))) for graph in graphs]
    else:
        stale = [_beside(graph, some, mode) for graph, some in zip(graphs, changed, strict=True)]
    while any(stale):
        looks: dict[int, dict[Look, list[set[int]]]] = {}
        for n, (graph, own) in enumerate(zip(graphs, colours, strict=True)):
            for i in stale[n]:
                # Sorted, so that the order the neighbours were written in does not matter.
                around = tuple(sorted(own[j] for j in graph.neighbours[i]))
                groups = looks.setdefault(own[i], {})
                look = around, _hand(graph, own, i, mode)
                groups.setdefault(look, [set() for _ in graphs])[n].add(i)
        moved: list[set[int]] = [set() for _ in graphs]
        # Sorted, so that both graphs hand out the same new colours in the same order.
        for colour in sorted(looks):
            groups = looks[colour]
            for parts in groups.values():
                if any(len(part) != len(parts[0]) for part in parts):
                    return False
            order = sorted(groups)
            if sum(len(parts[0]) for parts in groups.values()) == len(cells[colour][0]):
                # Every atom of this colour was looked at, so one group can keep it. The largest
                # does, to leave the fewest atoms to look at next.
                order.remove(max(order, key=lambda look: len(groups[look][0])))
            for look in order:
                cells[fresh] = groups[look]
                for n, part in enumerate(groups[look]):
                    cells[colour][n] -= part
                    moved[n] |= part
                    for i in part:
                        colours[n][i] = fresh
                fresh += 1
        stale = [_beside(graph, some, mode) for graph, some in zip(graphs, moved, strict=True)]
    return True


Look = tuple[tuple[int, ...], tuple[int, ...]]


def _beside(graph: Graph, changed: Iterable[int], mode: int) -> set[int]:
    """The atoms that may look different once these have changed colour."""
    found = {j for i in changed for j in graph.neighbours[i]}
    if mode == _FULL and graph.sides:
        # The side stated at one end of a double bond also depends on what is at the other.
        found.update(*(ends for ends in graph.sides if not ends.isdisjoint(found)))
    return found


def _hand(graph: Graph, colours: Colours, i: int, mode: int = _FULL) -> tuple[int, ...]:
    """The hand or sides stated at an atom, told by colours instead of by the order written.

    Atoms of the same colour cannot be told apart, so while two neighbours share one, the hand
    is `_UNSETTLED`.
    """
    if mode != _FULL or i not in graph.marked:
        return ()
    found = []
    if turn := graph.turns[i]:
        around = [colours[j] for j in graph.neighbours[i]]
        distinct = len(set(around)) == len(around)
        found.append(turn * parity(around) if distinct else _UNSETTLED)
    found += (_side(graph, colours, ends) for ends in graph.sides if i in ends)
    return tuple(found)


def _side(graph: Graph, colours: Colours, ends: Ends) -> int:
    """Whether the neighbours with the highest colours at each end of a bond share a side."""
    *marked, same = graph.sides[ends]
    for end, (other,) in ((end, ends - {end}) for end in ends):
        rest = [j for j in graph.neighbours[end] if j != other]
        if len({colours[j] for j in rest}) < len(rest):
            return _UNSETTLED
        same ^= max(rest, key=colours.__getitem__) not in marked
    return int(same)


def parity(values: Sequence[int]) -> int:
    """1 if it takes an even number of swaps to sort these values, and -1 if odd."""
    return -1 if sum(x > y for x, y in combinations(values, 2)) % 2 else 1


def _split_twins(graphs: Sequence[Graph], colours: list[Colours]) -> None:
    """Tell apart atoms that hang from the same atom and look alike, such as H in CH4.

    Swapping two of them changes nothing unless the atom they hang from has a stated hand, so
    any order will do, and the search need not try the others.
    """
    # Multiplying leaves room to add a rank below `size` without clashing with another colour.
    size = max((len(joined) for joined in graphs[0].neighbours), default=0) + 1
    for graph, own in zip(graphs, colours, strict=True):
        split = [colour * size for colour in own]
        for i, joined in enumerate(graph.neighbours):
            seen: Counter[int] = Counter()
            for j in joined:
                if len(graph.neighbours[j]) == 1 and i not in graph.marked:
                    split[j] += seen[own[j]]
                    seen[own[j]] += 1
        own[:] = split


def _widest_choice(graph: Graph, colours: Colours, mode: int) -> list[int]:
    """Atoms that share a colour, or nothing if each has its own.

    Neighbours of an atom with an unsettled hand come first: if the hands cannot be made to
    agree, this finds out before trying everything else.
    """
    cells: dict[int, list[int]] = {}
    for i, colour in enumerate(colours):
        cells.setdefault(colour, []).append(i)
    shared = [cell for cell in cells.values() if len(cell) > 1]
    if not shared or mode != _FULL:
        return min(shared, key=len, default=[])
    # Failing early on these prunes the most, since a wrong choice there is found out at once.
    near = {
        j
        for i in graph.marked
        if _UNSETTLED in _hand(graph, colours, i)
        for j in (i, *graph.neighbours[i])
    }
    return min(shared, key=lambda cell: (near.isdisjoint(cell), len(cell)))


def holds(a: Graph, b: Graph, found: Sequence[int], mode: int = _FULL) -> bool:
    """Whether pairing atom `i` of `a` with atom `found[i]` of `b` shows they are the same.

    This does not rely on how the pairing was found.
    """
    if sorted(found) != list(range(len(b.atoms))) or len(a.atoms) != len(b.atoms):
        return False
    for i, j in enumerate(found):
        if a.atoms[i].element != b.atoms[j].element:
            return False
        if {found[k] for k in a.neighbours[i]} != set(b.neighbours[j]):
            return False
        if mode == _IGNORED:
            continue
        if bool(a.turns[i]) != bool(b.turns[j]):
            return False
        if mode == _FULL and a.turns[i]:
            place = {k: n for n, k in enumerate(b.neighbours[j])}
            if a.turns[i] * parity([place[found[k]] for k in a.neighbours[i]]) != b.turns[j]:
                return False
    # Translate each double bond of `a` into the atoms of `b` before comparing with its sides.
    moved = {frozenset(found[i] for i in ends): side for ends, side in a.sides.items()}
    if mode != _IGNORED and moved.keys() != b.sides.keys():
        return False
    if mode == _FULL:
        for ends, (x, y, same) in moved.items():
            *marked, expected = b.sides[ends]
            # Each end has at most one other neighbour, on the opposite side.
            if same ^ (found[x] not in marked) ^ (found[y] not in marked) != expected:
                return False
    return True
