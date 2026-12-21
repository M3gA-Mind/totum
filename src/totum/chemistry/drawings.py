"""Every standard way to draw one molecule.

Two drawings are equal when their atoms are joined alike (see `graphs`), so a benzene ring can be
drawn in two ways, and an allyl cation can have its charge at either end. What is said about a
molecule must not hang on which of them was typed. `standard` finds them all.

A standard drawing is one with the fewest charges and, among those, the fewest bonds beyond the
eight electrons around an atom. A carbon with only six is no reason to leave a drawing out: the
cation of a chloride with an oxygen beside it is drawn with C+ when the chloride has just left, and
with C=O+ by most books, and a mechanism must take what another one made. This depends only on how
the atoms are joined and on the charge and unpaired electrons of the whole, so equal molecules have
the same standard drawings."""

from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, replace
from itertools import product

from totum.chemistry.bonding import bonds_missing, outer_electrons
from totum.chemistry.graphs import Atom, Ends, Graph, without_marks
from totum.chemistry.smiles import write_smiles
from totum.chemistry.species import Species
from totum.errors import ChemError


@dataclass(frozen=True)
class Way:
    """One way to place the bonds, charges, and unpaired electrons of some atoms."""

    atoms: Mapping[int, Atom]
    orders: Mapping[Ends, int]


@dataclass(frozen=True)
class Part:
    """Atoms whose bonds and charges depend on each other, and every way to draw them."""

    members: frozenset[int]
    ways: tuple[Way, ...]
    too_many: bool = False
    """Whether there are more ways than are listed."""


Cost = tuple[int, int]
"""How many charges a drawing has, and how many bonds beyond eight electrons."""
Whole = tuple[int, int]
"""The charge and the unpaired electrons of some atoms together."""

MOST_WAYS = 4_000
_FREE: Cost = (0, 0)


class _Enough(Exception):
    """There are too many ways to list, and none is better than those found."""


@dataclass(frozen=True)
class _State:
    """A charge, unpaired electrons, and number of bonds that an atom can have."""

    charge: int
    unpaired: int
    bonds: int
    cost: Cost


def standard(graph: Graph, name: str) -> tuple[Part, ...]:
    """The parts of a molecule, each with its standard drawings. Any way of one goes with any other.

    Raises `ChemError` if the drawing given is not a standard one. A part with more than
    `MOST_WAYS` drawings is marked, as that only matters where something happens to it. If the
    charges or single electrons of the molecule could be there too, it is refused instead.
    """
    given = _cost_of(graph)
    for charges in range(abs(graph.charge), given[0] + 1, 2):
        states = [_states(graph, i, charges) for i in range(len(graph.atoms))]
        if not all(states):
            continue
        options = [
            (part, *_ways(graph, part, states, charges, name)) for part in _parts(graph, states)
        ]
        best = _cheapest(options, (graph.charge, graph.unpaired), charges, name)
        if best is None:
            continue
        cost, choices = best
        parts = _joined(options, choices, name)
        if cost < given:
            better = drawn_as(without_marks(graph), [part.ways[0] for part in parts])
            marks = ", with the hands and sides that you know" if graph.is_handed else ""
            raise ChemError(
                f"draw {name} {_advice(given, cost)}, such as "
                f"{write_smiles(Species.drawn(better))}{marks}"
            )
        return parts
    raise AssertionError(f"the drawing of {name} is not among its own drawings")


def _advice(given: Cost, best: Cost) -> str:
    """What to change in a drawing to make it a standard one."""
    if best[0] < given[0]:
        return "with fewer charges"
    return "with fewer double bonds on atoms that have eight electrons"


def _states(graph: Graph, i: int, charges: int) -> list[_State]:
    """What an atom can be, given how many others it is joined to."""
    atom, joined = graph.atoms[i], graph.neighbours[i]
    outer = outer_electrons(atom.element)
    if outer is None or not joined:
        # No rule says what else a metal or a lone atom could be, so it stays as it is drawn.
        return [_drawn(graph, i)]
    found = []
    for charge in range(-charges, charges + 1):
        for bonds in range(len(joined), 3 * len(joined) + 1):
            unpaired = bonds_missing(atom.element, charge, bonds)
            if unpaired is not None and 0 <= unpaired <= graph.unpaired:
                found.append(
                    _State(charge, unpaired, bonds, _cost(atom, outer, charge, bonds)),
                )
    return found


def _cost(atom: Atom, outer: int, charge: int, bonds: int) -> Cost:
    """What this atom adds to the cost of a drawing. It has its own electrons and one per bond."""
    full = 2 if atom.element.number <= 2 else 8
    return abs(charge), max(0, outer - charge + bonds - full)


def _drawn(graph: Graph, i: int) -> _State:
    """The state of an atom in the drawing given."""
    atom = graph.atoms[i]
    bonds = sum(graph.orders[frozenset((i, j))] for j in graph.neighbours[i])
    outer = outer_electrons(atom.element)
    cost = (abs(atom.charge), 0) if outer is None else _cost(atom, outer, atom.charge, bonds)
    return _State(atom.charge, atom.unpaired, bonds, cost)


def _cost_of(graph: Graph) -> Cost:
    return _sum(_drawn(graph, i).cost for i in range(len(graph.atoms)))


def _sum(costs: Iterable[Cost]) -> Cost:
    total = _FREE
    for cost in costs:
        total = total[0] + cost[0], total[1] + cost[1]
    return total


def _parts(graph: Graph, states: Sequence[Sequence[_State]]) -> list[list[int]]:
    """The atoms in groups, so that a bond between two groups is the same in every drawing."""
    free = [
        outer_electrons(graph.atoms[i].element) is not None
        and any(state.bonds > len(graph.neighbours[i]) for state in own)
        for i, own in enumerate(states)
    ]
    parts, seen = [], set()
    for start in range(len(graph.atoms)):
        if start in seen:
            continue
        seen.add(start)
        part = [start]
        for i in part:
            near = [j for j in graph.neighbours[i] if free[i] and free[j] and j not in seen]
            seen.update(near)
            part += near
        parts.append(part)
    return parts


def _ways(
    graph: Graph,
    part: Sequence[int],
    states: Sequence[Sequence[_State]],
    charges: int,
    name: str,
) -> tuple[dict[Whole, tuple[Cost, list[Way]]], bool]:
    """The cheapest ways to draw some atoms, for each charge and unpaired electrons in all.

    The second value says whether there are more of them than are listed.
    """
    members = set(part)
    place = {i: n for n, i in enumerate(part)}
    found: dict[Whole, tuple[Cost, list[Way]]] = {}
    chosen: list[_State] = []
    orders: dict[Ends, int] = {}

    def fill(n: int, spent: int, alone: int) -> None:
        if n == len(part):
            whole = sum(s.charge for s in chosen), alone
            cost = _sum(s.cost for s in chosen)
            known = found.get(whole)
            if known is None or cost < known[0]:
                found[whole] = cost, []
            elif cost > known[0]:
                return
            ways = found[whole][1]
            if len(ways) >= MOST_WAYS:
                if charges or graph.unpaired or cost != _FREE:
                    raise _refused(name)
                # Nothing is cheaper, and with no charge to place there is no other whole to fill.
                raise _Enough
            atoms = {
                i: Atom(graph.atoms[i].element, s.charge, s.unpaired)
                for i, s in zip(part, chosen, strict=True)
            }
            ways.append(Way(atoms, dict(orders)))
            return
        i = part[n]
        around = [j for j in graph.neighbours[i] if j in members]
        later = [j for j in around if place[j] > n]
        # Bonds that leave the part are as drawn, and those to earlier atoms are settled.
        settled = sum(
            orders[frozenset((i, j))] if j in members else graph.orders[frozenset((i, j))]
            for j in graph.neighbours[i]
            if j not in later
        )
        for state in states[i]:
            if spent + state.cost[0] > charges or alone + state.unpaired > graph.unpaired:
                continue
            for shared in _shares(state.bonds - settled, len(later)):
                orders.update((frozenset((i, j)), k) for j, k in zip(later, shared, strict=True))
                chosen.append(state)
                fill(n + 1, spent + state.cost[0], alone + state.unpaired)
                chosen.pop()

    try:
        fill(0, 0, 0)
    except _Enough:
        return found, True
    return found, False


def _refused(name: str) -> ChemError:
    return ChemError(
        f"{name} can be drawn in over {MOST_WAYS} ways, as its charges or single electrons may "
        "be in many places; leave out rings that take no part"
    )


def _shares(bonds: int, count: int) -> Iterator[tuple[int, ...]]:
    """Each way to share out this many pairs among some bonds, one to three for each."""
    if not count:
        if not bonds:
            yield ()
        return
    for first in range(1, min(3, bonds - count + 1) + 1):
        for rest in _shares(bonds - first, count - 1):
            yield first, *rest


Options = Sequence[tuple[Sequence[int], dict[Whole, tuple[Cost, list[Way]]], bool]]


def _cheapest(
    options: Options, whole: Whole, charges: int, name: str
) -> tuple[Cost, list[tuple[Whole, ...]]] | None:
    """The least cost at which the parts add up to the molecule, and each way to share that out."""
    sums: dict[Whole, tuple[Cost, list[tuple[Whole, ...]]]] = {(0, 0): (_FREE, [()])}
    for _, ways, _ in options:
        fresh: dict[Whole, tuple[Cost, list[tuple[Whole, ...]]]] = {}
        for (before, picks), (own, (cost, _)) in product(
            ((k, v) for k, v in sums.items()), ways.items()
        ):
            spent = _sum((picks[0], cost))
            if spent[0] > charges:
                continue
            total = before[0] + own[0], before[1] + own[1]
            known = fresh.get(total)
            if known is None or spent < known[0]:
                fresh[total] = spent, [(*pick, own) for pick in picks[1]]
            elif spent == known[0]:
                known[1].extend((*pick, own) for pick in picks[1])
                if len(known[1]) > MOST_WAYS:
                    raise _refused(name)
        sums = fresh
    return sums.get(whole)


def _joined(options: Options, choices: Sequence[tuple[Whole, ...]], name: str) -> tuple[Part, ...]:
    """The parts with their ways, with those that share a charge between them made into one."""
    varied = [n for n in range(len(options)) if len({choice[n] for choice in choices}) > 1]
    parts = [
        Part(frozenset(members), tuple(ways[choices[0][n]][1]), too_many)
        for n, (members, ways, too_many) in enumerate(options)
        if n not in varied
    ]
    if varied:
        together: list[Way] = []
        for choice in choices:
            for picked in product(*(options[n][1][choice[n]][1] for n in varied)):
                if len(together) >= MOST_WAYS:
                    raise _refused(name)
                atoms: dict[int, Atom] = {}
                orders: dict[Ends, int] = {}
                for way in picked:
                    atoms.update(way.atoms)
                    orders.update(way.orders)
                together.append(Way(atoms, orders))
        parts.append(Part(frozenset(i for n in varied for i in options[n][0]), tuple(together)))
    return tuple(parts)


def drawn_as(graph: Graph, ways: Sequence[Way]) -> Graph:
    """The drawing with some of its parts drawn in these ways."""
    atoms, orders = list(graph.atoms), dict(graph.orders)
    for way in ways:
        for i, atom in way.atoms.items():
            atoms[i] = atom
        orders.update(way.orders)
    return replace(graph, atoms=tuple(atoms), orders=orders)
