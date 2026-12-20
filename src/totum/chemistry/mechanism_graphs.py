"""Drawings of molecules as the mechanism search handles them.

Plumbing between `Species` and the `Graph` that `mechanisms.py` moves electrons on: take a
molecule's drawing, join several into one, put the bonds back after electrons have moved,
split the result into molecules, and compare products. It also counts the electrons on each
atom and in each bond, which `mechanisms.py` uses to re-check a result without trusting how
the search made it.
"""

from collections import Counter
from collections.abc import Hashable, Mapping, Sequence
from dataclasses import replace

from totum.chemistry.bonding import checked, outer_electrons
from totum.chemistry.drawings import Part, Way
from totum.chemistry.graphs import Atom, Ends, Graph, meaningless_mark, without_marks
from totum.chemistry.smiles import write_smiles
from totum.chemistry.species import Reaction, Species
from totum.errors import ChemError, UnstatedError


def _graph(species: Species) -> Graph:
    """The drawing of a molecule, since a formula does not say what is joined to what."""
    if species.graph is not None:
        return species.graph
    if sum(species.atoms.values()) != 1:
        raise ChemError(
            f"{species} is only a formula; draw its bonds, so that its sites can be found"
        )
    # A single atom has no bonds to draw.
    (element,) = species.atoms
    outer = outer_electrons(element)
    if outer is not None and (outer - species.charge) % 2:
        raise ChemError(
            f"{species} has an odd number of electrons, so one is alone; "
            f"write {element}(unpaired=1), with any charge"
        )
    return Graph((Atom(element, species.charge),), ((),), {}, (0,), {})


def _together(graphs: Sequence[Graph]) -> tuple[Graph, list[int]]:
    """Several molecules as one drawing, and which of them each atom belongs to."""
    atoms: list[Atom] = []
    neighbours: list[tuple[int, ...]] = []
    orders: dict[Ends, int] = {}
    turns: list[int] = []
    sides: dict[Ends, tuple[int, int, bool]] = {}
    owner: list[int] = []
    for which, graph in enumerate(graphs):
        shift = len(atoms)
        atoms += graph.atoms
        neighbours += (tuple(j + shift for j in joined) for joined in graph.neighbours)
        orders |= {frozenset(i + shift for i in e): pairs for e, pairs in graph.orders.items()}
        turns += graph.turns
        for ends, (x, y, same) in graph.sides.items():
            sides[frozenset(i + shift for i in ends)] = x + shift, y + shift, same
        owner += [which] * len(graph.atoms)
    return Graph(tuple(atoms), tuple(neighbours), orders, tuple(turns), sides), owner


def _rejoined(
    atoms: Sequence[Atom],
    before: Graph,
    orders: Mapping[Ends, int],
    flips: set[int],
    keeps: set[int],
) -> Graph:
    """The drawing with these bonds in place of the ones it had."""
    neighbours: list[tuple[int, ...]] = []
    turns: list[int] = []
    for i, old in enumerate(before.neighbours):
        new = {j for ends in orders if i in ends for j in ends if j != i}
        gone, come = [j for j in old if j not in new], sorted(new - set(old))
        if len(gone) == len(come) == 1:
            # The new neighbour takes the place of the old one in the order written.
            neighbours.append(tuple(come[0] if j in gone else j for j in old))
            turns.append(before.turns[i] * (-1 if i in flips else 1 if i in keeps else 0))
        else:
            neighbours.append((*(j for j in old if j in new), *come))
            turns.append(0 if gone or come else before.turns[i])
    sides = {
        ends: side
        for ends, side in before.sides.items()
        if orders.get(ends) == 2
        and all(set(neighbours[i]) == set(before.neighbours[i]) for i in ends)
    }
    return Graph(tuple(atoms), tuple(neighbours), orders, tuple(turns), sides)


def _split(whole: Graph) -> list[Species]:
    """The separate molecules of a drawing, each of them checked."""
    left, found = set(range(len(whole.atoms))), []
    while left:
        part, reached = {min(left)}, [min(left)]
        for i in reached:
            fresh = set(whole.neighbours[i]) - part
            part |= fresh
            reached += sorted(fresh)
        left -= part
        place = {i: n for n, i in enumerate(sorted(part))}
        graph = Graph(
            tuple(whole.atoms[i] for i in place),
            tuple(tuple(place[j] for j in whole.neighbours[i]) for i in place),
            {frozenset(place[i] for i in e): n for e, n in whole.orders.items() if e <= part},
            tuple(whole.turns[i] for i in place),
            {
                frozenset(place[i] for i in e): (place[x], place[y], same)
                for e, (x, y, same) in whole.sides.items()
                if e <= part
            },
        )
        graph = _without_empty_marks(graph)
        formula = "".join(f"{e}{n if n > 1 else ''}" for e, n in graph.elements.items())
        found.append(Species.drawn(checked(graph, formula)))
    return found


def _agree(one: Reaction, other: Reaction, given: Graph, parts: Sequence[Part]) -> bool:
    """Whether two reactions of the same molecules make the same ones."""
    try:
        return one.products == other.products
    except UnstatedError as error:
        # A side is stated of a double bond. In another standard drawing that bond is single and
        # the double one is elsewhere, with no side stated, so its product cannot have one.
        raise ChemError(
            f"two ways to do this may both make {one.products}, but only one of them says the hand "
            "of an atom or the side of a double bond; a side cannot be told where another "
            "standard drawing has that double bond elsewhere, so "
            f"draw {' and '.join(_with_fewer_marks(given, parts))} without those marks"
        ) from error


def _with_fewer_marks(given: Graph, parts: Sequence[Part]) -> list[str]:
    """The molecules that state something that others of their drawings cannot, without it.

    These are the sides of double bonds that are single in some standard drawing. If there are
    none, the mechanism itself loses a hand or a side, and then all marks have to go.
    """
    moving = {
        ends
        for ends in given.sides
        if any(way.orders.get(ends, 2) != 2 for part in parts for way in part.ways)
    }
    sides = {ends: side for ends, side in given.sides.items() if ends not in moving}
    fewer = replace(given, sides=sides) if moving else without_marks(given)
    return [
        write_smiles(after)
        for before, after in zip(_split(given), _split(fewer), strict=True)
        if _graph(before).marked != _graph(after).marked
    ]


def _electrons(graph: Graph) -> Counter[frozenset[int]]:
    """How many electrons are on each atom alone, and in each bond."""
    found = Counter({ends: 2 * pairs for ends, pairs in graph.orders.items()})
    for i, atom in enumerate(graph.atoms):
        found[frozenset((i,))] = atom.element.number - atom.charge
    for ends, pairs in graph.orders.items():
        for i in ends:
            found[frozenset((i,))] -= pairs
    return found


_AS_DRAWN = Way({}, {})


def _order(graph: Graph, way: Way, ends: Ends) -> int:
    """How many pairs a bond shares when the part at one end is drawn in this way."""
    return way.orders.get(ends, graph.orders.get(ends, 0))


def _moved_on(part: Part, shift: int) -> Part:
    """The same part, for a molecule whose atoms come after `shift` others."""
    return Part(
        frozenset(i + shift for i in part.members),
        tuple(
            Way(
                {i + shift: atom for i, atom in way.atoms.items()},
                {frozenset(i + shift for i in ends): n for ends, n in way.orders.items()},
            )
            for way in part.ways
        ),
        part.too_many,
    )


def _looks(products: Sequence[Species]) -> Hashable:
    """Something that is the same for equal products, to compare only those that may be equal."""
    found = []
    for species in products:
        graph = _graph(species)
        looks: list[Hashable] = [(a.element.number, a.element.isotope) for a in graph.atoms]
        for _ in range(4):
            looks = [
                hash((looks[i], tuple(sorted(hash(looks[j]) for j in near))))
                for i, near in enumerate(graph.neighbours)
            ]
        found.append((graph.charge, graph.unpaired, tuple(sorted(map(hash, looks)))))
    return tuple(sorted(found))


def _without_empty_marks(graph: Graph) -> Graph:
    """Drop the hands and sides that no longer mean anything, such as that of CH2 from CHBr."""
    while (i := meaningless_mark(graph)) is not None:
        turns = tuple(0 if j == i else turn for j, turn in enumerate(graph.turns))
        sides = {ends: side for ends, side in graph.sides.items() if i not in ends}
        graph = replace(graph, turns=turns, sides=sides)
    return graph
