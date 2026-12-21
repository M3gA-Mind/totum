"""Telling graphs apart, where symmetry or size makes it hard."""

from random import Random

from totum.chemistry.elements import ELEMENTS
from totum.chemistry.graphs import Atom, Graph, holds, match
from totum.chemistry.matching import pair_up

Edges = list[tuple[int, int]]


def carbon(size: int, edges: Edges, random: Random | None = None) -> Graph:
    """A graph of carbon atoms, listed in a random order if asked."""
    place = list(range(size))
    if random:
        random.shuffle(place)
    joined: list[list[int]] = [[] for _ in place]
    for i, j in edges:
        joined[place[i]].append(place[j])
        joined[place[j]].append(place[i])
    if random:
        for neighbours in joined:
            random.shuffle(neighbours)
    orders = {frozenset((place[i], place[j])): 1 for i, j in edges}
    return Graph((Atom(ELEMENTS["C"]),) * size, tuple(map(tuple, joined)), orders, (0,) * size, {})


def ring(*atoms: int) -> Edges:
    return list(zip(atoms, (*atoms[1:], atoms[0]), strict=True))


def prism(sides: int, twist: bool = False) -> Edges:
    """Two rings joined side by side, or one long ring joined to itself across the middle."""
    rungs = [(i, i + sides) for i in range(sides)]
    if twist:
        return ring(*range(2 * sides)) + rungs
    return ring(*range(sides)) + ring(*range(sides, 2 * sides)) + rungs


PETERSEN = ring(0, 1, 2, 3, 4) + ring(5, 7, 9, 6, 8) + [(i, i + 5) for i in range(5)]


def test_the_order_of_atoms_never_matters() -> None:
    random = Random(0)
    for size, edges in (
        (8, prism(4)),
        (10, PETERSEN),
        (40, prism(20)),
        (12, ring(*range(6)) + ring(*range(6, 12)) + [(0, 6)]),
        (30, [(i, random.randrange(i)) for i in range(1, 30)]),
    ):
        for _ in range(20):
            a, b = carbon(size, edges), carbon(size, edges, random)
            found = match(a, b)
            assert found is not None
            assert holds(a, b, found)


def test_graphs_that_look_alike_from_every_atom_are_told_apart() -> None:
    """Every atom here has three neighbours that have three neighbours, and so on."""
    for sides in (4, 5, 12):
        assert match(carbon(2 * sides, prism(sides)), carbon(2 * sides, prism(sides, True))) is None
    assert match(carbon(10, PETERSEN), carbon(10, prism(5))) is None
    assert match(carbon(6, ring(*range(6))), carbon(6, ring(0, 1, 2) + ring(3, 4, 5))) is None


def test_a_different_number_of_atoms_is_a_different_graph() -> None:
    assert match(carbon(3, ring(0, 1, 2)), carbon(4, ring(0, 1, 2, 3))) is None


def test_the_check_notices_bonds_that_differ() -> None:
    chain, star = carbon(4, [(0, 1), (1, 2), (2, 3)]), carbon(4, [(0, 1), (0, 2), (0, 3)])
    assert holds(chain, chain, (3, 2, 1, 0))
    assert not holds(chain, chain, (1, 0, 2, 3))
    assert not holds(chain, star, range(4))


def test_pairing_up_undoes_earlier_choices() -> None:
    path = {0: [1, 2], 1: [0], 2: [0, 3], 3: [2]}
    assert pair_up(path) == {0: 1, 1: 0, 2: 3, 3: 2}
    assert pair_up({0: [1, 2], 1: [0, 2], 2: [0, 1]}) is None


def test_pairing_up_sees_through_odd_rings() -> None:
    """Checked against trying everything, on small graphs full of odd rings."""

    def possible(left: frozenset[int], edges: set[frozenset[int]]) -> bool:
        if not left:
            return True
        first = min(left)
        return any(
            frozenset((first, j)) in edges and possible(left - {first, j}, edges)
            for j in left
            if j != first
        )

    random = Random(1)
    answers = set()
    for _ in range(600):
        size = random.choice([4, 6, 8])
        edges = {frozenset(random.sample(range(size), 2)) for _ in range(random.randint(3, 12))}
        joined = {i: [j for j in range(size) if frozenset((i, j)) in edges] for i in range(size)}
        pairs = pair_up(joined)
        answers.add(pairs is None)
        assert (pairs is not None) == possible(frozenset(range(size)), edges)
        if pairs is not None:
            assert all(pairs[pairs[i]] == i and pairs[i] in joined[i] for i in range(size))
    assert answers == {True, False}
