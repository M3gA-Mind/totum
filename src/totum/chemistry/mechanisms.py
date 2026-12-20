"""Kinds of reactions: which atoms take part, and where their electrons go.

`site` names an atom that takes part, `arrow` moves electrons from one place to another, and
`mechanism` puts them together. Calling a mechanism with molecules finds every way it can happen to
them. New bonds and charges are never stated. They follow from counting the electrons that moved,
so a mechanism cannot lose an atom, an electron, or a charge.
"""

from collections import Counter, defaultdict
from collections.abc import Hashable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field, replace

from totum.chemistry.bonding import (
    Fragment,
    Order,
    checked,
    electrons_outside_the_core,
    outer_electrons,
    single,
)
from totum.chemistry.drawings import MOST_WAYS, Part, Way, drawn_as, standard
from totum.chemistry.elements import Element
from totum.chemistry.graphs import Atom, Ends, Graph, meaningless_mark, without_marks
from totum.chemistry.smiles import write_smiles
from totum.chemistry.species import Mixture, Reaction, Species, Structure
from totum.errors import ChemError, UnstatedError


@dataclass(frozen=True, eq=False)
class Site:
    """An atom that takes part in a kind of reaction."""

    elements: tuple[Element, ...]
    charge: int
    unpaired: int
    joined: int | None
    hydrogens: int | None

    def __sub__(self, other: object) -> Sites:
        return Sites((self,), ()) - other

    def fits(self, graph: Graph, i: int, atom: Atom) -> bool:
        """Whether atom `i` of a molecule, drawn as `atom`, is what this site asks for."""
        return self.could_fit(graph, i) and (atom.charge, atom.unpaired) == (
            self.charge,
            self.unpaired,
        )

    def could_fit(self, graph: Graph, i: int) -> bool:
        """Whether this could fit atom `i` in some drawing, by what all drawings share."""
        around = graph.neighbours[i]
        hydrogens = sum(graph.atoms[j].element.number == 1 for j in around)
        return (
            any(_is_a(graph.atoms[i].element, element) for element in self.elements)
            and self.joined in (None, len(around))
            and self.hydrogens in (None, hydrogens)
        )

    def __str__(self) -> str:
        return " or ".join(map(str, self.elements))


def _is_a(found: Element, wanted: Element) -> bool:
    """An element stands for each of its isotopes, and an isotope only for itself."""
    return found == wanted or (wanted.isotope is None and found.number == wanted.number)


@dataclass(frozen=True, eq=False)
class Sites:
    """Sites in a chain, with the bonds between them."""

    chain: tuple[Site, ...]
    pairs: tuple[int, ...]
    """How many pairs of electrons each bond along the chain shares."""
    trail: Order | None = None

    def __sub__(self, other: object) -> Sites:
        if isinstance(other, Order):
            if self.trail is not None:
                raise ChemError("two bonds follow each other with no site between them")
            if other.same_side is not None:
                raise ChemError("a bond between sites cannot say which side its neighbours are on")
            return replace(self, trail=other)
        if isinstance(other, Site):
            other = Sites((other,), ())
        if not isinstance(other, Sites):
            raise ChemError(
                f"cannot join {other!r} to a site; make a site of each atom that takes part, "
                "such as site(C) - site(Br)"
            )
        between = (self.trail or single).pairs
        return Sites(self.chain + other.chain, (*self.pairs, between, *other.pairs), other.trail)

    @property
    def bonds(self) -> Iterator[tuple[Site, Site, int]]:
        """Each two sites that are joined, and how many pairs they share."""
        return zip(self.chain, self.chain[1:], self.pairs, strict=False)

    def __str__(self) -> str:
        return " - ".join(map(str, self.chain))


def site(
    *elements: Structure | Fragment,
    charge: int = 0,
    unpaired: int = 0,
    joined: int | None = None,
    hydrogens: int | None = None,
) -> Site:
    """Name an atom that takes part in a kind of reaction, such as `site(Cl, Br, I)`.

    It stands for an atom of one of these elements with this charge and these unpaired electrons.
    `joined` says how many atoms it is joined to, and `hydrogens` how many of them are hydrogen.
    """
    for name, count in (("charge", charge), ("unpaired", unpaired)):
        _whole(name, count, negative=name == "charge")
    for name, limit in (("joined", joined), ("hydrogens", hydrogens)):
        if limit is not None:
            _whole(name, limit)
    found = []
    for wanted in elements:
        if isinstance(wanted, Fragment) and len(wanted.atoms) == 1:
            atom = wanted.atoms[0]
            if atom.charge or atom.unpaired:
                raise ChemError(f"say it of the site: site({atom.element}, charge=...)")
            found.append(atom.element)
            continue
        if not isinstance(wanted, Structure):
            raise ChemError(f"a site is an atom, such as site(C) or site(Cl, Br, I), not {wanted}")
        (element, count), *others = wanted.parts
        if others or count != 1 or not isinstance(element, Element):
            raise ChemError(f"a site is one atom, not {wanted}; name one site for each atom")
        found.append(element)
    if not found:
        raise ChemError("say which element a site is, such as site(C)")
    return Site(tuple(found), charge, unpaired, joined, hydrogens)


def _whole(name: str, count: object, negative: bool = False) -> None:
    """Raise `ChemError` unless this is an `int`: others match no atom, or make a float charge."""
    if not isinstance(count, int) or isinstance(count, bool) or (count < 0 and not negative):
        least = "" if negative else ", 0 or more"
        raise ChemError(f"the {name} of a site is a whole number{least}, not {count!r}")


Place = Site | tuple[Site, Site]
"""Where electrons are: on an atom, or in the bond between two."""


@dataclass(frozen=True)
class Arrow:
    """Electrons that move from one place to another."""

    start: Place
    end: Place
    electrons: int


def arrow(start: Site | Sites, end: Site | Sites, electrons: int = 2) -> Arrow:
    """Move a pair of electrons, as a curly arrow does. `electrons=1` moves a single one.

    A place is an atom, which keeps electrons to itself, or a bond between two atoms. So
    `arrow(a, a - b)` makes a bond with a pair of `a`, `arrow(a - b, b)` breaks one and leaves the
    pair on `b`, and `arrow(a - b, b - c)` moves a bond along.
    """
    if type(electrons) is not int or electrons not in (1, 2):
        raise ChemError(f"an arrow moves one electron or a pair, not {electrons!r}")
    places = _place(start), _place(end)
    first, last = (set(_ends(place)) for place in places)
    if places[0] == places[1] or first == last or not first & last:
        raise ChemError(
            f"electrons cannot go from {start} to {end}; they move between an atom and one of its "
            "bonds, or between two bonds of the same atom"
        )
    return Arrow(*places, electrons)


def _place(value: object) -> Place:
    if isinstance(value, Site):
        return value
    if isinstance(value, Sites) and len(value.chain) == 2 and value.trail is None:
        first, second = value.chain
        if first is not second:
            return first, second
    raise ChemError(f"an arrow joins sites and bonds, such as arrow(a, a - b), not {value}")


def _ends(place: Place) -> tuple[Site, ...]:
    return (place,) if isinstance(place, Site) else place


@dataclass(frozen=True)
class Mechanism:
    """A kind of reaction. Call it with molecules to find every way it happens to them."""

    sites: tuple[Site, ...]
    bonds: Mapping[frozenset[Site], int] = field(hash=False)
    arrows: tuple[Arrow, ...]
    flips: frozenset[Site]
    keeps: frozenset[Site]

    def __call__(self, *molecules: Species | Fragment) -> tuple[Reaction, ...]:
        """Every different reaction of this kind in which each of these molecules takes part."""
        species = [_species(value) for value in molecules]
        if not species:
            raise ChemError("say which molecules react, such as substitution(hydroxide, bromide)")
        graphs = [_graph(s) for s in species]
        whole, owner = _together(graphs)
        parts = [
            _moved_on(part, owner.index(which))
            for which, (graph, s) in enumerate(zip(graphs, species, strict=True))
            for part in standard(graph, str(s))
        ]
        start = Mixture.of((s, 1) for s in species)
        found: dict[Hashable, list[Reaction]] = defaultdict(list)
        listed: list[Reaction] = []
        seen = set()
        for where, ways in self._ways(whole, parts):
            if {owner[i] for i in where} != set(range(len(species))):
                continue
            moved = frozenset(
                (frozenset(where[self.sites.index(s)] for s in _ends(place)), electrons)
                for place, electrons in self._changes().items()
            )
            # Two ways that change the same bonds and atoms of one drawing are one.
            if (key := (moved, frozenset(map(id, ways)))) in seen:
                continue
            seen.add(key)
            drawn = drawn_as(whole, ways)
            _check_placed(self, whole, drawn, where)
            after = self._after(drawn, where)
            _check_moved(self, drawn, where, after)
            products = _split(after)
            result = Reaction(start, Mixture.of((s, 1) for s in products))
            if result.imbalances:
                raise AssertionError(f"a mechanism lost something: {result.imbalances}")
            alike = found[_looks(products)]
            if not any(_agree(result, known, whole, parts) for known in alike):
                alike.append(result)
                listed.append(result)
        return tuple(listed)

    def _changes(self) -> Mapping[Place, int]:
        """How many electrons each atom and bond gains or loses."""
        total: Counter[Place] = Counter()
        for move in self.arrows:
            for place, change in ((move.start, -move.electrons), (move.end, move.electrons)):
                total[_one_way(place, self.sites)] += change
        return total

    def _ways(
        self, graph: Graph, parts: Sequence[Part]
    ) -> Iterator[tuple[tuple[int, ...], tuple[Way, ...]]]:
        """Each choice of an atom for every site, with the same bonds between them.

        A molecule may be drawn in several ways. Only the parts that a site touches matter, so
        each part is drawn in all its ways when the first site lands on it, and then stays so.
        """
        part_of = {i: n for n, part in enumerate(parts) for i in part.members}

        def fill(
            chosen: tuple[int, ...], drawn: dict[int, Way]
        ) -> Iterator[tuple[tuple[int, ...], tuple[Way, ...]]]:
            if len(chosen) == len(self.sites):
                yield chosen, tuple(drawn.values())
                return
            here = self.sites[len(chosen)]
            bonds = [self.bonds.get(frozenset((here, s)), 0) for s in self.sites[: len(chosen)]]
            near = next(
                (graph.neighbours[i] for i, n in zip(chosen, bonds, strict=True) if n), None
            )
            for i in range(len(graph.atoms)) if near is None else near:
                if i in chosen or not here.could_fit(graph, i):
                    continue
                n = part_of.get(i, -1)
                if n >= 0 and parts[n].too_many:
                    raise ChemError(
                        f"a molecule here can be drawn in over {MOST_WAYS} ways, and site "
                        f"{len(chosen) + 1}, {here}, could be anywhere on it; leave out rings "
                        "that take no part, or say more of that site, such as joined= or "
                        "hydrogens="
                    )
                choices = (drawn[n],) if n in drawn else parts[n].ways if n >= 0 else (_AS_DRAWN,)
                for way in choices:
                    joined = [_order(graph, way, frozenset((i, j))) for j in chosen]
                    if joined == bonds and here.fits(graph, i, way.atoms.get(i, graph.atoms[i])):
                        yield from fill((*chosen, i), {**drawn, n: way} if n >= 0 else drawn)

        return fill((), {})

    def _after(self, graph: Graph, where: tuple[int, ...]) -> Graph:
        """The drawing that is left when the electrons have moved, of all the molecules together."""
        at = dict(zip(self.sites, where, strict=True))
        charges = [atom.charge for atom in graph.atoms]
        unpaired = [atom.unpaired for atom in graph.atoms]
        shared = {ends: 2 * pairs for ends, pairs in graph.orders.items()}
        for place, change in self._changes().items():
            if isinstance(place, Site):
                i = at[place]
                self._check_own(graph, i, change, self.sites.index(place))
                charges[i] -= change
                # An odd electron ends what was alone there, or is alone itself.
                unpaired[i] = (unpaired[i] + change) if change % 2 else unpaired[i]
                continue
            ends = frozenset(at[s] for s in place)
            # `_check_changes` saw that this leaves whole pairs, as the bond is the one described.
            shared[ends] = shared.get(ends, 0) + change
            for i in ends:
                # Each atom counts as having half of what it shares.
                charges[i] -= change // 2
        return _rejoined(
            [
                Atom(atom.element, charge, alone)
                for atom, charge, alone in zip(graph.atoms, charges, unpaired, strict=True)
            ],
            graph,
            {ends: n // 2 for ends, n in shared.items() if n},
            {at[s] for s in self.flips},
            {at[s] for s in self.keeps},
        )

    def _check_own(self, graph: Graph, i: int, change: int, n: int) -> None:
        """Raise `ChemError` if an atom gives away electrons that it does not have."""
        if change >= 0:
            return
        atom = graph.atoms[i]
        around = ", ".join(str(graph.atoms[j].element) for j in graph.neighbours[i])
        place = (
            f"site {n + 1}, {self.sites[n]}, was placed on {atom.element} joined to "
            f"{around or 'nothing'}; say more of that site, such as joined= or hydrogens=, if it "
            "should not be there"
        )
        if change % 2 and not atom.unpaired:
            raise ChemError(
                f"{atom.element} has no unpaired electron to give in this mechanism: {place}"
            )
        # Which electrons of a metal bond is not known, so all that it has count as its own.
        outer = outer_electrons(atom.element)
        if outer is None:
            outer = electrons_outside_the_core(atom.element)
        own = (
            outer - atom.charge - sum(graph.orders[frozenset((i, j))] for j in graph.neighbours[i])
        )
        if own - atom.unpaired < -change - change % 2:
            raise ChemError(
                f"{atom.element} has no pair of its own to give in this mechanism: {place}"
            )


def _one_way(place: Place, sites: Sequence[Site]) -> Place:
    """The same bond, whichever of its ends was written first."""
    if isinstance(place, Site):
        return place
    first, second = sorted(place, key=sites.index)
    return first, second


def mechanism(
    sites: Site | Sites | Iterable[Site | Sites],
    *arrows: Arrow,
    flips: Site | Iterable[Site] = (),
    keeps: Site | Iterable[Site] = (),
) -> Mechanism:
    """Describe a kind of reaction: the sites that take part, as they are joined, and the arrows.

    Sites that are not joined in the description must not be joined in the molecule either. An atom
    with a hand that has one neighbour replaced loses it, unless `flips` says that the new one
    comes from the other side, or `keeps` that it takes the same place.
    """
    chains = [sites] if isinstance(sites, Site | Sites) else sites
    if not isinstance(chains, Iterable) or not (chains := list(chains)):
        raise ChemError(f"a mechanism is about sites, such as site(C) - site(Br), not {sites}")
    named: list[Site] = []
    bonds: dict[frozenset[Site], int] = {}
    for chain in chains:
        if isinstance(chain, Site):
            chain = Sites((chain,), ())
        if not isinstance(chain, Sites):
            raise ChemError(f"a mechanism is about sites, such as site(C) - site(Br), not {chain}")
        if chain.trail is not None:
            raise ChemError(f"the {chain.trail.name} bond after {chain} leads nowhere")
        named += (s for s in chain.chain if s not in named)
        for first, second, pairs in chain.bonds:
            if first is second:
                raise ChemError(f"{first} cannot be joined to itself; make two sites")
            ends = frozenset((first, second))
            if bonds.setdefault(ends, pairs) != pairs:
                raise ChemError(f"{chain} joins the same two sites in two ways")
    if not arrows:
        raise ChemError("say how the electrons move, such as arrow(a - b, b)")
    if any(not isinstance(move, Arrow) for move in arrows):
        raise ChemError("after the sites come arrows, such as arrow(a - b, b)")
    flipped, kept = _named(flips), _named(keeps)
    used = {s for move in arrows for place in (move.start, move.end) for s in _ends(place)}
    if unknown := (used | flipped | kept) - set(named):
        raise ChemError(
            f"the site {next(iter(unknown))} is in an arrow, flips, or keeps, "
            "but not among the sites of the mechanism"
        )
    if flipped & kept:
        raise ChemError("a site cannot both flip its hand and keep it")
    described = Mechanism(tuple(named), bonds, arrows, flipped, kept)
    _check_changes(described)
    return described


def _named(value: object) -> frozenset[Site]:
    """The sites given to `flips` or `keeps`: one, or several."""
    listed = [value] if isinstance(value, Site) else value
    if isinstance(listed, Iterable):
        found = list(listed)
        if all(isinstance(s, Site) for s in found):
            return frozenset(found)
    raise ChemError(f"flips and keeps name sites of the mechanism, not {value}")


def _check_changes(described: Mechanism) -> None:
    """Raise `ChemError` if the arrows leave a bond that cannot be, or reach too few of the sites.

    The sites say which bonds there are, so this is known before there is a molecule.
    """
    changes = {place: n for place, n in described._changes().items() if n}
    if not changes:
        raise ChemError("the arrows cancel, so nothing changes; leave out those that go back")
    for place, change in changes.items():
        if isinstance(place, Site):
            continue
        left = 2 * described.bonds.get(frozenset(place), 0) + change
        if left % 2 or not 0 <= left <= 6:
            raise ChemError(
                f"this leaves {left} electrons in the bond between {place[0]} and {place[1]}, and "
                "a bond takes one, two, or three pairs; join the sites as they are in the "
                "molecule, or change the arrows"
            )
    # Sites that are joined are in one molecule. If nothing in it changes, it takes no part.
    reached = {s for place in changes for s in _ends(place)}
    waiting = [s for s in described.sites if s not in reached]
    while near := [
        s for s in waiting if any(frozenset((s, t)) in described.bonds for t in reached)
    ]:
        reached.update(near)
        waiting = [s for s in waiting if s not in near]
    if waiting:
        raise ChemError(
            f"no arrow reaches {' - '.join(map(str, waiting))}, so it takes no part; leave it out"
        )


def _species(value: object) -> Species:
    if isinstance(value, Fragment):
        return Species.drawn(value.graph())
    if isinstance(value, Species):
        return value
    raise ChemError(f"a mechanism needs molecules, such as molecule(C(H * 3) - Br), not {value}")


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


def _check_placed(mechanism: Mechanism, given: Graph, drawn: Graph, where: Sequence[int]) -> None:
    """Raise `AssertionError` unless the sites are on atoms and bonds such as they describe.

    This does not use how the search placed them. It also holds the drawing that was picked
    against the one given: the same atoms, joined alike, with the same charge in all. And each
    molecule has a site on it, as one without takes no part.
    """
    joined: dict[int, set[int]] = {i: set() for i in range(len(given.atoms))}
    for ends in given.orders:
        for i in ends:
            joined[i] |= ends - {i}
    kinds = [atom.element for atom in given.atoms]
    fine = (
        len(set(where)) == len(where) == len(mechanism.sites)
        and kinds == [atom.element for atom in drawn.atoms]
        and given.orders.keys() == drawn.orders.keys()
        and (given.charge, given.unpaired) == (drawn.charge, drawn.unpaired)
    )
    # What can be reached from the sites along bonds is every molecule that takes part.
    reached, waiting = set(where), list(where)
    while waiting:
        fresh = joined[waiting.pop()] - reached
        reached |= fresh
        waiting += fresh
    fine = fine and len(reached) == len(joined)
    for n, (wanted, i) in enumerate(zip(mechanism.sites, where, strict=False)):
        atom, around = drawn.atoms[i], joined[i]
        fine = (
            fine
            and any(_is_a(kinds[i], element) for element in wanted.elements)
            and atom.charge == wanted.charge
            and atom.unpaired == wanted.unpaired
            and (wanted.joined is None or wanted.joined == len(around))
            and (
                wanted.hydrogens is None
                or wanted.hydrogens == len([j for j in around if kinds[j].number == 1])
            )
            and all(
                drawn.orders.get(frozenset((i, j)), 0)
                == mechanism.bonds.get(frozenset((wanted, other)), 0)
                for other, j in zip(mechanism.sites[:n], where[:n], strict=True)
            )
        )
    if not fine:
        raise AssertionError("a mechanism was placed where its sites do not fit")


def _check_moved(mechanism: Mechanism, before: Graph, where: Sequence[int], after: Graph) -> None:
    """Raise `AssertionError` unless what changed between two drawings is what the arrows say.

    This does not use how `after` was made. It counts the electrons that each atom keeps to itself
    and those in each bond, in both drawings, and moves them arrow by arrow.
    """
    at = dict(zip(mechanism.sites, where, strict=True))
    expected, found = _electrons(before), _electrons(after)
    # Besides unpaired electrons an atom keeps whole pairs, unless a metal was drawn without one.
    odd = [
        [(own[frozenset((i,))] - atom.unpaired) % 2 for i, atom in enumerate(graph.atoms)]
        for graph, own in ((before, expected), (after, found))
    ]
    for move in mechanism.arrows:
        for place, change in ((move.start, -move.electrons), (move.end, move.electrons)):
            expected[frozenset(at[s] for s in _ends(place))] += change
    joined = {frozenset((i, j)) for i, near in enumerate(after.neighbours) for j in near}
    if (
        any(expected[place] != found[place] for place in expected.keys() | found.keys())
        or joined != set(after.orders)
        or odd[0] != odd[1]
        or [a.element for a in before.atoms] != [a.element for a in after.atoms]
    ):
        raise AssertionError("a mechanism made something that does not match its arrows")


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
