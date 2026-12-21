"""Reading InChI, the identifier that IUPAC defines for a molecule.

An InChI does not say which bonds are double, so they are worked out here. It may also leave
open which atoms some hydrogens are on. Every possible place is then tried, and the text is
refused if they give different molecules. Totum does not write InChI: what counts as correct
is defined by what the official program prints.

The layers are described in Heller et al. 2015 (https://doi.org/10.1186/s13321-015-0068-4).
"""

import re
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field, replace
from itertools import combinations_with_replacement, product

from totum.chemistry.bonding import bonds_missing, checked
from totum.chemistry.elements import ELEMENTS, Element
from totum.chemistry.graphs import Atom, Ends, Graph
from totum.chemistry.species import Species
from totum.errors import ChemError

_HYDROGEN = ELEMENTS["H"]
_SWAPPED = {"+": "-", "-": "+"}


@dataclass(frozen=True)
class _Layers:
    """What an InChI says. Atoms are numbered from 0, and hydrogens are counts on them."""

    text: str
    elements: tuple[Element, ...]
    neighbours: tuple[tuple[int, ...], ...]
    hydrogens: tuple[int, ...]
    shared: tuple[tuple[int, tuple[int, ...]], ...] = ()
    """Hydrogens that could be on any of several atoms."""
    charge: int = 0
    protons: int = 0
    """Protons added, or taken away if negative, without saying where."""
    turns: Mapping[int, str] = field(default_factory=dict)
    sides: Mapping[tuple[int, int], str] = field(default_factory=dict)
    heavy: Mapping[int, int] = field(default_factory=dict)
    """How many hydrogens on an atom are deuterium."""

    def fail(self, why: str) -> ChemError:
        """The error to raise for this InChI, saying why it cannot be read."""
        return _fail(self.text, why)


def _fail(text: str, why: str) -> ChemError:
    return ChemError(f"cannot read the InChI '{text}': {why}")


def read_inchi(text: str) -> Species:
    """Read a molecule or ion from InChI, such as `InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3`.

    InChI treats some molecules as one, such as an amino acid and the form of it with a charge
    at each end. This gives the one with the fewest charges.
    """
    if not isinstance(text, str) or not text.startswith(("InChI=1S/", "InChI=1/")):
        raise ChemError(f"an InChI is text that starts with InChI=1S/, not {text!r}")
    if text.removeprefix("InChI=1S/") == "p+1":
        return Species.drawn(Graph((Atom(_HYDROGEN, 1),), ((),), {}, (0,), {}))
    layers = _read_layers(text)
    found: list[Graph] = []
    fewest = None
    for hydrogens in _places(layers):
        drawing = _draw_bonds(layers, hydrogens)
        if drawing is None:
            continue
        charged = sum(charge != 0 for charge in drawing[1])
        if fewest is None or charged < fewest:
            found, fewest = [], charged
        if charged == fewest:
            found.append(_build(layers, hydrogens, *drawing))
    if not found:
        raise layers.fail(
            "no drawing of it has all electrons in pairs; InChI does not record unpaired ones, "
            "so draw it with unpaired= instead"
        )
    # Handedness may depend on where a hydrogen is, so it is checked once that is known.
    first = Species.drawn(found[0])
    if any(Species.drawn(other) != first for other in found[1:]):
        raise layers.fail(
            "it does not say which atoms some hydrogens are on, and the choice makes different "
            "molecules; read a SMILES instead"
        )
    checked(found[0], f"'{text}'")
    return first


_FORMULA = re.compile(r"([A-Z][a-z]?)(\d*)")
_NUMBERS = r"\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*"
_HUNG = re.compile(rf"({_NUMBERS})H(\d*)(?:,|$)|\(H(\d*),([\d,]+)\),?")


def _read_layers(text: str) -> _Layers:
    """Split the text into layers and read each of them."""
    _, formula, *rest = text.split("/")
    if not re.fullmatch(rf"(?:{_FORMULA.pattern})+", formula):
        raise _fail(text, f"its formula '{formula}' is not that of one substance")
    counts = {symbol: int(n or 1) for symbol, n in _FORMULA.findall(formula)}
    if unknown := [symbol for symbol in counts if symbol not in ELEMENTS]:
        raise _fail(text, f"there is no element {unknown[0]}")
    total = counts.pop("H", 0)
    elements = [ELEMENTS[symbol] for symbol, n in counts.items() for _ in range(n)]
    if not elements:
        # Hydrogen is only numbered when there is nothing else, and then one hangs on the other.
        elements, total = [_HYDROGEN], total - 1
    if metal := next((e for e in elements if bonds_missing(e, 0, 0) is None), None):
        raise _fail(text, f"InChI does not keep the bonds of metals such as {metal}")

    found: dict[str, str] = {}
    for layer in rest:
        kind, value = layer[:1], layer[1:]
        if kind not in tuple("chqpbtmsi") or kind in found or "i" in found:
            raise _fail(text, f"the layer '/{layer}' is not supported")
        found[kind] = value
    if found.get("s", "1") != "1":
        raise _fail(text, "it gives handedness only relative to itself, or for a mixture")

    size = len(elements)
    neighbours = _read_bonds(text, found.get("c", ""), size)
    hydrogens, shared = _read_hydrogens(text, found.get("h", ""), size)
    if sum(hydrogens) + sum(n for n, _ in shared) != total:
        raise _fail(text, f"its layers do not place the {total} hydrogens in its formula")
    turns = _read_marks(text, found.get("t", ""), r"(\d+)", size)
    if found.get("m", "0") not in ("0", "1"):
        raise _fail(text, f"the layer '/m{found['m']}' is not supported")
    if found.get("m") == "1":
        turns = {at: _SWAPPED[mark] for at, mark in turns.items()}
    layers = _Layers(
        text,
        tuple(elements),
        neighbours,
        hydrogens,
        shared,
        _whole(text, found.get("q", "0")),
        _whole(text, found.get("p", "0")),
        {at: mark for (at,), mark in turns.items()},
        {
            (a, b): m
            for (a, b), m in _read_marks(text, found.get("b", ""), r"(\d+)-(\d+)", size).items()
        },
    )
    return _with_isotopes(layers, found["i"]) if "i" in found else layers


def _whole(text: str, value: str) -> int:
    if not re.fullmatch(r"[+-]?\d+", value):
        raise _fail(text, f"'{value}' is not a charge")
    return int(value)


def _at(text: str, number: str, size: int) -> int:
    if not 1 <= int(number) <= size:
        raise _fail(text, f"there is no atom {number}")
    return int(number) - 1


def _read_bonds(text: str, layer: str, size: int) -> tuple[tuple[int, ...], ...]:
    """Read which atoms are joined, such as `1-2(4)3` for a centre 2 with three neighbours."""
    neighbours: list[list[int]] = [[] for _ in range(size)]
    tokens = re.findall(r"\d+|[-(),]", layer)
    if "".join(tokens) != layer:
        raise _fail(text, f"the layer '/c{layer}' is not supported")
    last: int | None = None
    branches: list[int] = []
    for token in tokens:
        if token.isdigit():
            at = _at(text, token, size)
            if last is not None:
                if at == last or at in neighbours[last]:
                    raise _fail(text, "it joins two atoms twice, or one to itself")
                neighbours[last].append(at)
                neighbours[at].append(last)
            last = at
        elif token == "(" and last is not None:
            branches.append(last)
        elif token == "," and branches:
            last = branches[-1]
        elif token == ")" and branches:
            last = branches.pop()
        elif token != "-" or last is None:
            raise _fail(text, f"the layer '/c{layer}' is not supported")
    seen, queue = {0}, [0]
    for i in queue:
        queue += (new := [j for j in neighbours[i] if j not in seen])
        seen.update(new)
    if len(seen) != size:
        raise _fail(text, "some of its atoms are joined to nothing")
    return tuple(tuple(sorted(joined)) for joined in neighbours)


def _read_hydrogens(
    text: str, layer: str, size: int
) -> tuple[tuple[int, ...], tuple[tuple[int, tuple[int, ...]], ...]]:
    """Read how many hydrogens are on each atom, and which are shared between several."""
    counts, shared, position = [0] * size, [], 0
    while position < len(layer):
        item = _HUNG.match(layer, position)
        if item is None:
            raise _fail(text, f"the layer '/h{layer}' is not supported")
        position = item.end()
        numbers, each, several, among = item.groups()
        if among:
            shared.append((int(several or 1), tuple(_at(text, n, size) for n in among.split(","))))
            continue
        for part in numbers.split(","):
            first, _, last = part.partition("-")
            for at in range(_at(text, first, size), _at(text, last or first, size) + 1):
                counts[at] += int(each or 1)
    return tuple(counts), tuple(shared)


def _read_marks(text: str, layer: str, atoms: str, size: int) -> dict[tuple[int, ...], str]:
    """Read + and - marks on atoms or bonds, leaving out those that are marked unknown."""
    marks = {}
    for part in layer.split(",") if layer else []:
        item = re.fullmatch(atoms + r"([-+?u])", part)
        if item is None:
            raise _fail(text, f"the mark '{part}' is not supported")
        *numbers, mark = item.groups()
        if mark in _SWAPPED:
            marks[tuple(_at(text, n, size) for n in numbers)] = mark
    return marks


def _with_isotopes(layers: _Layers, layer: str) -> _Layers:
    """Read isotopes, such as `1+1,2D2`. A shift counts from the rounded usual weight."""
    elements, heavy = list(layers.elements), {}
    for part in layer.split(","):
        item = re.fullmatch(r"(\d+)([+-]\d+)?(?:D(\d*))?", part)
        if item is None or item.end() == item.end(1):
            raise layers.fail(f"the isotopes '{part}' are not supported")
        at = _at(layers.text, item[1], len(elements))
        if item[2]:
            weight = elements[at].weight
            if weight is None:
                raise layers.fail(f"{elements[at]} has no usual weight to count an isotope from")
            elements[at] = elements[at].of_mass(round(weight) + int(item[2]))
        if item[3] is not None:
            heavy[at] = int(item[3] or 1)
            if heavy[at] > layers.hydrogens[at]:
                raise layers.fail("it has more deuterium than hydrogen on an atom")
    return replace(layers, elements=tuple(elements), heavy=heavy)


_MOST_PLACES = 500


def _places(layers: _Layers) -> Iterator[tuple[int, ...]]:
    """Every way to put the hydrogens on the atoms that the text allows."""
    choices = [list(combinations_with_replacement(among, n)) for n, among in layers.shared]
    acidic = [i for i, e in enumerate(layers.elements) if e.symbol not in ("C", "H")]
    moves = list(combinations_with_replacement(acidic, abs(layers.protons)))
    size = len(moves)
    for choice in choices:
        size *= len(choice)
    if size > _MOST_PLACES:
        raise layers.fail("it leaves too many places open for its hydrogens")
    seen = set()
    for *picked, moved in product(*choices, moves):
        counts = list(layers.hydrogens)
        for group in picked:
            for i in group:
                counts[i] += 1
        for i in moved:
            counts[i] += 1 if layers.protons > 0 else -1
        if min(counts) >= 0 and tuple(counts) not in seen:
            seen.add(tuple(counts))
            yield tuple(counts)


_MOST_STEPS = 20_000
_MOST_PAIRS = 4


def _draw_bonds(
    layers: _Layers, hydrogens: Sequence[int]
) -> tuple[Mapping[Ends, int], tuple[int, ...]] | None:
    """Choose an order for each bond and a charge for each atom, with as few charges as possible.

    Any drawing that works will do: equality looks at the atoms that are joined and at the net
    charge, not at how a drawing shares them out.
    """
    charge = layers.charge + layers.protons
    for pairs in range(_MOST_PAIRS + 1):
        found = _draw_with(layers, hydrogens, charge, abs(charge) + 2 * pairs)
        if found is not None:
            return found
    return None


def _draw_with(
    layers: _Layers, hydrogens: Sequence[int], charge: int, most: int
) -> tuple[Mapping[Ends, int], tuple[int, ...]] | None:
    """Try to draw the bonds with at most this many charged atoms."""
    neighbours, size = layers.neighbours, len(layers.elements)
    # For each atom, the charges it may have, each with how many more bonds it then needs.
    options: list[list[tuple[int, int]]] = []
    for i, element in enumerate(layers.elements):
        bonds = len(neighbours[i]) + hydrogens[i]
        if not bonds:
            options.append([(charge, 0)])
            continue
        options.append(
            [
                (own, more)
                for own in (0, -1, 1)
                for more in range(4)
                if bonds_missing(element, own, bonds + more) == 0
            ]
        )
    extra: dict[Ends, int] = {}
    charges: dict[int, int] = {}
    steps = [_MOST_STEPS]

    def ways(i: int) -> list[tuple[int, dict[Ends, int]]]:
        """The charges atom `i` can have, with what that needs of its undecided bonds."""
        ends = [frozenset((i, j)) for j in neighbours[i]]
        free = [e for e in ends if e not in extra]
        fixed = sum(extra[e] for e in ends if e in extra)
        full = sum(c != 0 for c in charges.values()) >= most
        found = []
        for own, more in options[i]:
            if own and full:
                continue
            for split in (
                product(range(3), repeat=len(free)) if more > fixed else [(0,) * len(free)]
            ):
                if sum(split) + fixed == more:
                    found.append((own, dict(zip(free, split, strict=True))))
        return found

    def solve(known: dict[int, list[tuple[int, dict[Ends, int]]]]) -> bool:
        """Settle the atoms in `known` one at a time, backtracking; whether all could be settled.

        Raises `ChemError` once the search has taken too many steps.
        """
        if not known:
            return sum(charges.values()) == charge and _charges_meet(neighbours, charges)
        steps[0] -= 1
        if steps[0] < 0:
            raise layers.fail("it is too complicated to work out its double bonds")
        i = min(known, key=lambda i: len(known[i]))
        for own, split in known[i]:
            extra.update(split)
            charges[i] = own
            rest = {j: w for j, w in known.items() if j != i}
            beside = rest if own else [j for j in neighbours[i] if j in rest]
            rest.update({j: ways(j) for j in list(beside)})
            if all(rest.values()) and solve(rest):
                return True
            del charges[i]
            for e in split:
                del extra[e]
        return False

    start = {i: ways(i) for i in range(size)}
    try:
        if not all(start.values()) or not solve(start):
            return None
    except RecursionError:
        raise layers.fail("it is too large to work out its double bonds") from None
    return {e: 1 + more for e, more in extra.items()}, tuple(charges[i] for i in range(size))


def _charges_meet(neighbours: Sequence[Iterable[int]], charges: Mapping[int, int]) -> bool:
    """Whether charges beyond the net one sit beside opposite ones, as in a nitro group.

    Two far apart would more likely be two unpaired electrons, which InChI does not record.
    """
    net = sum(charges.values())
    return all(
        any(charges[j] * own < 0 for j in neighbours[i])
        for i, own in charges.items()
        if own * net < 0 or (own and not net)
    )


def _build(
    layers: _Layers,
    hydrogens: Sequence[int],
    orders: Mapping[Ends, int],
    charges: Sequence[int],
) -> Graph:
    """Put the pieces together, with hydrogens listed before the other neighbours."""
    atoms = [Atom(e, c) for e, c in zip(layers.elements, charges, strict=True)]
    neighbours = [list(joined) for joined in layers.neighbours]
    orders = dict(orders)
    for i, count in enumerate(hydrogens):
        for n in range(count):
            at = len(atoms)
            isotope = _HYDROGEN.of_mass(2) if n < layers.heavy.get(i, 0) else _HYDROGEN
            atoms.append(Atom(isotope))
            neighbours[i].insert(0, at)
            neighbours.append([i])
            orders[frozenset((i, at))] = 1
    turns = [0] * len(atoms)
    for i, mark in layers.turns.items():
        # A lone pair counts as the lowest neighbour here, but as the second one in a `Graph`.
        turns[i] = 1 if (mark == "+") == (len(neighbours[i]) == 4) else -1
    sides = {}
    for (i, j), mark in layers.sides.items():
        # The mark is about the neighbour with the highest number at each end.
        x, y = (
            max((k for k in layers.neighbours[a] if k != b), default=-1)
            for a, b in ((i, j), (j, i))
        )
        x = x if x >= 0 else neighbours[i][0]
        y = y if y >= 0 else neighbours[j][0]
        sides[frozenset((i, j))] = x, y, mark == "-"
    return Graph(tuple(atoms), tuple(map(tuple, neighbours)), orders, tuple(turns), sides)
