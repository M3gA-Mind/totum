"""Reading and writing SMILES, the usual way to store a molecule as a line of text.

It follows OpenSMILES (http://opensmiles.org/opensmiles.html). Anything it cannot hold exactly
is an error: several molecules in one line, unknown atoms, and shapes other than tetrahedral
centres and double bonds.
"""

import re
from dataclasses import dataclass, field

from totum.chemistry.bonding import bonds_missing, checked
from totum.chemistry.elements import ELEMENTS
from totum.chemistry.graphs import Atom, Ends, Graph, parity
from totum.chemistry.matching import pair_up
from totum.chemistry.species import Species
from totum.errors import ChemError

_TOKEN = re.compile(
    r"(?P<atom>\[(?P<isotope>\d+)?(?P<symbol>[A-Z][a-z]?|se|as|[bcnops])(?P<turn>@{1,2})?"
    r"(?P<hydrogens>H\d?)?(?P<charge>\++|-+|[+-]\d{1,2})?\])"
    r"|(?P<plain>Br|Cl|[BCNOPSFI]|[bcnops])|(?P<bond>[-=#:/\\])"
    r"|(?P<ring>\d|%\d\d)|(?P<open>\()|(?P<close>\))"
)
_ORDERS = {"-": 1, "=": 2, "#": 3, ":": 1, "/": 1, "\\": 1}
# The bonds each element may have when its hydrogens are left out.
_VALENCES = {
    "B": (3,), "C": (4,), "N": (3, 5), "O": (2,), "P": (3, 5), "S": (2, 4, 6),
    "F": (1,), "Cl": (1,), "Br": (1,), "I": (1,),
}  # fmt: skip


@dataclass
class _Draft:
    """A molecule while it is being read."""

    text: str
    atoms: list[Atom] = field(default_factory=list)
    joined: list[list[int]] = field(default_factory=list)
    """What each atom is joined to. Minus a ring number, less one, waits for the other end."""
    turns: list[int] = field(default_factory=list)
    orders: dict[Ends, int] = field(default_factory=dict)
    aromatic: set[int] = field(default_factory=set)
    plain: set[int] = field(default_factory=set)
    """Atoms without brackets, whose hydrogens are left out."""
    alternating: set[Ends] = field(default_factory=set)
    """Bonds between aromatic atoms, which may turn out single or double."""
    slopes: dict[tuple[int, int], bool] = field(default_factory=dict)
    """Whether the bond from one atom to the next goes up, for those written / or \\."""

    def fail(self, why: str) -> ChemError:
        """The error to raise for this SMILES, saying why it cannot be read."""
        return ChemError(f"cannot read the SMILES '{self.text}': {why}")

    def add(self, atom: Atom, turn: int = 0) -> int:
        """Append an atom, with no bonds yet, and return its index."""
        self.atoms.append(atom)
        self.joined.append([])
        self.turns.append(turn)
        return len(self.atoms) - 1

    def join(self, i: int, j: int, mark: str) -> None:
        """Record a bond written as `mark` (empty for the default) between atoms `i` and `j`.

        Raises `ChemError` if it joins an atom to itself or twice, or if `:` is not between
        two aromatic atoms.
        """
        ends = frozenset((i, j))
        if i == j or ends in self.orders:
            raise self.fail("it joins an atom to itself, or to another twice")
        self.orders[ends] = _ORDERS[mark or "-"]
        both = i in self.aromatic and j in self.aromatic
        if mark == ":" and not both:
            raise self.fail("a ':' bond joins two aromatic atoms, in lower case")
        if both and mark in ("", ":"):
            self.alternating.add(ends)
        if mark in ("/", "\\"):
            self.slopes[i, j] = mark == "/"
            self.slopes[j, i] = mark != "/"

    def bonds(self, i: int) -> int:
        """The sum of the bond orders of the bonds recorded at atom `i`."""
        return sum(self.orders[frozenset((i, j))] for j in self.joined[i])

    def hang_hydrogens(self, i: int, count: int) -> None:
        """Add `count` hydrogen atoms, each singly bonded to atom `i`."""
        for _ in range(count):
            hydrogen = self.add(Atom(ELEMENTS["H"]))
            self.joined[i].append(hydrogen)
            self.joined[hydrogen].append(i)
            self.orders[frozenset((i, hydrogen))] = 1


def read_smiles(text: str) -> Species:
    """Read a molecule or ion from SMILES, such as `read_smiles("CCO")` for ethanol."""
    if not isinstance(text, str) or not text:
        raise ChemError(f'a SMILES is text, such as read_smiles("CCO"), not {text!r}')
    draft = _Draft(text)
    if "." in text:
        raise draft.fail("it holds several substances; read each part between dots on its own")
    _read_atoms(draft)
    for i in sorted(draft.plain):
        bonds = draft.bonds(i) + (i in draft.aromatic)
        valences = _VALENCES[draft.atoms[i].element.symbol]
        if i in draft.aromatic:
            valences = valences[:1]
        draft.hang_hydrogens(i, next((v - bonds for v in valences if v >= bonds), 0))
    _place_double_bonds(draft)
    for i, atom in enumerate(draft.atoms):
        missing = bonds_missing(atom.element, atom.charge, draft.bonds(i))
        if missing is None or not draft.joined[i]:
            continue
        if missing < 0:
            raise draft.fail(
                f"{atom.element} has too many bonds"
                + ("; give it a charge, as in C[N+](=O)[O-]" if atom.element.symbol == "N" else "")
            )
        if missing > 1:
            raise draft.fail(
                f"{atom.element} has {missing} electrons over, and SMILES does not say whether "
                "they are a pair; draw it with unpaired= instead"
            )
        draft.atoms[i] = Atom(atom.element, atom.charge, missing)
    graph = Graph(
        tuple(draft.atoms),
        tuple(tuple(joined) for joined in draft.joined),
        draft.orders,
        tuple(draft.turns),
        _read_sides(draft),
    )
    return Species.drawn(checked(graph, f"'{text}'"))


def _read_atoms(draft: _Draft) -> None:
    """Read the atoms and bonds as written, leaving out hydrogens that are only implied."""
    text, position = draft.text, 0
    last: int | None = None
    mark = ""
    branches: list[int] = []
    rings: dict[int, tuple[int, str]] = {}
    while position < len(text):
        token = _TOKEN.match(text, position)
        if token is None:
            raise draft.fail(f"'{text[position:]}' starts with something it cannot hold")
        position = token.end()
        if token["atom"] or token["plain"]:
            at = _read_atom(draft, token)
            if last is not None:
                draft.joined[last].append(at)
                draft.joined[at].insert(0, last)
                draft.join(last, at, mark)
            elif mark:
                raise draft.fail("it starts with a bond")
            last, mark = at, ""
        elif last is None:
            raise draft.fail("it has to start with an atom")
        elif token["bond"]:
            if mark:
                raise draft.fail("two bonds follow each other")
            mark = token["bond"]
        elif token["ring"]:
            number = int(token["ring"].lstrip("%"))
            if number not in rings:
                rings[number] = last, mark
                draft.joined[last].append(-number - 1)
            else:
                _close_ring(draft, number, rings.pop(number), last, mark)
            mark = ""
        elif mark:
            raise draft.fail("a bond leads nowhere")
        elif token["open"]:
            branches.append(last)
        elif not branches or text[token.start() - 1] == "(":
            raise draft.fail("a bracket is empty, or closes without opening")
        else:
            last = branches.pop()
    if mark or branches or rings:
        raise draft.fail("a bond, bracket, or ring is left open")


def _read_atom(draft: _Draft, token: re.Match[str]) -> int:
    symbol = token["symbol"] or token["plain"]
    name = symbol.capitalize()
    if name not in ELEMENTS:
        raise draft.fail(f"there is no element {symbol}")
    element, charge = ELEMENTS[name], 0
    if token["isotope"]:
        element = element.of_mass(int(token["isotope"]))
    if written := token["charge"]:
        sign = 1 if written[0] == "+" else -1
        charge = sign * (int(written[1:]) if written[1:].isdigit() else len(written))
    at = draft.add(Atom(element, charge), {"@": -1, "@@": 1}.get(token["turn"] or "", 0))
    if symbol.islower():
        draft.aromatic.add(at)
    if token["plain"]:
        draft.plain.add(at)
    elif hydrogens := token["hydrogens"]:
        draft.hang_hydrogens(at, int(hydrogens[1:] or 1))
    return at


def _close_ring(draft: _Draft, number: int, opened: tuple[int, str], last: int, mark: str) -> None:
    first, before = opened
    if before in ("/", "\\") or mark in ("/", "\\"):
        # Each end is written from its own atom, so the same slope looks opposite at the other.
        flipped = {"/": "\\", "\\": "/"}.get(mark, mark)
        kinds = {m for m in (before, flipped) if m}
        mark = kinds.pop()
        if kinds and kinds != {"-"} and mark != "-":
            raise draft.fail(f"the two ends of ring bond {number} disagree")
        if kinds and mark == "-":
            mark = kinds.pop()
    elif before and mark and before != mark:
        raise draft.fail(f"the two ends of ring bond {number} disagree")
    else:
        mark = before or mark
    slots = draft.joined[first]
    slots[slots.index(-number - 1)] = last
    draft.joined[last].append(first)
    draft.join(first, last, mark)


def _place_double_bonds(draft: _Draft) -> None:
    """Draw aromatic rings with single and double bonds. Which way makes no difference."""
    wanting = {
        i
        for i in draft.aromatic
        if (bonds_missing(draft.atoms[i].element, draft.atoms[i].charge, draft.bonds(i)) or 0) > 0
    }
    choices = {
        i: [j for j in draft.joined[i] if j in wanting and frozenset((i, j)) in draft.alternating]
        for i in sorted(wanting)
    }
    pairs = pair_up(choices)
    if pairs is None:
        raise draft.fail(
            "its aromatic atoms cannot be joined by alternating double bonds; "
            "perhaps a hydrogen is missing, as in c1cc[nH]c1"
        )
    for i, j in pairs.items():
        draft.orders[frozenset((i, j))] = 2


def _read_sides(draft: _Draft) -> dict[Ends, tuple[int, int, bool]]:
    """Work out which double bonds have sides from the slopes of the bonds beside them."""
    sides, used = {}, set()
    for ends, order in draft.orders.items():
        if order != 2 or ends in draft.alternating:
            continue
        found = []
        for end in ends:
            sloped = [j for j in draft.joined[end] if (end, j) in draft.slopes]
            if len(sloped) == 2 and len({draft.slopes[end, j] for j in sloped}) == 1:
                raise draft.fail("two atoms are on the same side of one end of a double bond")
            found.append((end, sloped))
        (i, at_i), (j, at_j) = found
        if at_i and at_j:
            same = draft.slopes[i, at_i[0]] == draft.slopes[j, at_j[0]]
            sides[ends] = at_i[0], at_j[0], same
            used |= {frozenset((i, k)) for k in at_i} | {frozenset((j, k)) for k in at_j}
    if any(frozenset(pair) not in used for pair in draft.slopes):
        raise draft.fail("a / or \\ needs another one at the other end of a double bond")
    return sides


def write_smiles(value: Species) -> str:
    """Write a molecule drawn with bonds as SMILES, such as `CCO` for ethanol.

    One molecule has many SMILES. This gives one of them, which depends on how the molecule was
    drawn, so compare molecules with `==` and never by this text.
    """
    if not isinstance(value, Species) or not value.atoms:
        raise ChemError(f"cannot write {value!s} as SMILES; give it a molecule or ion")
    graph = value.graph
    if graph is None:
        if sum(value.atoms.values()) > 1:
            raise ChemError(f"cannot write {value} as SMILES: only its formula is known")
        (element,) = value.atoms
        graph = Graph((Atom(element, value.charge),), ((),), {}, (0,), {})
        return f"[{_atom_text(graph, 0, 0, 0).strip('[]')}]"
    text = _write(graph)
    try:
        same = read_smiles(text) == value
    except ChemError:
        same = False
    if not same:
        raise ChemError(
            f"cannot write {value} as SMILES, which would not say exactly what is known"
        )
    return text


def _write(graph: Graph) -> str:
    """Walk the molecule from one atom, writing each other one after a neighbour."""
    usual = ELEMENTS["H"]
    implied = {
        i
        for i, atom in enumerate(graph.atoms)
        if atom.element == usual
        and not atom.charge
        and len(graph.neighbours[i]) == 1
        and graph.atoms[graph.neighbours[i][0]].element.number != 1
    }
    start = next(i for i in range(len(graph.atoms)) if i not in implied)
    children, rings = _walk(graph, start, implied)
    slopes = _slopes(graph)
    numbers: dict[Ends, int] = {}
    parts: list[str] = []
    # Text is written as it is. An atom comes with the one before it, and leads to others.
    waiting: list[str | tuple[int, int | None]] = [(start, None)]
    while waiting:
        item = waiting.pop()
        if isinstance(item, str):
            parts.append(item)
            continue
        i, before = item
        hydrogens = [j for j in graph.neighbours[i] if j in implied]
        turn = graph.turns[i]
        if turn:
            place = {j: n for n, j in enumerate(graph.neighbours[i])}
            lead = [] if before is None else [before]
            turn *= parity([place[j] for j in (*lead, *hydrogens, *rings[i], *children[i])])
        if before is not None:
            parts.append(_mark(graph, slopes, before, i))
        parts.append(_atom_text(graph, i, len(hydrogens), turn))
        for j in rings[i]:
            ends = frozenset((i, j))
            if ends in numbers:
                number = numbers.pop(ends)
            else:
                number = next(n for n in range(1, 100) if n not in numbers.values())
                numbers[ends] = number
                parts.append(_mark(graph, slopes, i, j))
            parts.append(str(number) if number < 10 else f"%{number}")
        if children[i]:
            *branches, rest = children[i]
            waiting.append((rest, i))
            for child in reversed(branches):
                waiting += [")", (child, i), "("]
    return "".join(parts)


def _walk(graph: Graph, start: int, implied: set[int]) -> tuple[list[list[int]], list[list[int]]]:
    """Visit every atom once. Returns what follows each, and what it closes a ring with."""
    children: list[list[int]] = [[] for _ in graph.atoms]
    rings: list[list[int]] = [[] for _ in graph.atoms]
    seen, path = {start}, [(start, -1, iter(graph.neighbours[start]))]
    while path:
        i, before, rest = path[-1]
        j = next(rest, None)
        if j is None:
            path.pop()
        elif j in implied or j == before or j in rings[i]:
            continue
        elif j in seen:
            rings[i].append(j)
            rings[j].append(i)
        else:
            seen.add(j)
            children[i].append(j)
            path.append((j, i, iter(graph.neighbours[j])))
    return children, rings


def _slopes(graph: Graph) -> dict[tuple[int, int], bool]:
    """Choose which bonds beside double bonds go up, so that they show the sides."""
    slopes: dict[tuple[int, int], bool] = {}
    ends_at: dict[int, list[Ends]] = {}
    for ends in graph.sides:
        for i in ends:
            ends_at.setdefault(i, []).append(ends)
    done: set[Ends] = set()
    for first in graph.sides:
        queue = [first]
        for ends in queue:
            if ends in done:
                continue
            done.add(ends)
            x, y, same = graph.sides[ends]
            (i,), (j,) = (
                ends.intersection(graph.neighbours[x]),
                ends.intersection(graph.neighbours[y]),
            )
            up = slopes.get((i, x))
            if up is None:
                up = slopes.get((j, y), True) == same
            for end, named, value in ((i, x, up), (j, y, up == same)):
                for other in graph.neighbours[end]:
                    if other not in ends:
                        # `write_smiles` reads its answer back, so a clash here would be noticed.
                        slopes[end, other] = value == (other == named)
                        slopes[other, end] = not slopes[end, other]
                        queue += ends_at.get(other, [])
    return slopes


def _mark(graph: Graph, slopes: dict[tuple[int, int], bool], i: int, j: int) -> str:
    """The bond from one atom to the next."""
    if (i, j) in slopes:
        return "/" if slopes[i, j] else "\\"
    return {1: "", 2: "=", 3: "#"}[graph.orders[frozenset((i, j))]]


def _atom_text(graph: Graph, i: int, hydrogens: int, turn: int) -> str:
    """An atom, without brackets if its hydrogens can be worked out."""
    atom = graph.atoms[i]
    symbol = atom.element.symbol
    bonds = sum(graph.orders[frozenset((i, j))] for j in graph.neighbours[i]) - hydrogens
    implied = next((v - bonds for v in _VALENCES.get(symbol, ()) if v >= bonds), 0)
    plain = symbol in _VALENCES and not (atom.charge or atom.unpaired or atom.element.isotope)
    if plain and not turn and implied == hydrogens:
        return symbol
    size = abs(atom.charge)
    charge = ("+" if atom.charge > 0 else "-") + (str(size) if size > 1 else "") if size else ""
    hung = ("H" + (str(hydrogens) if hydrogens > 1 else "")) if hydrogens else ""
    mark = {0: "", 1: "@@", -1: "@"}[turn]
    return f"[{atom.element.isotope or ''}{symbol}{mark}{hung}{charge}]"
