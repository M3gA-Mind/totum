"""Numbers that a motion defines, as written: keys, shapes, and one formula in another (ADR 119).

An atom of a definition stands only for an atom of a definition that is the same as written:
`_key` is the whole of it, and `_shape` a formula of it with the unknowns named by their place.
`_same_number` and `_placed_number` say what such a number of another statement stands for here.
`_carried` makes a formula of one table of atoms again in another, with formulas put in for its
unknowns, as the steps `ends`, `at_end` and `jet` (`follow_steps`) carry what they cite.

Each look through the atoms of a statement for one that is there (`_again`) is charged
`work._TERM` an atom before it is made, and what `_carried` makes again is kept by its weight while
it works (ADR 129).

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

from collections.abc import Callable, Container, Mapping, Sequence
from typing import TYPE_CHECKING

from .atoms import Atom, _atoms_in, _in_order
from .core import Json, Polynomial, _ask
from .formulas import (
    _MOST_TIMES,
    _exact_angle_wave,
    _exact_square_root,
    _settle_waves,
    _wave_by_laws,
)
from .polynomials import _add, _atom, _number, _polynomial, _power, _times, _weight
from .shapes import Shape, _AsWritten, _interned, _Step, _waited
from .statements import Definition, Statement
from .work import _TERM, _keeping, _spend

if TYPE_CHECKING:
    from .steps import Run

_OWN = ("unknown", "pi", "sin", "cos", "root", "inverse", "exp", "log", "atan", "erf_integral")
"""The kinds of atom that a definition, and a claim that `ends` puts in, may be made of.

Each is smooth wherever it has a value, and a root, a log, and one over something only where what
it is of is above zero, or not zero. Gamma has poles, and a floor, a least, an integral, a whole
number, and a field are not taken: what they mean at the end of another motion is not argued. A
definition's rates may also hold a number of an earlier definition (ADR 145,
`follows._held_numbers`), which a claim that `ends` puts in may not, and a derivative of a field
of the statement (ADR 146, `follows._fields_held`), which `_carried` never makes again.

A motion of order 2 or more (ADR 149) rests on each of these being C^infinity wherever it has a
value, and not only C^1: a kind added here has to be so, with its derivatives in `_atom_rate` made
of these kinds alone, or be left out of `follows._OF_EVERY_ORDER`. A test holds it to that."""


# --- As written. ---


def _written(atoms: Sequence[Atom], names: Mapping[int, object]) -> _AsWritten:
    """The shapes of the formulas of a list of atoms as written, with each unknown named by
    `names` and each other atom by what it is (`shapes._AsWritten`), each atom worked out once.

    Two formulas of two statements have one shape exactly when they are the same as written: the
    same atoms, with the same polynomial in them. A formula that is the same only where both have
    a value has another shape, as `1` and `(v - 5) / (v - 5)` do. Only the kinds of `_OWN` are
    taken.
    """
    return _Nested(atoms, names, _OWN)


class _Nested(_AsWritten):
    """`_AsWritten`, with a number of another definition named by that definition's key, its
    unknown, its `by` and the shapes of its arguments (ADR 145), and a field's derivative by
    the field's name, unit, order, index, the units of its coordinates and its arguments, the
    four things that `Placed` matches a jet by, and its name (ADR 146). So the key of a
    definition whose rates hold another's numbers holds the other's key, as one shape: two outers
    alike but for the inner's rates have two keys. Each inner key is made into a shape once in a
    walk, spent by its length. Every formula with no such number has the shape it had."""

    def __init__(
        self, atoms: Sequence[Atom], names: Mapping[int, object], kinds: Container[str]
    ) -> None:
        """As `_AsWritten`, with no inner key made into a shape yet."""
        super().__init__(atoms, names, kinds)
        self.wholes: dict[int, Shape] = {}

    def _parts(self, atom: int) -> list[int]:
        one = self.atoms[atom]
        if one.follow is not None:
            _ask(bool(one.follow.key), "a number that a motion defines has no definition yet")
            return [n for argument in one.members for n in _in_order(argument)]
        if one.jet is not None:
            # A field's coordinates name its slots, and are no unknowns of the motion.
            return [n for argument in one.members for n in _in_order(argument)]
        return super()._parts(atom)

    def _made(self, atom: int) -> Shape:
        one = self.atoms[atom]
        if one.follow is not None:
            whole = self.wholes.get(one.follow.definition)
            if whole is None:
                _spend(_TERM + len(one.follow.key))
                whole = self.wholes[one.follow.definition] = _interned(
                    ("definition", *one.follow.key)
                )
            at = tuple(self._formula(member) for member in one.members)
            if one.follow.extreme is not None:
                # A least or greatest over a window (ADR 148), by what it is as written.
                return _interned(("extreme", whole, one.follow.extreme_key, at))
            return _interned(("number", whole, one.follow.unknown, one.follow.by, at))
        if one.jet is not None:
            jet = one.jet
            units = tuple(dimension for _, dimension in jet.coordinates)
            at = tuple(self._formula(member) for member in one.members)
            return _interned(("field", one.name, jet.dimension, jet.order, jet.index, units, at))
        return super()._made(atom)


def _shape(atoms: Sequence[Atom], a: Polynomial, names: Mapping[int, object]) -> Shape:
    """A formula, with each unknown named by `names` and each other atom by what it is: see
    `_written`, for many formulas of one list."""
    return _written(atoms, names).formula(a)


def _places(d: Definition) -> dict[int, object]:
    """Each unknown and argument of a definition, named by its place."""
    named: dict[int, object] = {x: ("u", k) for k, x in enumerate(d.unknowns)}
    named |= {a: ("a", j) for j, a in enumerate(d.arguments)}
    return named


def _key(atoms: Sequence[Atom], d: Definition) -> tuple[object, ...]:
    """The whole of a definition, as written: two definitions are one exactly if this is one.

    Its last part is the derivatives in arguments, by place (`formulas._change` reads them).
    The order of a motion of order 2 or more is the part before it (ADR 149): two motions alike
    but for their order are two, and the key of a motion of order 1 is what it was.
    """
    written = _written(atoms, _places(d))
    places = {x: k for k, x in enumerate(d.unknowns)}
    return (
        d.name,
        len(d.unknowns),
        len(d.arguments),
        tuple(written.formula(rate) for rate in d.rates),
        tuple(written.formula(at) for at in d.start),
        places[d.clock],
        written.formula(d.until),
        d.timed,
        *((("order", d.order),) if d.order != 1 else ()),
        tuple(sorted((places[x], i, places[w]) for x, i, w in d.tangents)),
    )


def _same_number(run: Run, there: Statement, atom: Atom, value: Polynomial) -> Polynomial:
    """A number that a motion defines there stands only for one of the same definition here.

    It is the same number of a definition with the same key, and at the arguments put in. A
    definition that has another rate, start or end is another motion, so its numbers are others,
    whatever its name is (ADR 119). Gives the atom here.
    """
    assert atom.follow is not None
    lone = _only_atom(value)
    here = None if lone is None else run.atoms[lone]
    _ask(
        here is not None and here.follow is not None,
        "a number that a motion defines may stand only for the same number",
    )
    assert here is not None and here.follow is not None and lone is not None
    mine, theirs = here.follow, atom.follow
    _ask(
        0 <= mine.definition < len(run.definitions),
        "a number that a motion defines stands for one whose motion is not defined here",
    )
    _ask(
        (mine.unknown, mine.by, mine.extreme_key) == (theirs.unknown, theirs.by, theirs.extreme_key)
        and _key(run.atoms, run.definitions[mine.definition])
        == _key(there.atoms, there.follows[theirs.definition]),
        "a number that a motion defines may stand only for the same number of the same motion, "
        "as written",
    )
    return _atom(lone)


def _placed_number(
    run: Run, there: Statement, atom: Atom, entry: Json, put: Callable[[Polynomial], Polynomial]
) -> Polynomial:
    """What `Placed` puts in for a number that a motion defines there: the same number here.

    It need not have a value yet: a claim that uses it there gives it one. Its arguments do.
    """
    found = _polynomial(entry, len(run.atoms))
    _ask(
        all(
            _atoms_in(member) <= run.exist
            for n in _atoms_in(found)
            for member in run.atoms[n].members
        ),
        "it uses what may have no value",
    )
    value = _same_number(run, there, atom, found)
    number = run.atoms[next(iter(_atoms_in(value)))]
    _ask(
        all(
            run.same(mine, put(theirs))
            for mine, theirs in zip(number.members, atom.members, strict=True)
        ),
        "a number that a motion defines is put in at other arguments",
    )
    return value


def _only_atom(value: Polynomial) -> int | None:
    if len(value) != 1:
        return None
    [(monomial, number)] = value.items()
    if number != 1 or len(monomial) != 1 or monomial[0][1] != 1:
        return None
    return monomial[0][0]


# --- One formula of a table in another, with formulas for its unknowns. ---


def _carried(
    there: Sequence[Atom], here: Sequence[Atom], a: Polynomial, put: Mapping[int, Polynomial]
) -> Polynomial:
    """A formula there, with `put` for each of its unknowns, and each other atom made again here.

    An atom that is made of others is the atom here of the same kind, and of exactly what it is of
    there with all of that put in, or the exact value at a known angle or number, as `_at` makes
    one at an end. A wave that has no atom of its own is made by the laws of `_wave_by_laws`. Only
    the kinds of `_OWN` are made again, and an unknown with nothing in `put` is refused.

    Each atom is made once. Each step that needs an atom made asks for it (`yield`), and waits on
    a list of its own while it is made, not in a call: so the atoms are made, and refused, in the
    order of the steps, and no depth of atoms reaches Python's limit on nested calls. What each is
    made into is kept by its weight while this works, as the memo holds it.
    """
    made: dict[int, Polynomial] = {}
    on_the_way: set[int] = set()
    with _keeping() as kept:

        def atom(n: int) -> _Step:
            if n not in made:
                _spend(_TERM)
                one = there[n]
                if n in put:
                    made[n] = put[n]
                elif one.kind == "unknown":
                    _ask(n in put, "it speaks of an unknown that is not of the motion")
                    made[n] = put[n]
                elif one.kind == "pi":
                    _spend(_TERM * len(here))
                    pi = next((k for k, b in enumerate(here) if b.kind == "pi"), None)
                    _ask(pi is not None, "an atom at the end is not in the list of atoms")
                    assert pi is not None
                    made[n] = _atom(pi)
                else:
                    _ask(
                        one.kind in _OWN,
                        "it speaks of an atom of a kind that the motion does not take",
                    )
                    _ask(n not in on_the_way, "an atom is made of itself")
                    on_the_way.add(n)
                    of = yield from formula(one.of)
                    on_the_way.discard(n)
                    made[n] = _again(here, one.kind, of)
                kept.add(_weight(made[n]))
            return made[n]

        def formula(p: Polynomial) -> _Step:
            total: Polynomial = {}
            for monomial, number in p.items():
                part = _number(number)
                for n, power in monomial:
                    value = made[n] if n in made else (yield n)
                    part = _times(part, _power(value, power))
                total = _add(total, part)
            return total

        return _waited(formula(a), atom)


def _again(here: Sequence[Atom], kind: str, of: Polynomial) -> Polynomial:
    """The atom here of a kind, of a formula: its exact value, or the one in the list."""
    exact = _exact_angle_wave(here, kind, of) if kind in ("sin", "cos") else None
    if exact is not None:
        return _number(exact)
    if kind == "inverse" and set(of) <= {()}:
        _ask(bool(of), "one over zero has no value")
        return _number(1 / of[()])
    if kind == "root" and (square := _exact_square_root(of)) is not None:
        return _number(square)
    if kind == "root" and not of:
        return {}
    if kind in ("atan", "erf_integral") and not of:
        return {}
    if kind == "exp" and not of:
        return _number(1)
    if kind == "log" and of == _number(1):
        return {}
    # A look through the atoms, and a comparison, term by term, with each of the kind.
    _spend(_TERM * len(here))
    same = None
    for n, b in enumerate(here):
        if b.kind == kind:
            _spend(_TERM + len(of))
            if b.of == of:
                same = n
                break
    if same is None and kind in ("sin", "cos"):
        # A wave of many times an angle is as many uses of the addition law: as at an end, it is
        # refused past `formulas._MOST_TIMES`.
        return _settle_waves(here, _wave_by_laws(here, kind, of, most=_MOST_TIMES))
    _ask(same is not None, "an atom at the end is not in the list of atoms")
    assert same is not None
    return _atom(same)
