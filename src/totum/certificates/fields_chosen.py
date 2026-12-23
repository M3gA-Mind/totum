"""A field in `same_for_all`: its witness, the premise that says it, and what is claimed of it.

`same_for_all` may say that there is a field, made of its coordinates and its own list alone, with
which the statement inside is so (ADR 121). Its proof gives the field a witness: a polynomial in
its coordinates and its list. The statement inside takes the witness for true as a premise at
every point, `F(y) == W(y)`, and what is claimed of the field is a premise too, which is shown here
with the witness put in. `_check_field_choice` checks the witness and its premise,
`_ask_premises_claimed` what may be claimed, and `_check_claimed_premises` the proofs of it.

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

from collections.abc import Callable, Mapping, Sequence

from .atoms import Atom, _atoms_in
from .core import Claim, Json, Polynomial, _ask
from .formulas import _change, _reachable
from .polynomials import _add, _atom, _number, _polynomial, _put_atoms
from .statements import Statement
from .steps import Run
from .witnesses import _shows
from .words import _fields_named, _free, _premises_split


def _jet_of(atoms: Sequence[Atom], name: str) -> tuple[tuple[int, ...], int]:
    """The coordinates of a field, as atoms, and its order."""
    jet = next(one.jet for one in atoms if one.jet is not None and one.name == name)
    return tuple(axis for axis, _ in jet.coordinates), jet.order


def _check_field_choice(s: Statement, data: Json) -> dict[str, Polynomial]:
    """The witness of each field, and the premise of the statement inside that says it.

    - The witness is a polynomial in the field's coordinates and in the unknowns of its list, with
      exact numbers: every atom of it is one of those. No root, division, jet or other atom, even
      of the list alone. So it has a value, with every derivative, at every point, for every value
      of the list: it is a field defined at every point, of every order.
    - Its premise is at the place that the proof names, which no other field names. It is at
      distinct points, which `_check_premises` asks to be in no other part of the statement, one
      for each coordinate, in order; it holds everywhere, as `where` is empty; and it says one
      thing: the field at those points, as the jet with no derivative, less the witness with
      those points put in for the coordinates, is 0 (or the same with the sign turned).
    - The example of the field, which `_check_premises` checks every premise against, is the
      witness itself.

    Gives the witness of each field, by its name, and notes the places of their premises.
    """
    inner = s.inner
    assert inner is not None
    atoms = inner.atoms
    choice = data.get("field_choice")
    _ask(
        isinstance(choice, list) and len(choice) == len(s.fields_chosen),
        "each field needs one witness",
    )
    witnesses: dict[str, Polynomial] = {}
    for (name, members), pair in zip(s.fields_chosen.items(), choice, strict=True):
        _ask(
            isinstance(pair, list) and len(pair) == 2,
            "a witness of a field names the premise that says it",
        )
        of, index = pair
        witness = _polynomial(of, len(atoms))
        axes, _ = _jet_of(atoms, name)
        _ask(
            all(atoms[atom].kind == "unknown" for atom in _reachable(atoms, witness)),
            "a witness of a field is a polynomial in its coordinates and its list alone, so far: "
            "not a division, a root, a field, or another function",
        )
        _ask(
            _atoms_in(witness) <= {*axes, *members},
            "a witness of a field names something that is neither its coordinates nor in its list",
        )
        _ask(
            type(index) is int
            and 0 <= index < len(inner.everywhere)
            and index not in s.field_witnessed,
            "a witness of a field names no premise of its own",
        )
        premise = inner.everywhere[index]
        _ask(
            not premise.where and len(premise.claims) == 1 and len(premise.at) == len(axes),
            "the premise of a witness holds at every point, and says one thing, at a point for "
            "each coordinate",
        )
        [(kind, said)] = premise.claims
        field = next(
            (
                n
                for n, one in enumerate(atoms)
                if one.jet is not None
                and one.name == name
                and not any(one.jet.index)
                and one.members == tuple(_atom(point) for point in premise.at)
            ),
            None,
        )
        _ask(field is not None, "the premise of a witness is not about the field at its points")
        assert field is not None
        at = dict(zip(axes, (_atom(point) for point in premise.at), strict=True))
        gap = _add(_atom(field), _put_atoms(witness, at, keep=True), -1)
        _ask(
            kind == "==" and (_add(said, gap, -1) == {} or _add(said, gap) == {}),
            "the premise of a witness is not the field less its witness",
        )
        _ask(
            _add(inner.examples.get(name, {}), witness, -1) == {} and name in inner.examples,
            "the example of a field that is chosen is its witness",
        )
        witnesses[name] = witness
        s.field_witnessed.append(index)
    return witnesses


def _ask_premises_claimed(s: Statement) -> None:
    """What may be claimed at every point of what is chosen, and what may be taken for true.

    A premise that names a chosen field or number is claimed. It names no other field, and no
    unknown but its own points, the numbers it names, and what the lists of the fields and the
    numbers that it names hold: then it says something of them alone, and is shown with the
    witnesses and formulas put in. One that names a chosen field or number and something else
    would be a hypothesis about them, and is not taken, so far.
    """
    inner = s.inner
    assert inner is not None
    atoms = inner.atoms
    claimed, _ = _premises_split(s)
    for index in claimed:
        premise = inner.everywhere[index]
        formulas = [of for _, of in (*premise.where, *premise.claims)]
        fields = _fields_named(atoms, *formulas)
        numbers = _free(atoms, *formulas) & s.chosen.keys()
        allowed = {*premise.at, *numbers}
        allowed |= {member for number in numbers for member in s.chosen[number]}
        allowed |= {
            member for name in fields & s.fields_chosen.keys() for member in s.fields_chosen[name]
        }
        _ask(
            fields <= s.fields_chosen.keys() and _free(atoms, *formulas) <= allowed,
            "a premise at every point names what is chosen and what is not in its list: what is "
            "claimed of a field or a number names its list alone, and a premise about them and "
            "another thing is not taken yet",
        )


def _witness_values(
    atoms: Sequence[Atom], witnesses: Mapping[str, Polynomial]
) -> dict[int, Polynomial]:
    """Each jet of a chosen field, as its witness differentiated by each coordinate as often as its
    count, at the arguments of the jet. An argument may have a jet in it, which is worked out
    before, as an atom comes after what it is made of. Other jets stay as they are."""
    values: dict[int, Polynomial] = {}
    for number, one in enumerate(atoms):
        jet = one.jet
        if jet is None or one.name not in witnesses:
            continue
        found = witnesses[one.name]
        for (axis, _), count in zip(jet.coordinates, jet.index, strict=True):
            for _ in range(count):
                found = _change(atoms, found, {axis: _number(1)}, set())
        arguments = {
            axis: _put_atoms(argument, values, keep=True)
            for (axis, _), argument in zip(jet.coordinates, one.members, strict=True)
        }
        values[number] = _put_atoms(found, arguments, keep=True)
    return values


def _check_claimed_premises(
    s: Statement,
    data: Json,
    witnesses: Mapping[str, Polynomial],
    formulas: Mapping[int, Polynomial],
    prove: Callable[[Json, Sequence[Claim]], Run],
) -> None:
    """Each claim of each claimed premise, with the witnesses and the formulas put in, is shown at
    its points, which may be any numbers, from its `where` (with them put in too) and what is given
    of the lists alone: `field_claimed` has a proof of each, premise by premise, in order.

    `prove` runs a proof that may take for true what is given of the lists, their bounds, and the
    claims that it is handed, and nothing else: no other premise, nor what is taken for true of
    the motion. So the field that is the witness has each claimed property for every value of the
    lists that meets what is given of them, as the words say.
    """
    inner = s.inner
    assert inner is not None
    values = _witness_values(inner.atoms, witnesses)

    def put(of: Polynomial) -> Polynomial:
        # The jets first: then all that is left is a polynomial in unknowns, in which a number's
        # formula is put in for it as a plain factor.
        return _put_atoms(_put_atoms(of, values, keep=True), dict(formulas), keep=True)

    claimed, _ = _premises_split(s)
    proofs = data.get("field_claimed")
    _ask(
        isinstance(proofs, list) and len(proofs) == len(claimed),
        "each premise that is claimed of a field needs its proofs",
    )
    for index, shown in zip(claimed, proofs, strict=True):
        premise = inner.everywhere[index]
        _ask(
            isinstance(shown, list) and len(shown) == len(premise.claims),
            "each claim of a premise that is claimed of a field needs a proof",
        )
        where = [(kind, put(of)) for kind, of in premise.where]
        for (kind, of), steps in zip(premise.claims, shown, strict=True):
            _ask(isinstance(steps, list), "a proof is a list of steps")
            _shows(prove(steps, where), kind, put(of))
