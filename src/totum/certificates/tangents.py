"""Derivatives in the start: unknowns that say how the state at a time changes with the start.

A statement of "joined", "tells" or "goes" may name pairs (x, vx) and a direction d. Its words then
say that at each moment vx is the derivative at h = 0 of x at the same time after a start moved by
h times d, with all else as it was. `_read_tangent` reads the pairs, and `_check_tangent` asks what
makes that true.

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

from collections.abc import Sequence

from .atoms import Atom
from .core import Json, Polynomial, _ask
from .formulas import _change, _has_a_value, _is_smooth, _reachable, _unknowns, _vanishes
from .polynomials import _add, _atom, _number, _polynomial, _says
from .statements import Statement


def _read_tangent(data: Json, atoms: Sequence[Atom]) -> list[tuple[int, int, Polynomial]]:
    """Read the pairs of a statement and the direction: `[[x, vx, d], ...]`, each by its number."""
    _ask(isinstance(data, list) and bool(data), "a derivative in the start names its pairs")
    pairs: list[tuple[int, int, Polynomial]] = []
    for one in data:
        _ask(
            isinstance(one, list) and len(one) == 3 and all(type(n) is int for n in one[:2]),
            "a derivative in the start is an unknown, its derivative, and a direction",
        )
        x, v, d = one
        _ask(
            all(0 <= n < len(atoms) and atoms[n].kind == "unknown" for n in (x, v)),
            "a derivative in the start is of an unknown",
        )
        pairs.append((x, v, _polynomial(d, len(atoms))))
    return pairs


def _check_tangent(s: Statement) -> None:
    """Ask what makes each tangent the derivative of its unknown in the start, along the direction.

    "joined", "tells" and "goes" read the field (`_FIELDS`). With T the tangents, B the other
    unknowns that move, X those of B with a tangent, and O the rest of B, it asks:

    1. each x and each vx has a rate, none is named twice, and no vx is an x;
    2. no rate of B has a tangent in it, at any depth;
    3. every unknown in the rates of B moves or is fixed, so B is a flow with fixed parameters;
    4. every rate, the tangents' too, is made of atoms that are smooth where they have a value
       (`_is_smooth`), so each atom in a rate, at any depth, has a value wherever the rate has one;
    5. no rate of O has an unknown of X in it, so what is not moved at the start is not moved later;
    6. the rate of each vx less the change of x's rate when each y of X changes at vy vanishes;
    7. each atom that step 6, and the derivative of each rate of B along each unknown of B, needs
       is in the rates of B, at any depth, or has a value whatever is true, and so is each atom of
       the rates of the tangents. By 4 no rate reaches an atom inside an integral, which it would
       not need to have a value;
    8. `start` has vx - d == 0, with d made of fixed unknowns that are not limits.

    **Why that is enough.** Let U be the states of B at which every atom of the rates of B has a
    value. By 7 every atom that a derivative asked for has one there too. Each atom is smooth on an
    open set where it and what it asks for have a value: an unknown, a wave, e, atan and erf where
    what they are of is; one over D where D is not 0; a log where its argument is above 0; Gamma
    away from its poles. A root r of p is smooth only where p is above 0. If an unknown of B moves
    p, the derivative of r asked for one over r, which has a value only where r is not 0. If none
    does, p is constant near each point, and so is r. So U is open, and by 4 the rates of B are
    C^1 on it.

    A motion of B obeys its rates only where they have a value, so its state is in U at each
    moment. There it is the only one from its start, and the flow is C^1 in the start for each
    time up to then (Hartman, Ordinary Differential Equations, V, Theorem 3.1). Its derivative w
    along d, with 0 for each unknown of O, solves w' = Df w, w(0) = d. By 5, w of O stays 0, so w
    of X solves the equation of X alone. By 6 and 7 the rates of the tangents are that equation
    wherever the rates of B have a value, and by 8 they start at d. A linear equation with a
    continuous matrix has one solution from a start, and it goes on as long as the matrix does.
    So the tangents are w, and the motion of B and T goes on exactly as long as that of B. By 2
    and 3, "the motion" is that of B alone.
    """
    bases = [x for x, _, _ in s.tangent]
    tangents = [v for _, v, _ in s.tangent]
    named = {*bases, *tangents}
    _ask(len(named) == 2 * len(s.tangent), "a derivative in the start names an unknown twice")
    _ask(named <= s.rates.keys(), "a derivative in the start is of an unknown that moves")
    moving = s.rates.keys() - set(tangents)
    rates = {atom: s.rates[atom] for atom in sorted(moving)}
    _ask(
        not _unknowns(s.atoms, *rates.values()) & set(tangents),
        "the motion leans on a derivative in its start",
    )
    _ask(
        _unknowns(s.atoms, *rates.values()) <= moving | s.fixed,
        "an unknown in the rates has no rate and is not fixed, so there is no derivative in the "
        "start",
    )
    _ask(
        all(_is_smooth(s.atoms, rate) for rate in s.rates.values()),
        "a derivative in the start needs rates made of sums, products, roots, one over, waves, e, "
        "logs, atan, erf, and Gamma",
    )
    others = moving - set(bases)
    _ask(
        not _unknowns(s.atoms, *(rates[atom] for atom in others)) & set(bases),
        "an unknown that the start does not move changes with one that it does",
    )
    needed: set[int] = set()
    along = {x: _atom(v) for x, v, _ in s.tangent}
    for x, v, _ in s.tangent:
        expected = _change(s.atoms, rates[x], along, needed)
        _ask(
            _vanishes(s.atoms, _add(s.rates[v], expected, -1)),
            "the rate of a derivative in the start is not the derivative of the rates along it",
        )
    for rate in rates.values():
        for y in moving:
            _change(s.atoms, rate, {y: _number(1)}, needed)
    # In the motion's own rates, so that the motion of x and vx goes on exactly as long as x's.
    there = _reachable(s.atoms, *rates.values())
    _ask(
        all(atom in there or _has_a_value(s.atoms, atom) for atom in needed),
        "the rates may have no derivative where the motion goes: what that needs is not in the "
        "rates of the motion itself",
    )
    _ask(
        all(
            atom in there or _has_a_value(s.atoms, atom)
            for atom in _reachable(s.atoms, *(s.rates[v] for v in tangents))
        ),
        "the rate of a derivative in the start has what the rates of the motion itself do not have",
    )
    still = s.fixed - s.limits.keys()
    for _, v, d in s.tangent:
        # It has a value at the start, where vx is it, and it is the same number at every moment.
        _ask(_unknowns(s.atoms, d) <= still, "a direction is made of what never changes")
        _ask(
            _says(s.start, "==", _add(_atom(v), d, -1)),
            "a derivative in the start does not start at its direction",
        )
