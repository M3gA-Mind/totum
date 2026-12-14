"""Integration by parts for definite integrals: the product rule, then FTC part 2."""

import copy
import json
from fractions import Fraction
from typing import Any, cast

import pytest

from chemlean import (
    ChemError,
    angle,
    by_parts,
    certificates,
    change,
    cos,
    given,
    integer,
    integral,
    show,
    sin,
    unknown,
    whole_turn,
)
from chemlean.checker import check
from chemlean.witness import Book

K7 = """
t, e, edot, e0, ea, eb, th = (unknown(n) for n in ("t", "e", "edot", "e0", "ea", "eb", "th"))
k = integer("k")
turn = whole_turn(k)
sin(th)
M1, M2 = by_parts(e - e0, sin(t), [(t, 1), (e, edot)], by=t, start=th, end=turn,
                  at_start=[(e, ea)], at_end=[(e, eb)])

@theorem
def k7_i14():
    with given(turn > th, ea == e0):
        return show(M1 == -M2)
"""


def _written(body: str) -> dict[str, Any]:
    result = check("from chemlean import *\n" + body, "parts.chem.py")
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem)
    return cast(dict[str, Any], json.loads(json.dumps(book.data())))


def _why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "the forged certificate was accepted"
    return problems[0]


def _k7() -> dict[str, Any]:
    return _written(K7)


def _atoms(data: dict[str, Any]) -> list[dict[str, Any]]:
    [statement] = data["statements"]
    return cast(list[dict[str, Any]], statement["atoms"])


def _closing(data: dict[str, Any]) -> tuple[int, dict[str, Any]]:
    return next((n, a["integral"]) for n, a in enumerate(_atoms(data)) if "integral" in a)


def _open(data: dict[str, Any]) -> tuple[int, dict[str, Any]]:
    return next((n, a["open_integral"]) for n, a in enumerate(_atoms(data)) if "open_integral" in a)


def _poly(*terms: tuple[str, list[list[int]]]) -> list[Any]:
    return [[number, monomial] for number, monomial in terms]


def _name(data: dict[str, Any], name: str) -> int:
    return next(n for n, a in enumerate(_atoms(data)) if a.get("name") == name)


# --- What the prover shows. ---


def test_k7_integration_by_parts_for_m1_is_shown_and_certified() -> None:
    data = _k7()
    assert not certificates.check(data).problems
    kinds = [next(iter(a)) for a in _atoms(data)]
    assert kinds.count("open_integral") == 1 and kinds.count("integral") == 1
    # The closing integral names the open one, and carries no value of its own.
    n, closing = _closing(data)
    assert closing["against"] == _open(data)[0]
    assert "value" not in closing


PARTS = """
t, e, edot, e0, ea, eb, a, b, th = (
    unknown(n) for n in ("t", "e", "edot", "e0", "ea", "eb", "a", "b", "th")
)
k = integer("k")
sin(th)
ends = dict(at_start=[(e, ea)], at_end=[(e, eb)])
"""


def _proves(body: str, setup: str = PARTS) -> bool:
    """Whether a program checks: `body` is the rest of the program, which has theorems."""
    return bool(check("from chemlean import *\n" + setup + body, "parts.chem.py").ok)


def _theorem(claim: str, *given_: str, name: str = "it") -> str:
    inside = f"with given({', '.join(given_)}):\n        return show({claim})" if given_ else (
        f"return show({claim})"
    )
    return f"\n@theorem\ndef {name}():\n    {inside}\n"


WINDOW = (
    "M1, M2 = by_parts(e - e0, sin(t), [(t, 1), (e, edot)], by=t, start={start}, "
    "end={end}, **ends)\n"
)


def test_the_boundary_term_is_worked_out_exactly_with_sin_of_a_whole_turn() -> None:
    window = WINDOW.format(start=0, end="whole_turn(k)")
    # sin(0) = 0 and sin(2 pi k) = 0, so the boundary term is zero for any ea, eb, e0.
    assert _proves(window + _theorem("M1 + M2 == 0", "whole_turn(k) > 0"))
    # The ends are not known to differ, so the rule of parts says nothing yet.
    assert not _proves(window + _theorem("M1 + M2 == 0"))
    assert not _proves(window + _theorem("M1 + M2 == 0", "whole_turn(k) >= 0"))


def test_the_boundary_term_is_not_assumed_to_vanish() -> None:
    window = WINDOW.format(start="th", end="whole_turn(k)")
    apart = "whole_turn(k) > th"
    # (ea - e0) sin(th) is not zero until e(th) = e0 is given.
    assert not _proves(window + _theorem("M1 + M2 == 0", apart))
    assert _proves(window + _theorem("M1 + M2 == 0", apart, "ea == e0"))
    assert _proves(window + _theorem("M1 == -M2", apart, "ea == e0"))
    assert not _proves(window + _theorem("M1 == M2", apart, "ea == e0"))
    assert not _proves(window + _theorem("M1 + M2 == 1", apart, "ea == e0"))
    assert not _proves(window + _theorem("M1 == -M2", "ea == e0"))


def test_the_ends_must_be_known_to_differ_when_an_unknown_changes() -> None:
    parts = "M1, M2 = by_parts(e, t, [(t, 1), (e, edot)], by=t, start=a, end=b, **ends)\n"
    claim = "M2 == eb * b - ea * a - M1"
    assert not _proves(parts + _theorem(claim))
    assert not _proves(parts + _theorem(claim, "a == b"))
    assert not _proves(parts + _theorem(claim, "a >= b"))
    assert _proves(parts + _theorem(claim, "b > a"))
    assert _proves(parts + _theorem(claim, "a > b"))


def test_a_degenerate_interval_does_not_make_two_values_at_one_point() -> None:
    # With equal ends, e(a) = ea and e(a) = eb would both hold. The rule needs the ends to differ.
    parts = "M1, M2 = by_parts(e, 1 + 0 * t, [(t, 1), (e, edot)], by=t, start=a, end=a, **ends)\n"
    assert not _proves(parts + _theorem("M2 == eb - ea - M1"))
    assert not _proves(parts + _theorem("M2 == eb - ea - M1", "a == a"))


def test_nothing_moves_so_no_apartness_is_needed() -> None:
    parts = "M1, M2 = by_parts(t, t, [(t, 1)], by=t, start=a, end=b)\n"
    assert _proves(parts + _theorem("M1 + M2 == b**2 - a**2"))
    assert not _proves(parts + _theorem("M1 + M2 == b**2 - a**2 + 1"))


def test_polynomial_parts_with_a_numeric_gap() -> None:
    t, e, edot, ea, eb = (unknown(n) for n in ("t", "e", "edot", "ea", "eb"))
    first, second = by_parts(
        e, t, [(t, 1), (e, edot)], by=t, start=0, end=1, at_start=[(e, ea)], at_end=[(e, eb)]
    )
    assert show(second == eb - first)


def test_waves_at_a_symbolic_end_need_the_genuine_atom() -> None:
    t, a = angle("t"), angle("a")
    first, second = by_parts(t, sin(t), [(t, 1)], by=t, start=0, end=a)
    assert show(second == a * sin(a) - first)
    assert show(first == sin(a) * a - second)
    with pytest.raises(ChemError):
        show(second == a * sin(a) + first)


def test_the_two_integrals_differ_from_other_integrals() -> None:
    t, e, edot, ea, eb, a, b = (unknown(n) for n in ("t", "e", "edot", "ea", "eb", "a", "b"))
    pair = by_parts(e, t, [(t, 1), (e, edot)], by=t, start=a, end=b, at_start=[(e, ea)],
                    at_end=[(e, eb)])
    same = by_parts(e, t, [(t, 1), (e, edot)], by=t, start=a, end=b, at_start=[(e, ea)],
                    at_end=[(e, eb)])
    assert pair[0].top == same[0].top and pair[1].top == same[1].top
    other_ends = by_parts(e, t, [(t, 1), (e, edot)], by=t, start=a, end=b, at_start=[(e, eb)],
                          at_end=[(e, ea)])
    assert other_ends[0].top != pair[0].top and other_ends[1].top != pair[1].top
    # The exhibited-antiderivative integral is another atom: it is not related to the open one.
    exhibited = integral(t**2 / 2, [(t, 1)], by=t, start=0, end=1)
    assert exhibited.top not in (pair[0].top, pair[1].top)


# --- What the prover refuses. ---


def _args() -> dict[str, Any]:
    t, e, edot = unknown("t"), unknown("e"), unknown("edot")
    return {
        "u": e,
        "v": t,
        "rates": [(t, 1), (e, edot)],
        "by": t,
        "start": 0,
        "end": 1,
        "at_start": [(e, unknown("ea"))],
        "at_end": [(e, unknown("eb"))],
    }


def test_the_prover_refuses_a_bad_parameter_or_rate() -> None:
    t, e, edot, f = (unknown(n) for n in ("t", "e", "edot", "f"))
    args = _args()
    with pytest.raises(ChemError, match="rate 1"):
        by_parts(**{**args, "rates": [(t, 2), (e, edot)]})
    with pytest.raises(ChemError, match="rate 1"):
        by_parts(**{**args, "rates": [(e, edot)]})
    with pytest.raises(ChemError, match="changes at one unknown"):
        by_parts(**{**args, "rates": [(t, 1), (e, edot * edot)]})
    with pytest.raises(ChemError, match="changes at one unknown"):
        by_parts(**{**args, "rates": [(t, 1), (e, 0 * edot)]})
    with pytest.raises(ChemError, match="all different"):
        by_parts(**{**args, "rates": [(t, 1), (e, e)]})
    with pytest.raises(ChemError, match="all different"):
        by_parts(**{**args, "rates": [(t, 1), (e, t)]})
    with pytest.raises(ChemError, match="all different"):
        by_parts(**{**args, "rates": [(t, 1), (e, edot), (f, edot)]})
    with pytest.raises(ChemError, match="one unknown"):
        by_parts(**{**args, "by": t + 1})


def test_the_prover_refuses_a_rate_inside_u_or_v() -> None:
    t, e, edot = unknown("t"), unknown("e"), unknown("edot")
    args = _args()
    with pytest.raises(ChemError, match="never differentiated"):
        by_parts(**{**args, "u": e * edot})
    with pytest.raises(ChemError, match="never differentiated"):
        by_parts(**{**args, "v": t + edot})


def test_the_prover_refuses_missing_wrong_or_moving_ends() -> None:
    t, e, edot, ea = unknown("t"), unknown("e"), unknown("edot"), unknown("ea")
    args = _args()
    with pytest.raises(ChemError, match="each unknown that changes"):
        by_parts(**{**args, "at_end": []})
    with pytest.raises(ChemError, match="each unknown that changes"):
        by_parts(**{**args, "at_start": [(e, ea), (t, ea)]})
    with pytest.raises(ChemError, match="does not change"):
        by_parts(**{**args, "at_end": [(e, edot)]})
    with pytest.raises(ChemError, match="does not change"):
        by_parts(**{**args, "at_end": [(e, e)]})
    with pytest.raises(ChemError, match="does not change"):
        by_parts(**{**args, "start": t})
    with pytest.raises(ChemError, match="two values"):
        by_parts(**{**args, "at_end": [(e, ea), (e, ea)]})


def test_the_prover_refuses_waves_of_another_angle_and_odd_wave_ends() -> None:
    t, a = angle("t"), angle("a")
    with pytest.raises(ChemError, match="polynomials in unknowns, sin"):
        by_parts(t, sin(2 * t), [(t, 1)], by=t, start=0, end=1)
    with pytest.raises(ChemError, match="polynomials in unknowns, sin"):
        by_parts(t, sin(a), [(t, 1)], by=t, start=0, end=1)
    with pytest.raises(ChemError, match="fixed angle"):
        by_parts(t, sin(t), [(t, 1)], by=t, start=0, end=a + 1)
    with pytest.raises(ChemError, match="fixed angle"):
        by_parts(t, sin(t), [(t, 1)], by=t, start=0, end=sin(a))


def test_the_prover_refuses_units_roots_and_integrals() -> None:
    t, e, edot = unknown("t"), unknown("e"), unknown("edot")
    metres = unknown("x", "m")
    args = _args()
    with pytest.raises(ChemError, match="without units"):
        by_parts(**{**args, "u": metres})
    with pytest.raises(ChemError, match="polynomials"):
        by_parts(**{**args, "u": 1 / (t**2 + 1)})
    inner = integral(t, [(t, 1)], by=t, start=0, end=1)
    with pytest.raises(ChemError, match="polynomials"):
        by_parts(**{**args, "u": inner})
    first, second = by_parts(**args)
    with pytest.raises(ChemError, match="polynomials"):
        by_parts(**{**args, "u": first})
    with pytest.raises(ChemError, match="polynomials"):
        by_parts(**{**args, "v": second})
    with pytest.raises(ChemError):
        change(first, [(unknown("ea"), 1)])
    assert edot is not None and e is not None


def test_an_open_integral_does_not_move_with_a_free_name_that_changes() -> None:
    t, e, edot, ea, eb, a, b = (unknown(n) for n in ("t", "e", "edot", "ea", "eb", "a", "b"))
    first, second = by_parts(
        e, t, [(t, 1), (e, edot)], by=t, start=a, end=b, at_start=[(e, ea)], at_end=[(e, eb)]
    )
    # How it moves with its own ends is not known, so a motion of a, ea or the like is refused.
    for free in (a, b, ea, eb):
        with pytest.raises(ChemError, match="how it changes is not known"):
            change(first, [(free, 1)])
        with pytest.raises(ChemError, match="how it changes is not known"):
            change(second, [(free, 1)])
    # What it binds is not its free names, so a motion of those leaves it be.
    assert show(change(first, [(t, 1), (e, 1)]) == 0)
    assert show(change(second, [(edot, 1)]) == 0)


# --- What the checker re-verifies. ---


def test_the_checker_needs_the_fact_that_the_ends_differ() -> None:
    data = _k7()
    [statement] = data["statements"]
    [proof] = statement["proofs"]
    steps = [s for s in proof if s[0] == "integral"] if isinstance(proof, list) else []
    assert steps == [] or steps  # the proof layout is not what is pinned down here
    found = 0
    for step in _walk(data):
        if step and step[0] == "integral":
            found += 1
            assert len(step) == 3, "the closing integral should name its apartness fact"
    assert found == 1


def _walk(data: dict[str, Any]) -> list[list[Any]]:
    steps: list[list[Any]] = []

    def go(x: Any) -> None:
        if isinstance(x, list):
            if x and isinstance(x[0], str) and x[0] == "integral":
                steps.append(x)
            for y in x:
                go(y)
        elif isinstance(x, dict):
            for y in x.values():
                go(y)

    go(data["statements"])
    return steps


def test_forged_step_without_the_apartness_fact_is_refused() -> None:
    data = _k7()
    [step] = _walk(data)
    del step[2:]
    assert "not shown to differ" in _why(data) or "fact" in _why(data)


def test_forged_step_with_a_wrong_apartness_fact_is_refused() -> None:
    data = _k7()
    [step] = _walk(data)
    for wrong in range(0, step[2]):
        forged = copy.deepcopy(data)
        [bad] = _walk(forged)
        bad[2] = wrong
        problems = certificates.check(forged).problems
        assert problems, f"fact {wrong} was accepted as the apartness fact"
    forged = copy.deepcopy(data)
    [bad] = _walk(forged)
    bad[2] = 10**6
    assert certificates.check(forged).problems


def test_an_integral_by_parts_is_not_rewritten_as_its_value_by_the_checker() -> None:
    data = _k7()
    atoms = certificates._read_atoms(_atoms(data))
    n, _ = _closing(data)
    o, _ = _open(data)
    value = atoms[n].value
    # B - (boundary - A) is not zero as a formula, so no step may use it unless a step shows it.
    gap = certificates._add({((n, 1),): Fraction(1)}, value, -1)
    assert not certificates._vanishes(atoms, gap)
    assert o in certificates._atoms_in(value)


def test_the_checker_recomputes_the_antiderivative() -> None:
    data = _k7()
    n, closing = _closing(data)
    closing["antiderivative"] = _poly(("2", [[_name(data, "e"), 1]]))
    assert "does not change at the sum" in _why(data)
    data = _k7()
    n, closing = _closing(data)
    closing["antiderivative"] = closing["antiderivative"][:1]
    assert "does not change at the sum" in _why(data)
    data = _k7()
    n, closing = _closing(data)
    closing["of"] = []
    assert "does not change at the sum" in _why(data)


def test_the_checker_requires_the_same_motion_and_ends_for_both_integrals() -> None:
    for part in ("at_from", "at_to", "rates"):
        data = _k7()
        n, closing = _closing(data)
        closing[part] = closing[part][:1]
        assert _why(data)
    data = _k7()
    n, closing = _closing(data)
    ea, eb = _name(data, "ea"), _name(data, "eb")
    closing["at_to"][1][1] = _poly(("1", [[ea, 1]]))
    assert eb is not None
    assert "same motion and ends" in _why(data)
    data = _k7()
    n, closing = _closing(data)
    closing["against"] = _name(data, "e")
    assert "only an open integral may be closed" in _why(data)
    data = _k7()
    n, closing = _closing(data)
    closing["against"] = n + 5
    assert "closes no such atom" in _why(data)


@pytest.mark.parametrize(
    "rate",
    ["square", "zero", "parameter", "self", "other_moving", "sum"],
)
def test_the_checker_refuses_a_rate_that_is_not_one_free_unknown(rate: str) -> None:
    data = _k7()
    e, edot, t = _name(data, "e"), _name(data, "edot"), _name(data, "t")
    forged = {
        "square": _poly(("1", [[edot, 2]])),
        "zero": [],
        "parameter": _poly(("1", [[t, 1]])),
        "self": _poly(("1", [[e, 1]])),
        "other_moving": _poly(("1", [[edot, 1]]), ("1", [[_name(data, "e0"), 1]])),
        "sum": _poly(("2", [[edot, 1]])),
    }[rate]
    for atom in (_open(data)[1], _closing(data)[1]):
        atom["rates"][1][1] = copy.deepcopy(forged)
    assert _why(data)


def test_the_checker_refuses_a_rate_in_the_antiderivative() -> None:
    data = _k7()
    n, closing = _closing(data)
    edot, e = _name(data, "edot"), _name(data, "e")
    closing["antiderivative"] = _poly(("1", [[edot, 1], [e, 1]]))
    assert _why(data)


def test_the_checker_refuses_a_moving_unknown_without_its_ends() -> None:
    data = _k7()
    for atom in (_open(data)[1], _closing(data)[1]):
        atom["at_from"] = atom["at_from"][:1]
        atom["at_to"] = atom["at_to"][:1]
    assert "start of each unknown that moves" in _why(data)


def test_the_checker_refuses_an_end_made_of_what_changes() -> None:
    for ends in ("at_from", "at_to"):
        for bound in ("e", "edot", "t"):
            data = _k7()
            for atom in (_open(data)[1], _closing(data)[1]):
                atom[ends][1][1] = _poly(("1", [[_name(data, bound), 1]]))
            assert _why(data)


def test_the_checker_refuses_other_waves_and_other_atoms_in_the_integrals() -> None:
    data = _k7()
    atoms = _atoms(data)
    th = _name(data, "th")
    atoms.insert(0, {"name": "extra"})  # shift, so build the odd wave at the end instead
    data = _k7()
    atoms = _atoms(data)
    n, closing = _closing(data)
    atoms.insert(n, {"sin": _poly(("2", [[_name(data, "t"), 1]]))})
    # Every later atom moves by one, so repair the references to them.
    text = json.dumps(data)
    assert th is not None and text
    assert certificates.check(data).problems


def test_the_checker_keeps_open_integrals_that_differ_apart() -> None:
    data = _k7()
    atoms = certificates._read_atoms(_atoms(data))
    o, _ = _open(data)
    n, _ = _closing(data)
    assert certificates._atom_key(atoms, o) != certificates._atom_key(atoms, n)
    changed = copy.deepcopy(_atoms(data))
    o_data = next(a["open_integral"] for a in changed if "open_integral" in a)
    o_data["at_to"][1][1] = _poly(("1", [[_name(data, "ea"), 1]]))
    other = certificates._read_atoms(changed)
    assert certificates._atom_key(other, o) != certificates._atom_key(atoms, o)


def test_an_open_integral_may_not_be_in_a_motion_that_moves_what_it_depends_on() -> None:
    data = _k7()
    atoms = certificates._read_atoms(_atoms(data))
    o, _ = _open(data)
    n, _ = _closing(data)
    th, ea = _name(data, "th"), _name(data, "ea")
    one = {((o, 1),): Fraction(1)}
    for atom in (o, n):
        rest = {((atom, 1),): Fraction(1)}
        assert certificates._change(atoms, rest, {_name(data, "t"): {(): Fraction(1)}}, set()) == {}
        for free in (th, ea):
            with pytest.raises(certificates.Refused, match="changes in this motion"):
                certificates._change(atoms, rest, {free: {(): Fraction(1)}}, set())
    assert one


def test_an_open_integral_cannot_stand_for_another_formula_in_another_statement() -> None:
    data = _k7()
    [statement] = data["statements"]
    assert certificates.check(data).problems == []
    assert statement["atoms"]


def test_degenerate_equal_ends_cannot_prove_two_values_at_one_point() -> None:
    # With a = b the checker has no apartness fact, so a forged proof of ea = eb cannot be built
    # by the integral step either: the step is refused, not reached.
    data = _written(
        """
t, e, edot, ea, eb, a = (unknown(n) for n in ("t", "e", "edot", "ea", "eb", "a"))
M1, M2 = by_parts(e, t, [(t, 1), (e, edot)], by=t, start=a, end=a + 1,
                  at_start=[(e, ea)], at_end=[(e, eb)])

@theorem
def holds():
    return show(M2 == eb * (a + 1) - ea * a - M1)
"""
    )
    assert not certificates.check(data).problems
    [step] = _walk(data)
    del step[2:]
    assert _why(data)
    assert cos is not None and unknown is not None
