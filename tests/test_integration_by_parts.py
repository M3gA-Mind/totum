"""Integration by parts for definite integrals: the product rule, then FTC part 2."""

import copy
import json
from fractions import Fraction
from typing import Any, cast

import pytest
from conftest import add_normalized_construction

from totum import (
    ChemError,
    angle,
    by_parts,
    certificates,
    change,
    integral,
    show,
    sin,
    sqrt,
    unknown,
)
from totum.checking.checker import check
from totum.prover.witness.book import Book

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
    result = check("from totum import *\n" + body, "parts.totum.py")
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


def _kind(data: dict[str, Any], kind: str) -> int:
    return next(n for n, a in enumerate(_atoms(data)) if kind in a)


def _name(data: dict[str, Any], name: str) -> int:
    return next(n for n, a in enumerate(_atoms(data)) if a.get("name") == name)


# --- What the prover shows. ---


def test_k7_integration_by_parts_for_m1_is_shown_and_certified() -> None:
    data = _k7()
    assert not certificates.check(data).problems
    kinds = [next(iter(a)) for a in _atoms(data)]
    assert kinds.count("open_integral") == 1 and kinds.count("integral") == 1
    # The closing integral names the open one, and carries no value of its own.
    _n, closing = _closing(data)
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
    return bool(check("from totum import *\n" + setup + body, "parts.totum.py").ok)


def _theorem(claim: str, *given_: str, name: str = "it") -> str:
    inside = (
        f"with given({', '.join(given_)}):\n        return show({claim})"
        if given_
        else (f"return show({claim})")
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
    pair = by_parts(
        e, t, [(t, 1), (e, edot)], by=t, start=a, end=b, at_start=[(e, ea)], at_end=[(e, eb)]
    )
    same = by_parts(
        e, t, [(t, 1), (e, edot)], by=t, start=a, end=b, at_start=[(e, ea)], at_end=[(e, eb)]
    )
    assert pair[0].top == same[0].top and pair[1].top == same[1].top
    other_ends = by_parts(
        e, t, [(t, 1), (e, edot)], by=t, start=a, end=b, at_start=[(e, eb)], at_end=[(e, ea)]
    )
    assert other_ends[0].top != pair[0].top and other_ends[1].top != pair[1].top
    # The exhibited-antiderivative integral is another atom: it is not related to the open one.
    exhibited = integral(t**2 / 2, [(t, 1)], by=t, start=0, end=1)
    assert exhibited.top not in (pair[0].top, pair[1].top)


# --- What the prover refuses. ---


def _args() -> tuple[dict[str, Any], dict[str, Any]]:
    names = {n: unknown(n) for n in ("t", "e", "edot", "f", "ea", "eb")}
    t, e, edot = names["t"], names["e"], names["edot"]
    return names, {
        "u": e,
        "v": t,
        "rates": [(t, 1), (e, edot)],
        "by": t,
        "start": 0,
        "end": 1,
        "at_start": [(e, names["ea"])],
        "at_end": [(e, names["eb"])],
    }


def _refused(args: dict[str, Any], match: str, **changes: Any) -> None:
    with pytest.raises(ChemError, match=match):
        by_parts(**{**args, **changes})


def test_the_prover_refuses_a_bad_parameter_or_rate() -> None:
    n, args = _args()
    t, e, edot, f = n["t"], n["e"], n["edot"], n["f"]
    _refused(args, "rate 1", rates=[(t, 2), (e, edot)])
    _refused(args, "rate 1", rates=[(e, edot)])
    _refused(args, "changes at one unknown", rates=[(t, 1), (e, edot * edot)])
    _refused(args, "changes at one unknown", rates=[(t, 1), (e, 0 * edot)])
    _refused(args, "changes at one unknown", rates=[(t, 1), (e, edot + 1)])
    _refused(args, "all different", rates=[(t, 1), (e, e)])
    _refused(args, "all different", rates=[(t, 1), (e, t)])
    both = {"at_start": [(e, n["ea"]), (f, n["ea"])], "at_end": [(e, n["eb"]), (f, n["eb"])]}
    _refused({**args, **both}, "all different", rates=[(t, 1), (e, edot), (f, edot)])
    _refused(args, "one unknown", by=t + 1)


def test_the_prover_refuses_a_rate_inside_u_or_v() -> None:
    n, args = _args()
    _refused(args, "never differentiated", u=n["e"] * n["edot"])
    _refused(args, "never differentiated", v=n["t"] + n["edot"])


def test_the_prover_refuses_missing_wrong_or_moving_ends() -> None:
    n, args = _args()
    t, e, edot, ea = n["t"], n["e"], n["edot"], n["ea"]
    _refused(args, "each unknown that changes", at_end=[])
    _refused(args, "each unknown that changes", at_start=[(e, ea), (t, ea)])
    _refused(args, "does not change", at_end=[(e, edot)])
    _refused(args, "does not change", at_end=[(e, e)])
    _refused(args, "does not change", start=t)
    _refused(args, "two values", at_end=[(e, ea), (e, ea)])


def test_the_prover_refuses_waves_of_another_angle_and_odd_wave_ends() -> None:
    t, a = angle("t"), angle("a")
    for wave in (sin(t / 2), sin(a), sin(sin(t)), sin(t + a)):
        with pytest.raises(ChemError, match="polynomials in unknowns, sin"):
            by_parts(t, wave, [(t, 1)], by=t, start=0, end=1)
    with pytest.raises(ChemError, match="fixed angle"):
        by_parts(t, sin(t), [(t, 1)], by=t, start=0, end=a + 1)
    with pytest.raises(ChemError, match="fixed angle"):
        by_parts(t, sin(t), [(t, 1)], by=t, start=0, end=sin(a))


def test_the_prover_refuses_units_roots_and_integrals() -> None:
    n, args = _args()
    t = n["t"]
    _refused(args, "without units", u=unknown("x", "m"))
    _refused(args, "polynomials", u=1 / (t**2 + 1))
    _refused(args, "polynomials", u=sqrt(t**2 + 1))
    inner = integral(t, [(t, 1)], by=t, start=0, end=1)
    _refused(args, "polynomials", u=inner)
    first, second = by_parts(**args)
    _refused(args, "polynomials", u=first)
    _refused(args, "polynomials", v=second)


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


def test_the_closing_step_names_the_fact_that_the_ends_differ() -> None:
    [step] = _walk(_k7())
    assert len(step) == 3 and step[0] == "integral"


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
    assert "needs the fact that its ends differ" in _why(data) or "fact" in _why(data)


def test_forged_step_with_a_wrong_apartness_fact_is_refused() -> None:
    data = _k7()
    [_step] = _walk(data)
    # The fact that is named has to be about the gap between the ends, and not one near it.
    terms = [("-1", [[_name(data, "th"), 1]]), ("1", [[_kind(data, "whole_turn"), 1]])]
    gap = _poly(*sorted(terms, key=lambda term: term[1]))
    near = [*gap, ["1", []]]
    text = json.dumps(data).replace(json.dumps(gap), json.dumps(near))
    forged = json.loads(text)
    assert forged != data
    assert "not shown to differ" in _why(forged)
    forged = copy.deepcopy(data)
    [bad] = _walk(forged)
    bad[2] = 10**6
    assert certificates.check(forged).problems


def test_an_integral_by_parts_is_not_rewritten_as_its_value_by_the_checker() -> None:
    data = _k7()
    atoms = certificates.atom_reader._read_atoms(_atoms(data))
    n, _ = _closing(data)
    o, _ = _open(data)
    value = atoms[n].value
    # B - (boundary - A) is not zero as a formula, so no step may use it unless a step shows it.
    gap = certificates.polynomials._add({((n, 1),): Fraction(1)}, value, -1)
    assert not certificates.formulas._vanishes(atoms, gap)
    assert o in certificates.atoms._atoms_in(value)


def test_the_checker_recomputes_the_antiderivative() -> None:
    data = _k7()
    _, closing = _closing(data)
    closing["antiderivative"] = _poly(("2", [[_name(data, "e"), 1]]))
    assert "does not change at the sum" in _why(data)
    data = _k7()
    _, closing = _closing(data)
    closing["antiderivative"] = closing["antiderivative"][:1]
    assert "does not change at the sum" in _why(data)
    data = _k7()
    _n, closing = _closing(data)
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
    _n, closing = _closing(data)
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
    wave = next(n for n, a in enumerate(_atoms(data)) if "cos" in a)
    for make in (_open, _closing):
        forged = copy.deepcopy(data)
        _atoms(forged)[wave] = {"cos": _poly(("2", [[_name(forged, "t"), 1]]))}
        assert "only of polynomials in unknowns, sin(t), and cos(t)" in _why(forged)
        forged = copy.deepcopy(data)
        make(forged)[1]["of"] = _poly(("1", [[_kind(forged, "whole_turn"), 1]]))
        assert "only of polynomials in unknowns, sin(t), and cos(t)" in _why(forged)
    forged = copy.deepcopy(data)
    _closing(forged)[1]["antiderivative"] = _poly(("1", [[_kind(forged, "whole_turn"), 1]]))
    assert "only of polynomials in unknowns, sin(t), and cos(t)" in _why(forged)


def test_the_checker_keeps_open_integrals_that_differ_apart() -> None:
    data = _k7()
    atoms = certificates.atom_reader._read_atoms(_atoms(data))
    o, _ = _open(data)
    n, _ = _closing(data)
    assert certificates.steps._atom_key(atoms, o) != certificates.steps._atom_key(atoms, n)
    changed = copy.deepcopy(_atoms(data))
    o_data = next(a["open_integral"] for a in changed if "open_integral" in a)
    o_data["at_to"][1][1] = _poly(("1", [[_name(data, "ea"), 1]]))
    other = certificates.atom_reader._read_atoms(
        changed[:n]
    )  # the open integral alone, with other ends
    assert certificates.steps._atom_key(other, o) != certificates.steps._atom_key(atoms, o)


def test_an_open_integral_may_not_be_in_a_motion_that_moves_what_it_depends_on() -> None:
    data = _k7()
    atoms = certificates.atom_reader._read_atoms(_atoms(data))
    o, _ = _open(data)
    n, _ = _closing(data)
    th, ea = _name(data, "th"), _name(data, "ea")
    for atom in (o, n):
        rest: certificates.Polynomial = {((atom, 1),): Fraction(1)}
        assert (
            certificates.formulas._change(atoms, rest, {_name(data, "t"): {(): Fraction(1)}}, set())
            == {}
        )
        for free in (th, ea):
            with pytest.raises(certificates.Refused, match="changes in this motion"):
                certificates.formulas._change(atoms, rest, {free: {(): Fraction(1)}}, set())


@pytest.mark.parametrize("which", ["open", "closing"])
def test_an_integral_by_parts_cannot_stand_for_another_formula(which: str) -> None:
    data = _k7()
    [statement] = data["statements"]
    atoms = statement["atoms"]
    into: list[Any] = [None] * len(atoms)
    into[(_open if which == "open" else _closing)(data)[0]] = _poly(("1", []))
    data["statements"].append(
        {
            "rule": "numbers",
            "atoms": [{"name": "u"}],
            "given": [],
            "always": [[">=", [["1", []]]]],
            "proofs": [[["use", 0, 0, into, [], []]]],
            "start": [],
            "throughout": [],
            "goal": [],
        }
    )
    assert "is not put in for another value" in _why(data)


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
    assert "needs the fact that its ends differ" in _why(data)


_P = Any


def _forged_moving_end() -> dict[str, Any]:
    """x' = v, and an open integral of edot whose e runs from x (which moves) to 0, "kept"."""

    def mono(*atoms: int) -> list[Any]:
        return ["1", [[a, 1] for a in atoms]]

    def pos(atom: int) -> list[Any]:
        return [">", [mono(atom)]]

    def steps(atom: int) -> list[Any]:
        return [
            ["given", ">", [mono(atom)], False],
            *(["sum", ">", [mono(atom)], [["1", [n], []]]] for n in range(3)),
        ]

    names = [{"name": n} for n in ("x", "v", "G", "t", "e", "edot", "a", "b")]
    opened = {
        "open_integral": {
            "of": [mono(5)],
            "by": 3,
            "rates": [[3, [["1", []]]], [4, [mono(5)]]],
            "at_from": [[3, [mono(6)]], [4, [mono(0)]]],
            "at_to": [[3, [mono(7)]], [4, []]],
        }
    }
    statement = {
        "rule": "lasts",
        "rates": [[0, [mono(1)]]],
        "fixed": [1, 5],
        "proofs": [steps(1), steps(8)],
        "events": [],
        "given": [pos(8), pos(1)],
        "always": [pos(1), pos(8)],
        "start": [pos(1)],
        "throughout": [],
        "goal": [],
        "atoms": [*names, opened],
    }
    return add_normalized_construction(
        {
            "format": 2,
            "theorems": [{"name": "good", "file": "", "shows": [0]}],
            "statements": [statement],
        }
    )


def test_a_given_about_an_open_integral_depends_on_the_names_in_its_ends() -> None:
    """A is minus x(t) here, so A > 0 cannot stay true while x grows at the rate v > 0."""
    data = _forged_moving_end()
    atoms = certificates.atom_reader._read_atoms(data["statements"][0]["atoms"])
    open_atom = len(atoms) - 1
    formula: certificates.Polynomial = {((open_atom, 1),): Fraction(1)}
    assert {0, 5, 6, 7} <= certificates.formulas._unknowns(atoms, formula)
    assert certificates.check(data).problems, "the forged certificate was accepted"
