"""What a bound on partial derivatives gives a value to, and what it asks (ADR 147).

`partial` reads a fact `B - P >= 0`. That P has a value says that each formula of its template
has one at the members, and that each partial derivative through its order is a number there.
It does not say that the formula `_change` writes for a derivative has a value: the slope of
sqrt(x**4) is 2 x, a number at 0, but `_change` writes it 2 x**3 / sqrt(x**4), and one over the
root has no value at 0. So `partial` gives a value to each formula's own atoms at the members and
to its jets, and asks the rest of what the derivative is made of to have one, as ADR 94 asks it
(review X1). These tests hold that, a template's slots in no other bound's members (X2), and the
count of an example's partials spent before they are listed (M32).
"""

import json
from collections.abc import Callable
from fractions import Fraction
from textwrap import dedent
from typing import Any

import pytest
from test_bounded_partials import (
    SQUARE,
    file_of,
    jet_atom,
    number,
    numbers,
    said,
    term,
    why,
    written,
)

from totum import certificates
from totum.certificates import bounded_partials, steps, work
from totum.certificates.atoms import Atom, Bound, Follow, Jet
from totum.certificates.bounded_partials import _partial
from totum.certificates.core import Polynomial, Refused
from totum.checking.checker import check
from totum.prover.witness.book import Book

Data = dict[str, Any]

NEEDS = (
    "a partial derivative of a bound is made of what may have no value at its members: show "
    "first that each atom of the formula there, and each one over a root or a log, e to a power "
    "and derivative of a number that a motion defines in its partial, has one"
)


def mono(atom: int, power: int = 1, value: Fraction | int = 1) -> Polynomial:
    return {((atom, power),): Fraction(value)}


def poly(*terms: tuple[Fraction | int, tuple[tuple[int, int], ...]]) -> Polynomial:
    return {tuple(factors): Fraction(value) for value, factors in terms}


# --- The review's x1, by hand: a stated bound that is true, used where a root is zero. ---


def stated_sqrt_x4() -> Data:
    """S1, stated: 1 - x**2 >= 0, so the slope of sqrt(x**4), which is 2 x, is at most 2."""
    return {
        "rule": "numbers",
        "open": "the slope of sqrt(x**4) is small near 0",
        "given": [[">=", [term(1), term(-1, (0, 2))]]],
        "always": [[">=", [term(2), term(-1, (3, 1))]]],
        "start": [],
        "throughout": [],
        "goal": [],
        "witness": [[0, "-1"]],
        "atoms": [
            {"name": "x"},
            {"name": "x_slot"},
            {"root": [term(1, (1, 4))]},
            {
                "partials": {
                    "slots": [1],
                    "of": [0],
                    "orders": [1, 1],
                    "formulas": [[term(1, (2, 1))]],
                    "at": [[term(1, (0, 1))]],
                }
            },
        ],
        "_name": "sq",
    }


X1_ATOMS = [
    {"name": "a"},
    {"name": "a_slot"},
    {"root": [term(1, (1, 4))]},
    {"inverse": [term(1, (2, 1))]},
    {
        "partials": {
            "slots": [1],
            "of": [0],
            "orders": [1, 1],
            "formulas": [[term(1, (2, 1))]],
            "at": [[term(1, (0, 1))]],
        }
    },
    {"root": [term(1, (0, 4))]},
    {"inverse": [term(1, (5, 1))]},
]
USE = ["use", 0, 0, [[term(1, (0, 1))], None, None, [term(1, (4, 1))]], [1], []]


def test_partial_asks_one_over_a_root_that_the_derivative_writes() -> None:
    """The review's x1: at a = 0, `partial` would give 1 / sqrt(a**4) a value, and -1 >= 0
    follows. It asks that value, and refuses."""
    given = [["==", [term(1, (0, 1))]]]
    proof = [
        ["given", "==", given[0][1], True],
        ["sum", ">=", [term(1), term(-1, (0, 2))], [["1", [], []], ["-1", [0, 0], []]]],
        USE,
        ["partial", 2, 0, [1]],
        ["sum", ">=", [term(-1)], [["-1", [0, 0, 0, 0], [[term(1, (6, 1))]]]]],
    ]
    s2 = numbers("zero_is_one", X1_ATOMS, given, [">=", [term(-1)]], proof, witness=[[0, "0"]])
    assert why(file_of(stated_sqrt_x4(), s2)).endswith(NEEDS)


def test_partial_takes_one_over_a_root_where_it_is_shown_to_have_a_value() -> None:
    """The positive twin: with sqrt(a**4) > 0, `exists` gives 1 / sqrt(a**4) its value, and
    `partial` gives the slope 2 a**3 / sqrt(a**4) at least -2."""
    given = [[">=", [term(1), term(-1, (0, 2))]], [">", [term(1, (5, 1))]]]
    slope = [term(2), term(2, (0, 3), (6, 1))]
    proof = [
        ["given", ">=", given[0][1], True],
        ["given", ">", given[1][1], True],
        ["exists", 6, 1],
        [*USE[:4], [0], []],
        ["partial", 3, 0, [1]],
    ]
    s2 = numbers("slope_at_a", X1_ATOMS, given, [">=", slope], proof, witness=[[0, "1/2"]])
    lines = certificates.check(file_of(stated_sqrt_x4(), s2))
    assert not lines.problems, lines.problems


# --- Other holes of the symbolic derivative, each at a partial step by itself. ---


def run_with(atoms: list[Atom], bound: int, most: int = 2) -> steps.Run:
    """A run in which the bound has a value and `most - P >= 0` is the fact 0."""
    run = steps.Run(atoms, [])
    run._let_exist({bound})
    run.facts.append((">=", {(): Fraction(most), ((bound, 1),): Fraction(-1)}))
    return run


def bound_of(formula: Polynomial, member: Polynomial, most: int = 1, least: int = 1) -> Atom:
    bound = Bound((1,), (0,), least, most, (formula,), False)
    return Atom("partials", members=(member,), bound=bound)


X, S = mono(0), mono(1)


def case_root_of_a_fourth_power() -> tuple[list[Atom], set[int]]:
    """sqrt(s**4) at x: its slope writes 1 / sqrt(x**4)."""
    atoms = [
        Atom("unknown", "x"),
        Atom("unknown", "s"),
        Atom("root", of=mono(1, 4)),
        Atom("inverse", of=mono(2)),
        Atom("root", of=mono(0, 4)),
        Atom("inverse", of=mono(4)),
    ]
    return [*atoms, bound_of(mono(2), X)], {4, 5}


def case_a_power_below_one() -> tuple[list[Atom], set[int]]:
    """s * sqrt(s), x**(3/2), at x: its slope (3/2) sqrt(x) is a number at 0, but is written
    with 1 / sqrt(x)."""
    atoms = [
        Atom("unknown", "x"),
        Atom("unknown", "s"),
        Atom("root", of=S),
        Atom("inverse", of=mono(2)),
        Atom("root", of=X),
        Atom("inverse", of=mono(4)),
    ]
    return [*atoms, bound_of(poly((1, ((1, 1), (2, 1)))), X)], {4, 5}


def case_nested_roots() -> tuple[list[Atom], set[int]]:
    """sqrt(sqrt(s**8)), x**2, at x: its slope writes one over each root."""
    atoms = [
        Atom("unknown", "x"),
        Atom("unknown", "s"),
        Atom("root", of=mono(1, 8)),
        Atom("root", of=mono(2)),
        Atom("inverse", of=mono(3)),
        Atom("inverse", of=mono(2)),
        Atom("root", of=mono(0, 8)),
        Atom("root", of=mono(6)),
        Atom("inverse", of=mono(7)),
        Atom("inverse", of=mono(6)),
    ]
    return [*atoms, bound_of(mono(3), X)], {6, 7, 8, 9}


def case_one_over_a_root() -> tuple[list[Atom], set[int]]:
    """1 / (1 + sqrt(s**4)), 1 / (1 + x**2), at x: one over is its own atom and has a value; its
    slope writes one over the root, which may have none."""

    def one_plus(root: int) -> Polynomial:
        return poly((1, ()), (1, ((root, 1),)))

    atoms = [
        Atom("unknown", "x"),
        Atom("unknown", "s"),
        Atom("root", of=mono(1, 4)),
        Atom("inverse", of=mono(2)),
        Atom("inverse", of=one_plus(2)),
        Atom("root", of=mono(0, 4)),
        Atom("inverse", of=mono(5)),
        Atom("inverse", of=one_plus(5)),
    ]
    return [*atoms, bound_of(mono(4), X)], {5, 6, 7}


def case_a_log() -> tuple[list[Atom], set[int]]:
    """log(s) at x: its slope is 1 / x, asked though log(x) has a value."""
    atoms = [
        Atom("unknown", "x"),
        Atom("unknown", "s"),
        Atom("log", of=S),
        Atom("inverse", of=S),
        Atom("log", of=X),
        Atom("inverse", of=X),
    ]
    return [*atoms, bound_of(mono(2), X)], {4, 5}


def case_erf() -> tuple[list[Atom], set[int]]:
    """erf(s) at x: its slope is written with e to -x**2, which has a value only by `exp`."""
    atoms = [
        Atom("unknown", "x"),
        Atom("unknown", "s"),
        Atom("erf_integral", of=S),
        Atom("exp", of=mono(1, 2, -1)),
        Atom("erf_integral", of=X),
        Atom("exp", of=mono(0, 2, -1)),
    ]
    return [*atoms, bound_of(mono(2), X)], {5}


def case_a_defined_number() -> tuple[list[Atom], set[int]]:
    """A number that a motion defines, at s, then at x: its slope is its derivative in its
    argument, which has a value only as a step gives it one."""
    key = ("a definition", ((0, 0, 1),))

    def at(member: Polynomial, by: int | None = None) -> Atom:
        follow = Follow(0, 0, by, "w" if by == 0 else "", key)
        return Atom("follow", "top.y", members=(member,), follow=follow)

    atoms = [Atom("unknown", "x"), Atom("unknown", "s"), at(S), at(S, 0), at(X), at(X, 0)]
    return [*atoms, bound_of(mono(2), X)], {4, 5}


CASES: list[Callable[[], tuple[list[Atom], set[int]]]] = [
    case_root_of_a_fourth_power,
    case_a_power_below_one,
    case_nested_roots,
    case_one_over_a_root,
    case_a_log,
    case_erf,
    case_a_defined_number,
]


@pytest.mark.parametrize("case", CASES, ids=lambda case: case.__name__[5:])
def test_partial_asks_what_the_derivative_writes_and_the_formula_is_not(case: Any) -> None:
    """Each is refused while the formula at x, or what its slope writes, has no value, and taken
    once all of it has one: one at a time, so each is asked. Before the fourth review the
    formula's own atoms were given a value, and only the slope's were asked."""
    atoms, asked = case()
    bound = len(atoms) - 1
    for given in range(len(asked)):
        run = run_with(atoms, bound)
        run.exist |= set(sorted(asked)[:given])
        with pytest.raises(Refused, match=NEEDS):
            _partial(run, ["partial", 0, 0, [1]])
    run = run_with(atoms, bound)
    run.exist |= asked
    _partial(run, ["partial", 0, 0, [1]])
    assert len(run.facts) == 3


def test_partial_adds_nothing_to_what_has_a_value() -> None:
    """sin(F(x)) + log(x) at x: F(x), F'(x) of a field of order 4, and the waves of them, have a
    value with x (`Run._waves_follow`). log(x) and one over x are asked: refused until a proof
    gives them one, and then `partial` adds only its two facts, and no atom with a value (review
    Z1). Before the fourth review this test held that `partial` gave log(x) its value."""
    plain = (0,) * 7

    def jet(index: int) -> Jet:
        return Jet(((0, plain),), plain, 4, (index,), plain)

    atoms = [
        Atom("unknown", "x"),
        Atom("unknown", "s"),
        Atom("jet", "F", members=(S,), jet=jet(0)),
        Atom("jet", "F", members=(S,), jet=jet(1)),
        Atom("sin", of=mono(2)),
        Atom("cos", of=mono(2)),
        Atom("jet", "F", members=(X,), jet=jet(0)),
        Atom("jet", "F", members=(X,), jet=jet(1)),
        Atom("sin", of=mono(6)),
        Atom("cos", of=mono(6)),
        Atom("log", of=S),
        Atom("inverse", of=S),
        Atom("log", of=X),
        Atom("inverse", of=X),
    ]
    atoms.append(bound_of(poly((1, ((4, 1),)), (1, ((10, 1),))), X))
    run = run_with(atoms, len(atoms) - 1)
    assert {6, 7, 8, 9} <= run.exist and not {12, 13} & run.exist
    run.exist.add(13)
    with pytest.raises(Refused, match=NEEDS):
        _partial(run, ["partial", 0, 0, [1]])
    run.exist.add(12)
    before = set(run.exist)
    _partial(run, ["partial", 0, 0, [1]])
    assert run.exist == before
    assert len(run.facts) == 3


# --- The review's m11: a slot of one bound is a member of another. ---


def test_a_slot_is_in_no_members_of_another_bound() -> None:
    """With the slot zs of one bound the member of another, the walk of the members' formulas
    meets a slot: refused as a slot that is not fresh (review X2, M11)."""

    def jet(at: int) -> Data:
        return jet_atom([term(1, (at, 1))], 0)

    def two(slots: list[int], formula: int) -> Data:
        at = [[term(1, (0, 1))], [term(1, (1, 1))]]
        formulas = [[term(1, (formula, 1))]]
        return {
            "partials": {
                "slots": slots,
                "of": [0],
                "orders": [1, 1],
                "formulas": formulas,
                "at": at,
            }
        }

    s1_atoms = [{"name": "y"}, {"name": "c"}, {"name": "ys"}, {"name": "cs"}, jet(3), jet(1)]
    s1 = numbers(
        "s1",
        [*s1_atoms, two([2, 3], 4)],
        [],
        [">=", [term(1), term(-1, (6, 1))]],
        [["sum", ">=", [term(1)], [["1", [], []]]], ["all_partials", 6, number(1)]],
    )
    order_zero = {
        "partials": {
            "slots": [1],
            "of": [0],
            "orders": [0, 0],
            "formulas": [[term(1, (2, 1))]],
            "at": [[term(1, (0, 1))]],
        }
    }
    s2_atoms = [{"name": "y"}, {"name": "zs"}, jet(1), order_zero, jet(0)]
    s2_atoms += [{"name": "ys2"}, {"name": "cs2"}, jet(6), two([5, 6], 7)]
    g2 = [[term(1), term(-1, (4, 1))], [term(1), term(1, (4, 1))]]
    into = [[term(1, (0, 1))], [term(1, (1, 1))], None, None, None, [term(1, (2, 1))]]
    proof = [
        ["given", ">=", g2[0], False],
        ["given", ">=", g2[1], False],
        ["use", 0, 0, [*into, [term(1, (8, 1))]], [], []],
        ["partial", 2, 0, [1]],
        ["all_partials", 3, number(1)],
    ]
    s2 = numbers(
        "s2",
        s2_atoms,
        [[">=", one] for one in g2],
        [">=", [term(1), term(-1, (3, 1))]],
        proof,
        witness=[[0, "0"], [4, "0"]],
    )
    assert why(file_of(s1, s2)).endswith(
        "the slots of a bound on partial derivatives are unknowns of it alone, in no other part of "
        "the statement, with no bound of their own"
    )


# --- An example's count, spent before its partials are listed (M32). ---


def test_an_example_spends_the_count_of_its_partials_before_it_lists_them(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Each listing of an example's partials comes right after the count of them is spent."""
    data = written(SQUARE)
    events: list[tuple[str, object]] = []
    spend, indices = work._spend, bounded_partials._indices

    def spent(amount: int) -> None:
        events.append(("spend", amount))
        spend(amount)

    def listed(n: int, least: int, most: int) -> Any:
        events.append(("list", work._TERM * bounded_partials._count(n, least, most)))
        return indices(n, least, most)

    monkeypatch.setattr(bounded_partials, "_spend", spent)
    monkeypatch.setattr(bounded_partials, "_indices", listed)
    lines = certificates.check(data)
    assert not lines.problems, lines.problems
    places = [n for n, (kind, _) in enumerate(events) if kind == "list"]
    assert places
    for place in places:
        assert events[place - 1] == ("spend", events[place][1])


def test_two_formulas_from_order_zero_read_with_one_and() -> None:
    """Two formulas from order 0: "each of F(y), y * F(y) and their partial derivatives", with
    one "and" (review n2)."""
    lines = said(
        written(
            """
            SMALL = everywhere(
                [partials_at_most([F(y), y * F(y)], of=[y], orders=(0, 1), bound=1)],
                at=[y],
                example=[(F, 0)],
            )

            @theorem
            def two():
                with SMALL:
                    return lasts([(x, v), (v, -x + F(x))], always=[x**2 + v**2 + 1 > 0])
            """
        )
    )["two"]
    assert lines[1] == (
        "at every point y: each of F(y), y * F(y) and their partial derivatives in y through "
        "order 1 has a value, not above 1 and not below -1"
    )


# --- An atom at the members is found as it is, not as one only the same where all has a value. ---

MISS = "a partial derivative of a bound needs an atom at its members: write it"
PLAIN = (0,) * 7


def field_jet(member: Polynomial, index: int = 0) -> Atom:
    return Atom("jet", "F", members=(member,), jet=Jet(((0, PLAIN),), PLAIN, 4, (index,), PLAIN))


# x**2 * (1/x): the same as x wherever 1/x has a value, which it has not at 0.
NOT_REDUCED = poly((1, ((0, 2), (2, 1))))


def stated_sin_bound() -> Data:
    """S1, proved: |sin x| <= 1, as 1 -+ sin x = (1 -+ sin x)**2 / 2 + cos(x)**2 / 2, so the bound
    of sin of order 0 at x is at most 1. Atoms: x, xs, sin(xs), P, sin(x), cos(x)."""
    atoms = [
        {"name": "x"},
        {"name": "xs"},
        {"sin": [term(1, (1, 1))]},
        {
            "partials": {
                "slots": [1],
                "of": [0],
                "orders": [0, 0],
                "formulas": [[term(1, (2, 1))]],
                "at": [[term(1, (0, 1))]],
            }
        },
        {"sin": [term(1, (0, 1))]},
        {"cos": [term(1, (0, 1))]},
    ]
    below, above = [term(1), term(-1, (4, 1))], [term(1), term(1, (4, 1))]
    proof = [
        ["sum", ">=", below, [["1/2", [], [below]], ["1/2", [], [[term(1, (5, 1))]]]]],
        ["sum", ">=", above, [["1/2", [], [above]], ["1/2", [], [[term(1, (5, 1))]]]]],
        ["all_partials", 3, number(1)],
    ]
    return numbers("sin_small", atoms, [], [">=", [term(1), term(-1, (3, 1))]], proof)


def sin_used(*extra: Data, claim: list[Any], last: list[Any]) -> Data:
    """S2: x, 1/x, sin(x**2 * (1/x)), a slot, sin(slot), P at x, then `extra`. Given x == 0, S1
    is used at x and `partial` gives its one conjunct; `last` is the step after it."""
    atoms = [
        {"name": "x"},
        {"inverse": [term(1, (0, 1))]},
        {"sin": [term(1, (0, 2), (1, 1))]},
        {"name": "as"},
        {"sin": [term(1, (3, 1))]},
        {
            "partials": {
                "slots": [3],
                "of": [0],
                "orders": [0, 0],
                "formulas": [[term(1, (4, 1))]],
                "at": [[term(1, (0, 1))]],
            }
        },
        *extra,
    ]
    given = [["==", [term(1, (0, 1))]]]
    into = [[term(1, (0, 1))], None, None, [term(1, (5, 1))], None, None]
    proof = [
        ["given", "==", given[0][1], True],
        ["use", 0, 0, into, [], []],
        ["partial", 1, 0, [0]],
        *last,
    ]
    s2 = numbers("zero_is_one", atoms, given, claim, proof, witness=[[0, "0"]])
    return file_of(stated_sin_bound(), s2)


def test_a_proved_bound_of_sin_gives_no_value_to_one_over_zero() -> None:
    """The review's y1: sin(x**2 * (1/x)) is the same as sin(x) where 1/x has a value. Found by
    `same`, it was given a value as the formula's own atom, and 1/x with it, at x = 0: so -1 >= 0
    from a proved |sin x| <= 1. An atom is found as it is, so here none is."""
    minus_one = ["sum", ">=", [term(-1)], [["-1", [0, 0], [[term(1, (1, 1))]]]]]
    assert why(sin_used(claim=[">=", [term(-1)]], last=[minus_one])).endswith(MISS)


def test_a_proved_bound_of_sin_gives_its_conjunct_at_the_atom_as_it_is() -> None:
    """The twin: with sin(x) among the atoms, after the one that is only the same, `partial`
    finds it and gives 1 + sin(x) >= 0; 1/x still has no value, so -1 >= 0 is refused."""
    claim = [">=", [term(1), term(1, (6, 1))]]
    data = sin_used({"sin": [term(1, (0, 1))]}, claim=claim, last=[])
    assert said(data)["zero_is_one"][-1] == "so: sin(x) + 1 >= 0"
    minus_one = ["sum", ">=", [term(-1)], [["-1", [0, 0], [[term(1, (1, 1))]]]]]
    data = sin_used({"sin": [term(1, (0, 1))]}, claim=[">=", [term(-1)]], last=[minus_one])
    assert why(data).endswith("it uses what may have no value")


def field_bound() -> Data:
    """S1, proved: given |F(y)| <= 1, the bound of F of order 0 at y is at most 1."""
    atoms = [
        {"name": "y"},
        {"name": "ys"},
        jet_atom([term(1, (1, 1))], 0),
        jet_atom([term(1, (0, 1))], 0),
        {
            "partials": {
                "slots": [1],
                "of": [0],
                "orders": [0, 0],
                "formulas": [[term(1, (2, 1))]],
                "at": [[term(1, (0, 1))]],
            }
        },
    ]
    given = [[term(1), term(-1, (3, 1))], [term(1), term(1, (3, 1))]]
    proof = [*(["given", ">=", one, True] for one in given), ["all_partials", 4, number(1)]]
    return numbers(
        "s1",
        atoms,
        [[">=", one] for one in given],
        [">=", [term(1), term(-1, (4, 1))]],
        proof,
        witness=[[0, "0"], [3, "0"]],
    )


def test_a_proved_bound_of_a_field_gives_no_value_to_one_over_zero() -> None:
    """The review's y2: F(y**2 * (1/y)) before F(y) among the atoms. `use` puts F(y) in for F(y),
    and `partial` found F(y**2 / y) by `same`, and gave 1/y a value at y = 0. It finds F(y)."""
    atoms = [
        {"name": "y"},
        {"inverse": [term(1, (0, 1))]},
        jet_atom([term(1, (0, 2), (1, 1))], 0),
        {"name": "as"},
        jet_atom([term(1, (3, 1))], 0),
        jet_atom([term(1, (0, 1))], 0),
        {
            "partials": {
                "slots": [3],
                "of": [0],
                "orders": [0, 0],
                "formulas": [[term(1, (4, 1))]],
                "at": [[term(1, (0, 1))]],
            }
        },
    ]
    given = [
        ["==", [term(1, (0, 1))]],
        [">=", [term(1), term(-1, (5, 1))]],
        [">=", [term(1), term(1, (5, 1))]],
    ]
    into = [[term(1, (0, 1))], None, None, [term(1, (5, 1))], [term(1, (6, 1))]]
    proof = [
        *(["given", kind, of, True] for kind, of in given),
        ["use", 0, 0, into, [1, 2], []],
        ["partial", 3, 0, [0]],
        ["sum", ">=", [term(-1)], [["-1", [0, 0], [[term(1, (1, 1))]]]]],
    ]
    s2 = numbers("y2", atoms, given, [">=", [term(-1)]], proof, witness=[[0, "0"], [5, "0"]])
    assert why(file_of(field_bound(), s2)).endswith("it uses what may have no value")
    # The twin: its claim is the conjunct at F(y), which holds.
    s2 = numbers(
        "y2",
        atoms,
        given,
        [">=", [term(1), term(1, (5, 1))]],
        proof[:-1],
        witness=[[0, "0"], [5, "0"]],
    )
    assert said(file_of(field_bound(), s2))["y2"][-1] == "so: F(y) + 1 >= 0"


def test_a_jet_that_holds_a_slot_is_not_found_at_the_members() -> None:
    """The review's m11_observed: F(y * s * (1/s)), with s the template's own slot, comes before
    F(y). It is the same as F(y) where 1/s has a value, and was found, and only the second guard
    refused it. A jet that holds a slot is not found: F(y) is (review Y2)."""
    atoms = [
        {"name": "y"},
        {"name": "as"},
        {"inverse": [term(1, (1, 1))]},
        jet_atom([term(1, (0, 1), (1, 1), (2, 1))], 0),
        jet_atom([term(1, (1, 1))], 0),
        jet_atom([term(1, (0, 1))], 0),
        {
            "partials": {
                "slots": [1],
                "of": [0],
                "orders": [0, 0],
                "formulas": [[term(1, (4, 1))]],
                "at": [[term(1, (0, 1))]],
            }
        },
    ]
    given = [[term(1), term(-1, (5, 1))], [term(1), term(1, (5, 1))]]
    into = [[term(1, (0, 1))], None, None, [term(1, (5, 1))], [term(1, (6, 1))]]
    proof = [
        *(["given", ">=", one, True] for one in given),
        ["use", 0, 0, into, [0, 1], []],
        ["partial", 2, 0, [0]],
        ["sum", ">=", given[0], [["1", [0], []]]],
    ]
    s2 = numbers(
        "m11_observed",
        atoms,
        [[">=", one] for one in given],
        [">=", given[0]],
        proof,
        witness=[[0, "0"], [5, "0"]],
    )
    assert said(file_of(field_bound(), s2))["m11_observed"][-1] == "so: -F(y) + 1 >= 0"


def test_the_members_are_put_in_with_no_slot_left_as_a_second_guard(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`_rebuilt` finds only atoms that hold no slot, and the slots are in no members (X2), so a
    slot left after it is a fault of the lookup: refused, not given a value (review Y2, M11)."""
    atoms, _ = case_a_log()
    run = run_with(atoms, len(atoms) - 1)
    run.exist.add(5)
    monkeypatch.setattr(bounded_partials, "_rebuilt", lambda *_: S)
    with pytest.raises(Refused, match="a slot is left in it"):
        _partial(run, ["partial", 0, 0, [1]])


def lookup_case(name: str, exact: bool) -> tuple[list[Atom], int, list[Any], set[int]]:
    """One case of an atom that is the same as, and not equal to, the one at the members: its
    atoms, the bound, the multi-index, and the atoms here that the step must not give a value."""
    atoms = [Atom("unknown", "x"), Atom("unknown", "s"), Atom("inverse", of=X)]
    top = len(atoms)

    def at(kind: str, of: Polynomial) -> int:
        atoms.append(Atom(kind, of=of))
        return len(atoms) - 1

    if name == "a wave":
        template = at("sin", S)
        at("sin", NOT_REDUCED)
        if exact:
            at("sin", X)
        bound, index = bound_of(mono(template), X, most=0, least=0), [0]
    elif name == "a field at an argument not reduced":
        atoms.append(field_jet(S))
        template = len(atoms) - 1
        atoms.append(field_jet(NOT_REDUCED))
        if exact:
            atoms.append(field_jet(X))
        bound, index = bound_of(mono(template), X, most=0, least=0), [0]
    elif name == "nested functions":
        inner = at("sin", S)
        template = at("exp", mono(inner))
        at("exp", mono(at("sin", NOT_REDUCED)))
        if exact:
            at("exp", mono(at("sin", X)))
        bound, index = bound_of(mono(template), X, most=0, least=0), [0]
    else:
        # The derivative's jet: F'(x**2 / x) is the same as F'(x), which the slope needs.
        atoms += [field_jet(S), field_jet(S, 1), field_jet(X), field_jet(NOT_REDUCED, 1)]
        template = top
        if exact:
            atoms.append(field_jet(X, 1))
        bound, index = bound_of(mono(template), X), [1]
    atoms.append(bound)
    return atoms, len(atoms) - 1, index, {2}


LOOKUPS = ["a wave", "a field at an argument not reduced", "nested functions", "a jet of a slope"]


@pytest.mark.parametrize("name", LOOKUPS)
def test_an_atom_only_the_same_at_the_members_is_not_found(name: str) -> None:
    """Each table has an atom that is the same as the one at the members wherever 1/x has a
    value, and not equal to it. Alone, it is not found; with the atom itself after it, that one
    is found, and 1/x is given no value (review m1). e to sin(x) has a value only by `exp`."""
    atoms, bound, index, kept = lookup_case(name, exact=False)
    with pytest.raises(Refused, match=MISS):
        _partial(run_with(atoms, bound), ["partial", 0, 0, index])
    atoms, bound, index, kept = lookup_case(name, exact=True)
    run = run_with(atoms, bound)
    if name == "nested functions":
        run._exp(bound - 1)
    facts = len(run.facts)
    _partial(run, ["partial", 0, 0, index])
    assert not kept & run.exist
    assert len(run.facts) == facts + 2


def test_a_bound_given_a_value_gives_its_members_one() -> None:
    """P at 1/x has a value only where 1/x has one, as a jet at its arguments: so P given a value
    with its parts gives one to its members (`_let_exist_with_parts`)."""
    atoms = [Atom("unknown", "x"), Atom("unknown", "s"), Atom("inverse", of=X)]
    atoms.append(bound_of(S, mono(2), most=0, least=0))
    run = steps.Run(atoms, [])
    assert 2 not in run.exist
    run._let_exist({3})
    assert {2, 3} <= run.exist


def test_partial_asks_the_formula_at_the_members_to_have_a_value() -> None:
    """sin(s + sqrt(2)) at x: sin(x + sqrt(2)) has a value once sqrt(2) has one, which no member
    makes: refused until a proof gives it one, then the wave follows (`Run._waves_follow`). Before
    the fourth review `partial` gave the wave its value, and asked sqrt(2) first."""
    atoms = [
        Atom("unknown", "x"),
        Atom("unknown", "s"),
        Atom("root", of={(): Fraction(2)}),
        Atom("sin", of=poly((1, ((1, 1),)), (1, ((2, 1),)))),
        Atom("sin", of=poly((1, ((0, 1),)), (1, ((2, 1),)))),
        bound_of(mono(3), X, most=0, least=0),
    ]
    with pytest.raises(Refused, match=NEEDS):
        _partial(run_with(atoms, 5), ["partial", 0, 0, [0]])
    run = run_with(atoms, 5)
    run._let_exist({2})
    assert 4 in run.exist
    _partial(run, ["partial", 0, 0, [0]])
    assert len(run.facts) == 3


def test_each_comparison_of_an_atom_at_the_members_is_spent_by_its_size(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Each atom compared with the one at the members is spent 10 and a pass over the formula put
    in, each factor of each term, as `_pass_work` counts it (review Z4)."""
    charged: list[int] = []
    compared = bounded_partials._compared

    def spent(amount: int, equal: bool) -> bool:
        charged.append(amount)
        return compared(amount, equal)

    monkeypatch.setattr(bounded_partials, "_compared", spent)
    atoms, bound, index, _ = lookup_case("nested functions", exact=True)
    run = run_with(atoms, bound)
    run._exp(bound - 1)
    _partial(run, ["partial", 0, 0, index])
    assert charged
    assert all(amount >= work._pass_work(X) for amount in charged)


NAMED = """
x = unknown("x")

@theorem
def named():
    s = let("s", x**2 + 1)
    return show(s * s + s > 0)
"""


def test_a_name_in_a_statement_with_no_bound_spends_what_it_did_before() -> None:
    """A name is asked to be of no bound only where the statement holds one: so a program with a
    name and no bound spends what it spent before W5-J, 3,251 units on 581fa7f0d."""
    result = check("from totum import *\n" + dedent(NAMED), "named.totum.py")
    assert result.ok, [problem.message for problem in result.problems]
    book = Book()
    for one in result.theorems:
        book.add(one)
    data = json.loads(json.dumps(book.data()))
    assert [one.units for one in certificates.report(data)] == [3251]


def test_multi_indices_are_listed_without_a_call_for_each_slot() -> None:
    """Of order 0 there is one multi-index however many slots there are, so the count allows any
    number of them: neither checker may need a call for each slot (review of PR 989). Both list
    them in one order, by order and then with the first slot's count highest."""
    from totum.certificates.bounded_partials import _indices as checked
    from totum.prover.core.bounds import _indices as proved

    for listed in (list(checked(5000, 0, 0)), list(proved(5000, 0, 0))):
        assert listed == [(0,) * 5000]
    assert (
        list(checked(3, 0, 2))
        == list(proved(3, 0, 2))
        == [
            (0, 0, 0),
            (1, 0, 0),
            (0, 1, 0),
            (0, 0, 1),
            (2, 0, 0),
            (1, 1, 0),
            (1, 0, 1),
            (0, 2, 0),
            (0, 1, 1),
            (0, 0, 2),
        ]
    )
    assert list(checked(1, 1, 3)) == list(proved(1, 1, 3)) == [(1,), (2,), (3,)]


def test_multi_indices_are_given_one_at_a_time() -> None:
    """Of order 1 over n slots there are n + 1 multi-indices of n counts each, so a bound wide
    enough that their count passes the prover's caps still holds n**2 counts in all: both
    enumerations give them one at a time, so the first partial is checked before the rest are
    made, and none holds them all (review of PR 989)."""
    import inspect

    from totum.certificates.bounded_partials import _indices as checked
    from totum.prover.core.bounds import _indices as proved

    for listing in (checked, proved):
        indices = listing(5_000, 1, 1)
        assert inspect.isgenerator(indices)
        assert next(indices) == (1, *([0] * 4_999))
