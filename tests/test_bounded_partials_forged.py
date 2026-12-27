"""Files forged by hand against the step `partial` of a bound on partial derivatives (ADR 147).

The fourth code review's files: each proves a bound with `all_partials`, then reads it with
`partial`, then uses an atom that has no value, such as 1/x at x = 0, to show -1 >= 0. They were
accepted while `partial` gave a value to the atoms it found at the members: the member 0 for s in
s * (1/t) drops 1/x from the formula at the members, so `all_partials` asked nothing of it, and
`partial` gave it a value all the same (review Z1). `partial` gives a value to nothing now, and
`all_partials` asks each atom of the formula as written, so each is refused where it shows the
bound (review A1); with the bound stated, where the atom is used. The fifth review's files of
order 0 (n1, n2, n3, n14) and their twins of order 1 are here too.
"""

from collections.abc import Sequence
from typing import Any

import pytest
from test_bounded_partials import file_of, jet_atom, number, said, term, why

Data = dict[str, Any]

NO_VALUE = "it uses what may have no value"
NOT_SHOWN = "a partial derivative of a bound may have no value"
NEEDS = (
    "a partial derivative of a bound is made of what may have no value at its members: show "
    "first that each atom of the formula there, and each one over a root or a log, e to a power "
    "and derivative of a number that a motion defines in its partial, has one"
)
ONE = ["sum", ">=", number(1), [["1", [], [number(1)]]]]
MINUS_ONE = ["sum", ">=", [term(-1)], [["-1", [0, 0], [[term(1, (1, 1))]]]]]
X = term(1, (0, 1))


def bound(slots: list[int], formula: list[Any], at: list[Any]) -> Data:
    """A bound of order 0 in the first slot."""
    return {
        "partials": {"slots": slots, "of": [0], "orders": [0, 0], "formulas": [formula], "at": at}
    }


def statement(
    name: str, atoms: list[Data], steps: list[Any], given: Sequence[Any] = (), **more: Any
) -> Data:
    return {
        "rule": "numbers",
        "proofs": [steps],
        "given": [list(one) for one in given],
        "always": [more.get("always", [">=", [term(-1)]])],
        "start": [],
        "throughout": [],
        "goal": [],
        "witness": more.get("witness", []),
        "atoms": atoms,
        "_name": name,
    }


def at_zero(name: str, atoms: list[Data], number_of_bound: int) -> Data:
    """Given x == 0, `1 >= 0`, then the bound shown and read, then -1 >= 0 from 1/x."""
    steps = [
        ["given", "==", [X], True],
        ONE,
        ["all_partials", number_of_bound, number(1)],
        ["partial", 2, 0, [0]],
        MINUS_ONE,
    ]
    return file_of(statement(name, atoms, steps, [("==", [X])], witness=[[0, "0"]]))


def z1_zero() -> Data:
    """s * (1/t) at (0, x): 1/x is found, and dropped by the member 0."""
    atoms: list[Data] = [
        {"name": "x"},
        {"inverse": [X]},
        {"name": "s"},
        {"name": "t"},
        {"inverse": [term(1, (3, 1))]},
        bound([2, 3], [term(1, (2, 1), (4, 1))], [[], [X]]),
    ]
    return at_zero("z1_zero", atoms, 5)


def z2() -> Data:
    """s * sqrt(t) at (0, -1), with nothing given: sqrt(-1)**2 = -1."""
    atoms: list[Data] = [
        {"name": "s"},
        {"name": "t"},
        {"root": [term(1, (1, 1))]},
        {"root": [term(-1)]},
        bound([0, 1], [term(1, (0, 1), (2, 1))], [[], [term(-1)]]),
    ]
    steps = [
        ONE,
        ["all_partials", 4, number(1)],
        ["partial", 1, 0, [0]],
        ["sum", ">=", [term(-1)], [["1", [], [[term(1, (3, 1))]]]]],
    ]
    return file_of(statement("z2", atoms, steps))


def z3() -> Data:
    """s/t - u/t at (1, x, 1): it cancels, with no member 0."""
    atoms: list[Data] = [
        {"name": "x"},
        {"inverse": [X]},
        {"name": "s"},
        {"name": "t"},
        {"name": "u"},
        {"inverse": [term(1, (3, 1))]},
        {
            "partials": {
                "slots": [2, 3, 4],
                "of": [0],
                "orders": [0, 0],
                "formulas": [[term(1, (2, 1), (5, 1)), term(-1, (4, 1), (5, 1))]],
                "at": [number(1), [X], number(1)],
            }
        },
    ]
    return at_zero("z3", atoms, 6)


def z4() -> Data:
    """sin(s * (1/t)) at (0, x): 1/x is dropped inside a wave, and sin(0) is found."""
    atoms: list[Data] = [
        {"name": "x"},
        {"inverse": [X]},
        {"sin": []},
        {"cos": []},
        {"name": "s"},
        {"name": "t"},
        {"inverse": [term(1, (5, 1))]},
        {"sin": [term(1, (4, 1), (6, 1))]},
        bound([4, 5], [term(1, (7, 1))], [[], [X]]),
    ]
    below, above = [term(1), term(-1, (2, 1))], [term(1), term(1, (2, 1))]
    steps = [
        ["given", "==", [X], True],
        ["sum", ">=", below, [["1/2", [], [below]], ["1/2", [], [[term(1, (3, 1))]]]]],
        ["sum", ">=", above, [["1/2", [], [above]], ["1/2", [], [[term(1, (3, 1))]]]]],
        ["all_partials", 8, number(1)],
        ["partial", 3, 0, [0]],
        MINUS_ONE,
    ]
    return file_of(statement("z4", atoms, steps, [("==", [X])], witness=[[0, "0"]]))


def z5() -> Data:
    """s * log(t) at (0, -1): log(-1) is found, and dropped."""
    atoms: list[Data] = [
        {"log": [term(-1)]},
        {"name": "s"},
        {"name": "t"},
        {"log": [term(1, (2, 1))]},
        bound([1, 2], [term(1, (1, 1), (3, 1))], [[], [term(-1)]]),
    ]
    steps = [
        ONE,
        ["all_partials", 4, number(1)],
        ["partial", 1, 0, [0]],
        ["sum", ">=", [term(1, (0, 2))], [["1", [], [[term(1, (0, 1))]]]]],
    ]
    return file_of(statement("z5", atoms, steps, always=[">=", [term(1, (0, 2))]]))


def z6() -> Data:
    """Through `use`: S1 shows 1 - P >= 0 of s/t at (0, b) for every b; S2 uses it at x == 0."""

    def atoms(name: str) -> list[Data]:
        return [
            {"name": name},
            {"inverse": [X]},
            {"name": "s"},
            {"name": "t"},
            {"inverse": [term(1, (3, 1))]},
            bound([2, 3], [term(1, (2, 1), (4, 1))], [[], [X]]),
        ]

    shown = [">=", [term(1), term(-1, (5, 1))]]
    s1 = statement("z6_0", atoms("b"), [ONE, ["all_partials", 5, number(1)]], always=shown)
    into = [[X], None, None, None, None, [term(1, (5, 1))]]
    steps = [
        ["given", "==", [X], True],
        ["use", 0, 0, into, [], []],
        ["partial", 1, 0, [0]],
        MINUS_ONE,
    ]
    s2 = statement("z6_1", atoms("x"), steps, [("==", [X])], witness=[[0, "0"]])
    return file_of(s1, s2)


def w7() -> Data:
    """s * exp(1/t) at (0, x): 1/x and e to it are found, and dropped."""
    atoms: list[Data] = [
        {"name": "x"},
        {"inverse": [X]},
        {"exp": [term(1, (1, 1))]},
        {"name": "s"},
        {"name": "t"},
        {"inverse": [term(1, (4, 1))]},
        {"exp": [term(1, (5, 1))]},
        bound([3, 4], [term(1, (3, 1), (6, 1))], [[], [X]]),
    ]
    return at_zero("w7", atoms, 7)


def w9() -> Data:
    """A field: s * F(1/t) at (0, y), given y == 0: 1/y and F(1/y) are found, and dropped."""
    atoms: list[Data] = [
        {"name": "y"},
        {"inverse": [X]},
        jet_atom([term(1, (1, 1))], 0),
        {"name": "s"},
        {"name": "t"},
        {"inverse": [term(1, (4, 1))]},
        jet_atom([term(1, (5, 1))], 0),
        bound([3, 4], [term(1, (3, 1), (6, 1))], [[], [X]]),
    ]
    return at_zero("w9", atoms, 7)


@pytest.mark.parametrize(
    ("forged", "refused"),
    [
        (z1_zero, "z1_zero"),
        (z2, "z2"),
        (z3, "z3"),
        (z4, "z4"),
        (z5, "z5"),
        (z6, "z6_0"),
        (w7, "w7"),
        (w9, "w9"),
    ],
    ids=lambda one: getattr(one, "__name__", one),
)
def test_a_bound_is_not_shown_where_the_members_drop_an_atom_with_no_value(
    forged: Any, refused: str
) -> None:
    """Each file of the review's Z1 class is refused at its `all_partials` step: the formula as
    written has an atom with no value at the members, 1/x at 0, sqrt(-1) or log(-1), though the
    members drop it (review A1). Before the fifth review each was refused two steps later, where
    it used that atom (A4); z6 is refused in its first statement, which shows the bound."""
    assert why(forged()) == f"{refused}: {NOT_SHOWN}"


def test_a_stated_bound_gives_no_value_through_partial() -> None:
    """z6 with its first statement stated, not shown: the bound used at x == 0 is the author's
    word. `partial` gives 1/x no value, and asks it, as each atom of s/t as written: refused at
    `partial` (reviews Z1, A1)."""
    data = z6()
    first = data["statements"][0]
    first.pop("proofs")
    first.pop("construction")
    first["open"] = "a bound of s/t at (0, b)"
    second = data["statements"][1]
    second.pop("construction")
    data = file_of({**first, "_name": "z6_0"}, {**second, "_name": "z6_1"})
    assert why(data) == f"z6_1: {NEEDS}"


def test_a_bound_with_one_over_zero_left_in_it_is_not_shown() -> None:
    """The twin of z1: with x for s, the formula at the members is x * (1/x), which has no value
    at x = 0, so `all_partials` refuses it."""
    data = z1_zero()
    data["statements"][0]["atoms"][5]["partials"]["at"][0] = [X]
    data["statements"][0].pop("construction")
    data = file_of({**data["statements"][0], "_name": "z1_x"})
    assert why(data).endswith("a partial derivative of a bound may have no value")


# --- The fifth review: a conjunct of order 0 asks each atom of the formula as written. ---


def shown_alone(
    name: str, atoms: list[Data], number_of_bound: int, before: Sequence[Any] = ()
) -> Data:
    """A statement that shows `1 - P >= 0` by `all_partials` alone, after `before`."""
    steps = [*before, ONE, ["all_partials", number_of_bound, number(1)]]
    claim = [">=", [term(1), term(-1, (number_of_bound, 1))]]
    return statement(name, atoms, steps, always=claim)


def n1(t: Sequence[Any] = (), atom: Data | None = None) -> list[Data]:
    """s * sqrt(t) at (0, t), with sqrt(-1) for the review's n1."""
    at = list(t) or [term(-1)]
    return [
        {"name": "y"},
        {"name": "s"},
        {"name": "t"},
        {"root": [term(1, (2, 1))]},
        atom or {"root": at},
        bound([1, 2], [term(1, (1, 1), (3, 1))], [[], at]),
    ]


def n2(t: Sequence[Any] = (), atom: Data | None = None) -> list[Data]:
    """s * log(t) at (0, t), with log(-1) for the review's n2."""
    at = list(t) or [term(-1)]
    return [
        {"name": "y"},
        {"name": "s"},
        {"name": "t"},
        {"log": [term(1, (2, 1))]},
        atom or {"log": at},
        bound([1, 2], [term(1, (1, 1), (3, 1))], [[], at]),
    ]


def n3() -> list[Data]:
    """s/t - u/t at (1, y, 1), which cancels to 0 for every y, y = 0 too."""
    return [
        {"name": "y"},
        {"inverse": [X]},
        {"name": "s"},
        {"name": "t"},
        {"name": "u"},
        {"inverse": [term(1, (3, 1))]},
        {
            "partials": {
                "slots": [2, 3, 4],
                "of": [0],
                "orders": [0, 0],
                "formulas": [[term(1, (2, 1), (5, 1)), term(-1, (4, 1), (5, 1))]],
                "at": [number(1), [X], number(1)],
            }
        },
    ]


def n14() -> list[Data]:
    """sin(s * (1/t)) at (0, y), which is sin(0) for every y, y = 0 too."""
    return [
        {"name": "y"},
        {"inverse": [X]},
        {"sin": []},
        {"cos": []},
        {"name": "s"},
        {"name": "t"},
        {"inverse": [term(1, (5, 1))]},
        {"sin": [term(1, (4, 1), (6, 1))]},
        bound([4, 5], [term(1, (7, 1))], [[], [X]]),
    ]


POSITIVE = [["given", ">", [X], True]]


@pytest.mark.parametrize(
    ("atoms", "place"),
    [(n1(), 5), (n2(), 5), (n3(), 6), (n14(), 8)],
    ids=["n1 a root", "n2 a log", "n3 a cancellation", "n14 a wave"],
)
def test_a_bound_of_order_zero_asks_each_atom_of_the_formula_as_written(
    atoms: list[Data], place: int
) -> None:
    """The fifth review's A1: at the members, s * sqrt(t) at (0, -1) is 0, s/t - u/t at
    (1, y, 1) is 0, and sin(s * (1/t)) at (0, y) is sin(0). Each was shown to "have a value",
    though the formula as written has none there. Each atom of the formula as written is asked,
    put in at the members, at order 0 as `_change` asks it at higher orders."""
    assert why(file_of(shown_alone("n", atoms, place))).endswith(NOT_SHOWN)


def test_a_bound_of_order_zero_is_shown_where_each_atom_has_a_value() -> None:
    """The twins: at (0, y) with y > 0, and `exists` of sqrt(y), log(y) or 1/y."""
    at_y = [X]
    twins = [
        (n1(at_y, {"root": [X]}), 5, [["exists", 4, 0]]),
        (n2(at_y, {"log": [X]}), 5, [["exists", 4, 0]]),
        (n3(), 6, [["exists", 1, 0]]),
        (n14(), 8, [["exists", 1, 0]]),
    ]
    for atoms, place, shown in twins:
        one = shown_alone("twin", atoms, place, [*POSITIVE, *shown])
        one["given"] = [[">", [X]]]
        one["witness"] = [[0, "1"]]
        lines = said(file_of(one))["twin"]
        assert lines[-1].endswith("has a value, not above 1 and not below -1"), lines


def n13(name: str) -> list[Data]:
    """The review's twins of order 1: a log at 0, a root at -1 and one over y inside a wave."""
    if name == "a log":
        return [
            {"name": "s"},
            {"name": "t"},
            {"log": [term(1, (1, 1))]},
            {"log": []},
            {
                "partials": {
                    "slots": [0, 1],
                    "of": [0],
                    "orders": [1, 1],
                    "formulas": [[term(1, (0, 1), (1, 1), (2, 1))]],
                    "at": [[], []],
                }
            },
        ]
    if name == "a root":
        return [
            {"name": "s"},
            {"name": "u"},
            {"name": "t"},
            {"root": [term(1, (2, 1))]},
            {"root": [term(-1)]},
            {
                "partials": {
                    "slots": [0, 1, 2],
                    "of": [0],
                    "orders": [1, 1],
                    "formulas": [[term(1, (0, 1)), term(1, (1, 1), (3, 1))]],
                    "at": [[], [], [term(-1)]],
                }
            },
        ]
    return [
        {"name": "y"},
        {"inverse": [X]},
        {"sin": []},
        {"cos": []},
        {"name": "s"},
        {"name": "u"},
        {"name": "t"},
        {"inverse": [term(1, (6, 1))]},
        {"sin": [term(1, (5, 1), (7, 1))]},
        {"cos": [term(1, (5, 1), (7, 1))]},
        {
            "partials": {
                "slots": [4, 5, 6],
                "of": [0],
                "orders": [1, 1],
                "formulas": [[term(1, (4, 1)), term(1, (8, 1))]],
                "at": [[], [], [X]],
            }
        },
    ]


@pytest.mark.parametrize("name", ["a log", "a root", "a wave"])
def test_a_bound_of_order_one_asks_what_the_members_drop(name: str) -> None:
    """The review's n13, n13b and n13c: the same drops at order 1, which `_change` asked
    already; refused as they were."""
    atoms = n13(name)
    data = file_of(shown_alone("n13", atoms, len(atoms) - 1))
    assert why(data).endswith(NOT_SHOWN)


# --- What a `given` in the middle of a proof gives (ADR 147's table, review A3). ---


def test_a_bound_given_in_the_middle_of_a_proof_is_refused_at_its_end() -> None:
    """The review's n8: a `given` of -1 - P >= 0, taken whole, of a bound of F(s) at y, gives P
    and its members a value, and `partial` reads -1 - F(y) >= 0 and -1 + F(y) >= 0, so -1 >= 0.
    No statement gives such a claim (`_NOT_HERE`), so the proof assumes what it may not."""
    atoms: list[Data] = [
        {"name": "y"},
        jet_atom([X], 0),
        {"name": "s"},
        jet_atom([term(1, (2, 1))], 0),
        bound([2], [term(1, (3, 1))], [[X]]),
    ]
    steps = [
        ["given", ">=", [term(-1), term(-1, (4, 1))], True],
        ["partial", 0, 0, [0]],
        ["sum", ">=", [term(-1)], [["1/2", [1], []], ["1/2", [2], []]]],
    ]
    assert why(file_of(statement("n8", atoms, steps))) == "n8: a proof assumes what it may not"


def test_a_bound_given_in_the_middle_of_a_proof_gives_partial_no_value() -> None:
    """The review's w5: the same with 1/s at x, given x == 0: `partial` asks 1/x, which has no
    value, before the end of the proof is reached."""
    atoms: list[Data] = [
        {"name": "x"},
        {"inverse": [X]},
        {"name": "s"},
        {"inverse": [term(1, (2, 1))]},
        bound([2], [term(1, (3, 1))], [[X]]),
    ]
    steps = [
        ["given", "==", [X], True],
        ["given", ">=", [term(1), term(-1, (4, 1))], True],
        ["partial", 1, 0, [0]],
        MINUS_ONE,
    ]
    data = file_of(statement("w5", atoms, steps, [("==", [X])], witness=[[0, "0"]]))
    assert why(data) == f"w5: {NEEDS}"
