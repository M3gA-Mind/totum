"""Files forged by hand against the step `partial` of a bound on partial derivatives (ADR 147).

The fourth code review's files: each proves a bound with `all_partials`, then reads it with
`partial`, then uses an atom that has no value, such as 1/x at x = 0, to show -1 >= 0. They were
accepted while `partial` gave a value to the atoms it found at the members: the member 0 for s in
s * (1/t) drops 1/x from the formula at the members, so `all_partials` asked nothing of it, and
`partial` gave it a value all the same (review Z1). `partial` gives a value to nothing now, so
each is refused where the atom is used.
"""

from collections.abc import Sequence
from typing import Any

import pytest
from test_bounded_partials import file_of, jet_atom, number, term, why

Data = dict[str, Any]

NO_VALUE = "it uses what may have no value"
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


@pytest.mark.parametrize("forged", [z1_zero, z2, z3, z4, z5, z6, w7, w9], ids=lambda f: f.__name__)
def test_a_partial_gives_no_value_to_an_atom_the_members_drop(forged: Any) -> None:
    """Each file of the review's Z1 class is refused where it uses the atom that `partial` gave
    a value to: 1/x at 0, sqrt(-1) or log(-1)."""
    assert why(forged()).endswith(NO_VALUE)


def test_a_bound_with_one_over_zero_left_in_it_is_not_shown() -> None:
    """The twin of z1: with x for s, the formula at the members is x * (1/x), which has no value
    at x = 0, so `all_partials` refuses it."""
    data = z1_zero()
    data["statements"][0]["atoms"][5]["partials"]["at"][0] = [X]
    data["statements"][0].pop("construction")
    data = file_of({**data["statements"][0], "_name": "z1_x"})
    assert why(data).endswith("a partial derivative of a bound may have no value")
