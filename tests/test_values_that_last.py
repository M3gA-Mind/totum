"""What lasts keeps its value: each claim with > has one from what is true before it.

`lasts` argues from the first moment at which a claim fails. Just after it, each claim with `>`
has to have a value, and to change without a jump, or being true then says nothing of a moment
later. A root, one over something, and a log can lose their value, and an integral whose value is
not known can jump. These are the ways that were found to a false theorem through that, and claims
that are true and still pass.
"""

import json
from textwrap import dedent, indent
from typing import Any

import pytest
from conftest import add_normalized_construction

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

HEAD = """
from totum import *
x, y, z, p, k = unknown("x"), unknown("y"), unknown("z"), unknown("p"), unknown("k")
"""

VALUES = "`values` does not show that a claim with > has a value at every moment"
"""What the checker says of a claim with `>` that may lose its value."""


def program(body: str) -> Any:
    return check(dedent(HEAD) + dedent(body), "values.totum.py")


def refused(body: str) -> str:
    """Why the prover refuses a program."""
    result = program(body)
    assert not result.ok, "it was accepted"
    return str(result.problems[0].message)


def written(body: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = program(body)
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def why(data: dict[str, Any]) -> str:
    """Why the checker refuses a file."""
    problems = certificates.check(json.loads(json.dumps(data))).problems
    assert problems, "it was accepted"
    return problems[0]


def accepted(data: dict[str, Any]) -> bool:
    return not certificates.check(json.loads(json.dumps(data))).problems


def lasting(**parts: Any) -> dict[str, Any]:
    """A file with one statement of `lasts`, for proofs that the prover would never write."""
    statement = {"rule": "lasts", "fixed": [], "given": [], "throughout": [], "goal": [], **parts}
    theorem = {"name": "it", "file": "", "shows": [0]}
    return add_normalized_construction(
        {"format": 2, "theorems": [theorem], "statements": [statement]}
    )


def one(atom: int, number: str = "1", power: int = 1) -> list[Any]:
    return [[number, [[atom, power]]]]


ONE = ["1", []]
X = one(0)


# --- A root, one over something, or a log, that loses its value. ---


def stays_at_zero() -> dict[str, Any]:
    """x' = 1 from x = 0, so x = t. It says that x stays 0.

    `-x^2 >= 0` does not fall, as the claim with > is taken with its value, which makes x 0. And
    `1 + sqrt(-x^2) > 0` is shown from `-x^2 >= 0`. Each gives the other its value. Both are true at
    the first moment, and just after it the root has none.
    """
    claim, square = [ONE, ["1", [[1, 1]]]], one(0, "-1", 2)
    by_root = [["1", [-1, -1], []], ["1", [], [[["1", [[1, 1]]]]]]]
    return lasting(
        atoms=[{"name": "x"}, {"root": square}],
        rates=[[0, [ONE]]],
        start=[[">", claim], [">=", square]],
        always=[[">", claim], [">=", square], ["==", X]],
        proofs=[
            [
                ["given", ">", claim, True],
                ["absurd", ">=", one(0, "-2"), [["1", [-1, -1], []], ["4", [], [one(1)]]]],
            ],
            [
                ["given", ">=", square, False],
                ["exists", 1, 0],
                ["sum", ">", claim, [["1", [], []], ["1", [1], []]]],
            ],
            [
                ["given", ">", claim, True],
                ["absurd", ">=", X, by_root],
                ["absurd", ">=", one(0, "-1"), by_root],
                ["equal", X, 1, 2],
            ],
        ],
    )


def test_a_root_does_not_get_its_value_from_a_claim_with_at_least() -> None:
    assert why(stays_at_zero()) == f"it: {VALUES}"


def test_a_claim_with_greater_than_may_not_give_itself_a_value() -> None:
    data = stays_at_zero()
    root = [["given", ">", [ONE, ["1", [[1, 1]]]], True]]
    data["statements"][0]["values"] = [root]
    assert why(data) == "it: a proof assumes what it may not"


def test_a_claim_with_greater_than_may_not_take_its_value_from_one_with_at_least() -> None:
    data = stays_at_zero()
    square = one(0, "-1", 2)
    data["statements"][0]["values"] = [[["given", ">=", square, True], ["exists", 1, 0]]]
    assert why(data) == "it: a proof assumes what it may not"


def test_a_root_in_the_rate_does_not_give_a_claim_its_value() -> None:
    """x' = -sqrt(-x) from 0 has the motion -t^2 / 4. It says that x stays at least 0."""
    claim = [ONE, ["1", [[1, 1]]]]
    data = lasting(
        atoms=[{"name": "x"}, {"root": X}, {"root": one(0, "-1")}],
        rates=[[0, one(2, "-1")]],
        start=[[">", claim], [">=", X]],
        always=[[">", claim], [">=", X]],
        proofs=[
            [
                ["given", ">", claim, True],
                ["moving"],
                ["absurd", ">=", one(2, "-1"), [["1", [-1, -1], []], ["1", [], [one(1)]]]],
            ],
            [
                ["given", ">=", X, False],
                ["exists", 1, 0],
                ["sum", ">", claim, [["1", [], []], ["1", [1], []]]],
            ],
        ],
    )
    assert why(data) == f"it: {VALUES}"
    # What moves has a value at every moment, but that makes -x at least 0, and not x.
    data["statements"][0]["values"] = [[["moving"]]]
    assert why(data) == f"it: {VALUES}"


def test_a_root_whose_inside_is_shown_by_a_root_in_the_rate_is_refused() -> None:
    """x' = -sqrt(sqrt(x^2) - x). x = -t^2 / 2 obeys it from 0. It says that x stays 0 or more."""
    inside = [["1", [[1, 1]]], ["-1", [[0, 1]]]]
    atoms = [{"name": "x"}, {"root": one(0, "1", 2)}, {"root": inside}, {"root": X}]
    claim, rate = [ONE, ["1", [[3, 1]]]], one(2, "-1")
    weak = [
        ["given", ">", claim, True],
        ["moving"],
        ["sum", ">=", X, [["1", [], [one(3)]]]],
        ["sum", ">=", one(0, "1", 2), [["1", [], [X]]]],
        ["exists", 1, 2],
        [
            "absurd",
            ">=",
            [["1", [[0, 1]]], ["-1", [[1, 1]]]],
            [["1", [-1, -1], []], ["2", [1, -1], []]],
        ],
        ["absurd", ">=", rate, [["1", [-1, -1], []], ["1", [4], []]]],
    ]
    strict = [
        ["given", ">=", X, False],
        ["exists", 3, 0],
        ["sum", ">", claim, [["1", [], []], ["1", [1], []]]],
    ]
    data = lasting(
        atoms=atoms,
        rates=[[0, rate]],
        start=[[">", claim], [">=", X]],
        always=[[">", claim], [">=", X]],
        proofs=[weak, strict],
    )
    assert why(data) == f"it: {VALUES}"


def test_what_lasts_in_proportion_has_a_value_too() -> None:
    """x' = -1, and sqrt(x) times one over it is 1 while it has a value, so its change is 0."""
    claim = [["1", [[1, 1], [2, 1]]]]
    data = lasting(
        atoms=[{"name": "x"}, {"root": X}, {"inverse": one(1)}],
        rates=[[0, [["-1", []]]]],
        start=[[">", claim]],
        always=[[">", claim], [">", X]],
        proofs=[
            {
                "lasts": [">", claim],
                "share": [],
                "rest": [["given", ">", claim, True], ["sum", ">=", [], []]],
                "value": [],
            },
            [
                ["given", ">", claim, True],
                ["nonzero", one(1), one(2), 0],
                ["square", 1],
                ["sum", ">", X, [["1", [2], []]]],
            ],
        ],
    )
    assert why(data) == f"it: {VALUES}"


ONE_OVER_X = [{"name": "x"}, {"inverse": X}]


def one_over_x(*values: Any) -> dict[str, Any]:
    """x' = -1. That 1 / x > 0 lasts, as its change 1 / x^2 is not below zero."""
    claim = one(1)
    rest = [["given", ">", claim, True], ["sum", ">=", one(1, "1", 2), [["1", [], [[claim[0]]]]]]]
    return lasting(
        atoms=ONE_OVER_X,
        rates=[[0, [["-1", []]]]],
        start=[[">", claim]],
        always=[[">", claim]],
        proofs=[{"lasts": [">", claim], "share": [], "rest": rest, "value": []}],
        **({"values": list(values)} if values else {}),
    )


def test_one_over_what_reaches_zero_is_refused() -> None:
    assert why(one_over_x()) == f"it: {VALUES}"
    # Nothing before it says that x is not zero.
    assert why(one_over_x([])) == f"it: {VALUES}"


def test_a_log_of_what_reaches_zero_is_refused() -> None:
    """x' = -1, and -log(x) > 0 lasts in proportion, as its change is 1 / x."""
    atoms = [{"name": "x"}, {"log": X}, {"inverse": X}, {"exp": one(1)}]
    claim = one(1, "-1")
    rest = [
        ["given", ">", claim, True],
        ["exp", 3],
        ["exp_log", 3, 1],
        ["sum", ">", X, [["1", [1], []], ["-1", [2], []]]],
        ["exists", 2, 3],
        ["absurd", ">=", one(2), [["1", [-1, 3], []], ["1", [], []]]],
    ]
    data = lasting(
        atoms=atoms,
        rates=[[0, [["-1", []]]]],
        start=[[">", claim]],
        always=[[">", claim]],
        proofs=[{"lasts": [">", claim], "share": [], "rest": rest, "value": []}],
    )
    assert why(data) == f"it: {VALUES}"


ROOT = "with given(x >= 0):\n    q = sqrt(x) + 1 > 0\n"

ESCAPES = """\
pull = unknown("G M", "m^3 s^-2", above=0)
far, speed = unknown("R", "m"), unknown("v", "m/s")
start, slowest = unknown("start", "m", above=0), unknown("w", "m/s", above=0)
spare = unknown("c", "m^2 s^-2")
with given(spare > slowest**2, far > 0):
    return lasts(
        [(far, speed), (speed, -pull / far**2)],
        always=[speed > slowest, far > start / 2],
        never_falls=[far >= start, speed**2 - 2 * pull / far >= spare],
    )
"""
"""The body from `docs/specs/every-case/lasts.md` that goes straight up and never comes back."""


def test_a_root_of_what_stays_above_zero_keeps_its_value() -> None:
    """x' = 1 from x > 0. The root of x has a value as x > 0, which comes before it."""
    data = written(
        "@theorem\ndef it():\n" + indent(ROOT + "return lasts([(x, 1)], always=[x > 0, q])", "    ")
    )
    [statement] = [one for one in data["statements"] if one["rule"] == "lasts"]
    assert accepted(data)
    values = statement["values"]
    assert not values[0] and values[1]
    # It may not lean on a claim after it, nor on itself.
    for word in ("start", "always"):
        statement[word][:2] = statement[word][1::-1]
    statement["values"] = values[::-1]
    assert why(data) == "it: a proof assumes what it may not"
    statement["values"] = [[["given", *statement["start"][0], True]], []]
    assert why(data) == "it: a proof assumes what it may not"


def test_values_has_one_proof_for_each_claim_with_greater_than() -> None:
    data = one_over_x([], [])
    assert why(data) == "it: `values` has one proof for each claim with >"


# --- An integral whose value is not known, and that moves. ---


def open_integral(of: Any, by: int, rates: Any, ends: tuple[Any, Any]) -> dict[str, Any]:
    return {
        "open_integral": {"of": of, "by": by, "rates": rates, "at_from": ends[0], "at_to": ends[1]}
    }


T, E, EDOT, Z = range(4)
OPEN = open_integral(
    [["1", [[T, 1], [EDOT, 1]]]],
    T,
    [[T, [ONE]], [E, one(EDOT)]],
    ([[T, []], [E, []]], [[T, [ONE]], [E, one(Z)]]),
)
"""The integral of t e' from 0 to 1, for an e that goes from 0 to z. Its value is not known."""


def test_an_open_integral_that_moves_does_not_last_as_it_is() -> None:
    """z' = 1. The open integral A is any number for each z, so that A^2 >= 1 at every moment does
    not keep A above zero: it may jump from 1 to -1."""
    a = 4
    big = [["-1", []], ["1", [[a, 2]]]]
    data = lasting(
        atoms=[*({"name": n} for n in ("t", "e", "edot", "z")), OPEN],
        throughout=[[">=", big]],
        start=[[">", one(a)]],
        always=[[">", one(a)]],
        rates=[[Z, [ONE]]],
        fixed=[EDOT],
        proofs=[
            [
                ["given", ">=", big, True],
                ["given", ">=", one(a), False],
                ["sum", ">", [ONE], [["1", [], []]]],
                ["absurd", ">", one(a), [["1", [1, -1], []], ["1", [0], []], ["1", [2], []]]],
            ]
        ],
    )
    assert why(data) == "it: an open integral depends on a name that changes in this motion"


def test_an_integral_with_one_over_something_that_moves_does_not_last_as_it_is() -> None:
    """k' = -1. The integral of -2 x k^2 / (x^2 + k^2)^2 from 0 to 1 is k^2 / (1 + k^2) - 1 for k
    other than 0, and 0 at 0. So P = -I - 1/2 jumps from 1/2 to -1/2, and P^2 >= 1/100 at every
    moment."""
    xx, kk, inverse, i = 0, 1, 2, 5
    under = [["1", [[xx, 2]]], ["1", [[kk, 2]]]]
    integral = {
        "integral": {
            "of": [["-2", [[xx, 1], [kk, 2], [inverse, 2]]]],
            "by": xx,
            "antiderivative": [["1", [[kk, 2], [inverse, 1]]]],
            "rates": [[xx, [ONE]]],
            "at_from": [[xx, []]],
            "at_to": [[xx, [ONE]]],
        }
    }
    atoms = [{"name": "x"}, {"name": "k"}, {"inverse": under}, {"inverse": one(kk, "1", 2)}]
    atoms += [{"inverse": [ONE, ["1", [[kk, 2]]]]}, integral]
    claim = [["-1/2", []], ["-1", [[i, 1]]]]
    big = [["6/25", []], ["1", [[i, 1]]], ["1", [[i, 2]]]]
    data = lasting(
        atoms=atoms,
        throughout=[[">=", big]],
        start=[[">", claim]],
        always=[[">", claim]],
        rates=[[kk, [["-1", []]]]],
        fixed=[xx],
        # The integral has a value at every moment, as `throughout` gives it one.
        values=[[["given", ">=", big, True]]],
        proofs=[
            [
                ["given", ">=", big, True],
                ["given", ">=", claim, False],
                ["sum", ">", [ONE], [["1", [], []]]],
                ["absurd", ">", claim, [["1", [1, -1], []], ["1", [0], []], ["1/100", [2], []]]],
            ]
        ],
    )
    assert why(data).startswith("it: an integral with a log, a root, or one over something depends")


def test_an_open_integral_under_a_root_that_moves_does_not_last_as_it_is() -> None:
    """The root of 1 + A^2 has a value at every moment, and moves with A, which may jump."""
    a, root = 4, 5
    inside = [ONE, ["1", [[a, 2]]]]
    claim = [["1", [[root, 1]]], ONE]
    valued = [["sum", ">=", inside, [["1", [], []], ["1", [], [one(a)]]]], ["exists", root, 0]]
    data = lasting(
        atoms=[*({"name": n} for n in ("t", "e", "edot", "z")), OPEN, {"root": inside}],
        start=[[">", claim]],
        always=[[">", claim]],
        rates=[[Z, [ONE]]],
        fixed=[EDOT],
        proofs=[[*valued, ["sum", ">", claim, [["1", [], []], ["1", [1], []]]]]],
        values=[valued],
    )
    assert why(data) == "it: an open integral depends on a name that changes in this motion"
    data["statements"][0]["rates"] = []
    data["statements"][0]["fixed"] = [EDOT, Z]
    assert accepted(data)


def share_of(integral: dict[str, Any], *more: dict[str, Any]) -> dict[str, Any]:
    """z' = 1 and p' = A p, for the integral A. Then p = (1 - t)^2 obeys it for one path e at each
    moment, and reaches 0: A grows without bound."""
    a = 5 + len(more)
    none = [["sum", ">=", [], []]]
    return lasting(
        atoms=[*({"name": n} for n in ("z", "p", "t", "edot", "e")), integral, *more],
        rates=[[0, [ONE]], [1, [["1", [[1, 1], [a, 1]]]]]],
        fixed=[2, 3],
        start=[[">", one(1)]],
        always=[[">", one(1)]],
        proofs=[{"lasts": [">", one(1)], "share": one(a), "rest": none, "value": []}],
    )


OPEN_SHARE = open_integral(
    [["1", [[2, 1], [3, 1]]]],
    2,
    [[2, [ONE]], [4, one(3)]],
    ([[2, []], [4, []]], [[2, [ONE]], [4, one(0)]]),
)


def test_a_share_that_is_an_open_integral_that_moves_is_refused() -> None:
    data = share_of(OPEN_SHARE)
    assert why(data) == "it: an open integral depends on a name that changes in this motion"


def test_a_share_that_is_an_integral_by_parts_that_moves_is_refused() -> None:
    closing = {
        "integral": {
            "of": one(4),
            "by": 2,
            "antiderivative": [["1", [[2, 1], [4, 1]]]],
            "rates": [[2, [ONE]], [4, one(3)]],
            "at_from": [[2, []], [4, []]],
            "at_to": [[2, [ONE]], [4, one(0)]],
            "against": 5,
        }
    }
    data = share_of(OPEN_SHARE, closing)
    assert why(data) == "it: an open integral depends on a name that changes in this motion"


# --- What the prover says. ---


@pytest.mark.parametrize(
    "claim",
    [
        "exp(1 / x) - 2 > 0",
        "log(exp(1 / x) + 1) > 0",
        "exp(sqrt(1 / x)) - 1 > 0",
        "sin(1 / x) ** 2 + x > 0",
    ],
)
@pytest.mark.parametrize("more", ["", ", so=[x > 0]"])
def test_the_prover_asks_for_one_over_something_inside_another_atom(claim: str, more: str) -> None:
    """x' = -1 from x = 1. Each claim is true at first, and has no value where x reaches 0."""
    message = refused(f"""
        @theorem
        def it():
            with given(x > 0):
                q = {claim}
            return lasts([(x, -1)], always=[q]{more})
        """)
    assert "has a value at every moment" in message or "choose a formula" in message


def test_two_claims_do_not_give_each_other_a_value() -> None:
    message = refused("""
        @theorem
        def it():
            with given(x >= 0, y >= 0):
                p = sqrt(x) + y + 1 > 0
                q = sqrt(y) + x + 1 > 0
            return lasts([(x, -1), (y, -1)], always=[p, q])
        """)
    assert "has a value at every moment" in message


def test_only_what_lasts_has_values() -> None:
    data = lasting(atoms=[{"name": "x"}], start=[[">", X]], always=[[">", X]], values=[[]])
    data["statements"][0]["rule"] = "numbers"
    assert why(data) == "it: a statement has a field that its rule does not read"


def test_the_prover_refuses_a_share_that_is_an_open_integral_that_moves() -> None:
    message = refused("""
        t, e, edot = unknown("t"), unknown("e"), unknown("edot")
        A, B = by_parts(t, e, [(t, 1), (e, edot)], by=t, start=0, end=1, at_start=[(e, 0)],
                        at_end=[(e, z)])

        @theorem
        def it():
            return lasts([(z, 1), (p, A * p)], always=[p > 0])
        """)
    assert "an integral by parts depends on z, which changes here" in message


def test_the_prover_refuses_a_root_whose_value_comes_from_what_does_not_fall() -> None:
    message = refused("""
        @theorem
        def it():
            with given(x >= 0, x <= 0, example=[x == 0]):
                return lasts(
                    [(x, -sqrt(-x))], always=[1 + sqrt(x) > 0], never_falls=[x >= 0],
                    example=[x == 0],
                )
        """)
    assert "has a value at every moment" in message


# --- What is true, and still passes. ---


@pytest.mark.parametrize(
    "body",
    [
        # The root of x, with x > 0 before it.
        ROOT + "return lasts([(x, 1)], always=[x > 0, q])",
        # The same, written the other way round: the prover puts x > 0 first.
        ROOT + "return lasts([(x, 1)], always=[q, x > 0])",
        # e to the root of what stays above zero.
        "with given(x >= 0):\n    q = exp(sqrt(x)) > 0\nreturn lasts([(x, x)], always=[x > 0, q])",
        # A root and a log of a sum of squares have a value at every moment.
        "return lasts([(x, y), (y, -x)], always=[sqrt(x**2 + y**2 + 1) > 0])",
        "return lasts([(x, y), (y, -x)], always=[log(x**2 + 1) + 1 > 0], "
        "throughout=[log(x**2 + 1) >= 0])",
        # One over what `throughout` keeps above zero.
        "with given(x > 0):\n    q = 1 / x > 0\n"
        "return lasts([(x, -x)], always=[q], throughout=[x > 0])",
        # A body that escapes: the energy has one over the distance, which the rates give a value.
        ESCAPES,
    ],
)
def test_what_keeps_its_value_still_lasts(body: str) -> None:
    data = written("@theorem\ndef it():\n" + indent(body, "    ") + "\n")
    assert accepted(data)
