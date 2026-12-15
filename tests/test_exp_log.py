"""e to a power and the natural log, in the second checker.

These files are written by hand, as the prover never writes them yet. The checker takes each step
for what it says, and refuses a claim that is false, or that is of a log that has no value.
"""

from fractions import Fraction
from typing import Any

import pytest

from totum import certificates
from totum.certificates import Checked


def by_hand(rule: str = "numbers", **parts: Any) -> dict[str, Any]:
    theorem = {"name": "it", "file": "", "shows": [0]}
    return {"format": 1, "theorems": [theorem], "statements": [{"rule": rule, **parts}]}


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def accepted(data: dict[str, Any]) -> Checked:
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    return checked


def poly(*terms: tuple[str, tuple[tuple[int, int], ...]]) -> list[Any]:
    return [[number, [list(pair) for pair in powers]] for number, powers in terms]


def atom(n: int, power: int = 1) -> tuple[tuple[int, int], ...]:
    return ((n, power),)


X = poly(("1", atom(0)))
Y = poly(("1", atom(1)))
X_PLUS_Y = poly(("1", atom(0)), ("1", atom(1)))
ONE = poly(("1", ()))


def claim_of(kind: str, *terms: tuple[str, tuple[tuple[int, int], ...]]) -> list[Any]:
    return [kind, poly(*terms)]


# Atoms 0 and 1 are x and y. Atoms after them are e^x, e^y, e^(x + y).
UNKNOWNS: list[Any] = [{"name": "x"}, {"name": "y"}]
EXPS: list[Any] = [*UNKNOWNS, {"exp": X}, {"exp": Y}, {"exp": X_PLUS_Y}]


def numbers(atoms: list[Any], always: list[Any], steps: list[Any], given: list[Any] = ()) -> Any:  # type: ignore[assignment]
    return by_hand(atoms=atoms, given=list(given), always=[always], proofs=[steps])


# --- What is certified. ---


def test_e_to_any_power_is_above_zero() -> None:
    data = numbers([*UNKNOWNS, {"exp": X}], claim_of(">", ("1", atom(2))), [["exp", 2]])
    accepted(data)


def test_e_to_a_power_is_not_below_one_plus_the_power() -> None:
    goal = claim_of(">=", ("1", atom(2)), ("-1", ()), ("-1", atom(0)))
    accepted(numbers([*UNKNOWNS, {"exp": X}], goal, [["exp", 2], ["exp_bound", 2]]))


def test_e_to_the_power_zero_is_one() -> None:
    goal = claim_of("==", ("1", atom(2)), ("-1", ()))
    accepted(numbers([*UNKNOWNS, {"exp": []}], goal, [["exp", 2], ["exp_zero", 2]]))


def test_e_to_a_sum_is_the_product() -> None:
    goal = claim_of("==", ("1", atom(4)), ("-1", ((2, 1), (3, 1))))
    steps = [["exp", 2], ["exp", 3], ["exp", 4], ["exp_add", 4, 2, 3]]
    accepted(numbers(EXPS, goal, steps))


def test_the_log_of_e_to_a_power_is_the_power() -> None:
    atoms = [*UNKNOWNS, {"exp": X}, {"log": poly(("1", atom(2)))}]
    goal = claim_of("==", ("1", atom(3)), ("-1", atom(0)))
    accepted(numbers(atoms, goal, [["exp", 2], ["exists", 3, 0], ["log_exp", 3, 2]]))


def test_e_to_the_log_of_a_number_above_zero_is_that_number() -> None:
    atoms = [*UNKNOWNS, {"log": X}, {"exp": poly(("1", atom(2)))}]
    goal = claim_of("==", ("1", atom(3)), ("-1", atom(0)))
    steps = [["given", ">", X, False], ["exists", 2, 0], ["exp", 3], ["exp_log", 3, 2]]
    accepted(numbers(atoms, goal, steps, [[">", X]]))


def test_e_to_a_power_climbs_strictly() -> None:
    goal = claim_of(">", ("1", atom(2)), ("-1", atom(3)))
    diff = poly(("1", atom(0)), ("-1", atom(1)))
    steps = [["given", ">", diff, False], ["exp", 2], ["exp", 3], ["exp_mono", 2, 3, 0]]
    accepted(numbers(EXPS[:4], goal, steps, [[">", diff]]))


def test_a_log_climbs_strictly_where_both_have_a_value() -> None:
    atoms = [*UNKNOWNS, {"log": X}, {"log": Y}]
    diff = poly(("1", atom(0)), ("-1", atom(1)))
    steps = [
        ["given", ">", diff, False],
        ["given", ">", Y, False],
        ["sum", ">", X, [["1", [0], []], ["1", [1], []]]],
        ["exists", 2, 2],
        ["exists", 3, 1],
        ["log_mono", 2, 3, 0],
    ]
    goal = claim_of(">", ("1", atom(2)), ("-1", atom(3)))
    accepted(numbers(atoms, goal, steps, [[">", diff], [">", Y]]))


def test_the_log_of_a_number_is_not_above_it_less_one() -> None:
    atoms = [*UNKNOWNS, {"log": X}]
    goal = claim_of(">=", ("1", atom(0)), ("-1", ()), ("-1", atom(2)))
    steps = [["given", ">", X, False], ["exists", 2, 0], ["log_bound", 2]]
    accepted(numbers(atoms, goal, steps, [[">", X]]))


def test_a_proof_with_e_and_log_is_read_back_in_words() -> None:
    atoms = [*UNKNOWNS, {"exp": X}, {"log": poly(("1", atom(2)))}]
    goal = claim_of("==", ("1", atom(3)), ("-1", atom(0)))
    checked = accepted(numbers(atoms, goal, [["exp", 2], ["exists", 3, 0], ["log_exp", 3, 2]]))
    [(_, [lines])] = checked.theorems
    assert "-x + log(exp(x)) == 0" in lines[-1]


# --- Rates. ---


def test_e_to_a_power_changes_at_itself_times_the_rate_of_the_power() -> None:
    """x' = 1, so (e^x)' = e^x, which is not below zero."""
    data = by_hand(
        "lasts",
        atoms=[*UNKNOWNS[:1], {"exp": X}],
        rates=[[0, ONE]],
        start=[[">=", poly(("1", atom(1)))]],
        always=[[">=", poly(("1", atom(1)))]],
        proofs=[[["exp", 1], ["sum", ">=", poly(("1", atom(1))), [["1", [0], []]]]]],
    )
    accepted(data)


def test_e_to_a_power_does_not_fall_is_not_shown_for_a_falling_claim() -> None:
    """-e^x does fall when x' = 1: its change is -e^x, which is below zero."""
    minus = poly(("-1", atom(1)))
    data = by_hand(
        "lasts",
        atoms=[*UNKNOWNS[:1], {"exp": X}],
        rates=[[0, ONE]],
        start=[[">=", minus]],
        always=[[">=", minus]],
        proofs=[[["exp", 1], ["sum", ">=", minus, [["1", [0], []]]]]],
    )
    assert "the parts do not add up" in why(data)


def log_motion(**more: Any) -> dict[str, Any]:
    atoms = [{"name": "x"}, {"inverse": X}, {"log": X}]
    start = [[">=", poly(("1", atom(2)))]]
    steps = [
        ["given", ">", X, False],
        ["exists", 1, 0],
        ["exists", 2, 0],
        ["sum", ">=", poly(("1", atom(1))), [["1", [0], [poly(("1", atom(1)))]]]],
    ]
    parts: dict[str, Any] = {
        "atoms": atoms,
        "rates": [[0, ONE]],
        "throughout": [[">", X]],
        "start": start,
        "always": start,
        "proofs": [steps],
    }
    return by_hand("lasts", **{**parts, **more})


def test_a_log_changes_at_the_rate_of_what_it_is_the_log_of_over_that() -> None:
    """x' = 1 and x > 0, so (log x)' is one over x, which is above zero."""
    accepted(log_motion())


def test_the_change_of_a_log_needs_one_over_what_it_is_the_log_of() -> None:
    data = log_motion(atoms=[{"name": "x"}, {"name": "z"}, {"log": X}])
    data["statements"][0]["proofs"] = [[["given", ">", X, False], ["exists", 2, 0]]]
    assert "needs one over" in why(data)


# --- What is refused. ---


@pytest.mark.parametrize(
    ("kind", "what"),
    [(">=", "a log of what may be zero"), ("==", "a log of zero"), ("!=", "a log of a negative")],
)
def test_refuses_the_log_of_what_is_not_shown_above_zero(kind: str, what: str) -> None:
    atoms = [*UNKNOWNS[:1], {"log": X}]
    goal = claim_of(">=", ("1", atom(0)), ("-1", ()), ("-1", atom(1)))
    steps = [["given", kind, X, False], ["exists", 1, 0], ["log_bound", 1]]
    data = numbers(atoms, goal, steps, [[kind, X]])
    assert why(data) == "it: that does not give it a value", what


def test_refuses_a_log_that_was_not_given_a_value() -> None:
    atoms = [*UNKNOWNS[:1], {"log": X}]
    data = numbers(
        atoms, claim_of(">=", ("1", atom(0)), ("-1", ()), ("-1", atom(1))), [["log_bound", 1]]
    )
    assert why(data) == "it: an atom may have no value"


def test_refuses_the_log_of_a_number_whose_shown_formula_is_another() -> None:
    atoms = [*UNKNOWNS, {"log": Y}]
    steps = [["given", ">", X, False], ["exists", 2, 0]]
    goal = claim_of(">", ("1", atom(0)))
    assert why(numbers(atoms, goal, steps, [[">", X]])) == "it: that is shown of another formula"


def test_refuses_to_give_e_to_a_power_a_value_by_exists() -> None:
    atoms = [*UNKNOWNS[:1], {"exp": X}]
    steps = [["given", ">", X, False], ["exists", 1, 0]]
    assert "that does not give it a value" in why(
        numbers(atoms, claim_of(">", ("1", atom(0))), steps, [[">", X]])
    )


def test_refuses_e_to_a_power_that_is_below_one_plus_the_power_twice() -> None:
    """e^x >= 1 + 2 x is false for x = 1."""
    goal = claim_of(">=", ("1", atom(2)), ("-1", ()), ("-2", atom(0)))
    data = numbers([*UNKNOWNS, {"exp": X}], goal, [["exp", 2], ["exp_bound", 2]])
    assert why(data) == "it: a proof shows something else"


def test_refuses_e_to_a_power_that_is_strictly_above_one_plus_the_power() -> None:
    """e^0 = 1 + 0, so the strict claim is false, and the step only gives >=."""
    goal = claim_of(">", ("1", atom(2)), ("-1", ()), ("-1", atom(0)))
    data = numbers([*UNKNOWNS, {"exp": X}], goal, [["exp", 2], ["exp_bound", 2]])
    assert why(data) == "it: a proof shows something else"


def test_refuses_e_to_a_power_above_one() -> None:
    """e^x >= 1 is false for x < 0, and nothing given says otherwise."""
    goal = claim_of(">=", ("1", atom(2)), ("-1", ()))
    data = numbers([*UNKNOWNS, {"exp": X}], goal, [["exp", 2], ["exp_bound", 2]])
    assert why(data) == "it: a proof shows something else"


def test_refuses_e_to_a_sum_that_is_the_sum_of_the_e_s() -> None:
    goal = claim_of("==", ("1", atom(4)), ("-1", atom(2)), ("-1", atom(3)))
    steps = [["exp", 2], ["exp", 3], ["exp", 4], ["exp_add", 4, 2, 3]]
    assert why(numbers(EXPS, goal, steps)) == "it: a proof shows something else"


def test_refuses_that_e_to_a_sum_is_a_product_without_a_step() -> None:
    """The checker does not see e^(x + y) = e^x e^y by itself, so it asks for the step."""
    goal = claim_of("==", ("1", atom(4)), ("-1", ((2, 1), (3, 1))))
    steps = [["exp", 2], ["exp", 3], ["exp", 4]]
    assert why(numbers(EXPS, goal, steps)).startswith("it:")


def test_refuses_the_product_law_for_powers_that_do_not_add_up() -> None:
    atoms = [*UNKNOWNS, {"exp": X}, {"exp": Y}, {"exp": poly(("2", atom(0)), ("1", atom(1)))}]
    steps = [["exp", 2], ["exp", 3], ["exp", 4], ["exp_add", 4, 2, 3]]
    goal = claim_of("==", ("1", atom(4)), ("-1", ((2, 1), (3, 1))))
    assert why(numbers(atoms, goal, steps)) == "it: the powers do not add up"


def test_refuses_e_to_a_power_that_is_one_unless_the_power_is_zero() -> None:
    goal = claim_of("==", ("1", atom(2)), ("-1", ()))
    data = numbers([*UNKNOWNS, {"exp": X}], goal, [["exp", 2], ["exp_zero", 2]])
    assert why(data) == "it: the power is not zero"


def test_refuses_e_to_the_log_of_another_number() -> None:
    atoms = [*UNKNOWNS, {"log": Y}, {"exp": poly(("1", atom(2)))}]
    steps = [["given", ">", Y, False], ["exists", 2, 0], ["exp", 3], ["exp_log", 3, 2]]
    goal = claim_of("==", ("1", atom(3)), ("-1", atom(0)))
    assert why(numbers(atoms, goal, steps, [[">", Y]])) == "it: a proof shows something else"


def test_refuses_e_to_a_log_that_is_of_another_formula_than_the_one_named() -> None:
    atoms = [*UNKNOWNS, {"log": X}, {"exp": Y}]
    steps = [["given", ">", X, False], ["exists", 2, 0], ["exp", 3], ["exp_log", 3, 2]]
    goal = claim_of("==", ("1", atom(3)), ("-1", atom(0)))
    assert why(numbers(atoms, goal, steps, [[">", X]])) == "it: e is not to the power of that log"


def test_refuses_the_log_of_e_to_the_power_of_another() -> None:
    atoms = [*UNKNOWNS, {"exp": Y}, {"log": poly(("1", atom(2)))}]
    goal = claim_of("==", ("1", atom(3)), ("-1", atom(0)))
    steps = [["exp", 2], ["exists", 3, 0], ["log_exp", 3, 2]]
    assert why(numbers(atoms, goal, steps)) == "it: a proof shows something else"


def test_refuses_monotonicity_from_the_wrong_difference() -> None:
    """From y - x > 0 it does not follow that e^x - e^y > 0."""
    goal = claim_of(">", ("1", atom(2)), ("-1", atom(3)))
    wrong = poly(("1", atom(1)), ("-1", atom(0)))
    steps = [["given", ">", wrong, False], ["exp", 2], ["exp", 3], ["exp_mono", 2, 3, 0]]
    data = numbers(EXPS[:4], goal, steps, [[">", wrong]])
    assert why(data) == "it: that is shown of other powers"


def test_refuses_monotonicity_from_a_difference_that_may_be_zero_for_a_strict_claim() -> None:
    """x - y >= 0 gives e^x - e^y >= 0, and not the strict claim."""
    goal = claim_of(">", ("1", atom(2)), ("-1", atom(3)))
    diff = poly(("1", atom(0)), ("-1", atom(1)))
    steps = [["given", ">=", diff, False], ["exp", 2], ["exp", 3], ["exp_mono", 2, 3, 0]]
    data = numbers(EXPS[:4], goal, steps, [[">=", diff]])
    assert why(data) == "it: a proof shows something else"


def test_refuses_monotonicity_from_a_difference_that_is_not_ordered() -> None:
    diff = poly(("1", atom(0)), ("-1", atom(1)))
    steps = [["given", "!=", diff, False], ["exp", 2], ["exp", 3], ["exp_mono", 2, 3, 0]]
    goal = claim_of(">", ("1", atom(2)), ("-1", atom(3)))
    data = numbers(EXPS[:4], goal, steps, [["!=", diff]])
    assert why(data) == "it: that does not say a power is above another"


def test_refuses_a_log_that_climbs_where_the_second_has_no_value() -> None:
    atoms = [*UNKNOWNS, {"log": X}, {"log": Y}]
    diff = poly(("1", atom(0)), ("-1", atom(1)))
    steps = [["given", ">", diff, False], ["given", ">", X, False], ["exists", 2, 1]]
    steps.append(["log_mono", 2, 3, 0])
    data = numbers(atoms, claim_of(">", ("1", atom(2)), ("-1", atom(3))), steps)
    assert why(data) == "it: an atom may have no value"


def test_refuses_the_log_bound_for_a_log_of_a_number_that_is_not_above_zero() -> None:
    atoms = [*UNKNOWNS[:1], {"log": X}]
    goal = claim_of(">=", ("1", atom(0)), ("-1", ()), ("-1", atom(1)))
    steps = [["given", ">=", X, True], ["exists", 1, 0], ["log_bound", 1]]
    assert why(numbers(atoms, goal, steps, [[">=", X]])) == "it: that does not give it a value"


def test_refuses_the_step_for_the_wrong_kind_of_atom() -> None:
    goal = claim_of(">=", ("1", atom(2)), ("-1", ()), ("-1", atom(0)))
    atoms = [*UNKNOWNS, {"log": X}]
    steps = [["given", ">", X, False], ["exists", 2, 0], ["exp_bound", 2]]
    assert "only for an atom of the kind exp" in why(numbers(atoms, goal, steps, [[">", X]]))


def test_refuses_an_atom_of_a_kind_that_is_not_known() -> None:
    data = numbers([*UNKNOWNS, {"sinh": X}], claim_of(">", ("1", atom(0))), [])
    assert "nothing is known of atoms of the kind 'sinh'" in why(data)


def test_refuses_to_put_e_to_a_power_in_for_another_value() -> None:
    """A later statement cannot put anything for an atom of the kind exp: that is not yet sound."""
    first = {
        "rule": "numbers",
        "atoms": [*UNKNOWNS[:1], {"exp": X}],
        "given": [],
        "always": [[">", poly(("1", atom(1)))]],
        "proofs": [[["exp", 1]]],
    }
    second = {
        "rule": "numbers",
        "atoms": [{"name": "z"}],
        "given": [],
        "always": [[">", poly(("1", atom(0)))]],
        "proofs": [[["use", 0, 0, [None, ONE], [], []]]],
    }
    theorem = {"name": "it", "file": "", "shows": [1]}
    data = {"format": 1, "theorems": [theorem], "statements": [first, second]}
    assert "not put in for another value yet" in why(data)


@pytest.mark.parametrize("kind", ["exp", "log"])
def test_a_tube_is_not_made_for_e_to_a_power_or_a_log_yet(kind: str) -> None:
    """`reaches` has tubes for roots and fractions only, so an atom of these kinds is refused."""
    tube = certificates.Tube({(0,): 1}, 0, 1)
    what = certificates.Atom(kind, of={((0, 1),): Fraction(1)})
    with pytest.raises(certificates.Refused, match="only for a root or one over something"):
        certificates._solves(what.kind, what.of, tube, [tube], [1, 1, 1])


def forged_repeats(entry: Any) -> dict[str, Any]:
    """x starts at 0 and grows by 1 a step, and e^x <= 1 is kept: false, as e^1 is above 1."""
    e = poly(("1", atom(1)))
    claim = [">=", poly(("1", ()), ("-1", atom(1)))]
    start = ["exp", 1]
    return by_hand(
        "repeats",
        atoms=[*UNKNOWNS[:1], {"exp": X}],
        always=[claim],
        first=[[0, []]],
        after=[[0, poly(("1", atom(0)), ("1", ()))]],
        new=[],
        proofs=[
            {"into": [[], entry], "steps": [start, ["sum", ">=", e, [["1", [0], []]]]]},
            {"into": [X, entry], "steps": [start, ["sum", ">=", e, [["1", [0], []]]]]},
        ],
    )


@pytest.mark.parametrize("entry", [None, ONE, poly(("1", atom(1)))])
def test_refuses_a_step_that_changes_what_e_to_a_power_is_of(entry: Any) -> None:
    """x grows by 1 and e^x is kept as it was, which is not a state that this step can make."""
    problems = certificates.check(forged_repeats(entry)).problems
    assert problems
    assert "not put in for another value yet" in problems[0] or "needed" in problems[0]


@pytest.mark.parametrize(
    ("entry", "message"),
    [
        (None, "nothing is said of an atom that is needed"),
        (ONE, "not put in for another value yet"),
    ],
)
def test_refuses_an_event_that_changes_what_e_to_a_power_is_of(entry: Any, message: str) -> None:
    """The same for an event: x jumps, and a claim about e^x would be taken for what it was."""
    e = poly(("1", atom(1)))
    jump = poly(("1", atom(0)), ("5", ()))
    data = by_hand(
        "lasts",
        atoms=[*UNKNOWNS[:1], {"exp": X}],
        rates=[[0, ONE]],
        start=[[">=", e]],
        always=[[">=", e]],
        proofs=[[["exp", 1], ["sum", ">=", e, [["1", [0], []]]]]],
        events=[
            {
                "steps": [[0, jump]],
                "when": [],
                "proofs": [{"into": [jump, entry], "steps": [["exp", 1]]}],
            }
        ],
    )
    assert message in why(data)
