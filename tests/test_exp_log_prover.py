"""e to the power of an unknown and the log of one, in the prover, and in what it writes down.

The prover knows that e to a power is above zero and not below one more than the power, that the
log of a number above zero is not above that number less one, and how each changes in a motion.
The second checker re-checks all of it. A claim that is false is refused by the prover, a log of
what is not shown above zero is not made, and a proof that is changed is refused by the checker.
"""

import json
import math
import random
from collections.abc import Iterator
from textwrap import dedent
from typing import Any

import pytest

from totum import (
    ChemError,
    certificates,
    change,
    exact,
    exp,
    given,
    lasts,
    log,
    prover,
    quantity,
    show,
    unknown,
)
from totum.checking.checker import check
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.witness.book import Book

HEAD = """
from totum import *
x, y = unknown("x"), unknown("y")
p, a = unknown("p"), unknown("a", above=0)
m = unknown("m", "m")
"""


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    with gather("a test", request.function.__code__), nothing_given():
        yield


def written(body: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check(dedent(HEAD) + dedent(body), "proofs.totum.py")
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def accepted(body: str) -> dict[str, Any]:
    data = written(body)
    assert not certificates.check(data).problems
    return data


# --- What is proved, and checked a second time. ---


@pytest.mark.parametrize(
    "claim",
    [
        "return show(exp(x) > 0)",
        "return show(exp(x) >= 1 + x)",
        "return show(exp(x) * exp(y) > 0)",
        "return show(exp(x) + exp(-x) > 0)",
        "return show(exp(2 * x) > 0)",
        "return show(exp(x - x) == 1)",
        "with given(p > 0):\n        return show(exp(-a / p**3) > 0)",
        "with given(p > 0):\n        return show(exp(-1 / p) >= 1 - 1 / p)",
        "with given(x > 0):\n        return show(log(x) <= x - 1)",
        "with given(x > 0):\n        return show(x - 1 - log(x) >= 0)",
        "with given(x > 0, y > 0):\n        return show(log(x * y) <= x * y - 1)",
        "with given(x > 0):\n        return show(log(x) + 1 <= x)",
        "return show(exp(x) * exp(y) == exp(x + y))",
        "return show(exp(2 * x) == exp(x) * exp(x))",
        "with given(x > 0):\n        return show(exp(log(x)) == x)",
        "return show(log(exp(x)) == x)",
        "with given(x > y):\n        return show(exp(x) > exp(y))",
        "with given(x >= y):\n        return show(exp(x) >= exp(y))",
        "with given(a >= p):\n        return show(exp(-p) >= exp(-a))",
        "with given(x > y, y > 0):\n        return show(log(x) > log(y))",
    ],
)
def test_proves_what_follows_from_what_is_known_of_e_and_log(claim: str) -> None:
    accepted(f"@theorem\ndef it():\n    {claim}\n")


@pytest.mark.parametrize(
    "claim",
    [
        "return show(exp(x) * exp(-x) == 1)",
        "return show(exp(x - y) * exp(y - x) == 1)",
        "return show(exp(x) * exp(-x) >= 1)",
        "return show(exp(-x) == 1 / exp(x))",
        "return show(2 * exp(x) * exp(-x) + x**2 >= 2)",
        "with given(p > 0):\n        return show(exp(1 / p) * exp(-1 / p) == 1)",
        "with given(x >= 0):\n        return show(exp(-x) * (1 + x) <= exp(x) * exp(-x))",
        "with given(x >= 0):\n        return show(exp(-x) <= exp(x) * exp(-x))",
        "with given(exp(x) > 2):\n        return show(exp(-x) < 1 / 2)",
        "return show(exp(x) ** 2 * exp(-x) ** 2 == 1)",
        "return show(((exp(x) + exp(-x)) / 2) ** 2 - ((exp(x) - exp(-x)) / 2) ** 2 == 1)",
    ],
)
def test_e_to_a_power_times_e_to_the_opposite_power_is_one(claim: str) -> None:
    """The two powers add up to 0, and e to that is 1. Neither claim names e to the power 0, so
    the prover names it, and the second checker takes the two steps with it."""
    accepted(f"@theorem\ndef it():\n    {claim}\n")


@pytest.mark.parametrize(
    "claim",
    [
        "exp(x) * exp(-x) == 2",
        "exp(x) * exp(-x) > 1",
        "exp(x) * exp(-y) == 1",
        "exp(x) * exp(x) == 1",
        "exp(x) + exp(-x) == 1",
    ],
)
def test_refuses_what_is_false_of_e_to_opposite_powers(claim: str) -> None:
    x, y = unknown("x"), unknown("y")
    with pytest.raises(ChemError, match="does not hold in every case"):
        show(eval(claim, {"exp": exp, "x": x, "y": y}))


@pytest.mark.parametrize(
    "claim",
    [
        "lasts([(x, 1)], always=[], never_falls=[exp(x) >= 1])",
        "lasts([(x, y)], always=[], never_falls=[exp(x) - 1 >= 0], throughout=[y >= 0])",
        "lasts([(x, 1)], always=[exp(-x) > 0])",
        "lasts([(p, 1)], always=[], never_falls=[exp(-1 / p) >= 0], throughout=[p > 0])",
        "lasts([(p, 1)], always=[], never_falls=[log(p) >= 0], throughout=[p > 0])",
        "lasts([(p, 1)], always=[], never_falls=[-log(1 / p) >= 0], throughout=[p > 0])",
        "lasts([(p, 1), (y, exp(p))], always=[], never_falls=[y >= 0], throughout=[p > 0])",
    ],
)
def test_proves_what_lasts_in_a_motion_with_e_or_log(claim: str) -> None:
    accepted(f"@theorem\ndef it():\n    with given(p > 0):\n        return {claim}\n")


def test_the_rate_of_e_to_a_power_is_itself_times_the_rate_of_the_power() -> None:
    u, t = unknown("u"), unknown("t")
    assert show(change(exp(u * t), [(u, 1), (t, 2)]) == exp(u * t) * (t + 2 * u))


def test_the_rate_of_a_log_is_the_rate_over_the_number() -> None:
    u = unknown("u")
    with given(u > 0):
        assert show(change(log(u), [(u, 3)]) * u == 3)


def test_the_words_of_a_proof_with_e_say_what_was_shown() -> None:
    data = accepted("@theorem\ndef it():\n    return show(exp(x) >= 1 + x)\n")
    [(_, [lines])] = [(n, s) for n, s in certificates.check(data).theorems]
    assert any("exp(x)" in line for line in lines)


def test_numbers_are_taken_as_before() -> None:
    assert exp(0) == quantity("1")
    assert show(exp(exact(0)) == 1)
    assert log(1) == quantity("0")


# --- What is refused. ---


@pytest.mark.parametrize(
    "claim",
    [
        "exp(x) >= 1",
        "exp(x) > 1 + x",
        "exp(x) <= 1 + x",
        "exp(x) >= x + 2",
        "exp(x) == 1 + x",
    ],
)
def test_refuses_what_is_false_of_e_to_a_power(claim: str) -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="does not hold in every case"):
        show(eval(claim, {"exp": exp, "x": x}))


def test_refuses_e_to_a_power_that_climbs_where_the_power_does_not_strictly() -> None:
    x, y = unknown("x"), unknown("y")
    with given(x >= y), pytest.raises(ChemError, match="does not hold in every case"):
        show(exp(x) > exp(y))


def test_refuses_e_to_a_power_that_climbs_the_wrong_way() -> None:
    x, y = unknown("x"), unknown("y")
    with given(x > y), pytest.raises(ChemError, match="does not hold in every case"):
        show(exp(y) > exp(x))


def test_refuses_e_to_a_sum_that_is_the_sum_of_the_e_s() -> None:
    x, y = unknown("x"), unknown("y")
    with pytest.raises(ChemError, match="does not hold in every case"):
        show(exp(x + y) == exp(x) + exp(y))


def test_refuses_e_to_the_log_of_a_number_that_may_be_below_zero() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="not shown to be above zero"):
        show(exp(log(x)) == x)


def test_refuses_a_log_of_what_is_not_shown_above_zero() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="not shown to be above zero"):
        log(x)
    with given(x >= 0), pytest.raises(ChemError, match="not shown to be above zero"):
        log(x)
    with given(x != 0), pytest.raises(ChemError, match="not shown to be above zero"):
        log(x)


def test_refuses_the_log_of_a_difference_that_may_be_below_zero() -> None:
    x, y = unknown("x"), unknown("y")
    with given(x > 0, y > 0), pytest.raises(ChemError, match="not shown to be above zero"):
        log(x - y)


def test_a_log_made_where_it_has_a_value_is_not_used_where_it_may_not() -> None:
    """The positive x is not given outside the `with`, so the claim there has no value."""
    x = unknown("x")
    with given(x > 0):
        value = log(x)
    with pytest.raises(ChemError):
        show(value <= x - 1)


def test_refuses_the_log_bound_for_the_wrong_side() -> None:
    x = unknown("x")
    with given(x > 0), pytest.raises(ChemError, match="does not hold in every case"):
        show(log(x) >= x - 1)
    with given(x > 0), pytest.raises(ChemError, match="does not hold in every case"):
        show(log(x) >= 0)


def test_refuses_e_or_log_of_a_number_with_a_unit() -> None:
    m = unknown("m", "m")
    with pytest.raises(ChemError, match="its unit is not 1"):
        exp(m)
    with given(m > 0), pytest.raises(ChemError, match="its unit is not 1"):
        log(m)


def test_refuses_a_motion_in_which_e_to_a_power_falls() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="does not fall"):
        lasts([(x, -1)], always=[], never_falls=[exp(x) >= 1])


def test_refuses_a_motion_in_which_a_log_falls() -> None:
    p = unknown("p")
    with given(p > 0), pytest.raises(ChemError, match="does not fall"):
        lasts([(p, -1)], always=[], never_falls=[log(p) >= 0], throughout=[p > 0])


def test_e_to_a_power_cannot_be_put_in_for_another_name_yet() -> None:
    u, v = unknown("u"), unknown("v")
    value = prover._formula(exp(u))
    assert value is not None
    (name,) = prover._names_in(value.top)
    with pytest.raises(ChemError, match="cannot be put in"):
        prover._replaced(value, {name.number: v})


# --- What the second checker does with them. ---


def test_the_checker_refuses_a_changed_power() -> None:
    """With e^x changed to e^(2 x), the step e^x >= 1 + x gives something else."""
    data = accepted("@theorem\ndef it():\n    return show(exp(x) >= 1 + x)\n")
    [statement] = data["statements"]
    [atom] = [one for one in statement["atoms"] if "exp" in one]
    atom["exp"] = [["2", [[0, 1]]]]
    assert certificates.check(data).problems


LOG_BOUND = "@theorem\ndef it():\n    with given(x > 0):\n        return show(log(x) <= x - 1)\n"


def the_log_statement(data: dict[str, Any]) -> dict[str, Any]:
    [statement] = [one for one in data["statements"] if any("log" in a for a in one["atoms"])]
    found: dict[str, Any] = statement
    return found


def test_the_checker_refuses_a_log_of_another_number_than_the_one_shown_above_zero() -> None:
    """x > 0 is shown, and the log is moved to x - 1, which may be below zero."""
    data = accepted(LOG_BOUND)
    statement = the_log_statement(data)
    [atom] = [one for one in statement["atoms"] if "log" in one]
    atom["log"] = [["1", [[0, 1]]], ["-1", []]]
    assert certificates.check(data).problems


def test_the_checker_refuses_a_log_when_only_not_below_zero_is_given() -> None:
    """With x >= 0 in place of x > 0 the proof of the log's value does not stand."""
    data = accepted(LOG_BOUND)
    statement = the_log_statement(data)
    statement["given"] = [[">=", of] for _, of in statement["given"]]
    for step in statement["proofs"][0]:
        if step[0] == "given":
            step[1] = ">="
    assert certificates.check(data).problems


def test_the_checker_refuses_a_log_that_is_given_no_value() -> None:
    data = accepted(LOG_BOUND)
    statement = the_log_statement(data)
    statement["proofs"][0] = [step for step in statement["proofs"][0] if step[0] != "exists"]
    assert certificates.check(data).problems


OPPOSITE = "@theorem\ndef it():\n    return show(exp(x) * exp(-x) == 1)\n"


def test_the_written_proof_of_opposite_powers_names_e_to_the_power_zero() -> None:
    """The file has an atom for e to the power 0, which the claim does not have, and the two steps
    of the checker that use it: that it is the product, and that it is 1."""
    data = accepted(OPPOSITE)
    [statement] = data["statements"]
    assert {"exp": []} in statement["atoms"]
    zero = statement["atoms"].index({"exp": []})
    steps = [step for proof in statement["proofs"] for step in proof]
    assert ["exp_zero", zero] in steps
    # The law of sums is used once for each side of the equality, and both times for e^0.
    assert {step[1] for step in steps if step[0] == "exp_add"} == {zero}


def test_the_checker_refuses_opposite_powers_that_do_not_add_up_to_zero() -> None:
    """With e^(-x) changed to e^(-2 x), the two powers add up to -x, and not to 0."""
    data = accepted(OPPOSITE)
    [statement] = data["statements"]
    [atom] = [one for one in statement["atoms"] if one.get("exp") == [["-1", [[0, 1]]]]]
    atom["exp"] = [["-2", [[0, 1]]]]
    problems = certificates.check(data).problems
    assert problems
    assert "the powers do not add up" in problems[0]


def test_the_checker_refuses_e_to_another_power_in_place_of_e_to_zero() -> None:
    """With the helper changed to e^x, it is not 1."""
    data = accepted(OPPOSITE)
    [statement] = data["statements"]
    zero = statement["atoms"].index({"exp": []})
    statement["atoms"][zero] = {"exp": [["1", [[0, 1]]]]}
    assert certificates.check(data).problems


def test_random_opposite_powers_are_shown_and_random_others_are_refused() -> None:
    """Forty powers, each a random formula in `x` and `y`. e to it times e to its opposite is 1,
    and the checker agrees. With something more in the second power, it is not 1."""
    draw = random.Random(36)
    shown = refused = 0
    for _ in range(40):
        a, b, c = (draw.randint(-3, 3) for _ in range(3))
        if not (a or b or c):
            continue  # e to the power 0 is the number 1, and there is nothing to show.
        power = f"({a} * x + {b} * y + {c} * x * y) / 2"
        more = draw.choice(["0", "0", "1", "-1 / 2", "x", "y * y"])
        program = (
            f"@theorem\ndef it():\n    return show(exp({power}) * exp(-{power} + {more}) == 1)\n"
        )
        if more == "0":
            accepted(program)
            shown += 1
        else:
            # The product is e to what was added, which is not 1 where `x` and `y` are 1.
            assert not math.isclose(math.exp(eval(more, {"x": 1.0, "y": 1.0})), 1.0)
            result = check(dedent(HEAD) + program, "proofs.totum.py")
            assert not result.ok
            assert "does not hold in every case: it fails for" in str(result.problems)
            refused += 1
    assert shown > 10
    assert refused > 10


def test_a_bound_that_needs_e_to_the_opposite_power_is_still_left_open() -> None:
    """The prover makes e to the power 0, e to a sum, and e to a log, but not e to the opposite
    power. So `exp(x) * (1 - x) <= 1` for `x < 1` is left open, as it needs `exp(-x) >= 1 - x`.
    With `exp(-x)` in the claim, it is shown."""
    x = unknown("x")
    with given(x < 1):
        with pytest.raises(ChemError, match="It may still be true"):
            show(exp(x) * (1 - x) <= 1)
        assert show(exp(x) * (1 - x) <= exp(x) * exp(-x))


def test_the_second_checker_judges_a_witness_for_a_given_about_e_to_a_power() -> None:
    """exp(x) > 2 has the witness x = 1, whose e to a power is bounded outward. x = 0 gives 1."""
    data = accepted(
        "@theorem\ndef it():\n    with given(exp(x) > 2):\n        return show(exp(-x) < 1 / 2)\n"
    )
    witness = data["statements"][0]["witness"]
    assert len(witness) == 1
    witness[0][1] = "0"
    problems = certificates.check(data).problems
    assert [str(one) for one in problems] == ["it: the witness does not meet every given"]
