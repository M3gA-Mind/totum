"""The exact log of an exact number, which `exact_log` gives.

`log(2)` is a number with digits and a bound on its error, so nothing can be shown for every case
with it. `exact_log(2)` is the log itself, as a name: e to it is 2, and it is above zero. A
half-life is `exact_log(2) / k`, and a log to the base ten is a log over `exact_log(10)`.
"""

import json
import random
from collections.abc import Iterator
from fractions import Fraction
from textwrap import dedent
from typing import Any

import pytest

from totum import (
    ChemError,
    Unknown,
    certificates,
    exact,
    exact_log,
    exp,
    given,
    log,
    measured,
    pi,
    prover,
    quantity,
    show,
    source,
    unknown,
)
from totum.checking.checker import check
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.witness.book import Book

HEAD = """
from totum import *
from fractions import Fraction
x, y = unknown("x"), unknown("y")
k, n = unknown("k"), unknown("n")
"""


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    with gather("a test", request.function.__code__), nothing_given():
        yield


def program(claim: str, when: str = "") -> str:
    """A theorem that shows one claim, under what is given."""
    if when:
        return f"@theorem\ndef it():\n    with given({when}):\n        return show({claim})\n"
    return f"@theorem\ndef it():\n    return show({claim})\n"


def written(body: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check(dedent(HEAD) + body, "proofs.totum.py")
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def accepted(claim: str, when: str = "") -> dict[str, Any]:
    data = written(program(claim, when))
    assert not certificates.check(data).problems
    return data


def refusal(claim: str, when: str = "") -> str:
    result = check(dedent(HEAD) + program(claim, when), "proofs.totum.py")
    assert not result.ok
    return str(result.problems[0])


def top(formula: object) -> dict[Any, Fraction]:
    assert isinstance(formula, Unknown)
    return dict(formula.top)


# --- The word. ---


def test_the_exact_log_of_a_number_is_a_name_and_not_a_number_with_digits() -> None:
    half_life = exact_log(2)
    assert isinstance(half_life, Unknown)
    assert str(half_life) == "log(2)"
    assert half_life.as_quantity() is None
    # `log(2)` has digits, and nothing is shown for every case with it.
    with pytest.raises(ChemError, match="is not exact, so nothing can be proved"):
        show(unknown("x") * log(2) == unknown("x") * log(2))


def test_it_is_the_log_that_the_prover_already_made_of_a_formula_that_comes_to_the_number() -> None:
    x = unknown("x")
    assert top(exact_log(2)) == top(log(x - x + 2))
    assert top(exact_log(Fraction(1, 2))) == top(log(x - x + Fraction(1, 2)))
    assert top(exact_log(2)) == top(exact_log(2))
    assert top(exact_log(2)) != top(exact_log(3))


def test_the_exact_log_of_one_is_zero() -> None:
    assert top(exact_log(1)) == {}
    assert show(exact_log(1) == 0)


def test_it_takes_whole_numbers_fractions_and_exact_numbers_without_a_unit() -> None:
    assert top(exact_log(Fraction(4, 2))) == top(exact_log(2))
    assert top(exact_log(exact("0.5"))) == top(exact_log(Fraction(1, 2)))
    assert top(exact_log(quantity("2"))) == top(exact_log(2))


@pytest.mark.parametrize("number", [0, -2, Fraction(-1, 3)])
def test_refuses_a_number_that_is_not_above_zero(number: Fraction) -> None:
    with pytest.raises(ChemError, match=r"cannot take log of .*: it must be above zero"):
        exact_log(number)


def test_refuses_a_number_with_a_bound_on_its_error_and_says_to_use_log() -> None:
    for inexact in (pi, log(2), measured("2.0(1)", source("test-exact_log-a-test", "A test"))):
        with pytest.raises(ChemError, match="is not exact: use `log` for a number with a bound"):
            exact_log(inexact)


def test_refuses_a_number_with_a_unit() -> None:
    with pytest.raises(ChemError, match="its unit is not 1, so divide by a unit"):
        exact_log(quantity("2 s"))


def test_refuses_an_unknown_and_says_to_use_log() -> None:
    x = unknown("x", above=0)
    with pytest.raises(ChemError, match=r"exact_log is for a number.*for an unknown, use `log`"):
        exact_log(x)
    with pytest.raises(ChemError, match="exact_log is for a number"):
        exact_log(exact_log(2))


@pytest.mark.parametrize("what", ["2", None, True, [2]])
def test_refuses_what_is_not_a_number(what: object) -> None:
    with pytest.raises(ChemError, match="exact_log needs an exact number, such as 2 or Fraction"):
        exact_log(what)


def test_a_float_is_refused_before_anything_runs() -> None:
    result = check(dedent(HEAD) + program("exact_log(0.5) < 0"), "proofs.totum.py")
    assert not result.ok
    assert "0.5" in str(result.problems[0])


# --- What is shown of it, with no unknown at all. ---


@pytest.mark.parametrize(
    "claim",
    [
        "exp(exact_log(2)) == 2",
        "exact_log(2) > 0",
        "exact_log(2) <= 1",
        "exact_log(Fraction(1, 2)) < 0",
        "exact_log(4) == 2 * exact_log(2)",
        "exact_log(6) == exact_log(2) + exact_log(3)",
        "exact_log(Fraction(1, 2)) == -exact_log(2)",
        "exact_log(3) > exact_log(2)",
        "exact_log(8) / exact_log(2) == 3",
        "exact_log(100) / exact_log(10) == 2",
        "exp(2 * exact_log(10)) == 100",
    ],
)
def test_the_laws_of_the_log_hold_of_the_log_of_a_number(claim: str) -> None:
    accepted(claim)


@pytest.mark.parametrize(
    "claim",
    [
        "exact_log(2) >= 1",
        "exact_log(2) <= 0",
        "exact_log(4) == 3 * exact_log(2)",
        "exact_log(6) == exact_log(2) * exact_log(3)",
        "exact_log(3) < exact_log(2)",
        "exp(exact_log(2)) == 3",
        "exact_log(8) / exact_log(2) == 4",
    ],
)
def test_a_false_claim_about_the_log_of_a_number_is_refused(claim: str) -> None:
    said = refusal(claim)
    assert "does not hold" in said
    assert "there is no unknown in it" in said


def test_a_false_claim_with_no_unknown_says_so_and_names_no_case() -> None:
    """A case is a number for each unknown. With none, the refusal has nothing to list, and used
    to end in `it fails for` and nothing after it."""
    with pytest.raises(ChemError) as refused:
        show(exact_log(2) >= 1)
    assert str(refused.value) == (
        "'- 1 + log(2) >= 0' does not hold: there is no unknown in it, and it is false"
    )
    x = unknown("x")
    with pytest.raises(ChemError, match=r"does not hold in every case: it fails for x = "):
        show(x * exact_log(2) >= 1)


# --- A half-life, and what is left after some of them. ---


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("k > 0", "n * exp(-k * (exact_log(2) / k)) == n / 2"),
        ("k > 0", "n * exp(-k * (2 * exact_log(2) / k)) == n / 4"),
        ("k > 0", "n * exp(-k * (3 * exact_log(2) / k)) == n / 8"),
        ("k > 0", "exp(k * (exact_log(2) / k)) == 2"),
        ("k > 0", "exact_log(2) / k > 0"),
        ("k > 0, n > 0", "n * exp(-k * (2 * exact_log(2) / k)) < n * exp(-k * (exact_log(2) / k))"),
        # A tenth is left after `log(10) / k`, which is later than the half-life.
        ("k > 0", "exp(-k * (exact_log(10) / k)) == Fraction(1, 10)"),
        ("k > 0", "exact_log(10) / k > exact_log(2) / k"),
    ],
)
def test_half_is_left_after_a_half_life_whatever_the_rate(when: str, claim: str) -> None:
    accepted(claim, when)


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("k > 0", "n * exp(-k * (exact_log(2) / k)) == n / 3"),
        ("k > 0", "n * exp(-k * (3 * exact_log(2) / k)) == n / 6"),
        ("k > 0", "exact_log(10) / k < exact_log(2) / k"),
        ("", "exact_log(2) / k > 0"),
    ],
)
def test_a_wrong_half_life_is_refused(when: str, claim: str) -> None:
    said = refusal(claim, when)
    assert "does not hold in every case" in said or "could be zero" in said


def test_less_than_half_is_left_after_more_than_a_half_life() -> None:
    """The time is only in what is given. `exp(-k * t)` is held against e to the opposite of the
    log of 2, which is named, as no search makes it."""
    body = """
    @theorem
    def it():
        half = exp(-exact_log(2)) == Fraction(1, 2)
        with given(k > 0):
            with given(y > exact_log(2) / k):
                return show(y > 0) and show(exp(-k * y) < Fraction(1, 2), using=[half])
    """
    data = written(dedent(body))
    assert not certificates.check(data).problems
    wrong = body.replace("exp(-k * y) < Fraction(1, 2)", "exp(-k * y) > Fraction(1, 2)")
    result = check(dedent(HEAD) + dedent(wrong), "proofs.totum.py")
    assert "does not hold in every case" in str(result.problems[0])


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x > exact_log(2)", "x > 0"),
        ("x > exact_log(2)", "exp(x) > 2"),
        ("x < exact_log(Fraction(1, 2))", "x < 0"),
        ("x >= exact_log(3), y >= x", "y > 0"),
    ],
)
def test_the_log_of_a_number_that_is_only_given_has_its_sign(when: str, claim: str) -> None:
    accepted(claim, when)


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x > exact_log(Fraction(1, 2))", "x > 0"),
        ("x > exact_log(2)", "x > 1"),
        ("x < exact_log(2)", "x < 0"),
    ],
)
def test_the_log_of_a_number_gives_no_sign_that_it_does_not_have(when: str, claim: str) -> None:
    assert "does not hold in every case" in refusal(claim, when)


def test_the_log_of_zero_to_e_is_made_beside_the_log_of_a_number_and_of_nothing_else() -> None:
    """The log of a number is held against 0 as the log of e to the power 0. That name is made
    where a log of a number is among the names, and not beside the log of an unknown."""
    x = unknown("x", above=0)

    def made(formula: object) -> set[str]:
        names = prover._all_names_in(top(formula))
        return {name.text for name in prover._names_that_help(names, {}, [top(formula)])}

    assert "log(exp(0))" in made(x - exact_log(2))
    assert "log(exp(0))" not in made(x - log(x))
    assert not made(x)


# --- Logs to the base ten, as pH has them. ---


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        # Ten times less acid is one more on the scale.
        ("x > 0", "-log(x / 10) / exact_log(10) == -log(x) / exact_log(10) + 1"),
        ("x > 0, y == 100 * x", "log(y) / exact_log(10) == log(x) / exact_log(10) + 2"),
        ("x > 0", "log(2 * x) == exact_log(2) + log(x)"),
        ("x > 1", "log(x) / exact_log(10) > 0"),
        ("x > 0, y > x", "log(y) / exact_log(10) > log(x) / exact_log(10)"),
    ],
)
def test_a_log_to_the_base_ten_is_a_log_over_the_log_of_ten(when: str, claim: str) -> None:
    accepted(claim, when)


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x > 0", "-log(x / 10) / exact_log(10) == -log(x) / exact_log(10) - 1"),
        ("x > 0", "log(2 * x) == exact_log(3) + log(x)"),
        ("x > 0", "log(x) / exact_log(10) > 0"),
    ],
)
def test_a_wrong_log_to_the_base_ten_is_refused(when: str, claim: str) -> None:
    assert "does not hold in every case" in refusal(claim, when)


# --- e to the opposite of a sum of logs, which a number of half-lives needs. ---


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x > 0", "exp(-2 * log(x)) == 1 / x ** 2"),
        ("x > 0, y > 0", "exp(-log(x) - log(y)) == 1 / (x * y)"),
        ("", "exp(-3 * exact_log(2)) == Fraction(1, 8)"),
    ],
)
def test_e_to_the_opposite_of_a_sum_of_logs_is_one_over_the_product(when: str, claim: str) -> None:
    accepted(claim, when)


def test_a_name_is_made_for_e_to_a_sum_of_logs_whose_opposite_is_in_the_claim() -> None:
    """`e^(-2 log x)` is one over `e^(2 log x)`, which is `x^2`. The claim has only the first, so
    the second is made. Nothing is made for a power whose opposite has no log alone in it."""
    x, y = unknown("x", above=0), unknown("y")

    def made(formula: object) -> set[str]:
        names = prover._all_names_in(top(formula))
        return {name.text for name in prover._names_that_help(names, top(formula), [])}

    assert "exp(2 log(x))" in made(exp(-2 * log(x)))
    assert "exp(log(x) + y)" not in made(exp(-log(x) - y))
    assert not {text for text in made(exp(-y)) if "y" in text}
    assert not {text for text in made(exp(2 * log(x))) if text.startswith("exp(- ")}


# --- Bounds on the log of a number, by hand. ---


def test_a_bound_on_the_log_of_two_is_shown_from_the_logs_of_its_factors() -> None:
    """`log(2) = log(4/3) + log(3/2)`, and each log is below its number less one. So `log(2)` is
    at most `1/3 + 1/2`, and below 1. The split is named, as no search makes those two logs."""
    split = "exact_log(2) == exact_log(Fraction(4, 3)) + exact_log(Fraction(3, 2))"
    accepted(f"exact_log(2) <= Fraction(5, 6), using=[{split}]")
    accepted(f"exact_log(2) < 1, using=[{split}]")
    assert "does not hold" in refusal(f"exact_log(2) <= Fraction(1, 2), using=[{split}]")


def test_a_lower_bound_is_shown_with_e_to_the_opposite_power_named() -> None:
    accepted("exact_log(2) >= Fraction(1, 2), using=[exp(-exact_log(2)) >= 1 - exact_log(2)]")


# --- A case, where what is given was shown and has no digits that tell it from zero. ---


def test_a_shown_equality_of_logs_is_met_in_a_case_and_a_given_one_is_not() -> None:
    """`log(6) - log(2) - log(3)` comes to zero with a bound on its error, and no digits tell it
    from zero. Shown, it holds wherever what is before it does. Only given, it has to hold beyond
    doubt, and it does not."""
    equal = exact_log(6) == exact_log(2) + exact_log(3)
    assert isinstance(equal, prover.Claim)
    proof = equal.proof()
    assert proof is not None
    assert not prover._is_met([equal], {})
    assert prover._is_met([equal.once_shown(proof)], {})


def test_a_shown_claim_that_fails_in_a_case_beyond_doubt_is_not_met_there() -> None:
    """Being shown does not stand in for the case: what fails there, with digits that say so, is
    not met. Nor is a claim that has no value there."""
    true, false = exact_log(2) > 0, exact_log(2) >= 1
    assert isinstance(true, prover.Claim)
    assert isinstance(false, prover.Claim)
    proof = true.proof()
    assert proof is not None
    assert prover._is_met([true.once_shown(proof)], {})
    assert not prover._is_met([false.once_shown(proof)], {})
    x = unknown("x")
    with given(x != 0):
        over = 1 / x > 0
    assert isinstance(over, prover.Claim)
    assert not prover._is_met([over.once_shown(proof)], {top(x).popitem()[0][0][0]: Fraction(0)})


def test_a_false_claim_is_refused_with_its_case_though_a_hint_is_an_equality_of_logs() -> None:
    """The hint is shown and then given. No digits tell it from zero, and before this no case met
    it, so the false claim was searched for minutes and then called open."""
    hint = "log(x * y) == log(x) + log(y)"
    said = refusal(f"log(x * y) >= log(x), using=[{hint}]", "x > 0, y > 0")
    assert "does not hold in every case: it fails for x = " in said
    accepted(f"log(x * y) >= log(x), using=[{hint}]", "x > 0, y >= 1")


# --- Where it stops. ---


def test_a_time_that_is_given_as_a_half_life_has_no_case_and_is_refused() -> None:
    """What is given has to hold in a case with a fraction for each unknown, and no fraction is
    `log(2) / k`. So the half-life is written as a formula, and not given as an equality."""
    body = """
    @theorem
    def it():
        with given(k > 0):
            with given(y == exact_log(2) / k):
                return show(n * exp(-k * y) == n / 2)
    """
    result = check(dedent(HEAD) + dedent(body), "proofs.totum.py")
    assert not result.ok
    assert "no case was found" in str(result.problems[0])


def test_a_program_states_the_half_life_as_a_formula() -> None:
    body = """
    @theorem
    def it():
        with given(k > 0):
            half_life = exact_log(2) / k
            return show(half_life > 0) and show(n * exp(-k * half_life) == n / 2)
    """
    data = written(dedent(body))
    assert not certificates.check(data).problems


# --- The written proof, and what the second checker refuses. ---


def log_atom(data: dict[str, Any], number: str) -> tuple[dict[str, Any], dict[str, Any]]:
    """The statement that has the log of this number as an atom, and the atom."""
    for statement in data["statements"]:
        for atom in statement.get("atoms", []):
            if atom.get("log") == [[number, []]]:
                return statement, atom
    raise AssertionError(f"no statement has the log of {number}")


def problems_after(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems
    return " ".join(problems)


def test_the_written_proof_has_the_log_of_the_number_and_that_the_number_is_above_zero() -> None:
    data = accepted("exact_log(2) > 0")
    statement, atom = log_atom(data, "2")
    steps = [step for proof in statement["proofs"] for step in proof]
    index = statement["atoms"].index(atom)
    [exists] = [step for step in steps if step[0] == "exists" and step[1] == index]
    # The step that the log has a value points at the step that 2 is above zero.
    assert steps[exists[2]][:3] == ["sum", ">", [["2", []]]]


def test_the_checker_refuses_the_log_of_another_number() -> None:
    """With `log(2)` changed to `log(3)`, the step that 2 is above zero is not about it."""
    data = accepted("exact_log(2) > 0")
    _, atom = log_atom(data, "2")
    atom["log"] = [["3", []]]
    problems_after(data)


def test_the_checker_refuses_the_log_of_a_number_that_is_not_above_zero() -> None:
    data = accepted("exact_log(2) > 0")
    statement, atom = log_atom(data, "2")
    atom["log"] = [["-2", []]]
    for proof in statement["proofs"]:
        for step in proof:
            if step[:3] == ["sum", ">", [["2", []]]]:
                step[2] = [["-2", []]]
    problems_after(data)


def test_the_checker_refuses_a_log_whose_proof_of_a_value_is_cut() -> None:
    data = accepted("exact_log(2) > 0")
    statement, atom = log_atom(data, "2")
    index = statement["atoms"].index(atom)
    for proof in statement["proofs"]:
        for step in proof:
            if step[0] == "exists" and step[1] == index:
                step[0] = "sum"
                step[1:] = [">=", [], []]
    problems_after(data)


def test_the_checker_refuses_a_half_life_that_leaves_a_third() -> None:
    """The file of the true claim, with the goal changed to a third, does not add up."""
    data = accepted("exp(-k * (exact_log(2) / k)) == Fraction(1, 2)", "k > 0")
    text = json.dumps(data)
    assert '"1/2"' in text or '"-1/2"' in text
    changed = json.loads(text.replace('"-1/2"', '"-1/3"').replace('"1/2"', '"1/3"'))
    assert certificates.check(changed).problems


# --- Tried with random numbers. ---


def fraction_text(value: Fraction) -> str:
    return f"Fraction({value.numerator}, {value.denominator})"


def test_the_log_of_a_product_of_random_numbers_is_the_sum_and_of_nothing_else() -> None:
    chance = random.Random(61)
    for _ in range(8):
        a = Fraction(chance.randint(1, 9), chance.randint(1, 9))
        b = Fraction(chance.randint(1, 9), chance.randint(1, 9))
        c = Fraction(chance.randint(2, 9), chance.randint(10, 12))
        if a == 1 or b == 1 or a * b == 1:
            continue
        whole, first, second = (f"exact_log({fraction_text(v)})" for v in (a * b, a, b))
        accepted(f"{whole} == {first} + {second}")
        wrong = f"{whole} == {first} + {second} + exact_log({fraction_text(c)})"
        assert "does not hold" in refusal(wrong)


def test_the_logs_of_random_numbers_are_in_the_order_of_the_numbers() -> None:
    chance = random.Random(62)
    for _ in range(10):
        a = Fraction(chance.randint(1, 12), chance.randint(1, 12))
        b = a + Fraction(chance.randint(1, 5), chance.randint(1, 5))
        low, high = f"exact_log({fraction_text(a)})", f"exact_log({fraction_text(b)})"
        if a == 1:
            accepted(f"{high} > 0")
            assert "does not hold" in refusal(f"{high} <= 0")
            continue
        accepted(f"{high} > {low}")
        assert "does not hold" in refusal(f"{high} <= {low}")


def test_given_and_claims_meet_the_log_of_a_number_like_any_formula() -> None:
    """It is added, multiplied, and compared like a name, also with a unit beside it."""
    assert str(exact_log(2) + 1) == "1 + log(2)"
    assert str(exact_log(2) * quantity("3 s")) == "3 log(2)"
    with pytest.raises(ChemError, match=r"cannot compare 0\.5 and an unknown"):
        assert exact_log(2) > 0.5


@pytest.mark.parametrize(
    "claim",
    [
        "exact_log(2) > 69 / 100",
        "exact_log(2) < 1",
        "exact_log(2) >= 1 / 2",
        "exact_log(3) > 1",
        "exact_log(2) < 7 / 10",
        "exact_log(1 / 3) < -109 / 100",
        "exact_log(17 / 8) > 3 / 4",
    ],
)
def test_rational_log_bounds_replay(claim: str) -> None:
    accepted(claim)


def test_pi_in_a_symbolic_product_is_the_exact_angle() -> None:
    accepted("pi * x == pi_angle * x")
    accepted("x * pi == pi_angle * x")
    assert pi.ball is not None


def test_rational_log_keeps_its_bound_at_low_display_precision() -> None:
    accepted('exact_log(2) > exact("0.693147180559945309417232121458176568")')


def test_rational_log_refuses_a_comparison_on_the_wrong_side() -> None:
    assert "there is no unknown in it, and it is false" in refusal("exact_log(2) < 69 / 100")
