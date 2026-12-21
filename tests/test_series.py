"""`geometric_sum` and `power_series_tail`: sums of any number of terms with an explicit bound.

Both are `repeats`, so what is shown here is shown by the rule that was already there. The tests
say that the words show what their docstrings say, that the checker takes it, that false facts are
refused, and that the bounds hold for exact rows made at random. The rows are a check by running
and not a proof.
"""

import json
import random
from fractions import Fraction
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

HEAD = """
from totum import *
r, first = unknown("r"), unknown("first")
x, s, q, m, a = unknown("x"), unknown("s"), unknown("q"), unknown("m"), unknown("a")
z0, p0 = unknown("z0"), unknown("p0")
ZEROS = [x == 0, s == 0, q == 0, m == 0, a == 0, z0 == 0, p0 == 0]
"""

GEOMETRIC = "r >= 0, r < 1, first >= 0"
TAIL = "s >= 0, q >= 0, q * s < 1, -s <= x, x <= s, m >= 0, p0 >= 0, -p0 <= z0, z0 <= p0"
SUM = "geometric_sum(r, first)"
SERIES = "power_series_tail(x, s, q, m, a, z0, p0, example=ZEROS)"


def program(given: str, call: str) -> str:
    return (
        dedent(HEAD) + f"\n@theorem\ndef it():\n    with given({given}):\n        return {call}\n"
    )


def run(given: str, call: str) -> Any:
    return check(program(given, call), "series.totum.py")


def refused(given: str, call: str) -> str:
    result = run(given, call)
    assert not result.ok, "it was accepted"
    return " ".join(problem.message for problem in result.problems)


def written(given: str, call: str) -> dict[str, Any]:
    """The proofs, as another program would read them from a file."""
    result = run(given, call)
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


# --- What is shown, and what the checker says. ---


def test_a_geometric_sum_is_below_the_first_term_over_one_less_the_ratio() -> None:
    assert run(GEOMETRIC, SUM).ok


def test_a_geometric_sum_with_a_number_for_a_ratio() -> None:
    assert run("first >= 0", "geometric_sum(exact('1/2'), first)").ok
    assert run("", "geometric_sum(exact('1/2'), 3)").ok


def test_a_geometric_sum_keeps_the_units_of_the_first_term() -> None:
    head = dedent(HEAD) + (
        "\nu = unknown('u', 'm')\n"
        "@theorem\ndef it():\n    with given(u >= 0):\n"
        "        return geometric_sum(exact('1/2'), u)\n"
    )
    result = check(head, "series.totum.py")
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    assert not certificates.check(data).problems


def test_a_geometric_sum_with_units_is_still_refused_without_the_facts() -> None:
    head = dedent(HEAD) + (
        "\nu = unknown('u', 'm')\n@theorem\ndef it():\n    return geometric_sum(exact('1/2'), u)\n"
    )
    assert not check(head, "series.totum.py").ok


def test_a_power_series_tail_keeps_the_units_of_its_inputs() -> None:
    head = dedent(HEAD) + (
        "\nc = unknown('c', 'm')\nmm = unknown('mm', 'm')\n"
        "@theorem\ndef it():\n"
        "    with given(s >= 0, q >= 0, q * s < 1, -s <= x, x <= s, mm >= 0):\n"
        "        return power_series_tail(x, s, q, mm, c, example=[x == 0, s == 0, q == 0,"
        " mm == 0 * mm, c == 0 * c])\n"
    )
    result = check(head, "series.totum.py")
    assert result.ok, result.problems


def test_the_checker_takes_the_proof_of_a_geometric_sum() -> None:
    assert not certificates.check(written(GEOMETRIC, SUM)).problems


def test_the_checker_says_the_four_claims_in_words() -> None:
    [(_, many)] = certificates.check(written(GEOMETRIC, SUM)).theorems
    text = " ".join(" ".join(lines) for lines in many)
    assert "after any number of steps" in text
    assert "first" in text and "starts at 0" in text


def test_a_tail_of_a_power_series_is_below_a_geometric_bound() -> None:
    assert run(TAIL, SERIES).ok


def test_the_checker_takes_the_proof_of_a_tail() -> None:
    assert not certificates.check(written(TAIL, SERIES)).problems


def test_a_tail_from_a_later_term_has_its_own_start() -> None:
    """With `power` and `majorant` for term n, the bound has them, and the claim is the same."""
    example = "example=[x == 1, s == 1, q == 0, m == 1, a == 0, z0 == 1, p0 == 1]"
    assert run(TAIL, f"power_series_tail(x, s, q, m, a, z0, p0, {example})").ok


def test_the_theorem_may_use_what_it_is_given_about_the_numbers() -> None:
    """A tail with `s = 1/2`, and a majorant `q = 1`: a series `sum a_k x^k` with `|a_k| <= C`."""
    given = "-exact('1/2') <= x, x <= exact('1/2'), m >= 0"
    call = "power_series_tail(x, exact('1/2'), 1, m, a, 1, 1, example=[x == 0, m == 0, a == 0])"
    assert run(given, call).ok


# --- What is refused: facts that the bounds need and that are not given. ---


@pytest.mark.parametrize(
    ("given", "why_not"),
    [
        ("r >= 0, first >= 0", "'r < 1' has to be given"),
        # A ratio below 0 has terms that change sign.
        ("r < 1, first >= 0", "'geometric_next_term >= 0' is not kept by every step"),
        ("r >= 0, r < 1", "'geometric_next_term >= 0' is not so at the start"),
        ("r >= 0, r < 1, first >= -1", "'geometric_next_term >= 0' is not so at the start"),
        ("r > -1, r < 1, first >= 0", "'geometric_next_term >= 0' is not kept by every step"),
    ],
)
def test_a_geometric_sum_is_refused_without_what_it_needs(given: str, why_not: str) -> None:
    assert why_not in refused(given, SUM)


@pytest.mark.parametrize("given", ["r >= 0, r <= 1, first >= 0", "r >= 0, r < 2, first >= 0"])
def test_a_geometric_sum_with_a_ratio_that_may_be_1_or_more_is_refused(given: str) -> None:
    """With `r = 1` the claim `(1 - r) S <= first` is true and says nothing, so it is not made."""
    assert "has to be given" in refused(given, SUM)


def test_a_ratio_of_one_or_more_is_refused_for_a_number_too() -> None:
    assert "has to be given" in refused("first >= 0", "geometric_sum(1, first)")
    assert "has to be given" in refused("first >= 0", "geometric_sum(2, first)")


@pytest.mark.parametrize(
    ("given", "why_not"),
    [
        (TAIL.replace("q >= 0, ", ""), "'series_majorant >= 0' is not kept by every step"),
        (
            TAIL.replace("-s <= x, ", ""),
            "'series_power_size + series_power >= 0' is not kept by every step",
        ),
        (
            TAIL.replace("x <= s, ", ""),
            "'series_power_size + series_power >= 0' is not kept by every step",
        ),
        (TAIL.replace("m >= 0, ", ""), "'series_majorant >= 0' is not so at the start"),
        (
            TAIL.replace("-p0 <= z0, ", ""),
            "'series_power_size + series_power >= 0' is not so at the start",
        ),
        (
            TAIL.replace("z0 <= p0", "z0 <= 2 * p0"),
            "'series_power_size - series_power >= 0' is not so at the start",
        ),
    ],
)
def test_a_tail_is_refused_without_what_it_needs(given: str, why_not: str) -> None:
    """`s >= 0` and `p0 >= 0` follow from the bounds on `x` and `z0`, so they are not listed."""
    assert why_not in refused(given, SERIES)


@pytest.mark.parametrize("bound", ["q * s <= 1", "q * s < 2", "q >= 0"])
def test_a_tail_is_refused_if_the_ratio_of_the_sizes_may_be_one_or_more(bound: str) -> None:
    """With `q s = 1` each term may be as large as `C`, and the sum of n of them has no bound."""
    text = refused(TAIL.replace("q * s < 1", bound), SERIES)
    assert "has to be given" in text


# --- What the words refuse about their own arguments. ---


def test_the_coefficient_has_to_be_an_unknown() -> None:
    assert "`coefficient` is one ordinary unknown" in refused(
        TAIL, "power_series_tail(x, s, q, m, 1, z0, p0)"
    )


def test_the_coefficient_cannot_be_a_whole_number() -> None:
    """The checker keeps only unknowns among what is new at each step, so a whole one is refused."""
    text = refused(TAIL, "power_series_tail(x, s, q, m, integer('a'), z0, p0)")
    assert "`coefficient` is one ordinary unknown" in text


def test_the_coefficient_cannot_be_what_the_point_is() -> None:
    assert "`point` is fixed, so it cannot be about the coefficient" in refused(
        TAIL, "power_series_tail(a, s, q, m, a, z0, p0)"
    )


def test_a_ratio_has_to_be_a_formula() -> None:
    assert "ratio" in refused("", "geometric_sum('1/2', first)")


def test_an_example_has_to_be_numbers() -> None:
    assert "one number at a time" in refused(
        TAIL, "power_series_tail(x, s, q, m, a, z0, p0, example=[x < 1])"
    )


def test_an_example_has_to_say_each_number_that_the_start_is_made_of() -> None:
    assert "example" in refused(TAIL, "power_series_tail(x, s, q, m, a, z0, p0, example=[x == 0])")


# --- A proof that is changed is refused by the checker. ---


def _repeats_of(data: dict[str, Any]) -> dict[str, Any]:
    [one] = [s for s in data["statements"] if s["rule"] == "repeats"]
    found: dict[str, Any] = one
    return found


def test_the_checker_refuses_a_step_that_makes_the_next_term_too_large() -> None:
    """The term times 2 r, and not times r: the four claims do not hold up the step."""
    data = written(GEOMETRIC, SUM)
    one = _repeats_of(data)
    [made] = [piece for piece in one["after"] if len(piece[1]) == 1 and len(piece[1][0][1]) == 2]
    assert made[1][0][0] == "1"
    made[1][0][0] = "2"
    assert "a step is another one" in why(data)


def test_the_checker_refuses_a_start_that_is_not_the_first_term() -> None:
    data = written(GEOMETRIC, SUM)
    one = _repeats_of(data)
    [made] = [piece for piece in one["first"] if piece[1]]
    made[1][0][0] = "2"
    assert "a step is another one" in why(data)


def test_the_checker_refuses_a_step_of_the_tail_that_adds_a_larger_bound() -> None:
    data = written(TAIL, SERIES)
    one = _repeats_of(data)
    broken = 0
    for piece in one["after"]:
        for term in piece[1]:
            if term[0] == "1":
                term[0] = "2"
                assert "a step is another one" in why(data)
                term[0] = "1"
                broken += 1
    assert broken >= 6


# --- Exact rows, made at random. This runs the claims, and does not prove them. ---


def _fractions(rng: random.Random, low: int, high: int) -> Fraction:
    return Fraction(rng.randint(low * 8, high * 8), 8)


def test_exact_geometric_sums_meet_the_claims_at_each_step() -> None:
    rng = random.Random(7)
    for _ in range(200):
        ratio = Fraction(rng.randint(0, 7), 8)
        start = _fractions(rng, 0, 5)
        total, term = Fraction(0), start
        for _ in range(60):
            assert term >= 0 and total >= 0
            assert (1 - ratio) * total + term == start
            assert (1 - ratio) * total <= start
            total, term = total + term, ratio * term


def test_exact_tails_meet_the_claims_at_each_step() -> None:
    rng = random.Random(11)
    checked = 0
    for _ in range(300):
        size = _fractions(rng, 0, 4)
        shrink = Fraction(rng.randint(0, 8), 8)
        if shrink * size >= 1:
            continue
        ratio = shrink * size
        point = Fraction(rng.randint(-8, 8), 8) * size
        majorant, power_size = _fractions(rng, 0, 3), _fractions(rng, 0, 3)
        power = Fraction(rng.randint(-8, 8), 8) * power_size
        tail, bound, z, p, g = Fraction(0), Fraction(0), power, power_size, majorant
        term = majorant * power_size
        for _ in range(40):
            assert -bound <= tail <= bound
            assert -p <= z <= p and term == g * p
            assert (1 - ratio) * bound + term == majorant * power_size
            assert (1 - ratio) * bound <= majorant * power_size
            a = Fraction(rng.randint(-8, 8), 8) * g
            tail, bound = tail + a * z, bound + term
            z, p, g, term = point * z, size * p, shrink * g, ratio * term
        checked += 1
    assert checked > 50


# --- `counted_geometric_sum`. ---

COUNTED = "counted_geometric_sum(r, first)"


def test_a_counted_sum_is_below_the_first_term_over_one_less_the_ratio_squared() -> None:
    assert run(GEOMETRIC, COUNTED).ok


def test_a_counted_sum_is_refused_without_a_ratio_below_one() -> None:
    assert "has to be given" in refused("r >= 0, first >= 0", COUNTED)


def test_a_counted_sum_is_refused_without_a_ratio_and_a_first_term_above_zero() -> None:
    assert not run("r < 1, first >= 0", COUNTED).ok
    assert not run("r >= 0, r < 1", COUNTED).ok


def test_a_counted_sum_is_written_down_and_checked_again() -> None:
    assert not certificates.check(written(GEOMETRIC, COUNTED)).problems


def test_the_bound_of_a_counted_sum_holds_for_exact_rows() -> None:
    """A check by running: the sum of (k + 1) r^k stays below 1 / (1 - r)^2 for many terms."""
    rng = random.Random(5)
    for _ in range(50):
        ratio = Fraction(rng.randrange(0, 99), 100)
        total = sum(Fraction(k + 1) * ratio**k for k in range(60))
        assert (1 - ratio) ** 2 * total <= 1
