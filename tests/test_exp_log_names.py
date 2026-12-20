"""Laws of e and log that need a name that the claim does not have.

A law of e and log is a step between names: e to a sum is a product of three of them, and a larger
power gives a larger e of two. A claim such as `exp(-x) <= 1` has only one. So when the search
finds nothing, the prover makes the few names that the laws need, such as e to the power 0, and
looks again. The second checker has the same steps as before, and goes through each proof.
"""

import itertools
import json
import math
import random
from collections.abc import Iterator
from fractions import Fraction
from textwrap import dedent
from typing import Any

import pytest

from totum import ChemError, certificates, exp, given, log, prover, show, unknown
from totum.checking.checker import check
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.core import search as prover_search
from totum.prover.polynomials import add
from totum.prover.witness.book import Book

HEAD = """
from totum import *
x, y, z = unknown("x"), unknown("y"), unknown("z")
k, t = unknown("k"), unknown("t")
a, b = unknown("a"), unknown("b")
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


# --- e to a power beside 1, which is e to the power 0. ---


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x >= 0", "exp(-x) <= 1"),
        ("x > 0", "exp(-x) < 1"),
        ("x <= 0", "exp(x) <= 1"),
        ("k > 0, t >= 0", "exp(-k * t) <= 1"),
        ("k > 0, t > 0", "exp(-k * t) < 1"),
        ("", "exp(-x ** 2) <= 1"),
        ("k > 0, t >= 0, a >= 0", "a * exp(-k * t) <= a"),
    ],
)
def test_e_to_a_power_that_is_not_above_zero_is_not_above_one(when: str, claim: str) -> None:
    accepted(claim, when)


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x >= 0", "exp(-x) < 1"),
        ("", "exp(-x) <= 1"),
        ("k > 0", "exp(-k * t) <= 1"),
        ("x >= 0", "exp(-x) <= 1 / 2"),
        ("x <= 1", "exp(x) <= 1"),
    ],
)
def test_e_to_a_power_is_not_put_below_one_where_it_may_be_above(when: str, claim: str) -> None:
    assert "does not hold in every case" in refusal(claim, when)


# --- The order of two powers, where it is not given word for word. ---


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x + 1 <= y", "exp(x) < exp(y)"),
        ("x <= z, z <= y", "exp(x) <= exp(y)"),
        ("x <= z, z < y", "exp(x) < exp(y)"),
        ("x <= y, k >= 0", "exp(k * x) <= exp(k * y)"),
        ("2 * x <= 2 * y", "exp(x) <= exp(y)"),
        ("x > 0, y >= x + 1", "log(y) > log(x)"),
        ("x > 0, x <= z, z <= y", "log(x) <= log(y)"),
    ],
)
def test_the_order_of_two_powers_is_shown_and_not_only_looked_up(when: str, claim: str) -> None:
    accepted(claim, when)


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x <= y", "exp(x) < exp(y)"),
        ("x <= z, y <= z", "exp(x) <= exp(y)"),
        ("x <= y", "exp(k * x) <= exp(k * y)"),
        ("x > 0, y > 0, x <= y", "log(y) > log(x)"),
    ],
)
def test_an_order_of_powers_that_does_not_follow_is_not_used(when: str, claim: str) -> None:
    assert "does not hold in every case" in refusal(claim, when)


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x <= z, z <= y", "exp(x) < exp(y)"),
        ("2 * x <= 2 * y", "exp(x) < exp(y)"),
        ("x <= y, k >= 0", "exp(k * x) < exp(k * y)"),
        ("x > 0, x <= z, z <= y", "log(x) < log(y)"),
        ("x >= 1", "log(x) > 0"),
        ("k >= 0, t >= 0", "exp(-k * t) < 1"),
    ],
)
def test_an_order_that_may_be_equal_gives_nothing_strict(when: str, claim: str) -> None:
    """Each fails only where two numbers are equal, which a case that is drawn seldom is. So
    it is the proof that has to hold these back, and the second checker that would refuse it."""
    result = check(dedent(HEAD) + program(claim, when), "proofs.totum.py")
    assert not result.ok


# --- A product of more than two, which needs e to a sum that is not in the claim. ---


@pytest.mark.parametrize(
    "claim",
    [
        "exp(x) * exp(y) * exp(-x - y) == 1",
        "exp(2 * x) * exp(-x) * exp(-x) == 1",
        "exp(x + y) * exp(-x) * exp(-y) == 1",
        "exp(3 * x) == exp(x) ** 3",
        "exp(x + y + z) == exp(x) * exp(y) * exp(z)",
    ],
)
def test_a_product_of_three_is_e_to_the_sum_of_the_powers(claim: str) -> None:
    accepted(claim)


@pytest.mark.parametrize(
    "claim",
    [
        "exp(x) * exp(y) * exp(-x - y) == 2",
        "exp(3 * x) == exp(x) ** 2",
        "exp(x) * exp(y) * exp(-x + y) == 1",
        "exp(x + y + z) == exp(x) * exp(y) + exp(z)",
    ],
)
def test_a_product_of_three_is_not_e_to_another_power(claim: str) -> None:
    assert "does not hold in every case" in refusal(claim)


# --- The laws of the log. ---


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x > 0, y > 0", "log(x * y) == log(x) + log(y)"),
        ("x > 0", "log(x ** 2) == 2 * log(x)"),
        ("x > 0, y > 0", "log(x / y) == log(x) - log(y)"),
        ("x > 0", "log(1 / x) == -log(x)"),
        ("x >= 1", "log(x) >= 0"),
        ("x > 1", "log(x) > 0"),
        ("a > 0, b > 0", "log(a / b) + log(b) == log(a)"),
        ("x > 0", "log(exp(x) * x) == x + log(x)"),
        ("x > 0", "exp(2 * log(x)) == x ** 2"),
        ("x > 0, y > 0", "exp(log(x) + log(y)) == x * y"),
    ],
)
def test_the_laws_of_the_log_follow_from_e_to_both_sides(when: str, claim: str) -> None:
    accepted(claim, when)


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x > 0, y > 0", "log(x * y) == log(x) * log(y)"),
        ("x > 0, y > 0", "log(x + y) == log(x) + log(y)"),
        ("x > 0", "log(x ** 2) == log(x) ** 2"),
        ("x > 0", "log(x ** 2) == 3 * log(x)"),
        ("x > 0", "log(x) >= 0"),
        ("x > 0, y > 0", "log(x / y) == log(y) - log(x)"),
    ],
)
def test_a_law_of_the_log_that_is_false_is_refused(when: str, claim: str) -> None:
    assert "does not hold in every case" in refusal(claim, when)


# --- Laws of chemistry that are one of these. ---


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        # Arrhenius: with the same barrier, a reaction is faster where it is hotter.
        ("a > 0, b > 0, k > 0, t > 0, z > t", "k * exp(-a / (b * z)) > k * exp(-a / (b * t))"),
        # Henderson and Hasselbalch: the acid constant in logs, from the law of mass action.
        ("a > 0, b > 0, x > 0, y > 0, k * y == x * a", "log(k) == log(x) + log(a) - log(y)"),
        # What is left of a first-order reaction is never more than there was.
        ("k > 0, t >= 0, a > 0", "a * exp(-k * t) <= a"),
    ],
)
def test_laws_of_chemistry_are_shown_with_no_hint(when: str, claim: str) -> None:
    accepted(claim, when)


@pytest.mark.parametrize(
    ("when", "claim"),
    [
        ("x > 0", "log(x ** 3) == 3 * log(x)"),
        ("x > 0, y > 0, z > 0", "log(x * y * z) == log(x) + log(y) + log(z)"),
        ("x > 0", "log(x.square_root()) == log(x) / 2"),
        ("x > 0, y > 0", "log(x * y ** 2) == log(x) + 2 * log(y)"),
        ("x > 1, y > 1", "log(x * y) > 0"),
        ("x > 0, y > 0, x <= y", "log(x / y) <= 0"),
        ("x > 0, y > 0, x * y == 1", "log(x) == -log(y)"),
        ("x > 0", "exp(-log(x)) == 1 / x"),
        ("x > 0, y > 0", "exp(log(x) - log(y)) == x / y"),
    ],
)
def test_more_logs_and_other_numbers_of_them(when: str, claim: str) -> None:
    accepted(claim, when)


# --- What is written down, and what the second checker makes of a proof that was changed. ---


def steps_of(data: dict[str, Any], *names: str) -> tuple[dict[str, Any], list[list[Any]]]:
    """The statement that has these steps, and its steps."""
    for statement in data["statements"]:
        steps = [step for proof in statement["proofs"] for step in proof]
        if all(any(step[0] == name for step in steps) for name in names):
            return statement, steps
    raise AssertionError(f"no statement has the steps {names}")


def test_the_written_proof_holds_e_to_a_power_against_e_to_the_power_zero() -> None:
    """The file has the atom of e to the power 0, which the claim does not have, the step that
    it is 1, and the step that it is not below e to the other power."""
    data = accepted("exp(-x) <= 1", "x >= 0")
    statement, steps = steps_of(data, "exp_mono")
    zero = statement["atoms"].index({"exp": []})
    other = statement["atoms"].index({"exp": [["-1", [[0, 1]]]]})
    assert ["exp_zero", zero] in steps
    [mono] = [step for step in steps if step[0] == "exp_mono"]
    assert mono[1:3] == [zero, other]


def test_the_order_of_the_powers_is_a_step_of_its_own_in_the_file() -> None:
    """`x + 1 <= y` is what is given, and `y - x > 0` is what the step `exp_mono` needs. The
    file has the second as a sum of the first and the number 1, and the step names that sum."""
    data = accepted("exp(x) < exp(y)", "x + 1 <= y")
    statement, steps = steps_of(data, "exp_mono")
    [mono] = [step for step in steps if step[0] == "exp_mono"]
    order = steps[mono[3]]
    assert order[:2] == ["sum", ">"]
    x, y = (statement["atoms"].index({"name": name}) for name in "xy")
    assert order[2] == [["-1", [[x, 1]]], ["1", [[y, 1]]]]


def test_the_written_law_of_a_log_names_e_to_each_side() -> None:
    """For `log(x^2) == 2 log(x)` the file has e to `2 log(x)`, and the log of that, which the
    claim does not have. The steps are those that the checker had: `exp_add`, `exp_log`,
    `log_exp`, and `log_mono`."""
    data = accepted("log(x ** 2) == 2 * log(x)", "x > 0")
    statement, steps = steps_of(data, "log_mono")
    atoms = statement["atoms"]
    log_x = atoms.index({"log": [["1", [[0, 1]]]]})
    side = atoms.index({"exp": [["2", [[log_x, 1]]]]})
    assert {"log": [["1", [[side, 1]]]]} in atoms
    assert {step[0] for step in steps} >= {"exp_add", "exp_log", "log_exp", "log_mono"}


def problems_after(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems
    return " ".join(problems)


def test_the_checker_refuses_an_order_of_powers_that_is_another_fact() -> None:
    """The step is pointed at what is given, `y - x - 1 >= 0`, which is not the gap `y - x`."""
    data = accepted("exp(x) < exp(y)", "x + 1 <= y")
    _, steps = steps_of(data, "exp_mono")
    [mono] = [step for step in steps if step[0] == "exp_mono"]
    mono[3] = next(index for index, step in enumerate(steps) if step[0] == "given")
    assert "that is shown of other powers" in problems_after(data)


def test_the_checker_refuses_the_order_of_powers_the_other_way_round() -> None:
    data = accepted("exp(x) < exp(y)", "x + 1 <= y")
    _, steps = steps_of(data, "exp_mono")
    [mono] = [step for step in steps if step[0] == "exp_mono"]
    mono[1], mono[2] = mono[2], mono[1]
    assert "that is shown of other powers" in problems_after(data)


def test_the_checker_refuses_an_order_whose_sum_was_changed() -> None:
    """The sum that shows `y - x > 0` is made to say `y - x - 2 > 0`, which does not add up."""
    data = accepted("exp(x) < exp(y)", "x + 1 <= y")
    _, steps = steps_of(data, "exp_mono")
    [mono] = [step for step in steps if step[0] == "exp_mono"]
    steps[mono[3]][2].insert(0, ["-2", []])
    problems_after(data)


def test_the_checker_refuses_one_in_place_of_e_to_another_power() -> None:
    """With e to the power 0 changed to e to the power `x`, the step that it is 1 has no hold."""
    data = accepted("exp(-x) <= 1", "x >= 0")
    statement, _ = steps_of(data, "exp_mono")
    statement["atoms"][statement["atoms"].index({"exp": []})] = {"exp": [["1", [[0, 1]]]]}
    assert "the power is not zero" in problems_after(data)


def test_the_checker_refuses_a_law_of_logs_for_another_number() -> None:
    """`log(x^2)` is changed to `log(x^3)`. Then e to `2 log(x)` is not what it is the log of."""
    data = accepted("log(x ** 2) == 2 * log(x)", "x > 0")
    statement, _ = steps_of(data, "log_mono")
    atoms = statement["atoms"]
    atoms[atoms.index({"log": [["1", [[0, 2]]]]})] = {"log": [["1", [[0, 3]]]]}
    problems_after(data)


def test_the_checker_refuses_e_to_another_side() -> None:
    """e to `2 log(x)` is changed to e to `3 log(x)`. The log of that is `3 log(x)`, so the sum
    that has it as `2 log(x)` does not add up."""
    data = accepted("log(x ** 2) == 2 * log(x)", "x > 0")
    statement, _ = steps_of(data, "log_mono")
    atoms = statement["atoms"]
    log_x = atoms.index({"log": [["1", [[0, 1]]]]})
    atoms[atoms.index({"exp": [["2", [[log_x, 1]]]]})] = {"exp": [["3", [[log_x, 1]]]]}
    assert "the parts do not add up to the goal" in problems_after(data)


def test_the_checker_refuses_the_log_of_a_name_in_place_of_the_log_of_e_to_a_power() -> None:
    """The log of e to a side has a value as e to any power is above zero. With `x - 1` in its
    place, nothing shows that it has one."""
    data = accepted("log(x) >= 0", "x >= 1")
    statement, _ = steps_of(data, "log_mono")
    atoms = statement["atoms"]
    zero = atoms.index({"exp": []})
    atoms[atoms.index({"log": [["1", [[zero, 1]]]]})] = {"log": [["-1", []], ["1", [[0, 1]]]]}
    problems_after(data)


# --- Many of them, true and false. ---


def test_random_products_of_e_are_shown_only_where_the_powers_add_up() -> None:
    """Thirty products of e to three powers, each a random formula in `x` and `y`. Where the
    third is the opposite of the sum of the other two, the product is 1, and the checker agrees.
    With something more in the third, it is not 1."""
    draw = random.Random(52)
    shown = refused = 0
    for _ in range(30):
        a, b, c, d = (draw.randint(-2, 2) for _ in range(4))
        first, second = f"({a} * x + {b} * y)", f"({c} * x + {d} * y)"
        more = draw.choice(["0", "0", "1", "x", "-y / 2"])
        third = f"(-{first} - {second} + {more})"
        if not (a or b) or not (c or d) or not (a + c or b + d):
            continue  # One of the three is e to the power 0, which is the number 1.
        claim = f"exp({first}) * exp({second}) * exp({third}) == 1"
        if more == "0":
            accepted(claim)
            shown += 1
        else:
            assert not math.isclose(math.exp(eval(more, {"x": 1.0, "y": 1.0})), 1.0)
            assert "does not hold in every case: it fails for" in refusal(claim)
            refused += 1
    assert shown > 5
    assert refused > 5


def test_random_laws_of_logs_are_shown_only_with_the_right_numbers() -> None:
    """Twenty-four logs of `x^i y^j`. Each is `i log(x) + j log(y)`, and the checker agrees. With
    another number of one of the logs it is refused, with a case in which it fails."""
    draw = random.Random(53)
    shown = refused = 0
    for _ in range(24):
        i, j = draw.randint(1, 3), draw.randint(0, 2)
        wrong = draw.choice([0, 0, 1, -1])
        product = f"x ** {i}" + (f" * y ** {j}" if j else "")
        claim = f"log({product}) == {i + wrong} * log(x) + {j} * log(y)"
        if not wrong:
            accepted(claim, "x > 0, y > 0")
            shown += 1
        else:
            assert "does not hold in every case: it fails for" in refusal(claim, "x > 0, y > 0")
            refused += 1
    assert shown > 5
    assert refused > 5


def test_random_orders_of_powers_are_used_only_where_they_follow() -> None:
    """Thirty pairs of powers `p x` and `p y + c`, with `x <= y` given. e to the first is not
    above e to the second where `p >= 0` and `c >= 0`. Elsewhere the claim is false, and is
    refused with a case in which it fails."""
    draw = random.Random(54)
    shown = refused = 0
    for _ in range(30):
        p, c = draw.randint(-2, 3), Fraction(draw.randint(-2, 3), 2)
        claim = f"exp({p} * x) <= exp({p} * y + {c})"
        if p >= 0 and c >= 0:
            if p or c:
                accepted(claim, "x <= y")
                shown += 1
        else:
            assert "does not hold in every case: it fails for" in refusal(claim, "x <= y")
            refused += 1
    assert shown > 5
    assert refused > 5


# --- How the names are made. ---


def top(formula: object) -> dict[Any, Fraction]:
    """The polynomial of a formula with no division left in it."""
    assert isinstance(formula, prover.Unknown)
    assert not formula.below
    return dict(formula.top)


def test_no_name_is_made_for_a_claim_that_is_shown_without_one() -> None:
    """The names are made only after a search found nothing. A claim that was shown before is
    shown as before, and leaves no name behind."""
    x, y = unknown("x"), unknown("y")
    claims = [exp(x + y) == exp(x) * exp(y), exp(x) >= 1 + x, exp(x) > 0]
    with given(x > y):
        claims.append(exp(x) > exp(y))
        before = len(prover._names)
        for claim in claims:
            assert show(claim)
        assert len(prover._names) == before


def test_the_sides_of_a_goal_that_has_a_log_alone_in_a_term() -> None:
    x, y = unknown("x", above=0), unknown("y", above=0)
    goal = top(log(x * y) - log(x) - log(y) / 2)
    up, down = prover._sides(goal)
    # The goal is doubled, so that each log has a whole number.
    assert up == top(2 * log(x * y))
    assert down == top(2 * log(x) + log(y))
    logs, rest = prover._in_logs(down)
    assert [name.text for name in logs] == ["log(x)", "log(x)", "log(y)"]
    assert rest == {}
    # What is not a log alone is the rest, and goes into one power.
    logs, rest = prover._in_logs(top(log(x) + x * log(y) + 3))
    assert [name.text for name in logs] == ["log(x)"]
    assert rest == top(x * log(y) + 3)
    # With no log alone there are no sides, and with too many logs none either.
    assert prover._sides(top(exp(x) - x * log(y))) == []
    assert prover._sides(top(7 * log(x) - log(y))) == []


def test_the_names_that_help_are_few_and_none_without_e_or_log() -> None:
    x, y = unknown("x", above=0), unknown("y", above=0)
    plain = top(x * y - 1)
    assert prover._names_that_help(prover._all_names_in(plain), plain, []) == []
    goal = top(log(x * y) - log(x) - log(y))
    made = prover._names_that_help(prover._all_names_in(goal), goal, [])
    assert sorted(name.text for name in made) == [
        "exp(0)",
        "exp(log(x y))",
        "exp(log(x) + log(y))",
        "exp(log(x))",
        "exp(log(y))",
        "log(exp(log(x) + log(y)))",
    ]
    # Many products make many sums, and no more names are made than the most that is set.
    powers = [exp(unknown(f"u{n}")) for n in range(9)]
    many = top(sum((a * b for a, b in itertools.combinations(powers, 2)), start=powers[0]))
    made = prover._names_that_help(prover._all_names_in(many), many, [])
    assert len(made) == prover._HELPERS


def test_cases_for_an_order_are_drawn_where_the_names_are_known_to_be() -> None:
    """Three names that are given above zero are all drawn so once in 27 tries, and a claim
    that two products are equal is met by few of those. With the sign of each, most tries do."""
    x, y, a, k = (unknown(name) for name in "xyak")
    with given(
        x > 0, y > 0, a > 0, k > 0, k * y == x * a, example=[x == 2, y == 3, a == 6, k == 4]
    ):
        names = prover._all_names_in(top(x + y + a + k))
        known = prover._with_signs(prover._known(top(x + y + a + k)))
        cases = prover._cases_for_orders(names, known)
        assert len(cases) == prover._ORDER_CASES
        for case in cases:
            assert all(value > 0 for value in case.values())
        assert len(list(itertools.islice(prover._cases(prover._now.given, 400), 12))) < 12
        # A case is tried before a search: these two are in no order, and nothing is looked for.
        gap = top(x - y)
        assert prover._order(gap, known, cases) == []
        assert prover._order(gap, known, []) == []
        # What is given is equal both ways, and each way is shown.
        for way in (k * y - x * a, x * a - k * y):
            [fact] = prover._order(top(way), known, cases)
            assert not fact.strict


def test_a_gap_that_is_below_zero_in_a_case_is_not_searched_for(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A search that finds nothing is the slowest, so the cases come first. Here the search is
    taken away: the answer for a gap that fails in a case does not need it."""
    x, y = unknown("x"), unknown("y")
    with given(x > 0, y > 0):
        names = prover._all_names_in(top(x + y))
        known = prover._with_signs(prover._known(top(x + y)))
        cases = prover._cases_for_orders(names, known)
        in_no_order = [top(x - y), top(log(x) + log(y))]
        above_zero = top(x + y)

        def no_search(*_: object, **__: object) -> None:
            raise AssertionError("a search was made")

        monkeypatch.setattr(prover_search, "_searched", no_search)
        for gap in in_no_order:
            assert prover._order(gap, known, cases) == []
        with pytest.raises(AssertionError, match="a search was made"):
            prover._order(above_zero, known, cases)


def test_only_the_log_of_e_to_a_power_is_written_as_that_power() -> None:
    """`log(e^p)` is `p`. No other log is a power: not `log(x)`, and not the log of twice e to a
    power or of its square. So the order of two logs of names is left as it is."""
    x, y = unknown("x", above=0), unknown("y", above=0)

    def name_of(formula: object) -> Any:
        [(monomial, _)] = top(formula).items()
        return prover._names[monomial[0][0]]

    assert prover._is_log_of_e(name_of(log(exp(x))))
    assert not prover._is_log_of_e(name_of(log(x)))
    assert not prover._is_log_of_e(name_of(log(2 * exp(x))))
    assert not prover._is_log_of_e(name_of(log(exp(x) ** 2)))
    assert not prover._is_log_of_e(name_of(log(exp(x) + 1)))
    with given(y > x):
        known = prover._known(top(log(y) - log(x)), helped=True)
        orders = [fact for fact in known if getattr(fact.why, "says", "") == "log mono"]
        [above] = [fact for fact in orders if fact.of == top(log(y) - log(x))]
        assert above.strict
        assert prover._as_powers(above, name_of(log(y)), name_of(log(x))) == []
        # Nothing that is known says that a log of a name is zero, or that nothing is above zero.
        assert all(fact.of for fact in known)
        assert top(log(x)) not in [fact.of for fact in known]
    # With the log of e to a power on one side, the power is written for it.
    side = name_of(log(exp(x + y)))
    with given(exp(x + y) >= y, y > 0):
        known = prover._known(top(log(exp(x + y)) - log(y)), helped=True)
        said = [fact.of for fact in known]
        assert top(x + y - log(y)) in said
        assert prover._is_log_of_e(side)


def test_e_to_a_sum_of_logs_is_offered_as_the_product_with_its_proof() -> None:
    """`e^(log x + log y)` is `x y`, and `e^(2 log(sqrt x))` is `x`: each as two facts, one for
    each way, that the prover has added up from the steps of the checker."""
    x, y = unknown("x", above=0), unknown("y", above=0)

    def said_of(power: object, product: object) -> None:
        whole = prover._e_to(top(power))
        gap = add({((whole.number, 1),): Fraction(1)}, top(product), -1)
        facts = prover._e_to_logs(whole)
        assert [fact.of for fact in facts] == [gap, add({}, gap, -1)]
        assert all(isinstance(fact.why, prover.Sum) and not fact.strict for fact in facts)

    said_of(log(x) + log(y), x * y)
    said_of(2 * log(x) + log(y), x * x * y)
    said_of(2 * log(x.square_root()), x)
    # What is not a log alone stays e to a power: e^(log x + y) is x e^y.
    said_of(log(x) + y, x * exp(y))
    # One log alone is the step `exp_log` itself, and a power with no log has nothing to say.
    assert prover._e_to_logs(prover._e_to(top(log(x)))) == []
    assert prover._e_to_logs(prover._e_to(top(x + y))) == []
    assert prover._e_to_logs(prover._e_to(top(-log(x) - log(y)))) == []


def test_the_first_case_is_the_one_that_was_found_before() -> None:
    x, y = unknown("x"), unknown("y")
    with given(x > y, y > 2):
        first = prover._a_case(prover._now.given)
        assert first == next(prover._cases(prover._now.given, 400))
        assert first is not None


def test_a_claim_that_no_name_helps_is_still_left_open() -> None:
    """The log of a number is not below one less one over the number. That is true, and it
    needs e to the opposite of the log, which is not made."""
    x = unknown("x")
    with given(x > 0), pytest.raises(ChemError, match="It may still be true"):
        show(log(x) >= 1 - 1 / x)
