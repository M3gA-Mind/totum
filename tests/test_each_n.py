"""`for_each_n`: what holds for each n in a row, and one n that is large enough."""

import json
import random
from fractions import Fraction
from itertools import product
from textwrap import dedent
from typing import Any

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

HEAD = """
from totum import *
G, c = unknown("G"), unknown("c")
N = unknown("2^n", above=0)
"""

# G N <= c for each N in the row 1, 2, 4, ...: then G is not above 0.
SMALL = """
@theorem
def what_is_below_each_margin_is_not_above_zero():
    if G > 0:
        return for_each_n(N, G <= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])
    return show(G <= 0)
"""


def theorem(body: str) -> Any:
    """The result of checking a program that begins with the usual names."""
    return check(dedent(HEAD) + dedent(body), "each_n.totum.py")


def problem(body: str) -> str:
    """Why a program is refused."""
    result = theorem(body)
    assert not result.ok, "it was accepted"
    return str(result.problems[0].message)


def written(body: str = SMALL) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = theorem(body)
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def the_statement(data: dict[str, Any]) -> dict[str, Any]:
    [one] = [s for s in data["statements"] if s["rule"] == "each_n"]
    found: dict[str, Any] = one
    return found


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def test_something_below_each_margin_is_not_above_zero() -> None:
    assert theorem(SMALL).ok


def test_the_checker_accepts_what_the_prover_wrote() -> None:
    assert not certificates.check(written()).problems


def test_the_checker_says_what_it_checked_in_words() -> None:
    shown = [lines for _, many in certificates.check(written()).theorems for lines in many]
    [lines] = [one for one in shown if any("grows" in line for line in one)]
    assert "for each n: - c + G * 2^n <= 0" in " ".join(lines).replace("-c", "- c") or any(
        line.startswith("for each n:") for line in lines
    )
    assert any("2^n grows past every number" in line for line in lines)


def test_two_things_that_settle_are_joined_at_a_later_moment() -> None:
    """ "A from some moment on, and B too": `joined` waits for both, so it needs no new word."""
    assert theorem(
        """
x, y = unknown("x"), unknown("y")
w1, w2 = unknown("w1"), unknown("w2")
e1, e2 = unknown("e1", above=0), unknown("e2", above=0)

@theorem
def x_settles():
    return settles(x, [(x, -x)], at=w1, within=e1, never_below=0, throughout=[x >= 0])

@theorem
def y_settles():
    return settles(y, [(y, -y)], at=w2, within=e2, never_below=0, throughout=[y >= 0])

@theorem
def both_at_one_moment():
    return joined(
        [x_settles, y_settles],
        [(x, -x), (y, -y)],
        throughout=[x >= 0, y >= 0],
        once=[x + y < w1 + w2 + e1 + e2],
        always=[x < w1 + e1, y < w2 + e2],
    )
"""
    ).ok


def test_the_later_of_two_moments_is_not_taken_in_the_wrong_order() -> None:
    """What is true only from the later moment on is not true from the earlier one."""
    text = problem(
        """
x, y = unknown("x"), unknown("y")
w1, w2 = unknown("w1"), unknown("w2")
e1, e2 = unknown("e1", above=0), unknown("e2", above=0)

@theorem
def x_settles():
    return settles(x, [(x, -x)], at=w1, within=e1, never_below=0, throughout=[x >= 0])

@theorem
def y_settles():
    return settles(y, [(y, -y)], at=w2, within=e2, never_below=0, throughout=[y >= 0])

@theorem
def too_early():
    return joined(
        [x_settles],
        [(x, -x), (y, -y)],
        throughout=[x >= 0, y >= 0],
        once=[y < w2 + e2],
    )
"""
    )
    assert "w2" in text


# --- What the prover refuses. ---


def test_refuses_a_claim_that_does_not_follow() -> None:
    """G N >= c for each N says nothing against c above 0, as G may be large."""
    text = problem(
        """
@theorem
def it():
    if G > 0:
        return for_each_n(N, c >= 1, each=[G * N >= c], large=[G * N - 2 * c >= 0])
    return True
"""
    )
    assert "does not hold in every case" in text


def test_refuses_a_row_without_a_sign_for_what_multiplies_n() -> None:
    """With G of any sign, there may be no n that makes G N large: for G = -1 there is none."""
    text = problem(
        """
@theorem
def it():
    return for_each_n(N, c >= 1, each=[G * N <= c], large=[G * N - 2 * c >= 0])
"""
    )
    assert "what multiplies" in text


def test_refuses_a_large_claim_that_is_not_of_the_first_degree_in_n() -> None:
    text = problem(
        """
@theorem
def it():
    return for_each_n(N, G <= 0, each=[G * N <= c], large=[N * N - c >= 0])
"""
    )
    assert "first degree" in text


def test_refuses_a_large_claim_that_is_an_equation() -> None:
    text = problem(
        """
@theorem
def it():
    return for_each_n(N, G <= 0, each=[G * N <= c], large=[N - c == 0])
"""
    )
    assert "`large` takes" in text


def test_refuses_a_large_claim_that_falls_as_n_grows() -> None:
    """N <= c is true for small N, and is no help for a large one."""
    text = problem(
        """
@theorem
def it():
    return for_each_n(N, G <= 0, each=[G * N <= c], large=[N - c <= 0])
"""
    )
    assert "has to be given above 0" in text


def test_refuses_a_large_claim_about_a_number_that_changes_with_n() -> None:
    """If the number to pass changes with n, it can grow as fast as n does."""
    text = problem(
        """
K = unknown("K")
@theorem
def it():
    return for_each_n(N, c >= 1, each=[K >= N, K <= c], large=[N - K >= 0], varying=[K])
"""
    )
    assert "changes with n" in text


def test_refuses_what_is_given_about_a_number_that_changes_with_n() -> None:
    text = problem(
        """
@theorem
def it():
    with given(N > 1):
        return for_each_n(N, G <= 0, each=[G * N <= c], large=[N - c >= 0])
"""
    )
    assert "changes with n" in text


def test_refuses_a_claim_about_a_number_that_changes_with_n() -> None:
    text = problem(
        """
@theorem
def it():
    with given(G > 0):
        return for_each_n(N, N >= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])
"""
    )
    assert "changes with n" in text


def test_refuses_a_row_that_cannot_be_met_by_any_n() -> None:
    text = problem(
        """
@theorem
def it():
    with given(G > 0):
        return for_each_n(N, G <= 0, each=[N < 0], large=[G * N - c >= 0])
"""
    )
    assert "no case was found" in text


def test_refuses_to_take_a_count_that_is_not_one_unknown() -> None:
    text = problem(
        """
@theorem
def it():
    with given(G > 0):
        return for_each_n(N + 1, G <= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])
"""
    )
    assert "single unknown" in text


def test_refuses_a_count_with_a_unit() -> None:
    text = problem(
        """
M = unknown("M", "m", above=0)
@theorem
def it():
    with given(G > 0):
        return for_each_n(M, G <= 0, each=[M >= quantity("0 m")], large=[M - quantity("1 m") >= 0])
"""
    )
    assert "without a unit" in text


def test_refuses_to_say_nothing_of_each_n_or_of_largeness() -> None:
    assert "each" in problem(
        "@theorem\ndef it():\n    return for_each_n(N, G <= 0, each=[], large=[N >= 1])\n"
    )
    assert "large" in problem(
        "@theorem\ndef it():\n    return for_each_n(N, G <= 0, each=[N >= 1], large=[])\n"
    )


def test_show_requires_the_givens_of_an_each_n_statement() -> None:
    text = problem(
        """
@theorem
def once():
    with given(G > 0):
        return for_each_n(N, G <= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])

@theorem
def after():
    return show(G <= 0, using=[once])
"""
    )
    assert "cannot show 'G > 0' here, and it was given" in text


# --- What the checker refuses, in a file that was broken on purpose. ---


def test_refuses_a_proof_without_a_sign_for_what_multiplies_n() -> None:
    data = written()
    s = the_statement(data)
    s["given"] = [claim for claim in s["given"] if claim[0] != ">"]
    s["witness"] = []
    s["construction"] = [record for record in s["construction"] if record[0] != "given"]
    assert "a number that grows needs" in why(data)


def test_refuses_a_sign_that_may_be_zero() -> None:
    data = written()
    s = the_statement(data)
    s["given"] = [[">=" if kind == ">" else kind, of] for kind, of in s["given"]]
    assert "a number that grows needs" in why(data)


def test_refuses_a_large_claim_of_the_second_degree() -> None:
    data = written()
    s = the_statement(data)
    n = s["grows"]
    s["large"] = [[">=", [["1", [[n, 2]]]]]]
    assert "first degree" in why(data)


def test_refuses_a_checked_large_claim_that_is_an_equation() -> None:
    data = written()
    s = the_statement(data)
    s["large"] = [["==", of] for _, of in s["large"]]
    assert "`large` takes" in why(data)


def test_refuses_a_row_that_does_not_name_its_growing_number() -> None:
    data = written()
    s = the_statement(data)
    s["grows"] = (s["grows"] + 1) % len(s["atoms"])
    assert why(data)


def test_refuses_a_claim_about_what_changes_with_n() -> None:
    data = written()
    s = the_statement(data)
    s["varies"] = sorted({*s["varies"], *range(len(s["atoms"]))})
    assert "changes with n" in why(data)


def test_refuses_a_proof_that_takes_a_large_claim_that_is_not_listed() -> None:
    data = written()
    the_statement(data)["large"] = []
    assert "a proof assumes what it may not" in why(data)


def test_refuses_a_proof_that_takes_what_holds_for_each_n_but_is_not_listed() -> None:
    data = written()
    the_statement(data)["each"] = []
    assert "a proof assumes what it may not" in why(data)


def test_refuses_a_proof_with_a_step_dropped() -> None:
    data = written()
    proofs = the_statement(data)["proofs"]
    proofs[0] = [*proofs[0][:-2], proofs[0][-1]]  # The step that finds the contradiction.
    assert why(data)


def test_refuses_a_claim_with_no_proof() -> None:
    data = written()
    the_statement(data)["proofs"] = []
    assert "each claim needs a proof" in why(data)


def test_refuses_a_row_that_is_said_to_be_a_motion() -> None:
    data = written()
    s = the_statement(data)
    s["rates"] = [[s["grows"], [["1", []]]]]
    assert "not about a motion" in why(data)


def test_refuses_each_and_large_in_any_other_rule() -> None:
    data = written()
    the_statement(data)["rule"] = "numbers"
    assert "only a proof for each n" in why(data)


def test_refuses_a_growing_number_with_no_unknown_at_that_place() -> None:
    data = written()
    the_statement(data)["grows"] = 999
    assert why(data)


def test_the_checker_requires_the_premises_of_an_each_n_application() -> None:
    data = written()
    first = the_statement(data)
    number = data["statements"].index(first)
    data["statements"].append(
        {
            "rule": "numbers",
            "atoms": first["atoms"],
            "given": [],
            "always": first["always"],
            "proofs": [[["use", number, 0, [None] * len(first["atoms"]), [], []]]],
        }
    )
    data["theorems"].append({"name": "later", "file": "", "shows": [len(data["statements"]) - 1]})
    assert "each claim that is needed has to be shown" in why(data)


# --- Random attacks: no claim that fails for some row may be shown. ---


_RELATIONS = {"<=": lambda x: x <= 0, ">=": lambda x: x >= 0}


def _form(rng: random.Random) -> tuple[tuple[int, int, int], tuple[int, int, int], str]:
    """(a G + b c + d) N + (e G + f c + g) rel 0, as the numbers and the relation."""
    one = tuple(rng.randint(-2, 2) for _ in range(3))
    two = tuple(rng.randint(-2, 2) for _ in range(3))
    return one, two, rng.choice(list(_RELATIONS))  # type: ignore[return-value]


def _text(one: tuple[int, int, int], two: tuple[int, int, int], relation: str) -> str:
    (a, b, d), (e, f, g) = one, two
    return f"(({a}) * G + ({b}) * c + ({d})) * N + (({e}) * G + ({f}) * c + ({g})) {relation} 0"


def _holds(form: tuple[Any, ...], g: Fraction, c: Fraction, n: int) -> bool:
    (a, b, d), (e, f, h), relation = form
    return bool(_RELATIONS[relation]((a * g + b * c + d) * 2**n + (e * g + f * c + h)))


_CLAIMS = {
    "G <= 0": lambda g, c: g <= 0,
    "c <= 0": lambda g, c: c <= 0,
    "c >= 0": lambda g, c: c >= 0,
    "G >= 1": lambda g, c: g >= 1,
    "G + c <= 0": lambda g, c: g + c <= 0,
    "c <= G": lambda g, c: c <= g,
}


def _attack(seed: int) -> tuple[bool, bool]:
    """Whether the claim was shown, and whether some row makes it false."""
    rng = random.Random(seed)
    forms = [_form(rng) for _ in range(rng.randint(1, 2))]
    claim = rng.choice(list(_CLAIMS))
    positive = rng.choice([True, False])
    big = rng.randint(1, 3)
    large = f"G * N - {big} * c >= 0"
    program = f"""
@theorem
def it():
    with given({"G > 0" if positive else "G > -100"}):
        return for_each_n(
            N, {claim}, each=[{", ".join(_text(*one) for one in forms)}], large=[{large}]
        )
"""
    shown = theorem(program).ok
    values = [Fraction(k, 2) for k in range(-8, 9)]
    counter = any(
        (g > 0 if positive else g > -100)
        and all(_holds(form, g, c, n) for form in forms for n in range(70))
        and not _CLAIMS[claim](g, c)
        for g, c in product(values, values)
    )
    return shown, counter


def test_no_claim_that_fails_for_some_row_is_shown() -> None:
    shown = refused = 0
    for seed in range(40):
        was_shown, false = _attack(seed)
        assert not (was_shown and false), f"seed {seed} showed a claim that fails for a row"
        shown += was_shown
        refused += not was_shown
    assert shown + refused == 40
    assert refused >= 20


def test_joined_requires_the_givens_of_an_each_n_statement() -> None:
    text = problem(
        """
x = unknown("x")

@theorem
def once():
    with given(G > 0):
        return for_each_n(N, G <= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])

@theorem
def after():
    return joined([once], [(x, 1)], always=[G <= 0])
"""
    )
    assert "cannot show 'G > 0' here, and it was given" in text
