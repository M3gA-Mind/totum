"""e to a power in a definite integral.

An integral of e to a power has its value at once, as e has a value and a rate at every number.
These tests hold what is shown and checked again, what stays refused, and proof files that were
changed by hand.
"""

import json
from copy import deepcopy
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.checker import check
from totum.witness import Book

HEAD = """
from totum import *
x, a, b, k = unknown("x"), unknown("a"), unknown("b"), unknown("k")
"""


def results(body: str) -> Any:
    return check(dedent(HEAD) + dedent(body), "exp_log_integrals.chem.py")


def written(body: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = results(body)
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def accepted(body: str) -> dict[str, Any]:
    """The prover shows it, writes it down, and the second checker accepts the file."""
    data = written(body)
    problems = certificates.check(data).problems
    assert not problems, problems
    return data


def refusal(body: str) -> str:
    """What the prover says of a program that it does not take."""
    result = results(body)
    assert not result.ok, "it was shown"
    return str(result.problems[0].message)


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return str(problems[0])


def atoms_of(data: dict[str, Any]) -> list[dict[str, Any]]:
    """The atoms of the last statement of a file, which is the one that a test is about."""
    found: list[dict[str, Any]] = data["statements"][-1]["atoms"]
    return found


def the_integral(data: dict[str, Any]) -> tuple[int, dict[str, Any]]:
    """The one integral of a file: its number among the atoms, and what is written of it."""
    [(number, one)] = [(n, one) for n, one in enumerate(atoms_of(data)) if "integral" in one]
    found: dict[str, Any] = one["integral"]
    return number, found


def the_atom(data: dict[str, Any], kind: str, of: Any) -> int:
    """The number of the atom of this kind and of this formula."""
    [number] = [n for n, one in enumerate(atoms_of(data)) if one.get(kind) == of]
    return number


def unknown_named(data: dict[str, Any], name: str) -> int:
    return the_atom(data, "name", name)


E_TO_THE_MINUS_X = """
    @theorem
    def it():
        return show(integral(-exp(-x), [(x, 1)], by=x, start=0, end=b) == 1 - exp(-b))
    """


# --- e to a power: a value with no condition. ---


def test_the_integral_of_e_to_the_minus_x_needs_nothing_given() -> None:
    accepted(E_TO_THE_MINUS_X)


def test_an_integral_of_e_with_its_ends_turned_has_the_other_sign() -> None:
    accepted("""
        @theorem
        def it():
            return show(integral(-exp(-x), [(x, 1)], by=x, start=b, end=0) == exp(-b) - 1)
        """)


def test_what_has_decayed_by_a_time_at_any_rate() -> None:
    """The integral of `k e^(-k x)` from 0 to `b`, with `k` fixed along it."""
    accepted("""
        @theorem
        def it():
            return show(integral(-exp(-k * x), [(x, 1)], by=x, start=0, end=b) == 1 - exp(-k * b))
        """)


def test_an_integral_of_e_between_two_unknown_ends() -> None:
    accepted("""
        @theorem
        def it():
            return show(integral(exp(x), [(x, 1)], by=x, start=a, end=b) == exp(b) - exp(a))
        """)


def test_e_to_e_is_taken_and_made_again_at_both_ends() -> None:
    accepted("""
        @theorem
        def it():
            area = integral(exp(exp(x)), [(x, 1)], by=x, start=a, end=b)
            return show(area == exp(exp(b)) - exp(exp(a)))
        """)


def test_e_to_a_fixed_power_is_a_number_along_the_integral() -> None:
    accepted("""
        @theorem
        def it():
            area = integral(exp(k) * x**2 / 2, [(x, 1)], by=x, start=0, end=b)
            return show(area == exp(k) * b**2 / 2)
        """)


def test_an_integral_of_e_over_no_distance_is_zero() -> None:
    """The e at each end is written though the two cancel, as the second checker makes both."""
    accepted("""
        @theorem
        def it():
            return show(integral(-exp(-x), [(x, 1)], by=x, start=a, end=a) == 0)
        """)


def test_an_integral_of_e_moves_with_its_end() -> None:
    """Its value holds for every end, so in a motion it changes as its value does."""
    accepted("""
        @theorem
        def it():
            area = integral(-exp(-x), [(x, 1)], by=x, start=0, end=b)
            return show(change(area, [(b, 1)]) == exp(-b))
        """)


def test_an_integral_of_e_has_a_number_for_an_assertion() -> None:
    result = results("""
        assert integral(-exp(-x), [(x, 1)], by=x, start=0, end=0) == 0
        """)
    assert result.ok, result.problems


def test_a_wrong_value_of_an_integral_of_e_is_not_shown() -> None:
    assert "exp" in refusal("""
        @theorem
        def it():
            return show(integral(-exp(-x), [(x, 1)], by=x, start=0, end=b) == 1 + exp(-b))
        """)


def test_an_integral_of_e_has_only_the_rate_of_its_parameter() -> None:
    assert "exactly one rate" in refusal("""
        area = integral(-exp(-x), [(x, 1), (k, 0)], by=x, start=0, end=b)
        """)


@pytest.mark.parametrize(
    ("call", "message"),
    [
        (
            "integral(x**2 / 2, [(x, 1)], by=x, start=0, end=exp(k))",
            "the start and end of an integral have to be polynomials in unknowns",
        ),
        (
            "integral(-exp(-x) * (sin(x) + cos(x)) / 2, [(x, 1)], by=x, start=0, end=b)",
            "a wave integral antiderivative has to be a polynomial in unknowns and sin(t), cos(t)",
        ),
        (
            "by_parts(x, exp(-x), [(x, 1)], by=x, start=0, end=b)",
            "u and v are polynomials in unknowns, sin(t), and cos(t) of the parameter",
        ),
    ],
)
def test_what_an_integral_of_e_still_does_not_take(call: str, message: str) -> None:
    assert message in refusal(f"area = {call}")


def test_the_second_checker_refuses_another_integrand_for_e() -> None:
    data = accepted(E_TO_THE_MINUS_X)
    _, one = the_integral(data)
    one["of"] = [["2", powers] for _, powers in one["of"]]
    assert "the antiderivative does not change at the integrand" in why(data)


def test_the_second_checker_refuses_another_antiderivative_for_e() -> None:
    data = accepted(E_TO_THE_MINUS_X)
    _, one = the_integral(data)
    one["antiderivative"] = [["1", powers] for _, powers in one["antiderivative"]]
    assert "the antiderivative does not change at the integrand" in why(data)


def test_the_second_checker_refuses_e_of_another_power_at_the_end() -> None:
    """The e at the end has to be the atom of that very power, and not one that looks like it."""
    data = accepted(E_TO_THE_MINUS_X)
    end = unknown_named(data, "b")
    at_end = the_atom(data, "exp", [["-1", [[end, 1]]]])
    atoms_of(data)[at_end]["exp"] = [["1", [[end, 1]]]]
    assert "an atom at an end is not in the list of atoms" in why(data)


def test_the_second_checker_refuses_a_second_rate_beside_e() -> None:
    data = accepted("""
        @theorem
        def it():
            return show(integral(-exp(-k * x), [(x, 1)], by=x, start=0, end=b) == 1 - exp(-k * b))
        """)
    _, one = the_integral(data)
    one["rates"].append([unknown_named(data, "k"), [["1", []]]])
    assert "has exactly the rate of its parameter" in why(data)


def test_the_second_checker_refuses_an_end_that_is_e_to_a_power() -> None:
    data = accepted(E_TO_THE_MINUS_X)
    end = unknown_named(data, "b")
    at_end = the_atom(data, "exp", [["-1", [[end, 1]]]])
    _, one = the_integral(data)
    one["at_to"] = [[one["by"], [["1", [[at_end, 1]]]]]]
    assert "the ends of an integral are polynomials in unknowns" in why(data)


def test_a_changed_end_gives_another_value_and_not_the_old_one() -> None:
    """With the start moved from 0 to `b`, the value is zero, so the old claim is not shown."""
    data = accepted(E_TO_THE_MINUS_X)
    end = unknown_named(data, "b")
    _, one = the_integral(data)
    one["at_from"] = [[one["by"], [["1", [[end, 1]]]]]]
    assert why(deepcopy(data))
