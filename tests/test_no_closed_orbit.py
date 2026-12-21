"""`no_closed_orbit`: what the prover refuses, and what the second checker refuses to take."""

import copy
import json
from textwrap import dedent
from typing import Any

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

HEAD = """
from totum import *
x, y = unknown("x"), unknown("y")
drag, push = unknown("drag", above=0), unknown("push", above=0)
"""


def run(body: str) -> Any:
    return check(dedent(HEAD) + dedent(body), "orbits.totum.py")


def refused(body: str) -> str:
    result = run(body)
    assert not result.ok
    return " ".join(str(problem) for problem in result.problems)


def written(body: str = "") -> dict[str, Any]:
    """The proofs of a damped spring, as another program would read them from a file."""
    result = run(
        body
        or """
        @theorem
        def it():
            return no_closed_orbit([(x, y), (y, -x - drag * y)])
        """
    )
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def test_a_divergence_below_zero_everywhere_leaves_no_closed_orbit() -> None:
    data = written()
    assert [s["rule"] for s in data["statements"]] == ["no_closed_orbit"]
    checked = certificates.check(data)
    assert not checked.problems
    [(_, [lines])] = checked.theorems
    assert "both rates are weighed by 1" in lines
    assert any(line.startswith("so, no path closes in the region, as") for line in lines)


def test_lotka_volterra_with_crowding_has_no_closed_orbit() -> None:
    source = """
    @theorem
    def crowded_prey_and_predators():
        library = use("bendixson_dulac")
        prey, predator = unknown("prey", above=0), unknown("predator", above=0)
        rates = library.prey_and_predators(push, prey, predator, x, y)
        with given(x > 0, y > 0):
            weight = 1 / (x * y)
            proof = show(library.divergence(rates, weight) == -prey / y - predator / x)
        return proof and no_closed_orbit(rates, weight, where=[x > 0, y > 0])
    """
    result = run(source)
    assert result.ok, result.problems
    book = Book()
    assert book.add(result.theorems[0])
    checked = certificates.check(book.data())
    assert not checked.problems
    assert checked.theorems


def test_a_divergence_of_zero_is_refused_with_a_place_where_it_is_not_above_zero() -> None:
    message = refused(
        """
        @theorem
        def it():
            return no_closed_orbit([(x, y), (y, -x)])
        """
    )
    assert "is not above zero everywhere in the region" in message


def test_a_divergence_that_changes_sign_is_refused_in_a_region_that_holds_both_signs() -> None:
    message = refused(
        """
        @theorem
        def it():
            return no_closed_orbit([(x, y), (y, -x + push * (1 - x**2) * y)], where=[x < 2])
        """
    )
    assert "is not above zero everywhere in the region" in message


def test_a_region_that_is_no_half_plane_is_refused() -> None:
    message = refused(
        """
        @theorem
        def it():
            return no_closed_orbit([(x, y), (y, -x - drag * y)], where=[x**2 + y**2 > 1])
        """
    )
    assert "is not a half-plane" in message


def test_a_place_with_a_bound_of_its_own_is_refused() -> None:
    message = refused(
        """
        z = unknown("z", above=0)
        @theorem
        def it():
            return no_closed_orbit([(z, y), (y, -z - drag * y)])
        """
    )
    assert "give an unknown without a bound" in message


def test_the_rates_of_two_unknowns_are_needed() -> None:
    assert "rates of two unknowns" in refused(
        "@theorem\ndef it():\n    return no_closed_orbit([(x, -drag * x)])\n"
    )


def test_a_rate_that_divides_by_what_could_be_zero_is_refused() -> None:
    message = refused(
        """
        @theorem
        def it():
            with given(x > 0):
                rate = y / x
            return no_closed_orbit([(x, rate), (y, -drag * y)])
        """
    )
    assert "may have no value somewhere in the region" in message


def test_the_checker_works_out_the_divergence_itself() -> None:
    """A weight that is changed after the proof was written does not make the same divergence."""
    data = written()
    data["statements"][0]["weight"] = [["1", [[0, 1]]]]
    assert "it is not the divergence" in why(data) or "shows something else" in why(data)


def test_the_checker_refuses_rates_that_are_not_those_of_the_claim() -> None:
    data = written()
    rates = data["statements"][0]["rates"]
    rates[1][1] = [["-1", [[0, 1]]]]  # the drag is gone, and with it the divergence
    assert why(data)


def test_checker_refuses_a_divergence_that_changes_sign() -> None:
    data = written()
    statement = data["statements"][0]
    statement["rates"] = [
        [statement["rates"][0][0], [["1", [[1, 1]]]]],
        [
            statement["rates"][1][0],
            [
                ["-1", [[0, 1]]],
                ["1", [[1, 1], [2, 1]]],
                ["-1", [[0, 2], [1, 1], [2, 1]]],
            ],
        ],
    ]
    assert why(data)


def test_the_checker_refuses_a_region_that_is_not_made_of_half_planes() -> None:
    data = written()
    data["statements"][0]["throughout"] = [[">", [["1", [[0, 1], [1, 1]]]]]]
    assert "linear in the two places" in why(data)


def test_the_checker_refuses_a_claim_about_the_places_among_what_is_given() -> None:
    data = written()
    data["statements"][0]["given"] = [[">", [["1", [[0, 1]]]]]]
    data["statements"][0]["witness"] = [[0, "1"]]
    assert "what is given is about the places" in why(data)


def test_the_checker_refuses_a_claim_that_is_not_the_divergence_or_its_opposite() -> None:
    data = copy.deepcopy(written())
    data["statements"][0]["always"] = [[">", [["2", [[2, 1]]]]]]
    assert why(data)


def test_the_checker_refuses_a_second_proof() -> None:
    data = written()
    data["statements"][0]["proofs"].append(data["statements"][0]["proofs"][0])
    assert "one claim needs one proof" in why(data)


def test_the_checker_refuses_a_place_with_a_bound_of_its_own() -> None:
    data = written()
    data["statements"][0]["atoms"][0]["above"] = "0"
    assert "no bound of its own" in why(data)
