"""A power that is not a whole number.

`p ** 3` is `p * p * p`, for any `p`. A power that is not a whole number has no such product, so
`p ** y` is e to `y` times the log of `p`, which is there for a `p` above zero. A half is the
root that `sqrt` gives, and a number as the base, as in `2 ** n`, has the log that `exact_log`
gives. The second checker has no step for any of this: the file has e to a power and a log.
"""

import json
from collections.abc import Iterator
from fractions import Fraction
from textwrap import dedent
from typing import Any

import pytest

from totum import (
    ChemError,
    Quantity,
    Unknown,
    certificates,
    exact,
    exact_log,
    exp,
    given,
    integer,
    log,
    quantity,
    sqrt,
    unknown,
)
from totum.checker import check
from totum.evidence import gather
from totum.exactness import _MAX_EXACT_BITS, divide, power
from totum.prover import nothing_given
from totum.witness import Book

HEAD = """
from totum import *
p, q = unknown("p", above=0), unknown("q", above=0)
x, y, z = unknown("x"), unknown("y"), unknown("z")
n = integer("n")
m = unknown("m", "m")
"""


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    with gather("a test", request.function.__code__), nothing_given():
        yield


def test_division_refuses_exact_results_past_the_bit_limit() -> None:
    with pytest.raises(ChemError, match=f"{_MAX_EXACT_BITS}-bit limit"):
        divide(1, 1 << _MAX_EXACT_BITS)


def test_power_refuses_exact_results_past_the_bit_limit() -> None:
    with pytest.raises(ChemError, match=f"{_MAX_EXACT_BITS}-bit limit"):
        power(2, _MAX_EXACT_BITS)


def program(claim: str, when: str = "", using: str = "") -> str:
    """A theorem that shows one claim, under what is given, with what helps."""
    show = f"show({claim}, using=[{using}])" if using else f"show({claim})"
    if when:
        return f"@theorem\ndef it():\n    with given({when}):\n        return {show}\n"
    return f"@theorem\ndef it():\n    return {show}\n"


def written(body: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check(dedent(HEAD) + body, "proofs.totum.py")
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def accepted(claim: str, when: str = "", using: str = "") -> dict[str, Any]:
    data = written(program(claim, when, using))
    assert not certificates.check(data).problems
    return data


def refusal(claim: str, when: str = "") -> str:
    result = check(dedent(HEAD) + program(claim, when), "proofs.totum.py")
    assert not result.ok
    return str(result.problems[0])


def same(one: object, other: object) -> bool:
    """Whether two formulas are one formula, and not only equal in every case."""
    assert isinstance(one, Unknown)
    assert isinstance(other, Unknown)
    return (
        dict(one.top) == dict(other.top)
        and dict(one.below) == dict(other.below)
        and one.dimension == other.dimension
    )


# --- What a power means. ---


def test_an_unknown_power_is_e_to_the_power_times_the_log_of_the_base() -> None:
    p, y = unknown("p", above=0), unknown("y")
    assert same(p**y, exp(y * log(p)))
    assert str(p**y) == "exp(y log(p))"


def test_a_whole_unknown_as_the_power_is_the_same() -> None:
    p, n = unknown("p", above=0), integer("n")
    assert same(p**n, exp(n * log(p)))


def test_a_number_to_an_unknown_power_has_the_exact_log_of_the_number() -> None:
    y, n = unknown("y"), integer("n")
    assert same(2**n, exp(n * exact_log(2)))
    assert same(quantity("4") ** y, exp(y * exact_log(4)))
    assert same(power(Fraction(1, 3), y), exp(y * exact_log(Fraction(1, 3))))


def test_one_to_any_power_is_one() -> None:
    y = unknown("y")
    assert dict((1**y).top) == {(): Fraction(1)}


def test_a_half_is_the_root_that_sqrt_gives() -> None:
    p, x = unknown("p", above=0), unknown("x")
    assert same(p ** Fraction(1, 2), sqrt(p))
    assert same(p ** exact("0.5"), sqrt(p))
    assert same(p ** Fraction(3, 2), sqrt(p) ** 3)
    assert same(p ** Fraction(-1, 2), 1 / sqrt(p))
    with given(x >= 0):
        # A root is there for zero too, where a log is not.
        assert same(x ** Fraction(1, 2), sqrt(x))


def test_a_half_power_halves_a_unit_as_sqrt_does() -> None:
    area = unknown("A", "m^2", above=0)
    side = area ** Fraction(1, 2)
    assert same(side, sqrt(area))
    assert side.dimension == unknown("s", "m").dimension


def test_another_fraction_is_e_to_that_share_of_the_log() -> None:
    p = unknown("p", above=0)
    assert same(p ** Fraction(1, 3), exp(log(p) / 3))
    assert same(p ** Fraction(-2, 5), exp(-2 * log(p) / 5))


def test_a_power_that_comes_to_a_whole_number_is_the_whole_power_however_it_is_written() -> None:
    x, y, p = unknown("x"), unknown("y"), unknown("p", above=0)
    assert same(x ** Fraction(2), x**2)
    assert same(x ** exact("3"), x**3)
    assert same(x ** quantity("2"), x**2)
    assert same(x ** (y - y + 2), x**2)
    assert same(p ** Fraction(-2), 1 / p**2)
    # The base may be zero or below, as for any whole power.
    assert dict((x ** (y - y)).top) == {(): Fraction(1)}
    assert dict((x ** Fraction(0)).top) == {(): Fraction(1)}


def test_a_number_to_a_power_that_comes_to_a_number_is_worked_out() -> None:
    y = unknown("y")
    assert dict((2 ** (y - y + 3)).top) == {(): Fraction(8)}
    assert same(2 ** (y - y + Fraction(1, 2)), sqrt(y - y + 2))


def test_a_whole_power_is_as_it_was() -> None:
    x, m = unknown("x"), unknown("m", "m")
    assert str(x**3) == "x^3"
    assert (m**2).dimension == unknown("A", "m^2").dimension
    assert dict((x**0).top) == {(): Fraction(1)}


# --- What is shown, and checked a second time. ---


@pytest.mark.parametrize(
    ("claim", "when"),
    [
        ("p**y == exp(y * log(p))", ""),
        ("p ** (y + z) == p**y * p**z", ""),
        ("p**y > 0", ""),
        ("2**y > 0", ""),
        ("exact('1/3') ** y > 0", ""),
        ("p ** (-y) == 1 / p**y", ""),
        ("p**y * p ** (-y) == 1", ""),
        ("2 ** (n + 1) == 2 * 2**n", ""),
        ("(p ** exact('1/3')) ** 3 == p", ""),
        ("p**2 * p**y == p ** (y + 2)", ""),
        ("p**2 == exp(2 * log(p))", ""),
        ("p ** exact('1/2') * p ** exact('1/2') == p", ""),
        ("(x**2) ** exact('1/2') == abs(x)", ""),
        ("p**y < 1", "p < 1, y > 0"),
        ("x**y > 0", "x > 0"),
        ("change(p**y, [(y, 1)]) == p**y * log(p)", ""),
    ],
)
def test_a_law_of_powers_is_shown_and_the_checker_accepts_its_proof(claim: str, when: str) -> None:
    accepted(claim, when)


HINTED = [
    ("(p**y) ** z == p ** (y * z)", "", "log(p**y) == y * log(p)"),
    ("(p * q) ** y == p**y * q**y", "", "log(p * q) == log(p) + log(q)"),
    ("(p / q) ** y == p**y / q**y", "", "log(p / q) == log(p) - log(q)"),
    ("p**y > p**z", "p > 1, y > z", "log(p) > 0"),
    ("p**y >= 1", "p >= 1, y >= 0", "log(p) >= 0, y * log(p) >= 0"),
    ("p**y > q**y", "p > q, y > 0", "log(p) > log(q), y * log(p) > y * log(q)"),
]
"""Laws that the search does not find by itself, each with what helps."""


@pytest.mark.parametrize(("claim", "when", "using"), HINTED)
def test_a_law_that_needs_a_hint_is_shown_with_it(claim: str, when: str, using: str) -> None:
    accepted(claim, when, using)


@pytest.mark.parametrize(("claim", "when"), [(claim, when) for claim, when, _ in HINTED[2:5]])
def test_a_law_that_needs_a_hint_is_not_shown_without_it(claim: str, when: str) -> None:
    """The gap of the two powers is a product, and the search for their order finds only sums."""
    assert "cannot show" in refusal(claim, when)


@pytest.mark.parametrize(
    ("claim", "when", "case"),
    [
        ("p**y >= 1", "", "it fails for"),
        ("p**y > p**z", "y > z", "it fails for"),
        ("p ** (y + z) == p**y + p**z", "", "it fails for"),
        ("2**n >= n + 2", "n >= 0", "it fails for n = 0"),
        ("(x**2) ** exact('1/2') == x", "", "it fails for"),
        ("2**y == y**2", "", "it fails for"),
    ],
)
def test_a_false_claim_about_a_power_is_refused_with_a_case(
    claim: str, when: str, case: str
) -> None:
    said = refusal(claim, when)
    assert "does not hold in every case" in said
    assert case in said


# --- What is refused, and what to write. ---


def test_refuses_a_base_that_is_not_shown_to_be_above_zero() -> None:
    x, y = unknown("x"), unknown("y")
    message = (
        "cannot raise x to the power y: x is not shown to be above zero, and only a whole "
        "number as the power takes a base that may be zero or below; say when it is, "
        r"as in `with given\(x > 0\):`"
    )
    with pytest.raises(ChemError, match=message):
        x**y
    with given(x >= 0), pytest.raises(ChemError, match="cannot raise x to the power y"):
        x**y
    with given(x != 0), pytest.raises(ChemError, match="cannot raise x to the power 1/3"):
        x ** Fraction(1, 3)


@pytest.mark.parametrize("base", [0, -2, Fraction(-1, 3)])
def test_refuses_a_number_that_is_not_above_zero_as_the_base_of_an_unknown_power(
    base: Fraction,
) -> None:
    n = integer("n")
    with pytest.raises(ChemError, match=r"to the power n: .* is not shown to be above zero"):
        power(base, n)


def test_refuses_a_half_power_of_what_could_be_below_zero() -> None:
    x = unknown("x")
    message = (
        "cannot raise x to the power 1/2: it could be below zero; say when it is not, "
        r"as in `with given\(x >= 0\):`"
    )
    with pytest.raises(ChemError, match=message):
        x ** Fraction(1, 2)


def test_refuses_a_unit_on_the_base_of_a_power_that_is_not_whole_or_a_half() -> None:
    m, y = unknown("m", "m", above=0), unknown("y")
    with pytest.raises(ChemError, match="cannot raise m to the power y: its unit is not 1"):
        m**y
    with pytest.raises(ChemError, match="cannot raise m to the power 1/3: its unit is not 1"):
        m ** Fraction(1, 3)
    with pytest.raises(ChemError, match="to the power y: its unit is not 1, so divide"):
        quantity("2 m") ** y
    with pytest.raises(ChemError, match="its unit is not the square of a unit"):
        m ** Fraction(1, 2)


def test_refuses_a_unit_on_the_power() -> None:
    p, m = unknown("p", above=0), unknown("m", "m")
    message = "cannot raise p to the power m: the unit of a power is not 1, so divide by a unit"
    with pytest.raises(ChemError, match=message):
        p**m
    with pytest.raises(ChemError, match="the unit of a power is not 1"):
        p ** quantity("2 s")
    with pytest.raises(ChemError, match="the unit of a power is not 1"):
        2**m


def test_refuses_a_number_with_a_bound_on_its_error_as_base_or_power() -> None:
    p, y = unknown("p", above=0), unknown("y")
    with pytest.raises(ChemError, match="is not exact, so nothing can be proved for every case"):
        sqrt(2) ** y
    with pytest.raises(ChemError, match="is not exact, so nothing can be proved for every case"):
        p ** log(2)


def test_refuses_a_rounded_float_as_base_or_power() -> None:
    p, y = unknown("p", above=0), unknown("y")
    with pytest.raises(ChemError, match=r"0.5 is a rounded float.*use exact\(\.\.\.\)"):
        p**0.5
    with pytest.raises(ChemError, match=r"2.5 is a rounded float.*use exact\(\.\.\.\)"):
        2.5**y


@pytest.mark.parametrize("what", ["2", None, [2]])
def test_refuses_what_is_not_a_number_as_base_or_power(what: object) -> None:
    p, y = unknown("p", above=0), unknown("y")
    with pytest.raises(ChemError, match="the power of an unknown is an exact number or a formula"):
        p**what
    with pytest.raises(ChemError, match="to the power of an unknown: it is not an exact number"):
        what**y


def test_a_power_made_where_its_base_is_above_zero_is_refused_where_that_is_not_given() -> None:
    body = """
    @theorem
    def it():
        with given(x > 0):
            made = x**y
        return show(made > 0)
    """
    result = check(dedent(HEAD) + dedent(body), "proofs.totum.py")
    assert not result.ok
    assert "divides by what could be zero, or takes a root" in str(result.problems[0])


@pytest.mark.parametrize("claim", ["2**n > 0", "exact('1/3') ** y > 0", "quantity('4') ** y > 0"])
def test_a_number_to_an_unknown_power_is_not_an_error_of_python(claim: str) -> None:
    """Each was `TypeError: unsupported operand type(s) for ** or pow()`."""
    result = check(dedent(HEAD) + program(claim), "proofs.totum.py")
    assert result.ok, result.problems


@pytest.mark.parametrize(
    ("claim", "message"),
    [
        ("0**y >= 0", "cannot raise 0 to the power y: 0 is not shown to be above zero"),
        ("x**y > 0", "cannot raise x to the power y: x is not shown to be above zero"),
        ("m**y > 0", "cannot raise m to the power y: its unit is not 1"),
        ("sqrt(2) ** y > 0", "is not exact, so nothing can be proved for every case"),
    ],
)
def test_a_program_is_told_what_to_change(claim: str, message: str) -> None:
    assert message in refusal(claim)


# --- The written proof, and what the second checker refuses. ---

SUM_OF_POWERS = "p ** (y + z) == p**y * p**z"


def with_powers(data: dict[str, Any]) -> dict[str, Any]:
    """The statement that has e to a power among its atoms: the claim, and not a step on the way."""
    found: list[dict[str, Any]] = [
        one for one in data["statements"] if any("exp" in atom for atom in one.get("atoms", []))
    ]
    [statement] = found
    return statement


def steps(statement: dict[str, Any]) -> list[list[Any]]:
    return [step for proof in statement["proofs"] for step in proof]


def problems_after(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems
    return " ".join(problems)


def test_the_written_proof_has_e_to_a_power_and_a_log_and_no_power_of_its_own() -> None:
    statement = with_powers(accepted(SUM_OF_POWERS))
    kinds = [next(iter(atom)) for atom in statement["atoms"]]
    assert sorted(kinds) == ["exp", "exp", "exp", "log", "name", "name", "name"]
    used = {step[0] for step in steps(statement)}
    assert {"exists", "exp", "exp_add"} <= used
    # Every power in the file is a whole number above zero, of an atom.
    for atom in statement["atoms"]:
        for _, powers in atom.get("exp", []) + atom.get("log", []):
            assert all(type(power) is int and power > 0 for _, power in powers)


def test_the_checker_refuses_the_log_of_a_base_that_is_not_shown_above_zero() -> None:
    """With the log moved from `p` to `y`, the step that `p` is above zero is not about it."""
    data = accepted(SUM_OF_POWERS)
    statement = with_powers(data)
    names = [atom.get("name") for atom in statement["atoms"]]
    [log_atom] = [atom for atom in statement["atoms"] if "log" in atom]
    assert log_atom["log"] == [["1", [[names.index("p"), 1]]]]
    log_atom["log"] = [["1", [[names.index("y"), 1]]]]
    problems_after(data)


def test_the_checker_refuses_a_power_whose_log_has_no_proof_of_a_value() -> None:
    data = accepted(SUM_OF_POWERS)
    statement = with_powers(data)
    [index] = [at for at, atom in enumerate(statement["atoms"]) if "log" in atom]
    cut = 0
    for step in steps(statement):
        if step[0] == "exists" and step[1] == index:
            step[0] = "sum"
            step[1:] = [">=", [], []]
            cut += 1
    assert cut
    problems_after(data)


def test_the_checker_refuses_a_sum_of_powers_that_does_not_add_up() -> None:
    """With one power doubled, e to the sum is no longer the product of the two."""
    data = accepted(SUM_OF_POWERS)
    statement = with_powers(data)
    exps = [atom for atom in statement["atoms"] if "exp" in atom]
    one_term = next(atom for atom in exps if len(atom["exp"]) == 1)
    one_term["exp"][0][0] = "2"
    problems_after(data)


def test_the_checker_refuses_the_log_of_a_number_that_is_not_above_zero() -> None:
    data = accepted("2 ** (n + 1) == 2 * 2**n")
    statement = with_powers(data)
    [log_atom] = [atom for atom in statement["atoms"] if "log" in atom]
    assert log_atom["log"] == [["2", []]]
    log_atom["log"] = [["-2", []]]
    for step in steps(statement):
        if step[:3] == ["sum", ">", [["2", []]]]:
            step[2] = [["-2", []]]
    problems_after(data)


@pytest.mark.parametrize("power", ["1/2", 0, -1, 1.5])
def test_the_checker_still_reads_no_power_but_a_whole_number_above_zero(power: object) -> None:
    """The file has no way to write `p ** (1 / 2)`: a power in it is of an atom, and whole."""
    data = accepted(SUM_OF_POWERS)
    statement = with_powers(data)
    exp_atom = next(atom for atom in statement["atoms"] if "exp" in atom)
    exp_atom["exp"][0][1][0][1] = power
    assert "a power is not a whole number above zero" in problems_after(data)


# --- Quantities. ---


def test_a_quantity_to_a_power_that_is_not_whole_is_refused_and_not_an_error_of_python() -> None:
    """It was `TypeError: unsupported operand type(s) for ** or pow(): 'Quantity' and 'float'`."""
    message = r"to the power 1/2 is not exact; use sqrt\(x\), or exp\(y \* log\(x\)\) for x \*\* y"
    with pytest.raises(ChemError, match=message):
        power(quantity("4 m^2"), Fraction(1, 2))
    with pytest.raises(ChemError, match=message):
        quantity("4 m^2") ** quantity("0.5")


def test_a_quantity_takes_a_whole_power_however_it_is_written() -> None:
    assert power(quantity("3 m"), Fraction(2)) == quantity("9 m^2")
    assert quantity("3 m") ** quantity("2") == quantity("9 m^2")
    assert 2 ** quantity("3") == 8
    assert power(Fraction(1, 2), quantity("3")) == Fraction(1, 8)


def test_a_power_that_was_measured_leaves_its_mark_on_the_result() -> None:
    counted = Quantity(Fraction(3), measured=True)
    assert (2**counted).measured
    assert (quantity("2 m") ** counted).measured
    assert not (2 ** quantity("3")).measured


def test_a_quantity_as_a_power_has_no_unit_and_no_bound() -> None:
    with pytest.raises(ChemError, match="the unit of a power is not 1, so divide by a unit"):
        2 ** quantity("3 m")
    with pytest.raises(ChemError, match="the unit of a power is not 1, so divide by a unit"):
        quantity("2") ** quantity("3 m")
    with pytest.raises(ChemError, match="is not exact; use sqrt"):
        2 ** sqrt(2)
