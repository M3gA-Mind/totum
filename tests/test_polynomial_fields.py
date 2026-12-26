"""A chosen field that is said to be a polynomial (ADR 139).

`same_for_all(..., polynomial=[U])` says that the field U it chooses is a polynomial in its
coordinates and its list, with fractions for its coefficients. The words say so in place of "a
field ... defined at every point", and its witness may hold no whole power of an exact number, as
`2 ** -N`, which an unmarked witness may (ADR 123). Without the argument nothing changes. Each way
in which a file changed by hand could make the second checker print a false claim is refused here,
with its message.
"""

import copy
import json
import re
from pathlib import Path
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

DOCS = Path(__file__).parent.parent / "docs"


def written(program: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check("from totum import *\n" + dedent(program), "polynomials.totum.py")
    assert result.ok, [problem.message for problem in result.problems]
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def said(data: dict[str, Any]) -> dict[str, list[str]]:
    """What the second checker prints for each theorem, shown or resting on what is stated."""
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    shown = [(name, lines) for name, [lines] in checked.theorems]
    resting = [(name, lines) for name, [lines], _ in checked.resting]
    return dict([*shown, *resting])


def why(data: dict[str, Any]) -> str:
    """Why the second checker refuses a file."""
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def refused(program: str) -> str:
    """Why the prover refuses a program."""
    result = check("from totum import *\n" + dedent(program), "polynomials.totum.py")
    assert not result.ok, "it was accepted"
    return result.problems[0].message


def statement_of(data: dict[str, Any], name: str) -> dict[str, Any]:
    """The statement that a theorem shows."""
    [theorem] = [one for one in data["theorems"] if one["name"] == name]
    found: dict[str, Any] = data["statements"][theorem["shows"][-1]]
    return found


# ADR 121's spring that hardens on the band |x| < 1, with the field said to be a polynomial.
BAND = """
x, v, E, k, q, y = (unknown(n) for n in ("x", "v", "E", "k", "q", "y"))
U = field("U", "1", of=[q], order=2)
spring = [(x, v), (v, -k * x - 4 * x**3)]


@theorem
def an_energy_is_kept_on_the_band():
    with given(k > 0):
        return same_for_all(
            [(U, k * q**2 / 2 + q**4)],
            of=[k],
            {mark}
            show=lambda: claimed_everywhere(
                [partial(U(y), y) - k * y - 4 * y**3 == 0],
                at=[y],
                where=[1 - y**2 > 0],
                show=lambda: lasts(
                    spring, [], throughout=[1 - x**2 > 0], never_falls=[E - v**2 / 2 - U(x) >= 0]
                ),
            ),
        )
"""

BAND_REST = [
    "x changes at the rate v",
    "v changes at the rate -x * k - 4 * x**3",
    "E never changes",
    "at every moment: -x**2 + 1 > 0",
    "at first: -(1/2) * v**2 + E - U(x) >= 0",
    "so, from then on: -(1/2) * v**2 + E - U(x) >= 0",
]

CLAIMED = "at every point y with -y**2 + 1 > 0: -k * y - 4 * y**3 + U(y) [jet q=1] == 0"


@pytest.fixture(scope="module")
def band() -> dict[str, Any]:
    """The band, with U marked as a polynomial."""
    return written(BAND.format(mark="polynomial=[U],"))


def test_a_field_said_to_be_a_polynomial_prints_a_polynomial_with_fractions_for_its_coefficients(
    band: dict[str, Any],
) -> None:
    assert said(band)["an_energy_is_kept_on_the_band"] == [
        "k never changes",
        "given: k > 0",
        "there is a polynomial U of (q) and (k), with fractions for its coefficients, with which "
        f"{CLAIMED}, and all that follows is so",
        *BAND_REST,
    ]
    statement = statement_of(band, "an_energy_is_kept_on_the_band")
    assert statement["chosen_fields"] == [
        ["U", [statement["chosen_fields"][0][1][0]], "polynomial"]
    ]


def test_a_field_without_the_mark_prints_as_before() -> None:
    data = written(BAND.format(mark=""))
    assert said(data)["an_energy_is_kept_on_the_band"][2] == (
        "there is a field U of (q) through order 2, made of k alone besides (q), defined at every "
        f"point, with which {CLAIMED}, and all that follows is so"
    )
    statement = statement_of(data, "an_energy_is_kept_on_the_band")
    assert [len(entry) for entry in statement["chosen_fields"]] == [2]


def test_the_mark_is_in_the_words(band: dict[str, Any]) -> None:
    """A proof that drops the mark checks, and says less: so it cannot match a marked goal."""
    forged = copy.deepcopy(band)
    statement_of(forged, "an_energy_is_kept_on_the_band")["chosen_fields"][0].pop()
    assert said(forged)["an_energy_is_kept_on_the_band"][2].startswith(
        "there is a field U of (q) through order 2, made of k alone besides (q), defined at every "
        "point"
    )


@pytest.mark.parametrize("third", ["smooth", True, 1, None])
def test_refuses_a_chosen_field_entry_with_another_third_word(
    band: dict[str, Any], third: object
) -> None:
    forged = copy.deepcopy(band)
    statement_of(forged, "an_energy_is_kept_on_the_band")["chosen_fields"][0][2] = third
    assert why(forged) == (
        "an_energy_is_kept_on_the_band: a field is named with the list of what it is made of, and "
        'with "polynomial" if it is said to be one'
    )


def test_refuses_a_chosen_field_entry_of_four(band: dict[str, Any]) -> None:
    forged = copy.deepcopy(band)
    statement_of(forged, "an_energy_is_kept_on_the_band")["chosen_fields"][0].append("polynomial")
    assert why(forged) == (
        "an_energy_is_kept_on_the_band: a field is named with the list of what it is made of, and "
        'with "polynomial" if it is said to be one'
    )


# A free climb at the rate U'(x), with no list: U is made of its coordinate alone.
CLIMB = """
x, a, q = unknown("x"), unknown("a"), unknown("q")
U = field("U", "1", of=[q], order=2)


@theorem
def it_climbs():
    {around}return same_for_all(
        [{chosen}],
        of=[],
        polynomial=[U],
        show=lambda: lasts([(x, partial(U(x), x))], [], never_falls=[x - a >= 0]),
    )
"""

CLIMB_WORDS = [
    "there is a polynomial U of (q), with fractions for its coefficients, with which all that "
    "follows is so",
    "x changes at the rate U(x) [jet q=1]",
    "a never changes",
    "at first: x - a >= 0",
    "so, from then on: x - a >= 0",
]


def test_a_polynomial_with_no_list_prints_its_coordinates_once() -> None:
    data = written(CLIMB.format(around="", chosen="(U, q)"))
    assert said(data)["it_climbs"] == CLIMB_WORDS


def test_a_stated_polynomial_prints_the_words_of_its_proof() -> None:
    """One statement prints one text (ADR 71): a goal stated with the mark says "a polynomial",
    as every proof of it must."""
    data = written(STATED)
    assert said(data)["it_climbs_for_ever"][0] == CLIMB_WORDS[0]


STATED = """
x, a, q = unknown("x"), unknown("a"), unknown("q")
U = field("U", "1", of=[q], order=2)
climbs = ending("it climbs", says(always=[x - a >= 0]))


@theorem
def it_climbs_for_ever():
    with stated("it climbs"):
        return same_for_all(
            [U],
            of=[],
            polynomial=[U],
            show=lambda: goes([(x, partial(U(x), x))], [x == a], [climbs]),
        )


@theorem
def a_lemma():
    with given(a > 0):
        return show(a + 1 > 0)
"""


# A witness with a whole power of an exact number: an unmarked field takes it (ADR 123).
HALVES = """
x, a, q = unknown("x"), unknown("a"), unknown("q")
N = integer("N")
U = field("U", "1", of=[q], order=2)


@theorem
def it_climbs_by_a_power_of_a_half():
    return same_for_all(
        [(U, 2 ** (-N) * q)],
        of=[N],
        {mark}
        show=lambda: lasts([(x, partial(U(x), x))], [], never_falls=[x - a >= 0]),
    )
"""

NOT_A_POLYNOMIAL = (
    "a witness of a field that is said to be a polynomial is one in its coordinates and its list, "
    "with fractions for its coefficients: not a whole power of a number, as 2 ** -N, a division, "
    "a root, or another function"
)


def test_refuses_a_whole_power_in_the_witness_of_a_polynomial() -> None:
    """The prover refuses before anything is written, and the checker refuses a file marked by
    hand, both with one message. The prover's message ends with the witness as the prover prints
    it, whose factors are in the order in which their names were first made in the process: so
    only the start of it is asked, which is the same whatever ran before."""
    message = refused(HALVES.format(mark="polynomial=[U],"))
    assert message.startswith(f"field U: {NOT_A_POLYNOMIAL}, and not '")
    data = written(HALVES.format(mark=""))
    statement_of(data, "it_climbs_by_a_power_of_a_half")["chosen_fields"][0].append("polynomial")
    assert why(data) == f"it_climbs_by_a_power_of_a_half: {NOT_A_POLYNOMIAL}"


SPRINGS = """
x, v, E, q, y = (unknown(n) for n in ("x", "v", "E", "q", "y"))
N = integer("N")
U = field("U", "1", of=[q], order=2)
mode = [(x, v), (v, -(N**2) * x)]


@theorem
def each_mode_keeps_an_energy():
    return same_for_all(
        [(U, N**2 * q**2 / 2)],
        of=[N],
        polynomial=[U],
        show=lambda: claimed_everywhere(
            [partial(U(y), y) - N**2 * y == 0],
            at=[y],
            show=lambda: lasts(mode, [], never_falls=[E - v**2 / 2 - U(x) >= 0]),
        ),
    )
"""


def test_a_polynomial_with_a_whole_number_in_its_list() -> None:
    """A polynomial in N is one in (q) and (N), with fraction coefficients."""
    assert said(written(SPRINGS))["each_mode_keeps_an_energy"][:3] == [
        "N is a whole number",
        "N never changes",
        "there is a polynomial U of (q) and (N), with fractions for its coefficients, with which "
        "at every point y: -N**2 * y + U(y) [jet q=1] == 0, and all that follows is so",
    ]


# Three fields and a number: two marked, one not, and a list of two.
MIXED = """
x, w, z, a, k, m, B = (unknown(n) for n in ("x", "w", "z", "a", "k", "m", "B"))
p, q, r = (unknown(n) for n in ("p", "q", "r"))
U = field("U", "1", of=[p], order=2)
V = field("V", "1", of=[q], order=2)
W = field("W", "1", of=[r], order=2)


@theorem
def three_climb():
    with given(k > 0, m > 0):
        return same_for_all(
            [(B, k + 1), (U, k * m * p), (V, q), (W, m * r)],
            of=[k, m],
            polynomial=[U, W],
            show=lambda: lasts(
                [(x, partial(U(x), x)), (w, partial(V(w), w)), (z, partial(W(z), z))],
                [],
                never_falls=[B * (x - a) >= 0, w - a >= 0, z - a >= 0],
            ),
        )
"""


def test_a_polynomial_beside_a_number_prints_in_the_order_of_the_choice() -> None:
    """Each item of "there are" starts "a number", "a polynomial" or "a field", and a list of two
    is in brackets, as the coordinates are: so the ", and " that joins the items is never inside
    one of them."""
    lines = said(written(MIXED))["three_climb"]
    assert lines[2] == (
        "there are a number B, made of k, m alone, and a polynomial U of (p) and (k, m), with "
        "fractions for its coefficients, and a field V of (q) through order 2, made of k, m alone "
        "besides (q), defined at every point, and a polynomial W of (r) and (k, m), with "
        "fractions for its coefficients, with which all that follows is so"
    )


def test_refuses_the_mark_on_a_number_or_a_field_that_is_not_chosen() -> None:
    number = MIXED.replace("polynomial=[U, W]", "polynomial=[B]")
    assert refused(number) == "`polynomial` lists fields that `same_for_all` chooses, not B"
    other = MIXED.replace("polynomial=[U, W]", "polynomial=[U, field('Z', '1', of=[p], order=1)]")
    assert refused(other) == "`polynomial` lists fields that `same_for_all` chooses, not Z"
    twice = MIXED.replace("polynomial=[U, W]", "polynomial=[U, U]")
    assert refused(twice) == "field U is named twice in `polynomial`"


def test_the_program_on_the_page_of_choices_prints_what_the_page_shows() -> None:
    page = (DOCS / "specs/choices.md").read_text(encoding="utf-8")
    section = page.split("## A field that is a polynomial")[1].split("\n## ")[0]
    [source] = re.findall(r"^```python totum\n(.*?)^```", section, re.M | re.S)
    [printed] = re.findall(r"^```text\n(.*?)^```", section, re.M | re.S)
    assert said(written(source))["an_energy_is_kept_on_the_band"] == printed.splitlines()
