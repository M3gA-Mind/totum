"""An example that names a field's value or one of its jets, where a start or a stated claim needs
one (ADR 152).

A spring is pushed by a force field F of the place; a potential V has a slope. A start of `goes`
that ties an unknown to F at a point needs an example that names F there, as no case can work a
field's value out. The prover reads it as `given` reads one: each jet that it names is a number of
the case, which what is given has to speak of. Where a premise at every point gives the field an
example, the named value is that example's value there, so that the example field and the example
state together meet all that the theorem takes for true. A stated `show` may speak of a field's
jets in its claim, and its theorem's example names them, so that the claim is checked there.

The second checker does not read an example of a start or of a stated claim: it is the prover's
guard against a theorem about nothing. So the refusals here are the prover's, and the second
checker's where it reads what was written: a stated claim with a derivative of a field in what it
takes for true, which it refuses (`a field derivative premise needs a residual`).
"""

import copy
import json
from fractions import Fraction
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import check
from totum.errors import ChemError
from totum.prover.witness.book import Book
from totum.prover.witness.table import NotWritten

pytestmark = pytest.mark.xdist_group("examples_name_fields")

SPRING = """
x, v, a, b, c, y = (unknown(n) for n in ("x", "v", "a", "b", "c", "y"))
F = field("F", "1", of=[y], order=1)
SMALL = everywhere([partials_at_most(F(y), of=[y], orders=(0, 0), bound=c)], at=[y],
                   example=[(F, 0)])


@theorem
def a_spring_pushed_by_a_small_force_keeps_its_push_small():
    with given(c > 0):
        with SMALL:
            with stated("the push at the start is at most c"):
                return goes([(x, v), (v, -x + a), (a, 0), (b, 0)], [x == 0, v == 0, a - F(b) == 0],
                            [ending("small", says(always=[c - a >= 0]))],
                            example=EXAMPLE)


@theorem
def trivial():
    with given(c > 0):
        return show(c**2 > 0)
"""

SLOPE = """
a, c, y = (unknown(n) for n in ("a", "c", "y"))
V = field("V", "1", of=[y], order=1)


@theorem(example=EXAMPLE)
def a_low_potential_has_a_gentle_slope():
    with given(c > 0, c - V(a) >= 0):
        with stated("the slope is at most c where the potential is"):
            return show(c - partial(V(a), a) >= 0)


@theorem
def trivial():
    with given(c > 0):
        return show(c**2 > 0)
"""


def program(text: str, example: str) -> str:
    return "from totum import *\n" + dedent(text).replace("EXAMPLE", example)


def problems(text: str, example: str) -> list[str]:
    """What the prover says of a program that it refuses."""
    result = check(program(text, example), "examples.totum.py")
    assert not result.ok, "it was accepted"
    return [str(one) for one in result.problems]


def written(text: str, example: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check(program(text, example), "examples.totum.py")
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def said(data: dict[str, Any]) -> dict[str, list[str]]:
    """What the checker prints of each theorem that rests on what it states, by its name."""
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    return {name: lines for name, [lines], _ in checked.resting}


def why(data: dict[str, Any]) -> str:
    found = certificates.check(data).problems
    assert found, "it was accepted"
    return found[0]


SPRING_EXAMPLE = "[c == 1, x == 0, v == 0, a == 0, b == 0, F(b) == 0]"
SLOPE_EXAMPLE = "[a == 0, c == 1, V(a) == 0, partial(V(a), a) == 0]"


# --- 1. The start of `goes` with a field's value, and an example that names it. ---


def test_an_example_names_a_fields_value_at_the_start_of_goes() -> None:
    """The example names F(b): the stated `goes` is written, and the second checker reads it."""
    words = said(written(SPRING, SPRING_EXAMPLE))[
        "a_spring_pushed_by_a_small_force_keeps_its_push_small"
    ]
    assert any("F(b)" in line for line in words), words


def test_the_named_value_is_that_of_the_premises_example() -> None:
    """F is 0 at every point in the premise's example: an example with F(b) = 1/2 is not met by
    that field, so it is refused in words, and not taken as a field that meets all."""
    example = "[c == 1, x == 0, v == 0, a == Fraction(1, 2), b == 0, F(b) == Fraction(1, 2)]"
    found = problems("from fractions import Fraction\n" + SPRING, example)
    assert any(
        "the example gives F(b) the value 1/2, but the example of F at every point gives 0 there"
        in one
        for one in found
    ), found


def test_an_example_that_names_no_field_value_still_needs_one() -> None:
    """Without F(b), the example gives no number for it: the start is not met by a guess."""
    found = problems(SPRING, "[c == 1, x == 0, v == 0, a == 0, b == 0]")
    assert any("no state was found at the start" in one for one in found), found


def test_an_example_that_names_a_field_no_claim_speaks_of_is_refused() -> None:
    """F(c) is in no claim: it is a slip, said in words."""
    found = problems(SPRING, SPRING_EXAMPLE[:-1] + ", F(c) == 0]")
    assert any("the example names F(c), which no given mentions" in one for one in found), found


def test_the_start_that_the_example_names_has_to_be_met() -> None:
    """a = F(b) at the start, so a = 1 with F(b) = 0 meets no start."""
    found = problems(SPRING, "[c == 1, x == 0, v == 0, a == 1, b == 0, F(b) == 0]")
    assert any("no state was found at the start" in one for one in found), found


# --- 2. A stated `show` whose claim holds a field's jet, and its theorem's example. ---


def test_a_stated_claim_may_hold_a_fields_slope() -> None:
    """The claim speaks of V's slope at a: it is stated, and the second checker prints it."""
    lines = said(written(SLOPE, SLOPE_EXAMPLE))["a_low_potential_has_a_gentle_slope"]
    assert lines[-1].startswith("so: "), lines
    assert "V(a)" in lines[-1], lines


def test_a_stated_claim_with_a_slope_is_checked_at_its_example() -> None:
    """At a slope of 2 above c = 1 the claim fails, and the example says so."""
    found = problems(SLOPE, "[a == 0, c == 1, V(a) == 0, partial(V(a), a) == 2]")
    assert any("fails at its example" in one for one in found), found


def test_a_stated_claim_with_a_slope_needs_its_example_to_name_it() -> None:
    """The slope is in the claim, so the example names a number for it."""
    found = problems(SLOPE, "[a == 0, c == 1, V(a) == 0]")
    assert any("the example gives no number for" in one for one in found), found


def test_a_stated_claim_with_a_slope_in_what_it_takes_is_refused_by_the_checker() -> None:
    """A derivative of a field in what a stated claim takes for true is for the rule of partials,
    which needs a residual (the second checker): it is refused in its words, not written."""
    text = SLOPE.replace(
        "with given(c > 0, c - V(a) >= 0):",
        "with given(c > 0, c - partial(V(a), a) >= 0):",
    ).replace("show(c - partial(V(a), a) >= 0)", "show(c - V(a) >= 0)")
    result = check(program(text, SLOPE_EXAMPLE), "examples.totum.py")
    assert result.ok, result.problems
    [stated] = [one for one in result.theorems if one.name.startswith("a_low")]
    with pytest.raises(
        NotWritten, match="partial derivatives must be shown in a claim about numbers"
    ):
        Book().add(stated)


def test_a_slope_written_past_the_fields_order_is_refused_by_the_checker() -> None:
    """A forged file: the jet in the claim is of order 2, past V's order 1."""
    data = written(SLOPE, SLOPE_EXAMPLE)
    forged = copy.deepcopy(data)
    statement = forged["statements"][0]
    [jet] = [one["jet"] for one in statement["atoms"] if "jet" in one and one["jet"]["index"][0]]
    jet["index"] = [2]
    assert why(forged).endswith(
        "a jet index exceeds the field's declared order or has an invalid count"
    )


def test_a_slope_moved_into_what_is_given_is_refused_by_the_checker() -> None:
    """A forged file: the slope is put into what the stated claim takes for true."""
    data = written(SLOPE, SLOPE_EXAMPLE)
    forged = copy.deepcopy(data)
    statement = forged["statements"][0]
    statement["given"].append(statement["always"][0])
    statement["construction"].append(["given", len(statement["given"]) - 1, [["normalized", []]]])
    statement["construction"][-1][2] = [["normalized", statement["always"][0][1]]]
    assert why(forged).endswith("a field derivative premise needs a residual")


GENTLE = """
x, v, a, b, c, y = (unknown(n) for n in ("x", "v", "a", "b", "c", "y"))
F = field("F", "1", of=[y], order=1)
SMALL = everywhere([partials_at_most(F(y), of=[y], orders=(0, 1), bound=c)], at=[y],
                   example=[(F, 0)])


@theorem
def a_spring_pushed_by_a_gentle_force_keeps_its_push_small():
    with given(c > 0, c - partial(F(b), b) >= 0):
        with SMALL:
            with stated("the push at the start is at most c"):
                return goes([(x, v), (v, -x + a), (a, 0), (b, 0)], [x == 0, v == 0, a - F(b) == 0],
                            [ending("small", says(always=[c - a >= 0]))],
                            example=EXAMPLE)


@theorem
def trivial():
    with given(c > 0):
        return show(c**2 > 0)
"""


def test_an_example_of_goes_names_a_slope_that_is_given() -> None:
    """What is given holds F's slope at b, which moves (at the rate 0), so it is asked at the start
    alone, and the example of the start names it too."""
    example = "[c == 1, x == 0, v == 0, a == 0, b == 0, F(b) == 0, partial(F(b), b) == 0]"
    words = said(written(GENTLE, example))["a_spring_pushed_by_a_gentle_force_keeps_its_push_small"]
    assert "at first: x == 0 and v == 0 and a - F(b) == 0" in words, words


def test_a_slope_that_the_premises_example_does_not_have_is_refused() -> None:
    """F is 0 in the premise's example, so its slope at b is 0 there, and not 1/2."""
    example = (
        "[c == 1, x == 0, v == 0, a == 0, b == 0, F(b) == 0, partial(F(b), b) == Fraction(1, 2)]"
    )
    found = problems("from fractions import Fraction\n" + GENTLE, example)
    assert any(
        "the example gives F(b) jet (1,) the value 1/2, but the example of F at every point "
        "gives 0 there: give it that value" in one
        for one in found
    ), found


def test_the_instance_of_a_claim_holds_a_named_value_to_its_premises() -> None:
    """The check of a theorem's example holds a field's value to the example of a premise at every
    point of the statement too, as the start of `goes` does."""
    from totum import everywhere, field, partials_at_most, unknown
    from totum.prover.core.given import _instance_counterexample

    a, c, y = unknown("a"), unknown("c"), unknown("y")
    V = field("V", "1", of=[y], order=1)
    low = everywhere(
        [partials_at_most(V(y), of=[y], orders=(0, 0), bound=c)], at=[y], example=[(V, 0)]
    ).premise
    given, goals = [c > 0], [c - V(a) >= 0]
    assert _instance_counterexample([a == 0, c == 1, V(a) == 0], given, goals, (low,)) == (
        True,
        None,
    )
    with pytest.raises(ChemError, match="the example of V at every point gives 0 there"):
        _instance_counterexample([a == 0, c == 1, V(a) == Fraction(1, 2)], given, goals, (low,))
    # An example field of a number that the case does not name has no value there.
    k = unknown("k")
    loose = everywhere([V(y) ** 2 - k**2 <= 0], at=[y], example=[(V, k)]).premise
    with pytest.raises(ChemError, match="needs a number for each unknown that it is made of there"):
        _instance_counterexample([a == 0, c == 1, V(a) == 0], given, goals, (loose,))
    # Without the premise, V(a) may be any number.
    assert _instance_counterexample([a == 0, c == 1, V(a) == 1], given, goals) == (True, None)


BOUNDED_SLOPE = """
a, y = unknown("a"), unknown("y")
V = field("V", "1", of=[y], order=2)


@theorem(example=EXAMPLE)
def the_potential_and_its_slope_are_small():
    with stated("V and its slope at a are at most 1"):
        return show(partials_at_most(V(a), of=[a], orders=(0, 1), bound=1))


@theorem
def trivial():
    with given(a**2 >= 0):
        return show(a**2 + 1 > 0)
"""


def test_an_example_names_a_jet_of_a_bounds_partials() -> None:
    """The bound is V(a) and its slope at most 1, the conjunction of its partials (ADR 147): an
    example names each, as the claim that is checked there speaks of each. A slope of 2 fails the
    claim there, and a jet that no partial of the bound is, of order 2, is still a slip."""
    example = "[a == 0, V(a) == 0, partial(V(a), a) == {slope}]"
    lines = said(written(BOUNDED_SLOPE, example.format(slope=0)))[
        "the_potential_and_its_slope_are_small"
    ]
    assert lines[-1] == (
        "so: V(a) and each of its partial derivatives in a through order 1 has a value, not above "
        "1 and not below -1"
    )
    found = problems(BOUNDED_SLOPE, example.format(slope=2))
    assert any("fails at its example" in one for one in found), found
    found = problems(BOUNDED_SLOPE, "[a == 0, V(a) == 0, partial(partial(V(a), a), a) == 0]")
    assert any("the example names V(a) jet (2,), which no given mentions" in one for one in found)


HALF_SLOPE = """
a, y = unknown("a"), unknown("y")
V = field("V", "1", of=[y], order=2)


@theorem(example=EXAMPLE)
def the_slope_is_small_where_it_is_everywhere():
    with everywhere([partial(V(y), y)**2 <= 1], at=[y], example=[(V, y / 2)]):
        with stated("V at a, or its slope there, is at most 1"):
            return show(GOAL)


@theorem
def trivial():
    with given(a**2 >= 0):
        return show(a**2 + 1 > 0)
"""


@pytest.mark.parametrize(
    ("goal", "true_at", "false_at"),
    [("1 - V(a) >= 0", 2, 4), ("1 - partial(V(a), a) >= 0", 0, None)],
    ids=["value", "slope"],
)
def test_a_stated_claim_under_a_premise_is_checked_with_its_example_field(
    goal: str, true_at: int, false_at: int | None
) -> None:
    """Under a premise at every point, a jet of the claim is that of the example field y / 2 (ADR
    150): its value V(a) = a / 2 and its slope 1/2 alike. The claim is checked there and written,
    and one that is false there fails at its example, as the value of 1 - V(a) does at a = 4, and
    1/2 - 1 of the slope does at any a."""
    text = HALF_SLOPE.replace("GOAL", goal)
    lines = said(written(text, f"[a == {true_at}]"))["the_slope_is_small_where_it_is_everywhere"]
    assert lines[-1].startswith("so: "), lines
    if false_at is not None:
        found = problems(text, f"[a == {false_at}]")
    else:
        found = problems(
            text.replace(f"show({goal})", "show(partial(V(a), a) - 1 >= 0)"), "[a == 0]"
        )
    assert any("fails at its example: the example a = " in one for one in found), found


# --- 3. A stated claim of a defined number that no `meets` can serve needs no instance. ---

THROW = """
y, v, s, dy, dv, z = (unknown(n) for n in ("y", "v", "s", "dy", "dv", "z"))
u1, h1, h, w, C = (unknown(n) for n in ("u1", "h1", "h", "w", "C"))
G = field("G", "1", of=[z], order=2)
flight = follow("flight", [(y, v), (v, -1), (s, 1)], of=[u1, h1],
                start=[(y, h1), (v, u1), (s, 0)], clock=s, at_time=1,
                along=[(u1, [(y, dy), (v, dv)])])
pushed = follow("pushed", [(y, v), (v, -1 + G(y)), (s, 1)], of=[u1, h1],
                start=[(y, h1), (v, u1), (s, 0)], clock=s, at_time=1)
p, q, r, p1, q1 = (unknown(n) for n in ("p", "q", "r", "p1", "q1"))
lofted = follow("lofted", [(p, flight.end(y)(q, q1)), (q, 0), (r, 1)], of=[p1, q1],
                start=[(p, 0), (q, p1), (r, 0)], clock=r, at_time=1)


@theorem
def a_slow_throw_stays_low():
    with given(h > 0, C > 0, w > 0, 1 - w > 0, 1 - h > 0):
        with stated("the height after one second is at most C"):
            return show(CLAIM)


@theorem
def trivial():
    with given(C > 0):
        return show(C**2 > 0)
"""


@pytest.mark.parametrize(
    ("claim", "printed"),
    [
        # A definition that holds a field: the second checker refuses its `ends` (ADR 146).
        ("C - pushed.end(y)(w, h) >= 0", "pushed.y(w, h)"),
        # A definition whose rates hold another's number: its `ends` is refused too (ADR 145).
        ("C - lofted.end(p)(w, h) >= 0", "lofted.p(w, h)"),
        # A derivative of a field beside the number: the prover puts no numbers into it.
        ("C - flight.end(y)(w, h) * partial(G(h), h) >= 0", "flight.y(w, h)"),
    ],
)
def test_a_stated_claim_no_meets_can_serve_needs_no_instance(claim: str, printed: str) -> None:
    """No example of these can be checked, as no theorem of `meets` can be shown for it: the
    stated claim is written without an example, as a stated `goes` is, and the checker prints it."""
    words = said(written(THROW.replace("CLAIM", claim), "[]"))["a_slow_throw_stays_low"]
    assert words[-1].startswith("so: "), words
    assert printed in words[-1], words


@pytest.mark.parametrize(
    "claim",
    [
        "flight.end(s)(w, h) - 2 >= 0",
        "partials_at_most(flight.end(y)(w, h), of=[w], orders=(0, 1), bound=C)",
    ],
)
def test_a_stated_claim_of_a_plain_definition_still_needs_its_instance(claim: str) -> None:
    """Of a plain definition, `meets` can serve, so the instance is still asked: it catches the
    false claim that the clock reads 2 after one second (review X1)."""
    found = problems(THROW.replace("CLAIM", claim), "[]")
    assert any("has no checked instance" in one for one in found), found


def test_a_shown_claim_on_a_stated_one_still_needs_its_instance() -> None:
    """A claim that is shown from the stated one is not stated itself, so it is asked its instance
    (review X3)."""
    text = THROW.replace("CLAIM", "C - pushed.end(y)(w, h) >= 0").replace(
        "@theorem\ndef trivial",
        "@theorem\ndef higher():\n"
        "    with given(h > 0, C > 0, w > 0, 1 - w > 0, 1 - h > 0):\n"
        "        return show(2 * C - pushed.end(y)(w, h) >= 0, using=[a_slow_throw_stays_low])\n"
        "\n\n@theorem\ndef trivial",
    )
    found = problems(text, "[]")
    assert any("unproved theorem 'higher'" in one and "no checked instance" in one for one in found)


def test_an_example_of_a_claim_about_a_defined_number_is_still_checked() -> None:
    """With an example, the bound on the height is checked there, as `meets` says (ADR 126): no
    theorem of `meets` shows it, so it is refused, inside the bound too."""
    text = "from fractions import Fraction\n" + THROW.replace(
        "@theorem\ndef a_slow", "@theorem(example=EXAMPLE)\ndef a_slow"
    ).replace("CLAIM", "partials_at_most(flight.end(y)(w, h), of=[w], orders=(0, 1), bound=C)")
    found = problems(text, "[h == Fraction(1, 2), C == 1, w == Fraction(1, 2)]")
    assert any("as no theorem of `meets` shows it there" in one for one in found), found


# --- 4. Fields at a field's value, the order of the checks, and numbers the same for all. ---


def test_an_example_names_a_field_at_another_fields_value() -> None:
    """F at the point G(b): F's example is 0 there, whatever G(b) is, and G has no example, so its
    value is any number (review X2: this was a KeyError)."""
    text = SPRING.replace(
        'F = field("F", "1", of=[y], order=1)',
        'F = field("F", "1", of=[y], order=1)\nG = field("G", "1", of=[y], order=1)',
    ).replace("a - F(b) == 0]", "a - F(G(b)) == 0]")
    example = "[c == 1, x == 0, v == 0, a == 0, b == 0, G(b) == 3, F(G(b)) == 0]"
    words = said(written(text, example))["a_spring_pushed_by_a_small_force_keeps_its_push_small"]
    assert any("F(G(b))" in line for line in words), words
    found = problems(
        text, example.replace("F(G(b)) == 0", "F(G(b)) == 1").replace("a == 0", "a == 1")
    )
    assert any("but the example of F at every point gives 0 there" in one for one in found), found


def test_an_example_of_another_way_is_passed_over_not_refused() -> None:
    """An example that does not meet what this way through a theorem is given is of another way:
    it is passed over, before its field values are held to a premise (review X5)."""
    from totum import everywhere, field, partials_at_most, unknown
    from totum.prover.core.given import _instance_counterexample

    a, c, y = unknown("a"), unknown("c"), unknown("y")
    V = field("V", "1", of=[y], order=1)
    low = everywhere(
        [partials_at_most(V(y), of=[y], orders=(0, 0), bound=c)], at=[y], example=[(V, 0)]
    ).premise
    example = [a == 0, c == 1, V(a) == Fraction(1, 2)]
    assert _instance_counterexample(example, [c > 2], [c - V(a) >= 0], (low,)) == (False, None)


SOME_BOUND = """
a, c, y, k, C = (unknown(n) for n in ("a", "c", "y", "k", "C"))
V = field("V", "1", of=[y], order=1)


@theorem(example=EXAMPLE)
def some_bound_on_the_slope():
    with given(k > 0):
        with stated("some C bounds the slope"):
            return same_for_all([C], of=[k], show=lambda: show(C - partial(V(a), a) >= 0))


@theorem
def trivial():
    with given(c > 0):
        return show(c**2 > 0)
"""
SOME_EXAMPLE = "[a == 0, k == 1, C == 1, partial(V(a), a) == 0]"


def test_numbers_the_same_for_all_around_a_stated_slope() -> None:
    """`same_for_all` around a stated `show` with a field's jet: the checker prints it (X6)."""
    words = said(written(SOME_BOUND, SOME_EXAMPLE))["some_bound_on_the_slope"]
    assert words == [
        "given: k > 0",
        "there is a number C, made of k alone, with which all that follows is so",
        "field V of (y) through order 1",
        "so: C - V(a) [jet y=1] >= 0",
    ]


def test_a_slope_past_the_order_inside_numbers_the_same_for_all_is_refused() -> None:
    """A forged file: the jet in the claim inside `same_for_all` is of order 2, past V's order 1."""
    forged = copy.deepcopy(written(SOME_BOUND, SOME_EXAMPLE))
    statement = forged["statements"][0]
    [jet] = [one["jet"] for one in statement["atoms"] if "jet" in one and one["jet"]["index"][0]]
    jet["index"] = [2]
    assert why(forged).endswith(
        "a jet index exceeds the field's declared order or has an invalid count"
    )
