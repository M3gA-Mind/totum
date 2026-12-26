"""Fields inside a definition (ADR 146).

`turn` follows a free oscillator for one turn and gathers a push F at its place: `turn.m(a, b)` is
the push gathered over a turn from (a, b), for any field F. Fix one F of the declaration, and the
definition is one of ADR 119's, its rates C^1 when each derivative of F there is of one order less
than F is declared through. Every claim is for every F that meets the premises. No fact ever ties
a value of F to a number of the definition: `_carried` makes no derivative of a field again. Each
way to break that is refused here, in the second checker's words, and by the prover.
"""

import copy
import re
from dataclasses import replace

import pytest
from test_defined_numbers_in_claims import Data, number_of, problem, written

from totum import certificates
from totum.certificates.core import Polynomial, Refused
from totum.certificates.follow_keys import _carried
from totum.certificates.polynomials import _atom
from totum.certificates.statement_reader import _read_statement
from totum.certificates.words import in_words
from totum.certificates.work import _Budget, _opened
from totum.prover.witness.table import NotWritten

# The programs are proved once, in one process, for all the tests that change what they wrote.
pytestmark = pytest.mark.xdist_group("fields_inside_a_definition")

TURN = """
x, u, m, s = unknown("x"), unknown("u"), unknown("m"), unknown("s")
x1, u1, q = unknown("x1"), unknown("u1"), unknown("q")
a, b, eps = unknown("a"), unknown("b"), unknown("eps")
F = field("F", "1", of=[q], order=2)
turn = follow(
    "turn", [(x, u), (u, -x), (m, F(x)), (s, 1)], of=[x1, u1],
    start=[(x, x1), (u, u1), (m, 0), (s, 0)], clock=s, at_time=2 * pi_angle,
)


@theorem
def trivial():
    with given(b > 0):
        return show(b**2 > 0)
"""

SMALL = """
@theorem
def the_mean_push_is_small():
    with given(eps > 0):
        with everywhere([F(q) ** 2 <= eps**2], at=[q], example=[(F, 0)]):
            with stated("the push gathered over one turn is at most 2 pi eps"):
                return goes(
                    [(a, 0), (b, 0)],
                    [eps > 0],
                    [ending("small", says(always=[
                        4 * pi_angle**2 * eps**2 - turn.end(m)(a, b) ** 2 >= 0]))],
                    example=[a == 1, b == 1, eps == 1],
                )
"""

ONLY = """
@theorem
def a_number():
    with stated("the gathered push is a number"):
        return goes(
            [(a, 0), (b, 0)], [b > 0],
            [ending("e", says(always=[turn.end(m)(a, b) ** 2 >= 0]))], example=[a == 1, b == 1],
        )
"""

QUESTION = """
zz = unknown("zz")


@theorem
def does_it_stay_above():
    with stated("whether the gathered push stays above zz"):
        return whether(
            lambda by: goes(
                [(a, 0), (b, 0), (zz, 0)], [b > 0, zz == 0],
                [ending("above", says(always=[turn.end(m)(a, b) - zz >= 0]))], by=by,
            )
        )
"""

FIELD_LINE = "field F of (q) through order 2, defined at every point"
TURN_LINE = (
    "motion turn of (x1, u1): x changes at the rate u, u changes at the rate -x, m changes at the "
    "rate F(x), s changes at the rate 1 (its clock); at first: x - x1 == 0 and u - u1 == 0 and "
    "m == 0 and s == 0; it ends at the moment s is 2 * pi"
)
ORDER = (
    "in a motion that defines numbers, a field needs one order more than its derivatives there: "
    "declare it so"
)
CHOSEN = (
    "a field that same_for_all chooses is in no motion that defines numbers, so far: a choice "
    "could leave its numbers with no value"
)
COORDINATE = (
    "a field's coordinate is no unknown or argument of a motion that defines numbers: name it apart"
)
NO_SIDE_NO = (
    "in a question, a number of a motion that holds a field has no side no yet: the answer no "
    "needs its ends, which a lasts_for cannot give"
)


def resting_words(data: Data, name: str) -> list[str]:
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    [lines] = [lines for theirs, [lines], _ in checked.resting if theirs == name]
    return lines


@pytest.fixture(scope="module")
def pushed() -> Data:
    return written(TURN + SMALL)


def test_a_field_with_a_premise_is_in_a_definition(pushed: Data) -> None:
    """The field prints first, the definition reads it at its own state, and the premise
    narrows which F the claim is about."""
    lines = resting_words(pushed, "the_mean_push_is_small")
    assert lines[:2] == [FIELD_LINE, TURN_LINE]
    assert "at every point q: eps**2 - F(q)**2 >= 0" in lines
    assert lines[-1] == "from the start on: 4 * eps**2 * pi**2 - turn.m(a, b)**2 >= 0"


def test_a_field_only_inside_a_definition_prints_its_line() -> None:
    lines = resting_words(written(TURN + ONLY), "a_number")
    assert lines[0] == FIELD_LINE


def test_in_a_claim_about_numbers_the_field_is_defined_at_every_point() -> None:
    """The definition's motion reads F at every point it passes, so in a claim about numbers too F
    is a function, not free numbers at points, and the words say so; a claim about numbers whose
    definitions hold no field prints its field line as before (ADR 71). No program can show such a
    claim yet (it has no `ends`), so the statement is read from a goal and asked as one about
    numbers."""
    data = written(TURN + ONLY)
    with _opened(_Budget(10**9, "too much")):
        s = _read_statement(data["statements"][number_of(data, "a_number")])
        claim = s.endings[0].says[0].always
        about_numbers = replace(
            s,
            rule="numbers",
            rates={},
            fixed=set(),
            endings=[],
            always=claim,
            start=[],
            given=s.start,
        )
        assert in_words(about_numbers)[0] == FIELD_LINE
        held = [replace(one, fields=frozenset()) for one in about_numbers.follows]
        assert in_words(replace(about_numbers, follows=held))[0] == "field F of (q) through order 2"


def test_a_field_in_the_start_of_a_definition() -> None:
    """A ball thrown up from any ground G(x1): the start holds the field."""
    program = TURN.replace("(x, x1), (u, u1)", "(x, G(x1)), (u, u1)").replace(
        'F = field("F", "1", of=[q], order=2)',
        'F = field("F", "1", of=[q], order=2)\nG = field("G", "1", of=[q], order=1)',
    )
    lines = resting_words(written(program + ONLY), "a_number")
    assert "x - G(x1) == 0" in next(line for line in lines if line.startswith("motion turn"))


def test_the_derivatives_of_a_definition_hold_the_next_derivative_of_its_field() -> None:
    program = TURN.replace(
        "clock=s, at_time=2 * pi_angle,",
        "clock=s, at_time=2 * pi_angle, along=[(x1, [(x, dx), (u, du), (m, dm)])],",
    ).replace(
        'a, b, eps = unknown("a")',
        'dx, du, dm = unknown("dx"), unknown("du"), unknown("dm")\na, b, eps = unknown("a")',
    )
    lines = resting_words(written(program + ONLY), "a_number")
    assert "dm changes at the rate dx * F(x) [jet q=1]" in next(
        line for line in lines if line.startswith("motion turn")
    )


def test_a_field_in_a_definition_needs_one_order_more_than_its_derivatives() -> None:
    """In the rates, the prover says it in ADR 112's words; in the start, which no walk
    differentiates without derivatives, the direct rule says it (ADR 146, D3)."""
    in_a_rate = TURN.replace("(m, F(x))", "(m, partial(F(x), x))").replace("order=2", "order=1")
    assert problem(in_a_rate + ONLY) == (
        "field F is in a rate with derivatives of order 1, so it needs order 2 for the motion "
        "from a start to be one: declare it so"
    )
    in_the_start = (
        TURN.replace("(x, x1), (u, u1)", "(x, F(x1)), (u, u1)")
        .replace("order=2", "order=0")
        .replace("(m, F(x))", "(m, 0)")
    )
    assert problem(in_the_start + ONLY) == ORDER


def test_a_chosen_field_is_in_no_definition() -> None:
    """A choice could make the definition have no value anywhere, and the goal then speaks of no
    motion; and the definition's block would print before the line that binds the field."""
    program = TURN.replace(
        'turn = follow(\n    "turn", [(x, u), (u, -x), (m, F(x)), (s, 1)], of=[x1, u1],\n'
        "    start=[(x, x1), (u, u1), (m, 0), (s, 0)], clock=s, at_time=2 * pi_angle,\n)",
        'turn = follow(\n    "turn", [(x, u), (u, -x), (m, 0), (s, 1)], of=[x1, u1],\n'
        "    start=[(x, x1), (u, u1), (m, 0), (s, 0)], clock=s, until=F(x) + s - 1 >= 0,\n)",
    )
    pinned = """
zz = unknown("zz")


@theorem
def pinned():
    with stated("there is F with which zz never moves"):
        return same_for_all(
            [F], of=[],
            show=lambda: claimed_everywhere([F(q) ** 2 <= 1], at=[q], show=lambda: goes(
                [(a, 0), (b, 0), (zz, turn.end(s)(a, b))], [b > 0, zz == 0],
                [ending("e", says(always=[zz == 0]))], example=[a == 1, b == 1, zz == 0])),
        )
"""
    with pytest.raises(NotWritten, match=re.escape(CHOSEN)):
        written(program + pinned)


def test_a_field_is_not_declared_over_a_definition_own_unknown() -> None:
    """`field F of (x)` and then `x changes at the rate ...`: one name bound twice."""
    over_x = TURN.replace(
        'F = field("F", "1", of=[q], order=2)', 'F = field("F", "1", of=[x], order=2)'
    )
    assert problem(over_x + ONLY) == COORDINATE


def test_a_premise_is_not_at_a_definition_own_unknown() -> None:
    """`at every point x` and `x changes at the rate ...` beside it: the derivative F(x) of the
    definition's rate would be the premise's too."""
    at_x = """
@theorem
def at_its_unknown():
    with everywhere([F(x) ** 2 <= 1], at=[x], example=[(F, 0)]):
        with stated("the gathered push is a number"):
            return goes(
                [(a, 0), (b, 0)], [b > 0],
                [ending("e", says(always=[turn.end(m)(a, b) ** 2 >= 0]))], example=[a == 1, b == 1],
            )
"""
    with pytest.raises(NotWritten, match="in another part of the statement"):
        written(TURN + at_x)


def test_a_question_holds_no_definition_with_a_field() -> None:
    """Its side no would need the definition's `ends`, which no `lasts_for` with a field gives."""
    assert problem(TURN + QUESTION) == NO_SIDE_NO


def test_no_value_of_a_field_is_carried_into_a_fact(pushed: Data) -> None:
    """`at_end`, `jet` and a cited `given` carry what they cite by `_carried`, which makes again
    only the kinds of `_OWN`: no fact of a proof ties a value of F to a number of the definition,
    so a claim about numbers that reads F's jets as any numbers (`Placed`) stays sound."""
    with _opened(_Budget(10**9, "too much")):
        s = _read_statement(pushed["statements"][number_of(pushed, "the_mean_push_is_small")])
        [d] = s.follows
        put: dict[int, Polynomial] = {x: _atom(x) for x in (*d.unknowns, *d.arguments)}
        with pytest.raises(Refused, match="a kind that the motion does not take"):
            _carried(s.atoms, s.atoms, d.rate(d.unknowns[2]), put)


def test_the_key_holds_the_field_declaration(pushed: Data) -> None:
    """A definition with F of order 2, and one with F of order 3, are two definitions."""

    def key(data: Data) -> tuple[object, ...]:
        statement = data["statements"][number_of(data, "the_mean_push_is_small")]
        with _opened(_Budget(10**9, "too much")):
            s = _read_statement(statement)
        [found] = {one.follow.key for one in s.atoms if one.follow is not None}
        return found

    other = copy.deepcopy(pushed)
    statement = other["statements"][number_of(other, "the_mean_push_is_small")]
    for one in statement["atoms"]:
        if "jet" in one:
            one["jet"]["order"] = 3
    assert key(pushed) != key(other)
