"""Fields inside a definition (ADR 146).

`turn` follows a free oscillator for one turn and gathers a push F at its place: `turn.m(a, b)` is
the push gathered over a turn from (a, b), for any field F. Fix one F of the declaration, and the
definition is one of ADR 119's, its rates C^1 when each derivative of F there is of one order less
than F is declared through. Every claim is for every F that meets the premises. No fact ever ties
a value of F to a number of the definition: `_carried` makes no derivative of a field again. Each
way to break that is refused here, in the second checker's words, and by the prover. An open claim
may tie them, and be true: so where a statement is used, a field that its definitions hold stands
only for itself, as the forged files at the end show.
"""

import copy
from dataclasses import replace
from fractions import Fraction
from typing import Any

import pytest
from conftest import add_normalized_construction
from test_defined_numbers_in_claims import Data, number_of, problem, written

from totum import certificates
from totum.certificates.core import Polynomial, Refused
from totum.certificates.follow_keys import _carried, _key
from totum.certificates.follow_steps import _at_end
from totum.certificates.placed import Placed, _held_fields
from totum.certificates.polynomials import _atom
from totum.certificates.statement_reader import _read_statement
from totum.certificates.steps import Run
from totum.certificates.words import in_words
from totum.certificates.work import _TERM, _Budget, _opened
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


def test_claims_under_one_choice_say_that_a_held_field_is_defined_at_every_point() -> None:
    """Two claims about numbers under one choice, whose shared definition holds F: the field line
    above the claims says what the line of one such claim says, that F is defined at every point,
    as the definition's motion reads it there (review of PR 989). Without that, the words would
    speak of more fields than were checked."""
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
        a = next(n for n, one in enumerate(s.atoms) if one.name == "a")
        around = replace(
            about_numbers,
            rule="same_for_all",
            inner=None,
            always=[],
            given=[],
            chosen={a: []},
            fields_chosen={},
            follows=[],
        )
        views = [replace(around, inner=about_numbers, under_one_choice=[]) for _ in range(2)]
        lines = in_words(replace(around, under_one_choice=views))
    assert FIELD_LINE in lines and "field F of (q) through order 2" not in lines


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
    assert problem(program + pinned) == CHOSEN


PINNING = (
    TURN.replace(
        'turn = follow(\n    "turn", [(x, u), (u, -x), (m, F(x)), (s, 1)], of=[x1, u1],\n'
        "    start=[(x, x1), (u, u1), (m, 0), (s, 0)], clock=s, at_time=2 * pi_angle,\n)",
        'turn = follow(\n    "turn", [(x, u), (u, -x), (m, 0), (s, 1)], of=[x1, u1],\n'
        "    start=[(x, x1), (u, u1), (m, 0), (s, 0)], clock=s, until=F(x) + s - 1 >= 0,\n)",
    )
    + 'zz = unknown("zz")\n'
)

AS_A_POLYNOMIAL = """

@theorem
def pinned():
    with stated("there is a polynomial F with which zz never moves"):
        return same_for_all(
            [F], of=[], polynomial=[F],
            show=lambda: claimed_everywhere([F(q) ** 2 <= 1], at=[q], show=lambda: goes(
                [(a, 0), (b, 0), (zz, turn.end(s)(a, b))], [b > 0, zz == 0],
                [ending("e", says(always=[zz == 0]))], example=[a == 1, b == 1, zz == 0])),
        )
"""
"""W5-F1's mark on the chosen field: it is chosen all the same."""

IN_THE_SECOND_CLAIM = """

@theorem
def pinned():
    with stated("there is F with which zz never moves, and F is small"):
        return same_for_all(
            [F], of=[],
            show=lambda: [
                claimed_everywhere([F(q) ** 2 <= 1], at=[q], show=lambda: goes(
                    [(a, 0), (b, 0)], [b > 0],
                    [ending("e", says(always=[F(a) ** 2 <= 1]))], example=[a == 1, b == 1])),
                claimed_everywhere([F(q) ** 2 <= 1], at=[q], show=lambda: goes(
                    [(a, 0), (b, 0), (zz, turn.end(s)(a, b))], [b > 0, zz == 0],
                    [ending("e", says(always=[zz == 0]))], example=[a == 1, b == 1, zz == 0])),
            ],
        )
"""
"""W5-S: the definition is in the second claim alone, and the first holds it (ADR 140)."""


@pytest.mark.parametrize("pinned", [AS_A_POLYNOMIAL, IN_THE_SECOND_CLAIM])
def test_a_chosen_field_is_in_no_definition_with_the_other_pieces(
    pinned: str, monkeypatch: Any
) -> None:
    """A field said to be a polynomial, or chosen for several claims, is still chosen: the prover
    refuses it in a definition, and so does the second checker of the file it would write."""
    from totum.errors import ChemError
    from totum.language import choices

    assert problem(PINNING + pinned) == CHOSEN
    monkeypatch.setattr(choices, "_ask_no_chosen_field_inside", lambda *args: None)
    with pytest.raises(ChemError) as refusal:
        written(PINNING + pinned)
    assert str(refusal.value) == CHOSEN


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
    only the kinds of `_OWN`: no fact of a proof ties a value of F to a number of the definition.
    An open claim may, so `Placed` holds such a field to itself (see the forged files below)."""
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


# --- Each part of the key of a field's derivative (rule 4). ---


def read(data: Data, name: str) -> Any:
    with _opened(_Budget(10**9, "too much")):
        return _read_statement(data["statements"][number_of(data, name)])


@pytest.mark.parametrize("part", ["name", "index", "order", "unit", "coordinate unit", "arguments"])
def test_each_part_of_a_field_derivative_is_in_the_key(pushed: Data, part: str) -> None:
    """The field's name, the derivative's index, the field's order, its unit, the units of its
    coordinates and the arguments: change one, and the definition is another, as `Placed`
    reads a jet."""
    s = read(pushed, "the_mean_push_is_small")
    [d] = s.follows
    [number] = [n for n, one in enumerate(s.atoms) if one.jet is not None and n in rates(s, d)]
    one = s.atoms[number]
    jet = one.jet
    assert jet is not None
    other = {
        "name": replace(one, name="G"),
        "index": replace(one, jet=replace(jet, index=(1,))),
        "order": replace(one, jet=replace(jet, order=3)),
        "unit": replace(one, jet=replace(jet, dimension=(1, *jet.dimension[1:]))),
        "coordinate unit": replace(
            one,
            jet=replace(jet, coordinates=tuple((axis, (1, *u[1:])) for axis, u in jet.coordinates)),
        ),
        "arguments": replace(one, members=({((d.unknowns[1], 1),): 1},)),
    }[part]
    atoms = list(s.atoms)
    atoms[number] = other
    with _opened(_Budget(10**9, "too much")):
        assert _key(atoms, d) != _key(s.atoms, d)


def rates(s: Any, d: Any) -> set[int]:
    from totum.certificates.formulas import _reachable

    with _opened(_Budget(10**9, "too much")):
        return _reachable(s.atoms, *d.rates)


# --- `at_end` with the step itself: a cited motion with G is another; no claim with F is carried.

TOP_TURN = """
x, u, m, s = unknown("x"), unknown("u"), unknown("m"), unknown("s")
x1, u1, q = unknown("x1"), unknown("u1"), unknown("q")
a, b = unknown("a"), unknown("b")
F = field("F", "1", of=[q], order=2)
rates = [(x, u), (u, -1), (m, F(x)), (s, 1)]
turn = follow(
    "turn", rates, of=[x1, u1], start=[(x, x1), (u, u1**2 + 1), (m, 0), (s, 0)], clock=s,
    until=-u >= 0,
)


@theorem
def it_keeps_time():
    return lasts(rates, always=[], never_falls=[s >= 0])


@theorem
def at_the_top():
    # What is given fixes the arguments, as the definition's own `first` has them.
    with given(u1**2 + 1 > 0, x1**2 >= 0):
        return joined(
            [it_keeps_time], rates, once=[F(x) ** 2 + 1 > 0], start=turn.starts(), first=-u >= 0
        )


@theorem
def at_the_top_in_time():
    with given(u1**2 + 1 > 0, x1**2 >= 0):
        return joined([it_keeps_time], rates, once=[s >= 0], start=turn.starts(), first=-u >= 0)


@theorem
def its_numbers():
    with stated("its numbers are numbers"):
        return goes(
            [(a, 0), (b, 0)], [b > 0],
            [ending("they are", says(always=[
                turn.end(m)(a, b) ** 2 + turn.end(s)(a, b) ** 2 >= 0]))],
            example=[a == 1, b == 1],
        )
"""


def at_end_of(data: Data, cited: Data) -> None:
    """The step `at_end` of the goal's definition at (a, b), citing `at_the_top` as written in
    `cited`, as if `moving` had given the numbers at (a, b) a value."""
    s = read(data, "its_numbers")
    with _opened(_Budget(10**9, "too much")):
        other = _read_statement(cited)
        run = Run(s.atoms, [other])
        run.definitions = s.follows
        run.exist |= {n for n, one in enumerate(s.atoms) if one.follow is not None}
        [d] = s.follows
        by_name = {one.name: n for n, one in enumerate(other.atoms) if one.kind == "unknown"}
        names = [by_name.get(s.atoms[x].name) for x in (*d.unknowns, *d.arguments)]
        place = {one.name: n for n, one in enumerate(s.atoms) if one.kind == "unknown"}
        a, b = place["a"], place["b"]
        at = [[["1", [[a, 1]]]], [["1", [[b, 1]]]]]
        # What the cited statement is given, at (a, b), as facts of this proof.
        run.facts.append((">", {((b, 2),): Fraction(1), (): Fraction(1)}))
        run.facts.append((">=", {((a, 2),): Fraction(1)}))
        _at_end(run, ["at_end", 0, at, 0, names, [0, 1]])


@pytest.fixture(scope="module")
def topped() -> Data:
    return written(TOP_TURN)


def test_a_claim_with_a_field_at_the_end_is_not_carried(topped: Data) -> None:
    """The invariant, end to end: the cited `joined` is about this motion, with this F, and its
    claim `F(x)**2 + 1 > 0` at the end would tie a value of F to the definition's numbers.
    `_carried` refuses it."""
    cited = topped["statements"][number_of(topped, "at_the_top")]
    with pytest.raises(Refused, match="a kind that the motion does not take"):
        at_end_of(topped, cited)


def test_a_claim_with_no_field_at_the_end_is_carried(topped: Data) -> None:
    """The same step with a claim of `_OWN` atoms alone is taken: so what refuses the one above is
    the derivative of F in its claim, and nothing else."""
    at_end_of(topped, topped["statements"][number_of(topped, "at_the_top_in_time")])


def test_a_cited_motion_with_another_field_is_another_motion(topped: Data) -> None:
    """The same `joined`, with G in place of F: `_cited` compares the rates as written, a
    derivative by its field, and refuses it."""
    cited = copy.deepcopy(topped["statements"][number_of(topped, "at_the_top")])
    for one in cited["atoms"]:
        if "jet" in one:
            one["jet"]["name"] = "G"
    with pytest.raises(Refused, match="cites is about another motion, as written"):
        at_end_of(topped, cited)


# --- D6 across definitions, and `ends` in its own words. ---


def test_a_field_is_not_declared_over_another_definition_unknown() -> None:
    """`field F of (g2)` beside `motion other ...: g2 changes at the rate 1`: one name bound twice.
    The prover asks each definition alone, so the statement's rule refuses it as it is written."""
    other = """
g1, g2, k1 = unknown("g1"), unknown("g2"), unknown("k1")
other = follow("other", [(g1, 1), (g2, 1)], of=[k1], start=[(g1, 0), (g2, k1)], clock=g1, at_time=1)
"""
    program = TURN.replace(
        'F = field("F", "1", of=[q], order=2)', other + 'F = field("F", "1", of=[g2], order=2)'
    )
    claim = ONLY.replace(
        "turn.end(m)(a, b) ** 2 >= 0", "turn.end(m)(a, b) ** 2 + other.end(g2)(b) ** 2 >= 0"
    )
    with pytest.raises(NotWritten, match=COORDINATE):
        written(program + claim)


# --- An open claim may tie a held field to a number of the definition (found later, ADR 146). ---
#
# `impulse` of (x1) gathers the push F(x1) over one second, so `impulse.p(a)` is F(a) for every F:
# an open claim may say so, and it is true. When a claim is used, a field's jet in a claim about
# numbers could stand for any formula (`Placed`), as no proof ties a jet to such a number. An open
# claim is no proof: used with F(a) put in as F(a) + 1, it gave `-1 >= 0` "if what is open holds",
# and what is open holds. So a field that a definition of the used statement holds stands only for
# itself, at the arguments put in, as in a motion. No program can write such a file: the prover
# finds no example for a claim about numbers with a field at an unknown, so these are by hand.

NO_UNIT = [0, 0, 0, 0, 0, 0, 0]
SAME_FIELD = "used: a field in a motion may stand only for the same field"


def term(value: int, *factors: tuple[int, int]) -> list[Any]:
    return [str(value), [list(one) for one in factors]]


def field_of(name: str, argument: list[Any], index: int = 0) -> Data:
    """A derivative of a field of (q), q atom 3, through order 2, at a formula."""
    return {
        "jet": {
            "name": name,
            "coordinates": [[3, NO_UNIT]],
            "dimension": NO_UNIT,
            "order": 2,
            "arguments": [[NO_UNIT, argument]],
            "index": [index],
            "result_dimension": NO_UNIT,
        }
    }


def field_at(at: int, index: int = 0) -> Data:
    """A derivative of F of (q) at one atom."""
    return field_of("F", [term(1, (at, 1))], index)


def number_at(definition: int, at: int) -> Data:
    """The first number of a definition, at one atom."""
    return {"follow": [definition, 0, [[term(1, (at, 1))]], None]}


# 0 p, 1 s, 2 x1, 3 q, 4 F(x1), 5 a, 6 F(a), 7 impulse.p(a), 8 F'(x1), 9 F'(a)
IMPULSE_ATOMS = [
    {"name": "p"},
    {"name": "s"},
    {"name": "x1"},
    {"name": "q"},
    field_at(2),
    {"name": "a"},
    field_at(5),
    number_at(0, 5),
    field_at(2, 1),
    field_at(5, 1),
]
IN_THE_RATES = {
    "name": "impulse",
    "unknowns": [0, 1],
    "of": [2],
    "rates": [[term(1, (4, 1))], [term(1)]],
    "start": [[], []],
    "clock": 1,
    "until": [term(1, (1, 1)), term(-1)],
    "timed": True,
}
"""p changes at the rate F(x1) and s at 1, both from 0, until s is 1: p is F(x1)."""
IN_THE_START = {**IN_THE_RATES, "rates": [[], [term(1)]], "start": [[term(1, (4, 1))], []]}
"""p starts at F(x1) and never changes."""
# 10 n, 11 r, 12 x2, 13 impulse.p(x2), 14 wrap.n(a)
WRAP_ATOMS = [{"name": "n"}, {"name": "r"}, {"name": "x2"}, number_at(0, 12), number_at(1, 5)]
WRAP = {**IN_THE_RATES, "name": "wrap", "unknowns": [10, 11], "of": [12]}
WRAP |= {
    "rates": [[term(1, (13, 1))], [term(1)]],
    "clock": 11,
    "until": [term(1, (11, 1)), term(-1)],
}
"""n gathers impulse.p(x2) over one second (ADR 145): wrap.n(a) is F(a) too."""

# 10 p2, 11 s2, 12 x3, 13 F(x3), 14 F'(x3), 15 again.p(a)
AGAIN_ATOMS = [
    {"name": "p2"},
    {"name": "s2"},
    {"name": "x3"},
    field_at(12),
    field_at(12, 1),
    number_at(1, 5),
]
AGAIN = {**IN_THE_RATES, "name": "again", "unknowns": [10, 11], "of": [12]}
AGAIN |= {
    "rates": [[term(1, (13, 1))], [term(1)]],
    "clock": 11,
    "until": [term(1, (11, 1)), term(-1)],
}
"""A second definition that gathers F, at its own argument."""

SHAPES = {
    "rates": ([IN_THE_RATES], IMPULSE_ATOMS, 7),
    "start": ([IN_THE_START], IMPULSE_ATOMS, 7),
    "nested": ([IN_THE_RATES, WRAP], [*IMPULSE_ATOMS, *WRAP_ATOMS], 14),
    "twice": ([IN_THE_RATES, AGAIN], [*IMPULSE_ATOMS, *AGAIN_ATOMS], 15),
}
"""The definitions, the atoms, and the number that is F(a)."""


def numbers_statement(follows: list[Data], atoms: list[Data], **parts: Any) -> Data:
    found: Data = {
        "rule": "numbers",
        "given": [],
        "always": [],
        "start": [],
        "throughout": [],
        "goal": [],
        "witness": [],
        "follows": copy.deepcopy(follows),
        "atoms": copy.deepcopy(atoms),
    }
    found.update(parts)
    return found


def tied(shape: str) -> Data:
    """The open `N - F(a) >= 0` and `F(a) - N >= 0`, with N the number that is F(a): both true
    of every F."""
    follows, atoms, number = SHAPES[shape]
    return numbers_statement(
        follows,
        atoms,
        open="the impulse of F over one second is F",
        always=[
            [">=", [term(1, (number, 1)), term(-1, (6, 1))]],
            [">=", [term(1, (6, 1)), term(-1, (number, 1))]],
        ],
    )


def used(shape: str, f_of_a: list[Any], total: list[Any], *, at_b: bool = False) -> Data:
    """Both claims used and added, to show `total >= 0`. In the first, `f_of_a` is put in for
    F(a). With `at_b`, both are used at b, and in the second F(a) and the number are put in as
    F(b) and the number at b. `b`, F(b) and the number at b are atoms of this statement."""
    follows, atoms, number = SHAPES[shape]
    n = len(atoms)
    b, f_of_b, number_of_b = n, n + 1, n + 2
    here = [*atoms, {"name": "b"}, field_at(b), number_at(len(follows) - 1, b)]
    as_it_is: list[Any] = [None] * n
    as_it_is[5] = [term(1, (b if at_b else 5, 1))]
    as_it_is[6] = [term(1, (f_of_b if at_b else 6, 1))]
    as_it_is[number] = [term(1, (number_of_b if at_b else number, 1))]
    first = copy.deepcopy(as_it_is)
    first[6] = f_of_a
    return numbers_statement(
        follows,
        here,
        always=[[">=", total]],
        proofs=[
            [
                ["use", 0, 0, first, [], []],
                ["use", 0, 1, as_it_is, [], []],
                ["sum", ">=", total, [["1", [0], []], ["1", [1], []]]],
            ]
        ],
    )


def file_of(*statements: Data) -> Data:
    names = ["impulse_is_f", "used"]
    return add_normalized_construction(
        {
            "format": 2,
            "theorems": [
                {"name": name, "file": "", "shows": [n]}
                for n, name in enumerate(names[: len(statements)])
            ],
            "statements": list(statements),
        }
    )


@pytest.mark.parametrize("at_b", [False, True], ids=["at a", "at b"])
@pytest.mark.parametrize("shape", list(SHAPES))
def test_a_held_field_stands_for_itself_when_an_open_claim_is_used(shape: str, at_b: bool) -> None:
    """With F(a) put in as itself, or as F(b) where a is put in as b, the claims add up to
    `0 >= 0`, which is taken, resting on what is open."""
    f_of_a = [term(1, (len(SHAPES[shape][1]) + 1 if at_b else 6, 1))]
    checked = certificates.check(file_of(tied(shape), used(shape, f_of_a, [], at_b=at_b)))
    assert checked.problems == []
    [lines] = [lines for name, [lines], _ in checked.resting if name == "used"]
    assert lines[-1] == "so: 0 >= 0"


@pytest.mark.parametrize("shape", list(SHAPES))
def test_a_held_field_stands_for_no_other_formula_when_an_open_claim_is_used(shape: str) -> None:
    """With F(a) put in as F(a) + 1 they would add up to `-1 >= 0`: refused, with the field in the
    rates, in the start, or in a definition that another one holds."""
    data = file_of(tied(shape), used(shape, [term(1, (6, 1)), term(1)], [term(-1)]))
    assert certificates.check(data).problems == [SAME_FIELD]


@pytest.mark.parametrize("shape", list(SHAPES))
def test_a_held_field_is_not_put_in_at_other_arguments(shape: str) -> None:
    """Used at b, with F(a) left as F(a) in the first: it would read `N(b) - F(a) >= 0`, and the
    two would add up to `F(b) - F(a) >= 0`, which is false of most F."""
    f_of_b = len(SHAPES[shape][1]) + 1
    total = [term(1, (f_of_b, 1)), term(-1, (6, 1))]
    data = file_of(tied(shape), used(shape, [term(1, (6, 1))], total, at_b=True))
    assert certificates.check(data).problems == [
        "used: a field in a motion is put in at other arguments"
    ]


def test_a_field_that_no_definition_holds_is_read_as_before() -> None:
    """The same claims with no definition, `F(a) - c >= 0` and `c - F(a) >= 0` of an unknown c,
    are false of most F: a shown one could never tie them, and an open one is read as it was."""
    open_claim = tied("rates")
    del open_claim["follows"]
    open_claim["atoms"][7] = {"name": "c"}
    using = used("rates", [term(1, (6, 1)), term(1)], [term(-1)])
    del using["follows"]
    using["atoms"][7] = {"name": "c"}
    using["atoms"][-1] = {"name": "d"}
    checked = certificates.check(file_of(open_claim, using))
    assert checked.problems == []
    [lines] = [lines for name, [lines], _ in checked.resting if name == "used"]
    assert lines[-1] == "so: -1 >= 0"


def around_by_one_choice(statement: Data, *, two: bool) -> Data:
    """The open claims inside `same_for_all`, with z, made of a, chosen: as one claim, or as two
    claims under one choice (ADR 140), whose definitions are written in the first."""
    inner = {key: value for key, value in statement.items() if key != "atoms"}
    atoms = [*statement["atoms"], {"name": "z"}]
    z = len(atoms) - 1
    inner["always"] = [[kind, [*of, term(1, (z, 2))]] for kind, of in inner["always"]]
    claims: Any = inner
    if two:
        first, second = copy.deepcopy(inner), copy.deepcopy(inner)
        first["always"], second["always"] = inner["always"][:1], inner["always"][1:]
        del second["follows"]
        claims = [{"inner": first}, {"inner": second}]
    return {
        "rule": "same_for_all",
        "open": statement["open"],
        "atoms": atoms,
        "inner": claims,
        "chosen": [[z, [5]]],
    }


def normalized_inside(data: Data) -> Data:
    for one in data["statements"]:
        if one["rule"] == "same_for_all":
            one["construction"] = []
            inside = one["inner"] if isinstance(one["inner"], list) else [{"inner": one["inner"]}]
            for claim in inside:
                add_normalized_construction({"statements": [claim["inner"]]})
    return data


@pytest.mark.parametrize("two", [False, True], ids=["one claim", "two claims under one choice"])
def test_an_open_claim_around_which_numbers_are_chosen_is_not_used(two: bool) -> None:
    """The same claims inside `same_for_all`, whose definitions sit in the statement inside: it
    rests on what is open on its own, and no proof may use it at one moment."""
    around = around_by_one_choice(tied("rates"), two=two)
    using = used("rates", [term(1, (6, 1)), term(1)], [term(-1)])
    using["atoms"].append({"name": "z"})
    for step in using["proofs"][0][:2]:
        step[3].append(None)
    if two:
        using["proofs"][0][1][2] = 0
    alone = certificates.check(normalized_inside(file_of(copy.deepcopy(around))))
    assert alone.problems == [] and [one[0] for one in alone.resting] == ["impulse_is_f"]
    data = normalized_inside(file_of(around, using))
    assert certificates.check(data).problems == [
        "used: only a claim about every number or a checked row or start can be used at one moment"
    ]


@pytest.mark.parametrize("where", ["inner", "under one choice", "asked"])
def test_a_held_field_stands_for_itself_wherever_the_definitions_are_read(where: str) -> None:
    """`Placed` reads the fields that the definitions of the statement hold, and those of each
    statement inside it, where `same_for_all` and a question read them: a statement placed with
    its definitions inside is held to the same rule, so no later rule that places one can miss
    it."""
    data = file_of(tied("rates"), used("rates", [term(1, (6, 1)), term(1)], [term(-1)]))
    with _opened(_Budget(10**9, "too much")):
        there, here = (_read_statement(one) for one in data["statements"])
        around = replace(there, follows=[], held=frozenset())
        inside = {
            "inner": replace(around, inner=there),
            "under one choice": replace(around, under_one_choice=[replace(there, inner=there)]),
            "asked": replace(around, asked=there),
        }[where]
        run = Run(here.atoms, [inside])
        run.definitions = here.follows
        run.exist |= set(range(len(here.atoms)))
        # The number itself is left out: only the field's jet is put in.
        first = [*data["statements"][1]["proofs"][0][0][3][:7], None, None, None]
        with pytest.raises(Refused) as refusal:
            Placed(run, inside, first)
    assert str(refusal.value) == "a field in a motion may stand only for the same field"


@pytest.mark.parametrize("shape", ["rates", "nested", "twice", "none"])
def test_the_held_fields_cost_a_term_each_and_nothing_without_one(shape: str) -> None:
    """ADR 129: a statement whose definitions hold no field spends exactly what it spent before,
    and one with them a term for each field held, however many definitions hold it: in `twice`,
    two hold F."""
    statement = tied("rates" if shape == "none" else shape)
    if shape == "none":
        del statement["follows"]
        statement["atoms"][7] = {"name": "c"}
    data = file_of(statement)
    with _opened(_Budget(10**9, "too much")) as budget:
        s = _read_statement(data["statements"][0])
        before = budget.left
        found = _held_fields(s)
        spent = before - budget.left
    assert (found, spent) == ((set(), 0) if shape == "none" else ({"F"}, _TERM))
    assert sum("F" in one.fields for one in s.follows) == {"twice": 2, "none": 0}.get(shape, 1)


@pytest.mark.parametrize("asks", ["no field", "a held field"])
def test_what_a_question_asks_costs_nothing_without_a_held_field(asks: str) -> None:
    """A statement around one inside it, as a question about a motion is around what it asks:
    with no field held anywhere it spends nothing more (ADR 129), and with one the statement
    inside and the name are each a term."""
    free = tied("rates")
    del free["follows"]
    free["atoms"][7] = {"name": "c"}
    data = file_of(free, tied("rates"))
    with _opened(_Budget(10**9, "too much")) as budget:
        around, holding = (_read_statement(one) for one in data["statements"])
        s = replace(around, asked=around if asks == "no field" else holding)
        before = budget.left
        found = _held_fields(s)
        spent = before - budget.left
    assert (found, spent) == ((set(), 0) if asks == "no field" else ({"F"}, 2 * _TERM))


# --- Other places of a held field (review of the fix): only in `until`, at a constant, and inside
# the argument of another field. Each is used once with one jet shifted, and once as it is. ---


def with_next(atoms: list[Data]) -> list[Data]:
    """The atoms, and after them the next derivative of each field's value, which the walk of a
    definition's rates asks for."""
    found = list(atoms)
    for one in atoms:
        if "jet" in one and one["jet"]["index"] == [0]:
            following = copy.deepcopy(one)
            following["jet"]["index"] = [1]
            found.append(following)
    return found


def alone(n: int) -> list[Any]:
    return [term(1, (n, 1))]


ONCE = {
    "name": "same",
    "unknowns": [0, 1],
    "of": [2],
    "rates": [alone(4), [term(1)]],
    "start": [[], []],
    "clock": 1,
    "until": [term(1, (1, 1)), term(-1)],
    "timed": True,
}
"""m gathers atom 4 over one second, with s its clock."""

PLACES = {
    # s ends when s - 1 - F(x1)^2 >= 0, so N(a) is 1 + F(a)^2; F(a) shifted by 1 gives -2 F(a) - 1.
    "until": (
        [
            {"name": "s"},
            {"name": "x1"},
            {"name": "w"},
            {"name": "q"},
            field_at(1),
            {"name": "a"},
            field_at(5),
            number_at(0, 5),
        ],
        {
            "name": "same",
            "unknowns": [0],
            "of": [1],
            "rates": [[term(1)]],
            "start": [[]],
            "clock": 0,
            "until": [term(1, (0, 1)), term(-1), term(-1, (4, 2))],
        },
        [
            [">=", [term(1, (7, 1)), term(-1), term(-1, (6, 2))]],
            [">=", [term(1), term(1, (6, 2)), term(-1, (7, 1))]],
        ],
        [5, 6, 7],
        {6: [term(1, (6, 1)), term(1)]},
        [term(-2, (6, 1)), term(-1)],
    ),
    # m gathers F(0), so N(a) is F(0); F(0) shifted by 1 gives -1.
    "at a constant": (
        [
            {"name": "m"},
            {"name": "s"},
            {"name": "x1"},
            {"name": "q"},
            field_of("F", []),
            {"name": "a"},
            number_at(0, 5),
        ],
        ONCE,
        [[">=", [term(1, (6, 1)), term(-1, (4, 1))]], [">=", [term(1, (4, 1)), term(-1, (6, 1))]]],
        [4, 5, 6],
        {4: [term(1, (4, 1)), term(1)]},
        [term(-1)],
    ),
    # m gathers F(G(x1)): G is held too, through F's argument. G(a) put in as G(a) + 1 and F(G(a))
    # as F(G(a) + 1) would fit if only F were held, and gives F(G(a)) - F(G(a) + 1) >= 0.
    "inside another field": (
        [
            {"name": "m"},
            {"name": "s"},
            {"name": "x1"},
            {"name": "q"},
            field_of("G", alone(2)),
            field_of("F", alone(4)),
            {"name": "a"},
            field_of("G", alone(6)),
            field_of("F", alone(7)),
            number_at(0, 6),
            field_of("F", [term(1, (7, 1)), term(1)]),
        ],
        {**ONCE, "rates": [alone(5), [term(1)]]},
        [[">=", [term(1, (9, 1)), term(-1, (8, 1))]], [">=", [term(1, (8, 1)), term(-1, (9, 1))]]],
        [6, 7, 8, 9],
        {7: [term(1, (7, 1)), term(1)], 8: alone(10)},
        [term(1, (8, 1)), term(-1, (10, 1))],
    ),
}
"""The atoms, the definition, the open claims, the atoms that are put in as they are, the shift of
the first use, and what the two then add up to."""


def placed_file(place: str, *, shifted: bool) -> Data:
    """Both open claims used and added: the first with the shift put in, or as it is."""
    atoms, definition, claims, kept, shift, total = PLACES[place]
    every = with_next(atoms)
    open_claim = numbers_statement([definition], every, open="true of every F", always=claims)
    as_it_is: list[Any] = [None] * len(every)
    for n in kept:
        as_it_is[n] = alone(n)
    first = copy.deepcopy(as_it_is)
    if shifted:
        for n, formula in shift.items():
            first[n] = formula
    added = total if shifted else []
    using = numbers_statement(
        [definition],
        every,
        always=[[">=", added]],
        proofs=[
            [
                ["use", 0, 0, first, [], []],
                ["use", 0, 1, as_it_is, [], []],
                ["sum", ">=", added, [["1", [0], []], ["1", [1], []]]],
            ]
        ],
    )
    return file_of(open_claim, using)


@pytest.mark.parametrize("place", list(PLACES))
def test_a_held_field_anywhere_in_a_definition_stands_for_itself(place: str) -> None:
    """Used as they are, the claims add up to `0 >= 0`, which is taken. With one jet shifted they
    would add up to what is false of most F: refused, in `until`, at a constant argument, and
    inside another field's argument, where the inner field is held too."""
    checked = certificates.check(placed_file(place, shifted=False))
    assert checked.problems == []
    [lines] = [lines for name, [lines], _ in checked.resting if name == "used"]
    assert lines[-1] == "so: 0 >= 0"
    assert certificates.check(placed_file(place, shifted=True)).problems == [SAME_FIELD]
