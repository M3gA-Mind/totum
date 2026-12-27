"""Definitions whose rates hold numbers of an earlier definition (ADR 145).

`top` is the free flight of a ball thrown up from (y1, v1) until it stops rising, and `top.s(y1,
v1)` the time it takes. `drift` holds p and w still and gathers that time for one unit of its
clock, so `drift.z(a, b)` is `top.s(a, b)`. Its rate is a number of another definition, at its own
unknowns, by its value: so its rates are C^1 where they have a value, and ADR 119's argument holds
for it. Each way to break that is refused here, by the second checker in a file changed by hand,
with its exact words, and by the prover where a program can say it.
"""

import copy
from dataclasses import replace
from typing import Any

import pytest
from test_defined_numbers_in_claims import Data, alone, atom, forged, number_of, problem, written

from totum import certificates
from totum.certificates.core import Polynomial, Refused
from totum.certificates.follow_keys import _carried, _key
from totum.certificates.follow_steps import _jet
from totum.certificates.polynomials import _atom
from totum.certificates.statement_reader import _read_statement
from totum.certificates.steps import Run
from totum.certificates.work import _Budget, _opened

# The programs are proved once, in one process, for all the tests that change what they wrote.
pytestmark = pytest.mark.xdist_group("definitions_inside_rates")

TOP = """
y, v, s = unknown("y"), unknown("v"), unknown("s")
y1, v1 = unknown("y1"), unknown("v1")
top = follow(
    "top", [(y, v), (v, -1), (s, 1)], of=[y1, v1], start=[(y, y1), (v, v1), (s, 0)], clock=s,
    until=-v >= 0,
)
p, w, z, c, p1, w1 = (unknown(n) for n in ("p", "w", "z", "c", "p1", "w1"))
a, b = unknown("a"), unknown("b")


@theorem
def trivial():
    with given(b > 0):
        return show(b**2 > 0)
"""

DRIFT = """
drift = follow(
    "drift", [(p, 0), (w, 0), (z, top.end(s)(p, w)), (c, 1)], of=[p1, w1],
    start=[(p, p1), (w, w1), (z, 0), (c, 0)], clock=c, at_time=1,
)
"""

GOAL = """
@theorem
def the_gathered_time():
    with stated("one unit of time gathers the time to the top"):
        return goes(
            [(a, 0), (b, 0)],
            [b > 0],
            [ending("it is the time", says(always=[drift.end(z)(a, b) - top.end(s)(a, b) == 0]))],
            example=[a == 1, b == 1],
        )
"""

TANGENTS = """
dy, dv, ey, ev = unknown("dy"), unknown("dv"), unknown("ey"), unknown("ev")
top = follow(
    "top", [(y, v), (v, -1), (s, 1)], of=[y1, v1], start=[(y, y1), (v, v1), (s, 0)], clock=s,
    until=-v >= 0, along=[(y1, [(y, dy), (v, dv)]), (v1, [(y, ey), (v, ev)])],
)
dp, dw, dz = unknown("dp"), unknown("dw"), unknown("dz")
drift = follow(
    "drift", [(p, 0), (w, 0), (z, top.end(s)(p, w)), (c, 1)], of=[p1, w1],
    start=[(p, p1), (w, w1), (z, 0), (c, 0)], clock=c, at_time=1,
    along=[(w1, [(p, dp), (w, dw), (z, dz)])],
)


@theorem
def it_grows_with_the_speed():
    with stated("the derivative of the gathered time in the speed is 1"):
        return goes(
            [(a, 0), (b, 0)],
            [b > 0],
            [ending("it is one", says(always=[drift.end(z, by=w1)(a, b) - 1 == 0]))],
            example=[a == 1, b == 1],
        )
"""

NAME = "the_gathered_time"
TOP_WORDS = (
    "motion top of (y1, v1): y changes at the rate v, v changes at the rate -1, s changes at the "
    "rate 1 (its clock); at first: y - y1 == 0 and v - v1 == 0 and s == 0; it ends at the first "
    "moment at which -v >= 0"
)
DRIFT_WORDS = (
    "motion drift of (p1, w1): p changes at the rate 0, w changes at the rate 0, z changes at the "
    "rate top.s(p, w), c changes at the rate 1 (its clock); at first: p - p1 == 0 and w - w1 == 0 "
    "and z == 0 and c == 0; it ends at the moment c is 1"
)
BEFORE = "a definition holds only numbers of definitions before it, so far"
BY_VALUE = (
    "a definition holds a number of another by its value, of that motion itself, so far: a "
    "derivative, or the value of a derivative of its motion, needs a definition of order 2"
)
PLAIN = (
    "in a definition, a number of another is at arguments made of plain unknowns alone, so far: "
    "make any other argument a plain unknown of its own, with its rate"
)
IN_ITS_RATES = "a number of another motion in where a definition ends is in its rates too"
ELSEWHERE = (
    "an unknown or an argument of a motion that defines numbers is in another part of the statement"
)
AT_ITS_OWN = (
    "a step is about a number at the unknowns of a motion that defines numbers, which only that "
    "motion's own rates speak of"
)
NO_SIDE_NO = (
    "in a question, a number of a definition whose rates hold another's numbers has no side no "
    "yet: the answer no needs its ends, which a lasts_for cannot give"
)


@pytest.fixture(scope="module")
def drifting() -> Data:
    return written(TOP + DRIFT + GOAL)


@pytest.fixture(scope="module")
def tangents() -> Data:
    return written(TOP + TANGENTS)


def resting_words(data: Data, name: str) -> list[str]:
    """What the second checker prints for a stated theorem."""
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    [lines] = [lines for theirs, [lines], _ in checked.resting if theirs == name]
    return lines


def inner(statement: Data, *arguments: str) -> int:
    """The atom of `top.s` at plain unknowns of the statement."""
    at = [alone(atom(statement, one)) for one in arguments]
    [found] = [
        n
        for n, one in enumerate(statement["atoms"])
        if one.get("follow") is not None and one["follow"] == [0, 2, at, None]
    ]
    return found


# --- What a nested definition is, and how it prints. ---


def test_a_definition_holds_a_number_of_an_earlier_one_by_its_value(drifting: Data) -> None:
    """The inner block prints first, and the outer's rate holds the inner number at its own
    unknowns: nothing in the words is new."""
    lines = resting_words(drifting, NAME)
    assert lines[0] == TOP_WORDS
    assert lines[2] == DRIFT_WORDS
    assert lines[-1] == "from the start on: drift.z(a, b) - top.s(a, b) == 0"


def test_the_outer_derivative_holds_the_inner_first_derivatives(tangents: Data) -> None:
    """With `along`, the outer's tangent rates hold the inner's first jets, at the same
    arguments: they have a value wherever the inner number does."""
    lines = resting_words(tangents, "it_grows_with_the_speed")
    [outer] = [line for line in lines if line.startswith("motion drift")]
    assert (
        "dz changes at the rate dp * top.s(p, w) [jet y1=1] + dw * top.s(p, w) [jet v1=1]" in outer
    )


def test_a_chain_of_three_definitions_states() -> None:
    chain = """
q, r, e, k, q1, r1 = (unknown(n) for n in ("q", "r", "e", "k", "q1", "r1"))
again = follow(
    "again", [(q, 0), (r, 0), (e, drift.end(z)(q, r) + top.end(y)(r, q)), (k, 1)], of=[q1, r1],
    start=[(q, q1), (r, r1), (e, 0), (k, 0)], clock=k, at_time=1,
)


@theorem
def three():
    with stated("the third gathers the second"):
        return goes(
            [(a, 0), (b, 0)], [b > 0],
            [ending("it is", says(always=[again.end(e)(a, b) ** 2 >= 0]))],
            example=[a == 1, b == 1],
        )
"""
    lines = resting_words(written(TOP + DRIFT + chain), "three")
    blocks = [line.split(" of ")[0] for line in lines if line.startswith("motion ")]
    assert blocks == ["motion top", "motion drift", "motion again"]


def test_a_name_over_an_inner_number_prints_in_the_outer_block() -> None:
    """A name of the outer's unknowns that holds an inner number is the outer's; a name of the
    inner's own unknowns stays in the inner's block (ADR 136)."""
    program = (
        TOP.replace(
            "[(y, v), (v, -1), (s, 1)]", '[(y, v), (v, -1 - let("lift", y**2 + v**2)), (s, 1)]'
        )
        + DRIFT.replace("(z, top.end(s)(p, w))", '(z, let("tt", 2 * top.end(s)(p, w) + p))')
        + GOAL
    )
    lines = resting_words(written(program), NAME)
    top_at, drift_at = (
        next(k for k, line in enumerate(lines) if line.startswith(f"motion {name}"))
        for name in ("top", "drift")
    )
    assert "tt stands for p + 2 * top.s(p, w)" in lines[drift_at:]
    assert "tt stands for p + 2 * top.s(p, w)" not in lines[:drift_at]
    assert top_at < lines.index("lift stands for y**2 + v**2") < drift_at


# --- The three rules of the held walk, and the order of the list. ---


def test_a_definition_may_not_hold_its_own_number(drifting: Data) -> None:
    def change(statement: Data, data: Data) -> None:
        p, w = atom(statement, "p"), atom(statement, "w")
        statement["atoms"].append({"follow": [1, 2, [alone(p), alone(w)], None]})
        statement["follows"][1]["rates"][2] = alone(len(statement["atoms"]) - 1)

    assert forged(drifting, NAME, change) == BEFORE


def test_a_definition_may_not_hold_one_listed_after_it(drifting: Data) -> None:
    def change(statement: Data, data: Data) -> None:
        statement["follows"].reverse()
        for one in statement["atoms"]:
            if "follow" in one:
                one["follow"][0] = 1 - one["follow"][0]

    assert forged(drifting, NAME, change) == BEFORE


def test_a_definition_holds_no_value_of_a_tangent_of_another(tangents: Data) -> None:
    """A tangent's value at the end is only continuous for a definition of order 1."""

    def change(statement: Data, data: Data) -> None:
        statement["atoms"][inner(statement, "p", "w")]["follow"][1] = 6

    assert forged(tangents, "it_grows_with_the_speed", change) == BY_VALUE


def test_a_definition_holds_no_derivative_of_another_by_its_value(tangents: Data) -> None:
    def change(statement: Data, data: Data) -> None:
        statement["atoms"][inner(statement, "p", "w")]["follow"][3] = 0

    assert forged(tangents, "it_grows_with_the_speed", change) == BY_VALUE


def test_an_inner_number_is_at_plain_arguments() -> None:
    """The held walk never differentiates an inner number's arguments: at a root, the number may
    have a corner where the root is of 0, and it would be taken as C^1."""
    program = TOP + DRIFT.replace("top.end(s)(p, w)", "top.end(s)(p, sqrt(w**2 + p**2))") + GOAL
    assert problem(program) == PLAIN


def test_the_second_checker_asks_plain_arguments_too(drifting: Data) -> None:
    def change(statement: Data, data: Data) -> None:
        p, w = atom(statement, "p"), atom(statement, "w")
        statement["atoms"].append({"root": [["1", [[w, 2]]]]})
        root = len(statement["atoms"]) - 1
        statement["atoms"].append({"follow": [0, 2, [alone(p), alone(root)], None]})
        statement["follows"][1]["rates"][2] = alone(len(statement["atoms"]) - 1)

    assert forged(drifting, NAME, change) == PLAIN


def test_an_inner_number_where_a_definition_ends_is_in_its_rates_too() -> None:
    program = (
        TOP
        + DRIFT.replace("(z, top.end(s)(p, w))", "(z, 1)").replace(
            "at_time=1", "until=c - top.end(s)(p, w) >= 0"
        )
        + GOAL
    )
    assert problem(program) == IN_ITS_RATES


def test_the_jets_in_the_outer_derivative_are_of_the_number_in_its_rates(tangents: Data) -> None:
    """A jet of another unknown, or at other arguments, is no derivative of what the rates hold."""

    def other_unknown(statement: Data, data: Data) -> None:
        for one in statement["atoms"]:
            follow = one.get("follow")
            if follow is not None and follow[0] == 0 and follow[3] is not None:
                follow[1] = 0

    def other_arguments(statement: Data, data: Data) -> None:
        p, w = atom(statement, "p"), atom(statement, "w")
        for one in statement["atoms"]:
            follow = one.get("follow")
            if follow is not None and follow[0] == 0 and follow[3] is not None:
                follow[2] = [alone(w), alone(p)]

    for change in (other_unknown, other_arguments):
        assert forged(tangents, "it_grows_with_the_speed", change).startswith(
            "a motion that defines numbers has rates made of"
        )


# --- What stays fresh. ---


def test_the_outer_unknowns_stay_in_the_outer(drifting: Data) -> None:
    def in_the_claim(statement: Data, data: Data) -> None:
        outside = inner(statement, "a", "b")
        statement["atoms"][outside]["follow"][2] = copy.deepcopy(
            statement["atoms"][inner(statement, "p", "w")]["follow"][2]
        )

    def nowhere(statement: Data, data: Data) -> None:
        p, w = atom(statement, "p"), atom(statement, "w")
        statement["atoms"].append({"follow": [0, 0, [alone(p), alone(w)], None]})

    for change in (in_the_claim, nowhere):
        assert forged(drifting, NAME, change) == ELSEWHERE


def test_the_outer_key_holds_the_inner_key(drifting: Data) -> None:
    """Two outers alike but for the inner's rates are two definitions."""

    def outer_key(data: Data) -> tuple[object, ...]:
        statement = data["statements"][number_of(data, NAME)]
        with _opened(_Budget(10**9, "too much")):
            s = _read_statement(statement)
        [key] = {one.follow.key for one in s.atoms if one.follow and one.follow.definition == 1}
        return key

    other = copy.deepcopy(drifting)
    other["statements"][number_of(other, NAME)]["follows"][0]["rates"][1] = [["-2", []]]
    assert outer_key(drifting) != outer_key(other)


def test_a_fact_with_an_inner_number_is_not_carried(drifting: Data) -> None:
    """`at_end` and `jet` carry what they cite by `_carried`, which makes again only the kinds of
    `_OWN`: a claim at the end, or the jet fact of an unknown whose rate holds an inner number, is
    refused, so far (ADR 145)."""
    with _opened(_Budget(10**9, "too much")):
        s = _read_statement(drifting["statements"][number_of(drifting, NAME)])
        d = s.follows[1]
        z = d.unknowns[2]
        put: dict[int, Polynomial] = {x: _atom(x) for x in (*d.unknowns, *d.arguments)}
        with pytest.raises(Refused, match="a kind that the motion does not take"):
            _carried(s.atoms, s.atoms, d.rate(z), put)


# --- Steps and questions. ---

SUMS = """
y, v, s = (unknown(n) for n in ("y", "v", "s"))
u1, h1, h = unknown("u1"), unknown("h1"), unknown("h")
w, z, r = (unknown(n) for n in ("w", "z", "r"))
p, q, m, c, p1, q1 = (unknown(n) for n in ("p", "q", "m", "c", "p1", "q1"))
flight = follow(
    "flight", [(y, v), (v, -1), (s, 1)], of=[u1, h1], start=[(y, h1), (v, u1), (s, 0)], clock=s,
    until=-y >= 0,
)
carry = follow(
    "carry", [(p, 0), (q, 0), (m, flight.end(s)(p, q)), (c, 1)], of=[p1, q1],
    start=[(p, p1), (q, q1), (m, 0), (c, 0)], clock=c, at_time=1,
)
falls = flight.motion
kept = [
    s >= 0,
    v - u1 + s >= 0,
    u1 - s - v >= 0,
    y - h1 - u1 * s + s**2 / 2 >= 0,
    h1 + u1 * s - s**2 / 2 - y >= 0,
]


@theorem
def it_keeps_its_speed_and_height():
    return lasts(falls, always=[], never_falls=kept)


@theorem
def where_it_lands():
    with given(u1 >= 0, h1 > 0):
        return joined(
            [it_keeps_its_speed_and_height], falls,
            once=[s**2 - 2 * u1 * s - 2 * h1 == 0, v - u1 + s == 0, -v > 0],
            start=flight.starts(), first=-y >= 0,
        )


@theorem
def it_is_down_in_time():
    late = 2 * u1 + h1 + 1
    with given(u1 >= 0, h1 > 0):
        return lasts_for(
            late, falls, clock=s, box=[(y, -(late**2), h1 + u1 * late), (v, u1 - late, u1)],
            always=[], never_falls=kept, at_end=[-y >= 0],
        )


@theorem
def the_time_in_the_air_adds_up():
    with given(h > 0):
        return lasts(
            [(w, 1), (z, flight.end(s)(w, h)), (r, carry.end(m)(w, h))],
            always=[],
            never_falls=[w >= 0, z >= 0],
            using=[ends(flight, at=[w, h], first=where_it_lands, goes=it_is_down_in_time)],
        )
"""


def test_no_step_is_about_a_number_at_an_outer_unknowns() -> None:
    """`top.s(p, w)` is in the list of atoms, at the bound unknowns of the outer motion; no step
    may give it a value or a fact (ADR 145: the safe side)."""
    data = written(SUMS)
    name = "the_time_in_the_air_adds_up"

    def change(statement: Data, data: Data) -> None:
        p, q = atom(statement, "p"), atom(statement, "q")
        found = 0
        for proof in statement["proofs"]:
            for step in proof:
                if step[0] == "ends":
                    step[2] = [alone(p), alone(q)]
                    found += 1
        assert found

    assert forged(data, name, change) == AT_ITS_OWN


def test_a_question_holds_no_number_of_a_nested_definition() -> None:
    """Its side no would need the outer's `ends`, which no `lasts_for` can give: so it could be
    answered yes and never no, which ADR 137 decided against."""
    question = """
zz = unknown("zz")


@theorem
def does_it_stay_above():
    with stated("whether the gathered time stays above zz"):
        return whether(
            lambda by: goes(
                [(a, 0), (b, 0), (zz, 0)], [b > 0, zz == 0],
                [ending("above", says(always=[drift.end(z)(a, b) - zz >= 0]))], by=by,
            )
        )
"""
    assert problem(TOP + DRIFT + question) == NO_SIDE_NO


# --- Work. ---


def chain(depth: int) -> str:
    """Definitions d1 to d_depth, each holding two numbers of the one before, at two orders."""
    lines = [TOP.replace('top = follow(\n    "top"', 'd0 = follow(\n    "d0"')]
    for k in range(1, depth + 1):
        before = "d0" if k == 1 else f"d{k - 1}"
        clock = "s" if k == 1 else f"c{k - 1}"
        value = "y" if k == 1 else f"z{k - 1}"
        names = ", ".join(f'"{n}{k}"' for n in "pwzcab")
        rate = f"{before}.end({clock})(p{k}, w{k}) + {before}.end({value})(w{k}, p{k})"
        start = f"[(p{k}, a{k}), (w{k}, b{k}), (z{k}, 0), (c{k}, 0)]"
        lines.append(
            f"p{k}, w{k}, z{k}, c{k}, a{k}, b{k} = (unknown(n) for n in ({names}))\n"
            f'd{k} = follow("d{k}", [(p{k}, 0), (w{k}, 0), (z{k}, {rate}), (c{k}, 1)], '
            f"of=[a{k}, b{k}], start={start}, clock=c{k}, at_time=1)\n"
        )
    claim = f"d{depth}.end(z{depth})(a, b) >= 0"
    lines.append(
        "@theorem\ndef deep():\n    with stated('deep'):\n        return goes([(a, 0), (b, 0)], "
        f"[b > 0], [ending('e', says(always=[{claim}]))], example=[a == 1, b == 1])\n"
    )
    return "\n".join(lines)


def test_a_chain_of_definitions_is_read_in_work_linear_in_its_depth() -> None:
    """Each definition holds two numbers of the one before: the keys are made once each, and an
    inner key is one shape in an outer one, so each level costs the same."""

    def spent(depth: int) -> int:
        data = written(chain(depth))
        statement = data["statements"][number_of(data, "deep")]
        budget = _Budget(10**12, "too much")
        with _opened(budget):
            _read_statement(statement)
        return budget.spent()

    work = {depth: spent(depth) for depth in (2, 4, 6, 8)}
    steps = [work[4] - work[2], work[6] - work[4], work[8] - work[6]]
    assert max(steps) <= 1.2 * min(steps), work


# --- The held walk along each inner number (rule 5). ---

ROOT = "the change of a root needs one over that root"


def test_the_walk_differentiates_along_each_inner_number(drifting: Data) -> None:
    """`sqrt(top.y(p, w))` in a rate has no derivative where top.y is 0, and the walk along the
    number asks one over the root, which the rates lack: refused. Without that walk, from
    top.y = 0 the motion u' = sqrt(top.y) would have two solutions, and ADR 119's argument would
    fail."""

    def change(statement: Data, data: Data) -> None:
        p, w = atom(statement, "p"), atom(statement, "w")
        statement["atoms"].append({"follow": [0, 0, [alone(p), alone(w)], None]})
        height = len(statement["atoms"]) - 1
        statement["atoms"].append({"root": alone(height)})
        statement["follows"][1]["rates"][0] = [["-1", [[height + 1, 1]]]]

    assert forged(drifting, NAME, change) == ROOT


def test_the_prover_refuses_a_root_of_an_inner_number() -> None:
    """The prover builds no root of a number whose value it cannot show where it builds it, as it
    builds no root of a moving unknown without `where`."""
    program = TOP + DRIFT.replace("[(p, 0), (w, 0)", "[(p, -sqrt(top.end(y)(p, w))), (w, 0)") + GOAL
    assert problem(program) == (
        "'top.y(p, w) >= 0' speaks of top.y(p, w), a number that a motion defines, which has a "
        "value only where the motion gets to its end: show that with `ends` in `using` of `show`"
    )


def test_the_walk_takes_what_the_rates_hold_along_an_inner_number(drifting: Data) -> None:
    """`1 / top.s(p, w)`: its change along the number is minus its square, made of what is in the
    rates, so it is taken."""
    changed = copy.deepcopy(drifting)
    statement = changed["statements"][number_of(changed, NAME)]
    statement["atoms"].append({"inverse": alone(inner(statement, "p", "w"))})
    statement["follows"][1]["rates"][2] = alone(len(statement["atoms"]) - 1)
    assert not certificates.check(changed).problems


# --- Each part of the key of an inner number (rule 7). ---


def read(data: Data, name: str) -> Any:
    with _opened(_Budget(10**9, "too much")):
        return _read_statement(data["statements"][number_of(data, name)])


@pytest.mark.parametrize("part", ["unknown", "by", "arguments"])
def test_each_part_of_an_inner_number_is_in_the_outer_key(tangents: Data, part: str) -> None:
    """The inner's unknown, its `by` and its arguments: change one, and the outer is another
    definition, so no fact about the one is read of the other."""
    s = read(tangents, "it_grows_with_the_speed")
    outer = s.follows[1]
    [number] = [
        n
        for n, one in enumerate(s.atoms)
        if one.follow
        and one.follow.definition == 0
        and one.follow.by is None
        and one.follow.unknown == 2
        and n in _in_rates(s, outer)
    ]
    one = s.atoms[number]
    assert one.follow is not None
    if part == "unknown":
        changed = replace(one, follow=replace(one.follow, unknown=0))
    elif part == "by":
        changed = replace(one, follow=replace(one.follow, by=1))
    else:
        changed = replace(one, members=tuple(reversed(one.members)))
    atoms = list(s.atoms)
    atoms[number] = changed
    with _opened(_Budget(10**9, "too much")):
        assert _key(atoms, outer) != _key(s.atoms, outer)


def _in_rates(s: Any, d: Any) -> set[int]:
    from totum.certificates.formulas import _reachable

    with _opened(_Budget(10**9, "too much")):
        return _reachable(s.atoms, *d.rates)


# --- Rule 9 for `jet` and `at_end`, and `ends` of an outer in its own words. ---

SUMS_ALONG = (
    SUMS.replace(
        "    until=-y >= 0,\n)\ncarry",
        "    until=-y >= 0, along=[(u1, [(y, dy1), (v, dv1)]), (h1, [(y, dy2), (v, dv2)])],\n)\n"
        "carry",
    )
    .replace(
        "start=[(p, p1), (q, q1), (m, 0), (c, 0)], clock=c, at_time=1,",
        "start=[(p, p1), (q, q1), (m, 0), (c, 0)], clock=c, at_time=1,\n"
        "    along=[(p1, [(p, dp), (q, dq), (m, dm)])],",
    )
    .replace(
        'w, z, r = (unknown(n) for n in ("w", "z", "r"))',
        'w, z, r = (unknown(n) for n in ("w", "z", "r"))\n'
        "dy1, dv1, dy2, dv2, dp, dq, dm = (unknown(n) for n in "
        '("dy1", "dv1", "dy2", "dv2", "dp", "dq", "dm"))',
    )
)


@pytest.fixture(scope="module")
def sums() -> Data:
    return written(SUMS_ALONG)


def the_ends_step(statement: Data) -> list[Any]:
    found: list[list[Any]] = [
        step for proof in statement["proofs"] for step in proof if step[0] == "ends"
    ]
    [step] = found
    return step


def test_no_at_end_step_is_at_an_outer_unknowns(sums: Data) -> None:
    def change(statement: Data, data: Data) -> None:
        step = the_ends_step(statement)
        p, q = atom(statement, "p"), atom(statement, "q")
        statement["proofs"][0].insert(0, ["at_end", step[1], [alone(p), alone(q)], *step[3:6]])

    assert forged(sums, "the_time_in_the_air_adds_up", change) == AT_ITS_OWN


def test_no_jet_step_is_at_an_outer_unknowns(sums: Data) -> None:
    """The inner's first jets at (p, q) are in the outer's derivatives' rates, so in the list."""

    def change(statement: Data, data: Data) -> None:
        p, q = atom(statement, "p"), atom(statement, "q")
        at = [alone(p), alone(q)]
        [jet] = [
            n for n, one in enumerate(statement["atoms"]) if one.get("follow") == [0, 2, at, 0]
        ]
        statement["proofs"][0].insert(0, ["jet", jet])

    assert forged(sums, "the_time_in_the_air_adds_up", change) == AT_ITS_OWN


def test_ends_of_an_outer_is_refused_in_its_own_words(sums: Data) -> None:
    def change(statement: Data, data: Data) -> None:
        the_ends_step(statement)[1] = 1

    assert forged(sums, "the_time_in_the_air_adds_up", change) == (
        "a definition whose rates hold another's numbers has no `ends` yet: its `goes` would be "
        "a lasts_for with such a rate, which takes none"
    )


# --- No fact holds an inner number: the `jet` step itself (ADR 145). ---

JETS = """
@theorem
def all_of_its_numbers():
    with stated("its numbers and derivatives are numbers"):
        return goes(
            [(a, 0), (b, 0)], [b > 0],
            [ending("they are", says(always=[sum(
                one ** 2 for one in (
                    *(drift.end(x)(a, b) for x in (p, w, z, c, dp, dw, dz)),
                    drift.end(c, by=w1)(a, b), drift.end(z, by=w1)(a, b),
                )
            ) >= 0]))],
            example=[a == 1, b == 1],
        )
"""


def test_the_jet_of_an_unknown_whose_rate_holds_an_inner_number_is_refused() -> None:
    """Even where `moving` would give every number of drift at (a, b) a value, the jet fact of z
    holds its rate, top.s(p, w), at the end, and `_carried` makes no inner number again."""
    data = written(TOP + TANGENTS + JETS)
    s = read(data, "all_of_its_numbers")
    run = Run(s.atoms, [])
    run.definitions = s.follows
    run.exist |= {n for n, one in enumerate(s.atoms) if one.follow and one.follow.definition == 1}
    [z_jet] = [
        n
        for n, one in enumerate(s.atoms)
        if one.follow
        and one.follow.definition == 1
        and one.follow.unknown == 2
        and one.follow.by is not None
    ]
    with (
        _opened(_Budget(10**9, "too much")),
        pytest.raises(Refused, match="a kind that the motion"),
    ):
        _jet(run, ["jet", z_jet])


def test_the_numbers_held_as_variables_are_charged_for_each_change() -> None:
    """`_held_change` makes each held number a variable before it walks the formula, for every
    rate and `until`, along every unknown, argument and held number, so that setting up is charged
    by the held numbers' count: with many of them, a budget runs out (review of PR 989). With none
    held it is `_change`, which spends what it did."""
    from totum.certificates.follows import _held_change

    held = set(range(10**5))
    with _opened(_Budget(10**5, "too much")), pytest.raises(Refused, match="too much"):
        _held_change([], {}, {}, set(), held, None)
    with _opened(_Budget(10**5, "too much")):
        assert _held_change([], {}, {}, set(), set(), None) == {}


def test_a_chain_of_definitions_is_written_at_any_depth() -> None:
    """ADR 145 sets no depth: a definition may hold the number of one that holds another, and
    so on. Each is written after those that it holds, with a list rather than a call for each
    level, so a chain of 250, past the depth of calls that Python allows, is written and checked
    (review of PR 989)."""
    lines = ['a = unknown("a")', 'z0, c0 = unknown("z0"), unknown("c0")']
    lines.append(
        'd0 = follow("d0", [(z0, 1), (c0, 1)], of=[], start=[(z0, 0), (c0, 0)], clock=c0, '
        "at_time=1)"
    )
    deep = 250
    for k in range(1, deep):
        lines.append(f'z{k}, c{k} = unknown("z{k}"), unknown("c{k}")')
        lines.append(
            f'd{k} = follow("d{k}", [(z{k}, d{k - 1}.end(z{k - 1})()), (c{k}, 1)], of=[], '
            f"start=[(z{k}, 0), (c{k}, 0)], clock=c{k}, at_time=1)"
        )
    last = f"d{deep - 1}.end(z{deep - 1})()"
    program = (
        "\n".join(lines)
        + f"""


@theorem
def deep():
    with stated("the deepest number is at least 1"):
        return goes([(a, 0)], [a == 0], [ending("e", says(always=[{last} - 1 >= 0]))],
                    example=[a == 0])
"""
    )
    data = written(program)
    assert len(data["statements"][number_of(data, "deep")]["follows"]) == deep
    assert not certificates.check(data).problems


BRANCHING = """
q = unknown("q")
z1, c1, z2, c2, z3, c3 = (unknown(n) for n in ("z1", "c1", "z2", "c2", "z3", "c3"))
z4, c4, z5, c5 = (unknown(n) for n in ("z4", "c4", "z5", "c5"))
one = follow("one", [(z1, 1), (c1, 1)], of=[], start=[(z1, 0), (c1, 0)], clock=c1, at_time=1)
two = follow(
    "two", [(z2, one.end(z1)()), (c2, 1)], of=[], start=[(z2, 0), (c2, 0)], clock=c2, at_time=1
)
three = follow(
    "three", [(z3, 2 * one.end(z1)()), (c3, 1)], of=[], start=[(z3, 0), (c3, 0)], clock=c3,
    at_time=1,
)
four = follow(
    "four", [(z4, three.end(z3)() + two.end(z2)()), (c4, 1)], of=[], start=[(z4, 0), (c4, 0)],
    clock=c4, at_time=1,
)
five = follow(
    "five", [(z5, four.end(z4)() * one.end(z1)()), (c5, 1)], of=[], start=[(z5, 0), (c5, 0)],
    clock=c5, at_time=1,
)


@theorem
def branching():
    with stated("the last of five definitions, two of them side by side"):
        return goes([(q, 0)], [q == 0], [ending("e", says(always=[five.end(z5)() - 1 >= 0]))],
                    example=[q == 0])
"""


def test_definitions_are_written_in_the_order_of_a_walk_that_writes_each_where_it_is_reached() -> (
    None
):
    """Five definitions, two side by side, and one held by three others. The writer stops where
    it reaches a definition that is not written, writes it, and walks again; what the file holds,
    and in what order, is what the writer that wrote each in a call of its own wrote at
    cbd96b9a5 (the lists below are its output): each definition once, after what it holds, side
    by side ones in the order reached, and every atom where that walk made it."""
    data = written(BRANCHING)
    [told] = data["statements"]
    assert [one["name"] for one in told["follows"]] == ["one", "three", "two", "four", "five"]
    assert [one.get("name") or next(iter(one)) for one in told["atoms"]] == [
        *("q", "z5", "c5", "z1", "c1", "follow", "z4", "c4", "z3", "c3", "follow", "z2", "c2"),
        *("follow", "follow", "follow"),
    ]
    assert not certificates.check(data).problems
