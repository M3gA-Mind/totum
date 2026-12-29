"""Names inside a definition: names of a motion's own unknowns and arguments (ADR 136).

A name (`let`, ADR 124) whose formula is made of the unknowns and arguments of one motion that
defines numbers prints in that motion's block: right after its first line, which binds what the
name reaches, under one line that says where the name stands for its formula. Its scope is worked
out from its formula, so the file is as before. Each way in which the words could then say
something else is refused here, by the second checker in a file changed by hand, and by the prover,
with the checker's words: a name of a motion and of what is outside it, one over the argument in
which the motion is differentiated, one that another part binds too, and one that a print could
carry out of its block. And each statement with no such name prints, and spends, as before.
"""

import copy
import random
import re
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction
from pathlib import Path
from textwrap import dedent
from typing import Any

import pytest
from reference_time import within_seconds
from test_named_subexpressions import (
    BALL,
    MOMENTS,
    TOP_GOES,
    _asked,
    _evaluated,
    atom,
    named,
    not_written,
    opened,
    product,
    refused,
    why,
    written,
)

from totum import certificates, follow, let, unknown
from totum.certificates.atoms import Atom
from totum.certificates.core import Polynomial
from totum.certificates.lets import _PRINT_TOO_MUCH
from totum.certificates.polynomials import _add, _times
from totum.certificates.printing import _PRINTING, _formula_in_words, _Names, _Print
from totum.certificates.statement_reader import _read_statement
from totum.certificates.statements import Let
from totum.certificates.words import _ask_names_bind_nothing, in_words
from totum.certificates.work import _Budget, _opened
from totum.checking.checker import check
from totum.prover.witness.table import _Table

# The programs are proved once, in one process, for all the tests that change their files.
pytestmark = pytest.mark.xdist_group("names_inside_a_definition")

Data = dict[str, Any]


def header(motion: str) -> str:
    """The line above the names of a motion's block."""
    return (
        f"each name stands for its formula at each moment of motion {motion}, in each line of "
        "that motion"
    )


def unnamed(program: str) -> str:
    """The same program with every name written out: `let` gives back its formula."""
    return "let = lambda name, formula: formula\n" + dedent(program)


def without_names(data: Data) -> Data:
    """The file with every `let` deleted."""
    changed = copy.deepcopy(data)
    for statement in changed["statements"]:
        statement.pop("let", None)
    return changed


# --- The words. ---

SPOT = """
y, v, s = unknown("y"), unknown("v"), unknown("s")
y1, v1 = unknown("y1"), unknown("v1")
top = follow(
    "top",
    [(y, v), (v, -1 + let("big", (y + v) ** 3 + (y - v) ** 3)), (s, 1)],
    of=[y1, v1], start=[(y, y1), (v, v1), (s, 0)], clock=s, until=-v >= 0,
)
p, w = unknown("p"), unknown("w")


@theorem
def a_name_inside_a_definition():
    with stated("the time to the top is not negative"):
        return goes(
            [(p, 0), (w, 0)], [w > 0],
            [ending("it is not negative", says(always=[top.end(s)(p, w) >= 0]))],
            example=[p == 1, w == 1],
        )
"""
"""The spot check of wave 4: the force on a ball, named inside the motion that it moves by."""

TOP_LINE = (
    "motion top of (y1, v1): y changes at the rate v, v changes at the rate big - 1, s changes at "
    "the rate 1 (its clock); at first: y - y1 == 0 and v - v1 == 0 and s == 0; it ends at the "
    "first moment at which -v >= 0"
)
TOP_NUMBERS = (
    "top.y, top.v, top.s of (y1, v1) are y, v, s at that moment; each has a value only where -v is "
    "below 0 at the start, the motion goes on until that moment, and the rate of -v is above 0 then"
)
GOES_LINES = [
    "p changes at the rate 0",
    "w changes at the rate 0",
    "at first: w > 0",
    "for each motion from such a start, it goes one of these ways, which is then true of it:",
    "the way 'it is not negative' says that all of this is so",
]


@pytest.fixture(scope="module")
def spot() -> Data:
    return written(SPOT)


def test_a_name_of_a_motions_own_unknowns_prints_in_its_block(spot: Data) -> None:
    """The name's line comes after the line that binds y and v, and before the line of the numbers,
    which may use it too. No line of a name comes first: the statement has no name of its own."""
    [words] = opened(spot)
    assert words == [
        TOP_LINE,
        header("top"),
        "big stands for 6 * y * v**2 + 2 * y**3",
        TOP_NUMBERS,
        *GOES_LINES,
        "from the start on: top.s(p, w) >= 0",
    ]


def test_a_name_inside_a_definition_is_the_formula_itself_to_every_rule(spot: Data) -> None:
    """The file is the file of the program with the name written out, and a `let`. Deleted, the
    words are that program's words, with the formula where the name was."""
    plain = written(unnamed(SPOT))
    assert without_names(spot) == plain
    assert opened(plain) == [
        [
            TOP_LINE.replace("big - 1", "6 * y * v**2 + 2 * y**3 - 1"),
            TOP_NUMBERS,
            *GOES_LINES,
            "from the start on: top.s(p, w) >= 0",
        ]
    ]


DRAG = """
y, vx, vy, s = (unknown(n) for n in ("y", "vx", "vy", "s"))
u1, w1, k1 = unknown("u1"), unknown("w1"), unknown("k1")


def rates():
    r = let("r", sqrt(vx**2 + vy**2))
    sp = let("sp", (vx**2 + vy**2) * let("ir", 1 / r))
    return [(y, vy), (vx, -k1 * sp * vx), (vy, -1 - k1 * sp * vy), (s, 1)]


top = follow(
    "top", rates, of=[u1, w1, k1], start=[(y, 0), (vx, u1), (vy, w1), (s, 0)], clock=s,
    until=-vy >= 0, where=[vx**2 + vy**2 > 0],
)
p, w, k = unknown("p"), unknown("w"), unknown("k")


@theorem
def the_time_to_the_top_is_not_negative():
    with stated("the time to the top is not negative"):
        return goes(
            [(p, 0), (w, 0), (k, 0)], [w > 0, k > 0],
            [ending("it is not negative", says(always=[top.end(s)(p, w, k) >= 0]))],
            example=[p == 1, w == 1, k == 1],
        )
"""
"""A ball thrown up through air whose drag grows with the square of its speed: the speed is
named inside the motion, and so are the root and the one over it that it is made of."""


def test_names_of_one_atom_print_inside_other_atoms_and_other_names() -> None:
    """`ir` is one over the root `r`: it prints wherever that atom is, also in the line of `sp`.
    The prover writes the rate -1 under `where` as r times one over r, which prints so."""
    [words] = opened(written(DRAG))
    assert words[:5] == [
        "motion top of (u1, w1, k1): y changes at the rate vy, vx changes at the rate -vx * k1 * "
        "sp, vy changes at the rate -vy * k1 * sp - r * ir, s changes at the rate 1 (its clock); "
        "at first: y == 0 and vx - u1 == 0 and vy - w1 == 0 and s == 0; it ends at the first "
        "moment at which -vy >= 0",
        header("top"),
        "r stands for sqrt(vx**2 + vy**2)",
        "ir stands for (1 / (r))",
        "sp stands for vx**2 * ir + vy**2 * ir",
    ]
    assert words[-1] == "from the start on: top.s(p, w, k) >= 0"


TIMED = """
x, s = unknown("x"), unknown("s")
a, b = unknown("a"), unknown("b")
drift = follow(
    "drift", [(x, a * b + 1), (s, 1)], of=[a, b], start=[(x, 0), (s, 0)], clock=s,
    at_time=let("T0", a**2 + b**2 + 1),
)
p, q = unknown("p"), unknown("q")


@theorem
def it_drifts():
    with stated("the drift is not negative"):
        return goes(
            [(p, 0), (q, 0)], [p == 1],
            [ending("it is not", says(always=[drift.end(x)(p, q) >= 0]))],
            example=[p == 1, q == 1],
        )
"""
"""A motion that ends at a time made of its arguments, which is named."""


def test_a_name_of_the_arguments_prints_in_the_time_and_in_the_line_of_the_numbers() -> None:
    [words] = opened(written(TIMED))
    assert words[:4] == [
        "motion drift of (a, b): x changes at the rate a * b + 1, s changes at the rate 1 (its "
        "clock); at first: x == 0 and s == 0; it ends at the moment s is T0",
        header("drift"),
        "T0 stands for a**2 + b**2 + 1",
        "drift.x, drift.s of (a, b) are x, s at that moment; each has a value only where T0 is "
        "above 0, and the motion goes on until that moment",
    ]


HOSTS = """
y, v, s = unknown("y"), unknown("v"), unknown("s")
y1, v1 = unknown("y1"), unknown("v1")
pp = let("pp", pi_angle**2 + 1)
cube = let("cube", y**3 + v**3)
top = follow(
    "top", [(y, v), (v, -1 + let("big", pp * cube + y * v)), (s, 1)], of=[y1, v1],
    start=[(y, y1), (v, v1), (s, 0)], clock=s, until=-v >= 0,
)
p, w = unknown("p"), unknown("w")


@theorem
def it_is_not_negative():
    with stated("the time to the top is not negative"):
        room = let("room", p**2 + w**2 + 1)
        return goes(
            [(p, 0), (w, 0)], [w > 0],
            [ending("it is not negative", says(always=[top.end(s)(p, w) * room >= 0]))],
            example=[p == 1, w == 1],
        )
"""
"""A name of the motion made of an earlier one, and of a name of the statement: of constants."""


def test_a_line_in_a_block_uses_earlier_names_and_names_of_the_statement() -> None:
    """`big` is made of `cube`, an earlier name of the motion, and of `pp`, a name of constants
    alone, which is the statement's: its line is at the top with `room`, under the top line."""
    [words] = opened(written(HOSTS))
    assert words[:8] == [
        MOMENTS,
        "pp stands for pi**2 + 1",
        "room stands for p**2 + w**2 + 1",
        TOP_LINE,
        header("top"),
        "cube stands for y**3 + v**3",
        "big stands for y * v + pp * cube",
        TOP_NUMBERS,
    ]
    assert words[-1] == "from the start on: top.s(p, w) * room >= 0"


TWO = """
y, v, s, z, u, t = (unknown(n) for n in ("y", "v", "s", "z", "u", "t"))
y1, v1, z1, u1 = (unknown(n) for n in ("y1", "v1", "z1", "u1"))
top = follow(
    "top", [(y, v), (v, -1 + let("big", y**3 + v**3)), (s, 1)], of=[y1, v1],
    start=[(y, y1), (v, v1), (s, 0)], clock=s, until=-v >= 0,
)
low = follow(
    "low", [(z, u), (u, -1 - let("small", z**3 - u**3)), (t, 1)], of=[z1, u1],
    start=[(z, z1), (u, u1), (t, 0)], clock=t, until=-u >= 0,
)
p, w = unknown("p"), unknown("w")


@theorem
def both_are_not_negative():
    with stated("the times to the top are not negative"):
        return goes(
            [(p, 0), (w, 0)], [w > 0],
            [ending("they are not", says(always=[top.end(s)(p, w) + low.end(t)(p, w) >= 0]))],
            example=[p == 1, w == 1],
        )
"""
"""Two motions that define numbers, each with a name of its own."""


@pytest.fixture(scope="module")
def two() -> Data:
    return written(TWO)


def test_each_motion_prints_the_names_of_its_own_in_its_block(two: Data) -> None:
    [words] = opened(two)
    assert words[:8] == [
        "motion top of (y1, v1): y changes at the rate v, v changes at the rate big - 1, s changes "
        "at the rate 1 (its clock); at first: y - y1 == 0 and v - v1 == 0 and s == 0; it ends at "
        "the first moment at which -v >= 0",
        header("top"),
        "big stands for y**3 + v**3",
        TOP_NUMBERS,
        "motion low of (z1, u1): z changes at the rate u, u changes at the rate -small - 1, t "
        "changes at the rate 1 (its clock); at first: z - z1 == 0 and u - u1 == 0 and t == 0; it "
        "ends at the first moment at which -u >= 0",
        header("low"),
        "small stands for z**3 - u**3",
        "low.z, low.u, low.t of (z1, u1) are z, u, t at that moment; each has a value only where "
        "-u is below 0 at the start, the motion goes on until that moment, and the rate of -u is "
        "above 0 then",
    ]


SAME = """
y, v, s = unknown("y"), unknown("v"), unknown("s")
y1, v1 = unknown("y1"), unknown("v1")
pp = let("pp", pi_angle**2 + 1)
top = follow(
    "top", [(y, v), (v, -1 + pp * y + let("cube", y**3 + v**3)), (s, 1)], of=[y1, v1],
    start=[(y, y1), (v, v1), (s, 0)], clock=s, until=-v >= 0,
)
p, w, C = unknown("p"), unknown("w"), unknown("C")


@theorem
def one_bound():
    with stated("the time to the top is at most C w"):
        T = let("T", top.end(s)(p, w))
        return same_for_all(
            [C], of=[],
            show=lambda: goes(
                [(p, 0), (w, 0)], [w > 0],
                [ending("it is soon there", says(always=[C * w - T >= 0]))],
                example=[p == 1, w == 1, C == 1],
            ),
        )
"""
"""A number the same for all, about a motion with a name of its own, and of constants."""


def test_a_motion_of_same_for_all_prints_its_own_names_and_none_of_the_statement() -> None:
    """The motions inside "same_for_all" print with no name of the statement around (ADR 126):
    `pp` does not fold into the rate there, and `cube` does, in the block."""
    [words] = opened(written(SAME))
    assert words[:6] == [
        MOMENTS,
        "T stands for top.s(p, w)",
        "motion top of (y1, v1): y changes at the rate v, v changes at the rate y + y * pi**2 + "
        "cube - 1, s changes at the rate 1 (its clock); at first: y - y1 == 0 and v - v1 == 0 and "
        "s == 0; it ends at the first moment at which -v >= 0",
        header("top"),
        "cube stands for y**3 + v**3",
        TOP_NUMBERS,
    ]


ASKED = """
y, v, s = unknown("y"), unknown("v"), unknown("s")
y1, v1 = unknown("y1"), unknown("v1")
top = follow(
    "top", [(y, v), (v, -1 + let("big", y**3 + v**3)), (s, 1)], of=[y1, v1],
    start=[(y, y1), (v, v1), (s, 0)], clock=s, until=-v >= 0,
)
p, w = unknown("p"), unknown("w")


@theorem
def is_it_not_negative():
    with given(w > 0):
        with stated("the time to the top is not negative"):
            T = let("NAME", top.end(s)(p, w))
            return whether(
                lambda by: goes(
                    [(p, 0), (w, 0)], [w > 0],
                    [ending("it is not negative", says(always=[T >= 0]))],
                    example=[p == 1, w == 1], by=by,
                )
            )
"""
"""A question that the prover writes, about a motion with a name in its block."""


def test_the_prover_writes_a_question_whose_motion_has_a_name_in_its_block() -> None:
    """The prover writes the definitions of a question inside what it asks, which the second
    checker reads by the rule `goes` (ADR 132). So it writes this question itself, and it prints
    as the same question made by hand. A name of the motion is still refused, by the prover and,
    on the file, by the checker; so is a name of the block that is a name of the statement."""
    data = written(ASKED.replace("NAME", "T"))
    [question] = data["statements"]
    assert "follows" not in question
    assert [one["name"] for one in question["asked"]["follows"]] == ["top"]
    by_hand = _asked(
        written(
            TOP_GOES.replace("NAME", "T").replace("(v, -1)", '(v, -1 + let("big", y**3 + v**3))')
        )
    )
    assert opened(data) == opened(by_hand)
    [words] = opened(data)
    assert words[3:7] == [TOP_LINE, header("top"), "big stands for y**3 + v**3", TOP_NUMBERS]
    message = "the name 'top' is taken by an atom, a field or a motion"
    assert refused(ASKED.replace("NAME", "top")) == message
    [big, name] = question["let"]
    assert [big[0], name[0]] == ["big", "T"]
    name[0] = "top"
    assert why(data) == message
    name[0], big[0] = "T", "T"
    assert why(data) == "the name 'T' is given twice"


def test_a_question_prints_the_names_of_the_motion_of_what_it_asks_in_its_block() -> None:
    """A question about a motion prints the lines of what it asks (ADR 132), blocks and all."""
    data = _asked(
        written(
            TOP_GOES.replace("NAME", "T").replace("(v, -1)", '(v, -1 + let("big", y**3 + v**3))')
        )
    )
    [words] = opened(data)
    assert words[:7] == [
        MOMENTS,
        "T stands for top.s(p, w)",
        "the question, whether all that follows, up to the answer, is so",
        TOP_LINE,
        header("top"),
        "big stands for y**3 + v**3",
        TOP_NUMBERS,
    ]


@pytest.mark.parametrize("program", [DRAG, TIMED, HOSTS, TWO, SAME], ids=lambda one: one[1:20])
def test_each_file_with_names_inside_a_definition_is_the_file_without_them_and_a_let(
    program: str,
) -> None:
    """Names are read by no rule (ADR 124): deleted from the file, every statement is the one of
    the program that writes each formula out, and so are its words."""
    named_file, plain = written(program), written(unnamed(program))
    assert without_names(named_file) == plain
    assert any("let" in one for one in named_file["statements"])


def test_putting_each_name_of_a_block_back_gives_the_formula_without_names() -> None:
    """A property, as ADR 124's: random formulas printed in a block, with random names of the
    block and of the statement, then each name put back in brackets, the block's first, have the
    value of the formula printed without names, at random points. Outside the block, no name of it
    is printed."""
    rng = random.Random(136)
    atoms = [Atom("unknown", name) for name in ("x", "y", "z", "w")]

    def polynomial(terms: int, degree: int) -> dict[Any, Fraction]:
        found: dict[Any, Fraction] = {}
        for _ in range(terms):
            powers = {n: rng.randint(1, degree) for n in rng.sample(range(4), rng.randint(0, 3))}
            found[tuple(sorted(powers.items()))] = Fraction(
                rng.randint(-5, 5) or 1, rng.randint(1, 3)
            )
        return found

    def put_back(text: str, lines: list[str]) -> str:
        for line in reversed(lines):
            name, of = line.split(" stands for ")
            text = re.sub(rf"\b{name}\b", f"({of})", text)
        return text

    for _ in range(60):
        lets: list[Let] = []
        for index in range(rng.randint(2, 4)):
            expansion = polynomial(rng.randint(2, 3), 2)
            if len(expansion) > 1 and all(one.expansion != expansion for one in lets):
                lets.append(Let(f"N{index}", expansion))
        if len(lets) < 2:
            continue
        scopes = {j: "d" for j in range(len(lets)) if rng.random() < 0.5}
        formula = polynomial(rng.randint(1, 4), 2)
        for one in lets:
            formula = _add(formula, _times(one.expansion, polynomial(rng.randint(1, 2), 1)))
        naming = _Names(len(atoms), lets, scopes)
        with naming.block("d", True) as here:
            assert here is naming
            text = _formula_in_words(atoms, formula, here)
            block = naming.lines(atoms, "d")
        outside = _formula_in_words(atoms, formula, naming)
        top = naming.lines(atoms)
        plain = _formula_in_words(atoms, formula)
        mine = {lets[j].name for j in scopes}
        assert not mine & set(re.findall(r"\w+", outside + " ".join(top)))
        assert {line.split(" stands for ")[0] for line in block} <= mine
        for _ in range(3):
            point = {one.name: Fraction(rng.randint(-9, 9), rng.randint(1, 4)) for one in atoms}
            for shown in (put_back(put_back(text, block), top), put_back(outside, top)):
                assert _evaluated(shown, point) == _evaluated(plain, point)


# --- What is refused, and with which words. ---


@pytest.mark.parametrize(
    ("kind", "inside", "outside"),
    [
        ("an unknown of a motion that defines numbers", "y", "u"),
        ("an argument of a motion that defines numbers", "u1", "u"),
    ],
)
def test_a_name_of_a_motion_and_of_what_the_claims_speak_of_is_refused(
    kind: str, inside: str, outside: str
) -> None:
    """Its line can be in the block of the motion, after the line that binds `inside`, or at the
    top, before the claims about `outside`, but not both. These were refused as a name over what
    the words bind after its line (`BINDERS` of `test_named_subexpressions.py`); they are refused
    now as what they are, a mix of two places."""
    data = written(BALL)
    where = next(
        n
        for n, one in reversed(list(enumerate(data["statements"])))
        if any(inside in atom.values() for atom in one["atoms"])
    )
    statement = data["statements"][where]
    entries = [["A", product(atom(statement, inside), atom(statement, outside))]]
    assert why(named(data, entries, where)) == (
        f"the name 'A' stands for a formula of {inside}, of motion flight, and of {outside}, "
        "outside it; name each part where it is"
    )


def test_a_name_of_two_motions_or_made_of_a_name_of_one_is_refused(two: Data, spot: Data) -> None:
    statement = two["statements"][0]
    y, z = atom(statement, "y"), atom(statement, "z")
    assert why(named(two, [["A", product(y, z)]])) == (
        "the name 'A' stands for a formula of y, of motion top, and of z, outside it; name each "
        "part where it is"
    )
    statement = spot["statements"][0]
    p = atom(statement, "p")
    entries = [*statement["let"], ["H", [["1", [["big", 1], [p, 1]]]]]]
    assert why(named(spot, entries)) == (
        "the name 'H' stands for a formula of y, v, of motion top, and of p, outside it; name each "
        "part where it is"
    )


@pytest.mark.parametrize(
    ("name", "message"),
    [
        ("top", "the name 'top' is taken by an atom, a field or a motion"),
        ("y", "the name 'y' is taken by an atom, a field or a motion"),
        ("motion", "the name 'motion' is a word of the printed text; choose another"),
        ("line", "the name 'line' is a word of the printed text; choose another"),
        ("that", "the name 'that' is a word of the printed text; choose another"),
    ],
)
def test_a_name_of_a_block_that_reads_as_a_word_of_it_is_refused(
    spot: Data, name: str, message: str
) -> None:
    """A name of the motion top may not be `top`, an unknown of it, or a word of its header."""
    statement = spot["statements"][0]
    [[_, formula]] = statement["let"]
    assert why(named(spot, [[name, formula]])) == message


def test_a_name_of_one_unknown_of_a_motion_is_refused(spot: Data) -> None:
    statement = spot["statements"][0]
    y = atom(statement, "y")
    assert why(named(spot, [["Y", product(y)]])) == (
        "the name 'Y' stands for one unknown, or pi, which prints as one word already"
    )


ALONG = """
x, v, s, dx, dv = (unknown(n) for n in ("x", "v", "s", "dx", "dv"))
a, da, lm = unknown("a"), unknown("da"), unknown("lm")
spring = follow(
    "spring", [(x, v), (v, -x), (s, 1)], of=[a, da, lm],
    start=[(x, START), (v, 0), (s, 0)], clock=s, at_time=1,
    along=[(lm, [(x, dx), (v, dv)])],
)
p, q = unknown("p"), unknown("q")


@theorem
def it_moves():
    with stated("it moves with the start"):
        return goes(
            [(p, 0), (q, 0)], [q > 0],
            [ending("it does", says(always=[spring.end(x, by=lm)(p, q, 0) ** 2 >= 0]))],
            example=[p == 1, q == 1],
        )
"""
"""A spring whose start moves with lm, and how its end moves with lm."""


def test_a_name_over_the_argument_in_which_a_motion_is_differentiated_is_refused() -> None:
    """The line of the tangents moves lm after the name's line, "with all else as it was": a
    reader who takes E for a number fixed there would read another derivative. The prover refuses
    the program in the checker's words, and the checker refuses the file changed by hand. A name
    of the arguments that do not move is taken."""
    message = (
        "the name 'E' stands for a formula of lm, in which motion spring is differentiated after "
        "the name's line; write it out where it is"
    )
    assert not_written(ALONG.replace("START", 'let("E", a + lm * da)')) == message
    data = written(ALONG.replace("START", "a + lm * da"))
    statement = data["statements"][0]
    a, da, lm = (atom(statement, one) for one in ("a", "da", "lm"))
    assert why(named(data, [["E", [["1", [[a, 1]]], ["1", [[da, 1], [lm, 1]]]]]])) == message
    data = written(ALONG.replace("START", "(a + da) * (1 + lm)"))
    statement = data["statements"][0]
    a, da = atom(statement, "a"), atom(statement, "da")
    [words] = opened(named(data, [["A", [["1", [[a, 1]]], ["1", [[da, 1]]]]]]))
    assert words[0].endswith(
        "at first: x - lm * A - A == 0 and v == 0 and s == 0 and dx - A == 0 and dv == 0; it ends "
        "at the moment s is 1"
    )
    assert words[1:3] == [header("spring"), "A stands for a + da"]


BENDS = """
y, v, s = unknown("y"), unknown("v"), unknown("s")
y1, v1, p, w = unknown("y1"), unknown("v1"), unknown("p"), unknown("w")
top = follow(
    "top", [(y, v), (v, -1), (s, 1)], of=[y1, v1], start=[(y, START), (v, v1), (s, 0)], clock=s,
    until=-v >= 0, order=2,
)


@theorem
def it_bends():
    with stated("the height at the top bends"):
        return goes(
            [(p, 0), (w, 0)], [w > 0],
            [ending("it bends", says(always=[top.end(y, by=[y1, y1])(p, w) ** 2 >= 0]))],
            example=[p == 0, w == 1],
        )
"""
"""A ball thrown up, of order 2 and with no tangents, and how its height at the top bends with y1
(ADR 149): its jet line differentiates top twice in y1, with no line of tangents."""


def test_a_name_over_an_argument_of_a_derivative_of_a_higher_order_is_refused() -> None:
    """The jet line of `[jet y1=2]` moves y1 after the name's line, as the line of the tangents
    does for a first derivative: a reader who takes E for a number fixed there would read the
    derivative of another formula. The prover refuses the program in the checker's words, and the
    checker refuses the file changed by hand. A name of v1, in which top is not differentiated, is
    taken."""
    message = (
        "the name 'E' stands for a formula of y1, in which motion top is differentiated after "
        "the name's line; write it out where it is"
    )
    assert not_written(BENDS.replace("START", 'let("E", y1**2 + y1)')) == message
    data = written(BENDS.replace("START", "y1**2 + y1"))
    statement = data["statements"][0]
    y1 = atom(statement, "y1")
    assert why(named(data, [["E", [["1", [[y1, 1]]], ["1", [[y1, 2]]]]]])) == message
    data = written(BENDS.replace("START", 'let("V", v1**2 + v1) + y1'))
    [words] = opened(data)
    assert words[1:3] == [header("top"), "V stands for v1 + v1**2"]


def _integral_over_an_argument(spot: Data, name: str | None) -> Data:
    """The spot check's file, made by hand so that its motion ends at the time v1**2 + v1 + 1 of
    its argument v1, and its claim adds an integral over v1, of v1**2 + v1 + 1, from 0 to 1. The
    reader takes it: no rule of a motion that defines numbers looks into a plain integral but for
    its value. With `name`, that formula is named."""
    changed = without_names(spot)
    statement = changed["statements"][0]
    s, v1 = atom(statement, "s"), atom(statement, "v1")
    number = next(n for n, one in enumerate(statement["atoms"]) if "follow" in one)
    formula: list[Any] = [["1", [[v1, 2]]], ["1", [[v1, 1]]], ["1", []]]
    [top] = statement["follows"]
    top["timed"] = True
    top["until"] = [["1", [[s, 1]]], ["-1", [[v1, 2]]], ["-1", [[v1, 1]]], ["-1", []]]
    statement["atoms"].append(
        {
            "integral": {
                "of": formula,
                "antiderivative": [["1/3", [[v1, 3]]], ["1/2", [[v1, 2]]], ["1", [[v1, 1]]]],
                "by": v1,
                "rates": [[v1, [["1", []]]]],
                "at_from": [[v1, []]],
                "at_to": [[v1, [["1", []]]]],
            }
        }
    )
    integral = len(statement["atoms"]) - 1
    statement["ways"][0]["says"][0]["always"] = [
        [">=", [["1", [[number, 1]]], ["1", [[integral, 1]]]]]
    ]
    if name is not None:
        statement["let"] = [[name, formula]]
    return changed


def test_a_name_of_an_argument_that_an_integral_of_the_claims_binds_is_refused(spot: Data) -> None:
    """v1 is bound twice: by the motion, and by the integral, after the name's line. The name
    would print in the block, as the time, and could not print in the integral, which a reader by
    scope would then read as vv times 1. It is refused as a name over what the words bind after
    its line, as before (review B1)."""
    [words] = opened(_integral_over_an_argument(spot, None))
    assert words[0].endswith("it ends at the moment s is v1 + v1**2 + 1")
    assert (
        words[-1]
        == "from the start on: top.s(p, w) + integral(v1 + v1**2 + 1 dv1 from 0 to 1) >= 0"
    )
    assert why(_integral_over_an_argument(spot, "vv")) == (
        "the name 'vv' stands for a formula of v1, which the words bind after its line; write it "
        "out where it is bound"
    )


def test_a_name_of_a_block_is_printed_in_no_line_outside_it_whichever_comes_first() -> None:
    """The words of a formula, and those of an atom, are kept once made, for the names offered
    there (`_Names.offers`): a fold, or a root, made in the block is never given to a line outside
    it, nor one made outside to the block (review B1)."""
    for block_first in (True, False):
        assert _in_and_out_of_a_block(block_first) == (
            ["vv", "sqrt(vv)"],
            ["v1**2 + 1", "sqrt(v1**2 + 1)"],
        )


def _in_and_out_of_a_block(block_first: bool) -> tuple[list[str], list[str]]:
    """In one print, v1**2 + 1 and the root of it, printed in the block of the motion `top`,
    whose name vv is that formula, and outside it, in the order given."""
    atoms = [Atom("unknown", "v1"), Atom("root", of={((0, 2),): Fraction(1), (): Fraction(1)})]
    vv = Let("vv", {((0, 2),): Fraction(1), (): Fraction(1)})
    formulas: list[Polynomial] = [vv.expansion, {((1, 1),): Fraction(1)}]
    naming = _Names(len(atoms), (vv,), {0: "top"})
    found: dict[bool, list[str]] = {}
    token = _PRINTING.set(_Print(atoms))
    try:
        for inside in (block_first, not block_first):
            with naming.block("top", True) if inside else nullcontext(naming) as here:
                found[inside] = [_formula_in_words(atoms, one, here) for one in formulas]
    finally:
        _PRINTING.reset(token)
    return found[True], found[False]


# --- What it costs. ---


def _scoped(spot: Data, count: int, rate: bool = False) -> Data:
    """The spot check's file with `count` names of its motion, y**k + v, and with `rate`, a rate
    of v that each divides."""
    changed = copy.deepcopy(spot)
    statement = changed["statements"][0]
    y, v = atom(statement, "y"), atom(statement, "v")
    statement["let"] = [[f"N{k}", [["1", [[y, k]]], ["1", [[v, 1]]]]] for k in range(1, count + 1)]
    if rate:
        terms: list[Any] = [["-1", []]]
        for k in range(1, count + 1):
            terms += [["1", [[y, 2 * k]]], ["1", [[y, k], [v, 1]]]]
        statement["follows"][0]["rates"][1] = terms
    return changed


def test_the_scope_of_the_names_is_worked_out_in_work_linear_in_them(spot: Data) -> None:
    """Each name over what a motion binds is looked at once, and the map of what each motion
    binds is made once: the work grows by the same amount with each name."""

    def spent(count: int) -> int:
        s = _read_statement(_scoped(spot, count)["statements"][0])
        budget = _Budget(10**12, "too much")
        with _opened(budget):
            scopes = _ask_names_bind_nothing(s)
        assert scopes == dict.fromkeys(range(count), "top")
        return budget.spent()

    work = {count: spent(count) for count in (32, 64, 128, 256)}
    assert work[256] - work[128] == 2 * (work[128] - work[64]) == 4 * (work[64] - work[32])


def test_many_names_of_one_motion_that_divide_its_rate_are_refused_in_their_own_words_soon(
    spot: Data,
) -> None:
    """256 names of one motion, each dividing a rate of 513 terms: the folds pass what the names
    of one statement may take to print (ADR 124, 129), and the file is refused with the words of
    that cap, as one with 256 names of the statement is."""
    with within_seconds(2):
        assert certificates.check(_scoped(spot, 256, rate=True)).problems == [
            f"a_name_inside_a_definition: {_PRINT_TOO_MUCH}"
        ]
    [words] = opened(_scoped(spot, 4, rate=True))
    assert words[1:3] == [header("top"), "N4 stands for y**4 + v"]


# --- What no file printed, or spent, before this, prints and spends as it did. ---

CONSTANTS = """
y, v, s = unknown("y"), unknown("v"), unknown("s")
y1, v1 = unknown("y1"), unknown("v1")
pp = let("pp", pi_angle**2 + 1)
top = follow(
    "top", [(y, v), (v, -1 + pp * y), (s, 1)], of=[y1, v1], start=[(y, y1), (v, v1), (s, 0)],
    clock=s, until=-v >= 0,
)
p, w, C = unknown("p"), unknown("w"), unknown("C")


@theorem
def it_is_not_negative():
    with stated("the time to the top is not negative"):
        room = let("room", p**2 + w**2 + 1)
        return goes(
            [(p, 0), (w, 0)], [w > 0],
            [ending("it is not negative", says(always=[top.end(s)(p, w) * room >= 0]))],
            example=[p == 1, w == 1],
        )


@theorem
def one_bound():
    with stated("the time to the top is at most C w"):
        T = let("T", top.end(s)(p, w))
        return same_for_all(
            [C], of=[],
            show=lambda: goes(
                [(p, 0), (w, 0)], [w > 0],
                [ending("it is soon there", says(always=[C * w - T >= 0]))],
                example=[p == 1, w == 1, C == 1],
            ),
        )
"""
"""A name of constants folds into the rate of a motion that defines numbers, beside the names of
a statement about it, in a `goes` and in a `goes` inside "same_for_all", which offers none."""

CONSTANTS_WORDS = {
    "it_is_not_negative": [
        MOMENTS,
        "pp stands for pi**2 + 1",
        "room stands for p**2 + w**2 + 1",
        "motion top of (y1, v1): y changes at the rate v, v changes at the rate y * pp - 1, s "
        "changes at the rate 1 (its clock); at first: y - y1 == 0 and v - v1 == 0 and s == 0; it "
        "ends at the first moment at which -v >= 0",
        TOP_NUMBERS,
        *GOES_LINES,
        "from the start on: top.s(p, w) * room >= 0",
    ],
    "one_bound": [
        MOMENTS,
        "T stands for top.s(p, w)",
        "motion top of (y1, v1): y changes at the rate v, v changes at the rate y + y * pi**2 - 1, "
        "s changes at the rate 1 (its clock); at first: y - y1 == 0 and v - v1 == 0 and s == 0; it "
        "ends at the first moment at which -v >= 0",
        TOP_NUMBERS,
        "there is a number C, the same for all of this, with which all that follows is so",
        *GOES_LINES[:4],
        "the way 'it is soon there' says that all of this is so",
        "from the start on: w * C - T >= 0",
    ],
}
"""The words of `CONSTANTS` as main printed them before names inside a definition: recorded on
516416afe, and the same on c2cfa2206, which this change was built on."""


def _spent(statement: Data) -> int:
    """What printing a statement of a file spends, from a budget of its own."""
    s = _read_statement(statement)
    budget = _Budget(10**9, "too much")
    with _opened(budget):
        in_words(s)
    return budget.spent()


def test_a_name_of_constants_folds_into_a_motion_as_before_and_spends_as_before() -> None:
    """Golden words and work, recorded on main before this change (516416afe and c2cfa2206): no
    file has a name of a motion's own, so each prints as it did, and spends as much, unit for
    unit."""
    data = written(CONSTANTS)
    found = {name: lines for name, _, [(_, _, lines)] in certificates.check(data).resting}
    assert found == CONSTANTS_WORDS
    assert [_spent(one) for one in data["statements"]] == [3800, 2387]


def test_a_question_about_a_motion_that_defines_numbers_prints_and_spends_as_before() -> None:
    """The question of `test_named_subexpressions`, made by hand, with a name of the statement."""
    data = _asked(written(TOP_GOES.replace("NAME", "T")))
    [words] = opened(data)
    assert words == [
        MOMENTS,
        "T stands for top.s(p, w)",
        "the question, whether all that follows, up to the answer, is so",
        "motion top of (y1, v1): y changes at the rate v, v changes at the rate -1, s changes at "
        "the rate 1 (its clock); at first: y - y1 == 0 and v - v1 == 0 and s == 0; it ends at the "
        "first moment at which -v >= 0",
        TOP_NUMBERS,
        *GOES_LINES,
        "from the start on: T >= 0",
    ]
    assert _spent(data["statements"][0]) == 2218


def test_the_words_without_names_of_a_file_with_names_inside_a_definition_are_unchanged(
    spot: Data,
) -> None:
    """`in_words(replace(s, lets=()))` is the text that a judge may pin: the same with or
    without the names of a motion."""
    s = _read_statement(spot["statements"][0])
    plain = _read_statement(without_names(spot)["statements"][0])
    assert in_words(replace(s, lets=())) == in_words(plain)


# --- The pages show what the checker prints. ---

DOCS = Path(__file__).parent.parent / "docs"


@pytest.mark.parametrize(
    ("page", "heading"),
    [
        ("adr/0136-names-inside-a-definition.md", "## Decision"),
        ("specs/language/claims.md", "### Names inside a definition"),
    ],
)
def test_the_program_on_a_page_prints_what_the_page_shows(page: str, heading: str) -> None:
    """The text shown is the words of the open goal, or their first lines, then `...`."""
    section = (DOCS / page).read_text(encoding="utf-8").split(heading)[1].split("\n## ")[0]
    program = section.split("```python totum\n")[1].split("```")[0]
    shown = section.split("```text\n")[1].split("```")[0].splitlines()
    [words] = opened(written(program))
    if shown[-1] == "...":
        words, shown = words[: len(shown) - 1], shown[:-1]
    assert words == shown


# --- Names of the rates of the tangents: `follow(..., names=[...])`. ---

TANGENTS = """
x, v, s, dx, dv = (unknown(n) for n in ("x", "v", "s", "dx", "dv"))
a, lm, k = unknown("a"), unknown("lm"), unknown("k")
spring = follow(
    "spring", [(x, v), (v, -x - v**3), (s, 1)], of=[a, lm],
    start=[(x, a + lm), (v, 0), (s, 0)], clock=s, at_time=1,
    along=[(lm, [(x, dx), (v, dv)])],NAMES
)
p, q = unknown("p"), unknown("q")


@theorem
def it_moves():
    with stated("it moves with the start"):
        return goes(
            [(p, 0), (q, 0)], [q > 0],
            [ending("it does", says(always=[spring.end(x, by=lm)(p, 0) ** 2 >= 0]))],
            example=[p == 1, q == 1],
        )
"""
"""A stiff spring whose start moves with lm: `follow` works out the rate of dv, -dx - 3 v**2 dv."""


def tangents(names: str) -> str:
    """`TANGENTS` with `names=` given these, or with none."""
    return TANGENTS.replace("NAMES", f"\n    names=[{names}]," if names else "")


def test_a_name_given_to_follow_prints_in_the_rates_of_the_tangents() -> None:
    """No program builds the rate of dv, so its parts are named with `names=`."""
    [words] = opened(written(tangents('let("e", 3 * v**2 * dv)')))
    assert words[:3] == [
        "motion spring of (a, lm): x changes at the rate v, v changes at the rate -x - v**3, s "
        "changes at the rate 1 (its clock), dx changes at the rate dv, dv changes at the rate "
        "-dx - e; at first: x - a - lm == 0 and v == 0 and s == 0 and dx - 1 == 0 and dv == 0; it "
        "ends at the moment s is 1",
        header("spring"),
        "e stands for 3 * v**2 * dv",
    ]


def test_names_given_to_follow_are_no_part_of_the_motion() -> None:
    """The file is the file of the motion without them, and a `let`: what makes two definitions
    one, and all that a rule reads, is the same."""
    assert without_names(written(tangents('let("e", 3 * v**2 * dv)'))) == written(tangents(""))


@pytest.mark.parametrize(
    ("names", "message"),
    [
        (
            "3 * v**2 * dv",
            "names takes formulas named with let, as let('tX1', tY1 + mu * tQ1), not 3 v^2 dv",
        ),
        (
            'let("e", 3 * k * dv)',
            "the name 'e' is of k, which is not of the motion: a name of a motion is made of its "
            "unknowns, their derivatives in its arguments, and its arguments alone",
        ),
        (
            'let("e", least(v, dv) * dv)',
            "the name 'e' of a motion is made of sums, products, roots, one over, waves, e, logs, "
            "atan and erf",
        ),
        (
            'let("cc", pi_angle**2 + 1)',
            "the name 'cc' is of no unknown of the motion: a name of a motion is made of its "
            "unknowns, their derivatives in its arguments, and its arguments alone",
        ),
    ],
    ids=["no name", "not of the motion", "a least", "of constants alone"],
)
def test_follow_takes_names_of_the_motion_alone(names: str, message: str) -> None:
    """`follow` asks only their shape, as there is no statement yet, by the walk of its rates. A
    name of constants alone would be a name of each statement that writes the motion, printed at
    its top and folded into its claims, which is not what `names=` is for."""
    result = check("from totum import *\n" + dedent(tangents(names)), "names.totum.py")
    assert [problem.message for problem in result.problems][:1] == [message]


def test_a_name_given_to_follow_over_the_argument_of_along_is_refused_as_it_is_written() -> None:
    """Where a name may print, the checker works out from the statement, and the prover asks it,
    in the checker's words, before it writes one: there is one copy of that rule."""
    assert not_written(tangents('let("L", lm * dv + dx)')) == (
        "the name 'L' stands for a formula of lm, in which motion spring is differentiated after "
        "the name's line; write it out where it is"
    )


def test_names_given_to_follow_are_taken_where_a_statement_says_what_it_says_alone() -> None:
    """A statement that meets the motion first in a proof, and not in what it says, prints it
    without its names, as it does the names that its rates were built of."""
    x, v, s, dx, dv = (unknown(name) for name in ("x", "v", "s", "dx", "dv"))
    a, lm = unknown("a"), unknown("lm")
    spring = follow(
        "spring",
        [(x, v), (v, -x - v**3), (s, 1)],
        of=[a, lm],
        start=[(x, a + lm), (v, 0), (s, 0)],
        clock=s,
        at_time=1,
        along=[(lm, [(x, dx), (v, dv)])],
        names=[let("e", 3 * v**2 * dv)],
    )
    for saying, taken in ((True, ["e"]), (False, [])):
        table = _Table()
        table.saying = saying
        table.definition(spring)
        table.said_names(())
        assert [name for name, _ in table.lets] == taken
