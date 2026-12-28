"""A premise at every point is not read where one of its numbers runs (ADR 113, found later).

`increases` and an integral with a log, a root, or a division each prove a claim for any one
number between two ends, in a run of their own. A premise such as `F(y)^2 <= eps^2` holds for the
one value of eps that the statement speaks of, and not for every eps between two ends. Read inside
a run over eps, it would say that of each of them, with the same field F.
"""

import copy
import json
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.certificates.work import recording
from totum.checking.checker import check
from totum.prover.core import premises
from totum.prover.witness.book import Book
from totum.prover.witness.table import NotWritten

# A ball z on a ramp whose slope eps^2 - F(x)^2 is not below zero: z + 1 > 0 stays so.
GROWS = """
x, z, y, eps, k = (unknown(name) for name in ("x", "z", "y", "eps", "k"))
F = field("F", "1", of=[y], order=1)

@theorem
def grows():
    with given(k > 0, k**2 <= eps**2):
        with everywhere([F(y)**2 <= eps**2, F(y)**2 >= k**2], at=[y], example=[(F, k)]):
            return lasts([(x, 0), (z, eps**2 - F(x)**2)], [z + 1 > 0])
"""

SPENT = 9_271
"""What the second checker spends on the honest proof of GROWS, which has no run with a number
that runs: the same as before such a run asked anything of a premise (ADR 129)."""
SPENT_OVER_W = 11_532 + 2 * 103
"""What it spends on the proof of `_rate_shown_by_increases("w", "x")`: what it spent before, and
103 for each of the two claims read inside the run over w, for the atoms that each reaches."""

RUNS = (
    "grows: a premise at every point is about one value of each of its numbers: it is not read "
    "where one of them runs"
)


def _written(source: str) -> dict[str, Any]:
    """The proof file of a program that is accepted, checked again by `certificates/`."""
    result = check(dedent(source), "runs.totum.py")
    assert result.ok, [problem.message for problem in result.problems]
    book = Book()
    assert all(book.add(theorem) for theorem in result.theorems)
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    assert not certificates.check(copy.deepcopy(data)).problems
    return data


def _words(data: dict[str, Any]) -> list[str]:
    replay = certificates.check(copy.deepcopy(data))
    assert not replay.problems, replay.problems
    [(_, [lines])] = replay.theorems
    return lines


def _refused(data: dict[str, Any]) -> str:
    [problem] = certificates.check(copy.deepcopy(data)).problems
    return problem


class _File:
    """The proof file of a program, GROWS if no other, with names for its atoms."""

    def __init__(self, source: str = GROWS) -> None:
        self.data = _written(source)
        self.statement: dict[str, Any] = self.data["statements"][0]
        self.atoms: list[dict[str, Any]] = self.statement["atoms"]
        self.rest: list[Any] = self.statement["proofs"][0]["rest"]

    def number(self, name: str) -> int:
        return next(n for n, atom in enumerate(self.atoms) if atom.get("name") == name)

    def jet_at(self, name: str) -> int:
        """The atom of F at an unknown."""
        here = self.number(name)
        return next(
            n
            for n, atom in enumerate(self.atoms)
            if "jet" in atom and atom["jet"]["arguments"][0][1] == [["1", [[here, 1]]]]
        )

    def add(self, atom: dict[str, Any]) -> int:
        self.atoms.append(atom)
        return len(self.atoms) - 1

    def at(self, name: str) -> list[Any]:
        """The value of the point of a premise: an unknown."""
        return _formula((1, {name: 1}), names=self)

    def rate_of_z(self, *terms: tuple[int, dict[str | int, int]]) -> None:
        z = self.number("z")
        self.statement["rates"] = [[self.number("x"), []], [z, _formula(*terms, names=self)]]


def _formula(*terms: tuple[int, dict[str | int, int]], names: _File) -> list[Any]:
    """A polynomial as the file writes it: each term a number and the powers of named atoms."""
    written = []
    for number, powers in terms:
        monomial = sorted(
            (names.number(name) if isinstance(name, str) else name, power)
            for name, power in powers.items()
        )
        written.append([str(number), [list(pair) for pair in monomial]])
    return written


def _sum(kind: str, of: list[Any], *terms: tuple[int, list[int]]) -> list[Any]:
    return ["sum", kind, of, [[str(times), facts, []] for times, facts in terms]]


def _after(facts: int, rest: list[Any]) -> list[Any]:
    """A proof of sums and premises at points, as it reads after this many facts before it."""
    moved = copy.deepcopy(rest)
    for step in moved:
        assert step[0] in ("sum", "at_point")
        if step[0] == "sum":
            for term in step[3]:
                term[1] = [fact + facts for fact in term[1]]
        else:
            step[4] = [fact + facts for fact in step[4]]
    return moved


def _forged_rate() -> _File:
    """z falls at the rate 1 - 3 k^2, and a proof says that the rate is not below zero.

    It reads the premise `eps^2 - F(x)^2 >= 0` inside `increases` over eps from 0 to 1, where it
    would say that each eps there is at least |F(x)|. With the other premise, `F(x)^2 >= k^2`, the
    rate of eps^3 - 3 k^2 eps would be 3 eps^2 - 3 k^2 >= 0, and so 1 - 3 k^2 >= 0. That is false:
    with eps = k = 1 and F = 1 both premises and what is given hold, and z falls at the rate -2.
    """
    file = _File()
    file.rate_of_z((1, {}), (-3, {"k": 2}))
    x = file.at("x")
    three = _formula((3, {"eps": 2}), (-3, {"k": 2}), names=file)
    inside = [["at_point", 0, 0, [x], []], ["import", 0], _sum(">=", three, (3, [2]), (3, [3]))]
    cubic = _formula((1, {"eps": 3}), (-3, {"eps": 1, "k": 2}), names=file)
    one = _formula((1, {}), names=file)
    file.rest[:] = [
        ["at_point", 0, 1, [x], []],
        _sum(">", one, (1, [])),
        ["increases", file.number("eps"), [], one, cubic, 1, inside, False],
    ]
    return file


def test_a_premise_is_not_read_inside_an_increase_over_one_of_its_numbers() -> None:
    assert _refused(_forged_rate().data) == RUNS


def test_without_the_premise_inside_the_proof_does_not_add_up() -> None:
    """The same file, with the premise left out inside: so it was the premise that was used."""
    file = _forged_rate()
    three = _formula((3, {"eps": 2}), (-3, {"k": 2}), names=file)
    file.rest[2][6] = [_sum(">=", three, (3, []))]
    assert _refused(file.data) == "grows: the parts do not add up to the goal"


def test_a_premise_is_not_differentiated_inside_an_increase_over_one_of_its_numbers() -> None:
    """This pins where the refusal sits: before what `differentiated` asks of the claim. The claim
    here is not an equation, so the file was refused before, in other words. The hole itself, an
    equation of a premise about eps differentiated inside a run over eps, is `DIFFERENTIATED`."""
    file = _forged_rate()
    file.rest[2][6][0] = ["differentiated", 0, 0, [file.number("y")], [file.at("x")], []]
    assert _refused(file.data) == RUNS


def test_a_premise_is_not_read_inside_a_run_inside_a_run_over_one_of_its_numbers() -> None:
    """Inside `increases` over w, itself inside `increases` over eps, eps runs too.

    The run over w shows eps^2 - k^2 >= 0 for each w from the premise at x, and so that
    w (eps^2 - k^2) does not fall from 0 to 1. Around it eps runs from 0 to 1, as before.
    """
    file = _forged_rate()
    w = file.add({"name": "w"})
    x = file.at("x")
    gap = _formula((1, {"eps": 2}), (-1, {"k": 2}), names=file)
    innermost = [["at_point", 0, 0, [x], []], ["import", 2], _sum(">=", gap, (1, [2]), (1, [3]))]
    line = _formula((1, {w: 1, "eps": 2}), (-1, {w: 1, "k": 2}), names=file)
    one = _formula((1, {}), names=file)
    three = _formula((3, {"eps": 2}), (-3, {"k": 2}), names=file)
    file.rest[2][6] = [
        ["import", 0],
        _sum(">", one, (1, [])),
        ["increases", w, [], one, line, 3, innermost, False],
        _sum(">=", three, (3, [4])),
    ]
    assert _refused(file.data) == RUNS


def _integral_over_eps(low: int, high: int, inside: list[Any], times: int) -> _File:
    """GROWS, with the integral of 1 / eps^2 by eps from `low` to `high` given its value first.

    `inside` is the proof that 1 / eps has a value between the ends, which begins with two facts,
    where eps is, and ends with a fact that eps times eps to the power `times - 1` is above zero.
    Then eps is not zero, and 1 / eps has a value. A fact `k > 0` is the first fact around it.
    The proof of the rate follows, as it was written.
    """
    file = _File()
    eps, k = file.number("eps"), file.number("k")
    over = file.add({"inverse": _formula((1, {"eps": 1}), names=file)})
    area = file.add(
        {
            "integral": {
                "of": _formula((1, {over: 2}), names=file),
                "by": eps,
                "antiderivative": _formula((-1, {over: 1}), names=file),
                "rates": [[eps, _formula((1, {}), names=file)]],
                "at_from": [[eps, _formula((low, {}), names=file)]],
                "at_to": [[eps, _formula((high, {}), names=file)]],
            }
        }
    )
    plain = _formula((1, {"eps": 1}), names=file)
    shown = len(inside) + 1
    part = _formula((1, {"eps": times - 1} if times > 1 else {}), names=file)
    inside = [*inside, ["nonzero", plain, part, shown], ["exists", over, shown + 1]]
    file.rest[:] = [
        ["given", ">", [["1", [[k, 1]]]], False],
        _sum(">=", _formula((high - low, {}), names=file), (high - low, [])),
        ["integral", area, 1, inside],
        *_after(3, file.rest),
    ]
    return file


def test_a_premise_is_not_read_between_the_ends_of_an_integral_over_one_of_its_numbers() -> None:
    """The integral of 1 / eps^2 by eps from -1 to 1 has no value: 1 / eps has none at 0.

    The premises at x, read for each eps between the ends, would give eps^2 >= F(x)^2 >= k^2 > 0
    there, so that 1 / eps had a value at each one. Then the integral would be -1/1 - 1/1 = -2,
    though what is integrated is above zero.
    """
    probe = _File()
    x, square = probe.at("x"), _formula((1, {"eps": 2}), names=probe)
    inside = [
        ["at_point", 0, 0, [x], []],
        ["at_point", 0, 1, [x], []],
        ["import", 0],
        _sum(">", square, (1, [2]), (1, [3]), (1, [4, 4])),
    ]
    assert _refused(_integral_over_eps(-1, 1, inside, 2).data) == RUNS


def test_a_claim_of_a_premise_about_none_of_what_runs_is_read_between_the_ends() -> None:
    """From 1 to 2 eps is above zero. The claim `F(x)^2 >= k^2`, about k and not eps, is read
    there: it holds of the field as it is, at each point."""
    probe = _File()
    x, plain = probe.at("x"), _formula((1, {"eps": 1}), names=probe)
    inside = [["at_point", 0, 1, [x], []], _sum(">", plain, (1, [0]), (1, []))]
    lines = _words(_integral_over_eps(1, 2, inside, 1).data)
    assert lines[3] == "z changes at the rate eps**2 - F(x)**2"


def _rate_shown_by_increases(runner: str, at: str) -> _File:
    """z rises at the rate eps^2 - k^2, shown inside `increases` over `runner` from 0 to 1, of
    `runner` (eps^2 - k^2), from both premises at the point `at`. Neither is about the runner,
    which is a new unknown w, or the point y of the premise itself."""
    file = _File()
    if runner == "w":
        file.add({"name": "w"})
    file.rate_of_z((1, {"eps": 2}), (-1, {"k": 2}))
    point = file.at(at)
    gap = _formula((1, {"eps": 2}), (-1, {"k": 2}), names=file)
    inside = [["at_point", 0, 0, [point], []], ["at_point", 0, 1, [point], []]]
    inside.append(_sum(">=", gap, (1, [2]), (1, [3])))
    line = _formula((1, {runner: 1, "eps": 2}), (-1, {runner: 1, "k": 2}), names=file)
    one = _formula((1, {}), names=file)
    increase = ["increases", file.number(runner), [], one, line, 0, inside, False]
    file.rest[:] = [_sum(">", one, (1, [])), increase]
    return file


def test_a_premise_whose_numbers_do_not_run_is_read_inside_an_increase() -> None:
    lines = _words(_rate_shown_by_increases("w", "x").data)
    assert lines[3] == "z changes at the rate eps**2 - k**2"
    assert lines[-1] == "so, from then on: z + 1 > 0"


def test_a_premise_is_read_inside_an_increase_over_its_point_at_that_point() -> None:
    """The premise at the point y, for each y between the ends, is the premise at each point."""
    lines = _words(_rate_shown_by_increases("y", "y").data)
    assert lines[3] == "z changes at the rate eps**2 - k**2"


# What holds at every point only where a fixed number is above zero.
WHERE = """
x, z, y, eps, k = (unknown(name) for name in ("x", "z", "y", "eps", "k"))
F = field("F", "1", of=[y], order=1)

@theorem
def grows():
    with given(k > 0):
        with everywhere([F(y)**2 >= k**2], at=[y], where=[eps > 0], example=[(F, k)]):
            return lasts([(x, F(x)), (z, 0)], [z + 1 > 0])
"""


def test_a_premise_is_not_read_where_a_number_of_where_it_holds_runs() -> None:
    """Its claim `F(y)^2 >= k^2` is not about eps, but where it holds is. For eps = -1 the premise
    says nothing of F, and F = 0 meets it. Inside `increases` over eps from 1 to 2, eps > 0, and
    the claim at x would be read of that F too: before, this file was taken, with `F(x)^2 >= k^2`
    a fact there."""
    file = _File(WHERE)
    plain, one = _formula((1, {"eps": 1}), names=file), _formula((1, {}), names=file)
    inside = [
        _sum(">", plain, (1, [0]), (1, [])),
        ["at_point", 0, 0, [file.at("x")], [2]],
        _sum(">=", one, (1, [])),
    ]
    file.rest[:] = [
        _sum(">", one, (1, [])),
        ["increases", file.number("eps"), one, _formula((2, {}), names=file), plain, 0, inside],
        *_after(2, file.rest),
    ]
    assert _refused(file.data) == RUNS


def _spent(data: dict[str, Any]) -> int:
    with recording() as spent:
        assert not certificates.check(copy.deepcopy(data)).problems
    return sum(one.units for one in spent)


def test_a_proof_with_no_number_that_runs_spends_what_it_spent() -> None:
    """Only a run with a number that runs asks of a premise what it is about (ADR 129): what the
    honest proof of GROWS spends is what it spent before that was asked."""
    assert _spent(_File().data) == SPENT


def test_a_premise_read_inside_an_increase_is_charged_for_what_it_is_about() -> None:
    """Each claim read inside `increases` over w spends for the atoms that it, and where it holds,
    reach, which is asked of them there and nowhere else."""
    assert _spent(_rate_shown_by_increases("w", "x").data) == SPENT_OVER_W


# The false claim of `_forged_rate`, as a program: the prover is asked to show it.
FALLS = """
x, z, y, eps, k = (unknown(name) for name in ("x", "z", "y", "eps", "k"))
F = field("F", "1", of=[y], order=1)

@theorem
def falls():
    with given(k > 0, k**2 <= eps**2):
        with everywhere([F(y)**2 <= eps**2, F(y)**2 >= k**2], at=[y], example=[(F, k)]):
            ramp = increases(eps**3 - 3 * k**2 * eps, by=eps, start=0, end=1,
                             using=[F(x)**2 >= k**2])
            return lasts([(x, 0), (z, 1 - 3 * k**2)], [z + 1 > 0], using=[ramp])
"""


def test_the_prover_reads_no_premise_where_one_of_its_numbers_runs() -> None:
    """Inside `increases` over eps, the prover puts in the premise about k alone, and not the one
    about eps. So it finds no proof of the false claim, and gives a case where it fails."""
    result = check(dedent(FALLS), "runs.totum.py")
    [problem] = result.problems
    assert problem.message.startswith(
        "cannot show that '1 + z > 0' lasts: where '1 + z' is 0, its change can be below zero"
    )


def test_the_prover_writes_no_premise_where_one_of_its_numbers_runs(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Were the search to put the premise in there, the writer would refuse it, in the words of
    the second checker: so it never writes a file that the checker refuses."""
    monkeypatch.setattr(premises, "_about_what_runs", lambda *_: False)
    result = check(dedent(FALLS), "runs.totum.py")
    assert result.ok, [problem.message for problem in result.problems]
    with pytest.raises(NotWritten) as refused:
        Book().add(result.theorems[0])
    assert str(refused.value) == RUNS.removeprefix("grows: ")


def _not_shown(source: str) -> str:
    """What the prover says of a program it does not show."""
    result = check(dedent(source), "runs.totum.py")
    [problem] = result.problems
    return problem.message


HEAD = """
x, z, y, eps, k, w = (unknown(name) for name in ("x", "z", "y", "eps", "k", "w"))
F = field("F", "1", of=[y], order=1)
"""

# The false claim of FALLS, with the premises read in a run over w inside the run over eps.
NESTED = (
    HEAD
    + """
@theorem
def falls():
    with given(k > 0, k**2 <= eps**2):
        with everywhere([F(y)**2 <= eps**2, F(y)**2 >= k**2], at=[y], example=[(F, k)]):
            inner = increases(w * (eps**2 - k**2), by=w, start=0, end=1,
                              using=[F(x)**2 <= eps**2, F(x)**2 >= k**2])
            ramp = increases(eps**3 - 3 * k**2 * eps, by=eps, start=0, end=1, using=[inner])
            return lasts([(x, 0), (z, 1 - 3 * k**2)], [z + 1 > 0], using=[ramp])
"""
)


def test_the_prover_reads_no_premise_inside_a_run_inside_a_run_over_one_of_its_numbers() -> None:
    """In the run over w, eps runs too, as the run over eps is around it."""
    assert _not_shown(NESTED).startswith("'eps^2 - F(x)^2 >= 0' does not hold in every case")


def test_the_prover_writes_no_premise_inside_a_run_inside_a_run_over_one_of_its_numbers(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Its writer knows each number that runs around the run over w, and so refuses too."""
    monkeypatch.setattr(premises, "_about_what_runs", lambda *_: False)
    result = check(dedent(NESTED), "runs.totum.py")
    assert result.ok, [problem.message for problem in result.problems]
    with pytest.raises(NotWritten) as refused:
        Book().add(result.theorems[0])
    assert str(refused.value) == RUNS.removeprefix("grows: ")


# `F(x)^2 >= k^2` is asked for inside `increases` over eps from 1 to 2, where eps > 0.
WHERE_RUNS = (
    HEAD
    + """
@theorem
def grows():
    with given(k > 0):
        with everywhere([F(y)**2 >= k**2], at=[y], where=[eps > 0], example=[(F, k)]):
            ramp = increases(eps, by=eps, start=1, end=2, using=[F(x)**2 >= k**2])
            return lasts([(x, F(x)), (z, 0)], [z + 1 > 0], using=[ramp])
"""
)


def test_the_prover_reads_no_premise_where_a_number_of_where_it_holds_runs() -> None:
    """The premise holds only where eps > 0, for the one eps of the statement: so it is not read
    where eps runs, and `F(x)^2 >= k^2` is not shown there. For eps = -1, F = 0 meets it."""
    assert _not_shown(WHERE_RUNS).startswith("'- k^2 + F(x)^2 >= 0' does not hold in every case")


# Inside `increases` over the point y of the premise, the premise at y is read.
OVER_THE_POINT = (
    HEAD
    + """
@theorem
def grows():
    with given(k > 0, k**2 <= eps**2):
        with everywhere([F(y)**2 <= eps**2, F(y)**2 >= k**2], at=[y], example=[(F, k)]):
            ramp = increases(y * (eps**2 - k**2), by=y, start=0, end=1,
                             using=[F(y)**2 <= eps**2, F(y)**2 >= k**2])
            return lasts([(x, 0), (z, eps**2 - k**2)], [z + 1 > 0], using=[ramp])
"""
)


def test_the_prover_reads_a_premise_inside_a_run_over_its_point() -> None:
    """A point stands for any number, so the premise holds at each y between the ends."""
    lines = _words(_written(OVER_THE_POINT))
    assert lines[3] == "z changes at the rate eps**2 - k**2"


# A false claim: F = eps y and k = eps meet the premises and what is given, x does not move, and
# z falls at the rate -(1 - k)^3 - k^3, which is -1/4 at k = 1/2. Before, the prover showed it,
# reading `F'(x) - eps == 0`, the first premise differentiated, inside `increases` over eps.
DIFFERENTIATED = """
x, z, y, eps, k = (unknown(name) for name in ("x", "z", "y", "eps", "k"))
F = field("F", "1", of=[y], order=2)

@theorem
def falls():
    with given(k - eps == 0):
        with everywhere([F(y) - eps * y == 0, F(y) - k * y == 0], at=[y], example=[(F, eps * y)]):
            ramp = increases(-(eps - k)**3 / 3, by=eps, start=0, end=1,
                             using=[partial(F(x), x) - k == 0, partial(F(x), x) - eps == 0])
            return lasts([(x, partial(F(x), x) - k), (z, -(1 - k)**3 - k**3)], [z + 1 > 0],
                         using=[ramp])
"""


def test_the_prover_differentiates_no_premise_where_one_of_its_numbers_runs() -> None:
    assert _not_shown(DIFFERENTIATED).startswith(
        "'- eps + F(x) jet (1,) == 0' does not hold in every case"
    )


# A premise whose `F(eps)` cancels: it is written, and read, as `F(y)^2 >= k^2`, about no eps.
CANCELLED = (
    HEAD
    + """
@theorem
def grows():
    with given(k > 0, k**2 <= eps**2):
        with everywhere([{}, F(y)**2 <= eps**2], at=[y], example=[(F, k)]):
            ramp = increases(eps, by=eps, start=1, end=2, using=[{}])
            return lasts([(x, F(x)), (z, 0)], [z + 1 > 0], using=[ramp])
"""
)


@pytest.mark.parametrize(
    "premise", ["F(y)**2 + 0 * F(eps) >= k**2", "F(y + 0 * F(eps))**2 >= k**2"]
)
def test_a_premise_is_about_the_numbers_it_is_written_with(premise: str) -> None:
    """What cancelled in a premise, or in an argument of a field there, is not in it: the prover
    reads it inside `increases` over eps, and the second checker reads it there too, as it is
    written."""
    file = _File(CANCELLED.format(premise, "F(x)**2 >= k**2"))
    [written] = file.statement["everywhere"]
    assert written["claims"][0] == [
        ">=",
        _formula((-1, {"k": 2}), (1, {file.jet_at("y"): 2}), names=file),
    ]
    plain, one = _formula((1, {"eps": 1}), names=file), _formula((1, {}), names=file)
    inside = [["at_point", 0, 0, [file.at("x")], []], _sum(">=", one, (1, []))]
    file.rest[:] = [
        _sum(">", one, (1, [])),
        ["increases", file.number("eps"), one, _formula((2, {}), names=file), plain, 0, inside],
        *_after(2, file.rest),
    ]
    assert _words(file.data)[-1] == "so, from then on: z + 1 > 0"


def test_a_premise_about_a_field_at_the_number_that_runs_is_not_read_there() -> None:
    """`F(eps)` that does not cancel is about eps, which runs."""
    source = CANCELLED.format("F(y)**2 + F(eps)**2 >= k**2", "F(x)**2 + F(eps)**2 >= k**2")
    assert _not_shown(source).startswith("'- k^2 + F(eps)^2 + F(x)^2 >= 0' does not hold")
