"""Independent checks that refuse forged certificates and simulate a returned motion."""

import copy
import json
import random
from fractions import Fraction
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.checker import check
from totum.witness import Book


def _returns_certificate() -> dict[str, Any]:
    """Write a cycle whose moving coordinate returns to its start by exact integration."""
    source = dedent(
        """
        from totum import *
        q, x, k, Q = (unknown(name) for name in ("q", "x", "k", "Q"))

        @theorem
        def it_returns():
            with given(k > 0, Q > 0, example=[k == 1, Q == 2, q == 2, x == 0]):
                return returns(x == 0, [(q, -1), (x, -k * (q - Q / 2))], cycles=q, by=Q)
        """
    )
    return _written(source)


def _written(source: str) -> dict[str, Any]:
    result = check(source, "motion.totum.py")
    assert result.ok, result.problems
    book = Book()
    assert all(book.add(theorem) for theorem in result.theorems)
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    assert not certificates.check(data).problems
    return data


def test_rejects_a_forged_return_rate_and_simulates_exact_random_cycles() -> None:
    """The altered rate fails; exact rational starts return under the original rate."""
    data = _returns_certificate()
    forged = copy.deepcopy(data)
    statement = forged["statements"][0]
    moving = next(atom for atom, _ in statement["rates"] if atom != statement["rates"][0][0])
    statement["rates"] = [
        [atom, [["1", []]]] if atom == moving else [atom, rate] for atom, rate in statement["rates"]
    ]
    assert certificates.check(forged).problems

    random_ = random.Random(263)
    for _ in range(100):
        k = Fraction(random_.randint(1, 9), random_.randint(1, 9))
        duration = Fraction(random_.randint(1, 9), random_.randint(1, 9))
        initial = Fraction(random_.randint(-9, 9), random_.randint(1, 9))
        # Midpoint integration is exact for the affine rate over this full cycle.
        pieces = random_.randint(1, 12)
        step = duration / pieces
        net_change = sum(
            (
                -k * (duration * (1 - Fraction(2 * index + 1, 2 * pieces)) - duration / 2) * step
                for index in range(pieces)
            ),
            Fraction(0),
        )
        assert initial + net_change == initial


def test_rejects_a_changed_proof_step_in_a_valid_return_certificate() -> None:
    """Changing the equality step must invalidate an otherwise valid return proof."""
    data = _returns_certificate()
    [statement] = data["statements"]
    [proof] = statement["proofs"]
    [step] = proof
    assert step[0] == "sum"
    assert step[1] == "=="

    step[1] = ">"

    assert certificates.check(data).problems


@pytest.mark.parametrize(
    ("rule", "source", "field", "replacement", "expected"),
    [
        (
            "numbers",
            "x = unknown('x')\n@theorem\ndef it():\n    return show(x**2 >= 0)\n",
            "proofs",
            [],
            "each claim needs a proof",
        ),
        (
            "cases",
            "x = unknown('x')\n@theorem\ndef it():\n"
            "    if x >= 0:\n        return show(x**4 >= 0)\n    return show(x**4 >= 0)\n",
            "on",
            [">", [["1", [[0, 1]]]]],
            "a proof assumes what it may not",
        ),
        (
            "each_n",
            "from totum import *\nG, c = unknown('G'), unknown('c')\nN = unknown('2^n', above=0)\n"
            "@theorem\ndef it():\n"
            "    if G > 0:\n"
            "        return for_each_n(N, G <= 0, each=[G * N <= c], large=[G * N - 2 * c >= 0])\n"
            "    return show(G <= 0)\n",
            "large",
            [],
            "a proof assumes what it may not",
        ),
        (
            "eventually",
            "x = unknown('x')\n@theorem\ndef it():\n"
            "    return eventually(x >= 0, [(x, 1)], by=1)\n",
            "counts",
            [[], []],
            "distance",
        ),
        (
            "happens",
            "x = unknown('x')\n@theorem\ndef it():\n"
            "    return happens(x >= 0, [(x, 1)], counts_down=-x, by=1)\n",
            "counts",
            [[], []],
            "a proof shows something else",
        ),
        (
            "repeats",
            "from totum import *\nx = unknown('x')\n"
            "@theorem\ndef it():\n    return repeats([(x, x + 1)], [(x, 0)], keeps=[x >= 0])\n",
            "after",
            [[0, [["-1", []], ["1", [[0, 1]]]]]],
            "a step is another one",
        ),
        (
            "root",
            "from totum import *\nu, r = unknown('u'), unknown('r')\n"
            "@theorem\ndef it():\n"
            "    return root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=1, at=r)\n",
            "low",
            [["1", []]],
            "a root says something else than it shows",
        ),
        (
            "joined",
            "x = unknown('x')\nmotion = [(x, 1)]\n"
            "@theorem\ndef stays():\n    return lasts(motion, always=[x > 0])\n"
            "@theorem\ndef it():\n"
            "    return joined([stays], motion, start=[x > 0], always=[x > 0])\n",
            "links",
            [],
            "a proof assumes what it may not",
        ),
        (
            "comes_back",
            "x, t = unknown('x'), unknown('t')\nmotion = [(x, 0), (t, 1)]\n"
            "@theorem\ndef stays():\n"
            "    return lasts(motion, always=[], never_falls=[x >= 0, x <= 0])\n"
            "@theorem\ndef later():\n"
            "    return happens(t >= 1, motion, counts_down=1 - t, by=1)\n"
            "@theorem\ndef from_rest():\n"
            "    return joined([stays, later], motion, start=[x == 0, t == 0], "
            "once=[x == 0, t > 0])\n"
            "@theorem\ndef it():\n    return comes_back(from_rest, motion, clock=t)\n",
            "back",
            -1,
            "no such statement yet",
        ),
        (
            "tells",
            "x, a = unknown('x'), unknown('a')\nmotion = [(x, 1)]\n"
            "far = ending('gets there', says(once=[x >= 0]))\n"
            "@theorem\ndef arrives():\n"
            "    return happens(x >= 0, motion, counts_down=-x, by=1)\n"
            "@theorem\ndef it():\n"
            "    return tells(motion, start=[x == a], endings=[far], "
            "method=answers(far, [arrives]))\n",
            "endings",
            [],
            "ending",
        ),
        (
            "no_closed_orbit",
            "x, y = unknown('x'), unknown('y')\n@theorem\ndef it():\n"
            "    return no_closed_orbit([(x, y), (y, -x - y)])\n",
            "weight",
            [],
            "divergence",
        ),
    ],
    ids=[
        "numbers",
        "cases",
        "each_n",
        "eventually",
        "happens",
        "repeats",
        "root",
        "joined",
        "comes_back",
        "tells",
        "no_closed_orbit",
    ],
)
def test_refuses_forged_writer_certificates(
    rule: str, source: str, field: str, replacement: Any, expected: str
) -> None:
    """Each serialized mutant starts from a certificate accepted from the writer."""
    data = _written(source)
    [statement] = [one for one in data["statements"] if one["rule"] == rule]
    assert statement[field] != replacement
    statement[field] = replacement
    [problem] = certificates.check(data).problems
    assert expected in problem


@pytest.mark.parametrize(
    ("source", "step_kind", "replacement", "expected"),
    [
        (
            "from totum import *\nx = unknown('x')\n"
            "@theorem\ndef it():\n    with given(x > 0):\n"
            "        return show(exp(x) >= 1 + x)\n",
            "exp_bound",
            0,
            "only for an atom of the kind exp",
        ),
        (
            "from totum import *\nx = unknown('x')\n"
            "@theorem\ndef it():\n    with given(x > 0):\n"
            "        return show(log(x) <= x - 1)\n",
            "log_bound",
            0,
            "only for an atom of the kind log",
        ),
        (
            "from totum import *\na, b = unknown('a'), unknown('b')\n"
            "@theorem\ndef it():\n    with given(a > 0, b > 0):\n"
            "        return show(least(a, b) > 0)\n",
            "lower",
            0,
            "only a least has members",
        ),
    ],
    ids=["exp-bound", "log-bound", "lower-bound"],
)
def test_refuses_a_forged_writer_proof_step(
    source: str, step_kind: str, replacement: int, expected: str
) -> None:
    """A proof step cannot be reassigned to an unrelated atom in a writer record."""
    data = _written(source)
    [statement] = data["statements"]
    [proof] = statement["proofs"]
    [step] = [one for one in proof if one[0] == step_kind]
    if step_kind == "lower":
        step[3] = replacement
    else:
        step[1] = replacement

    [problem] = certificates.check(data).problems
    assert expected in problem


@pytest.mark.parametrize("field", ["each", "large"])
def test_refuses_a_changed_each_n_polynomial_construction(field: str) -> None:
    """The checker rebuilds both serialized polynomial claims of an each_n statement."""
    source = (
        "from totum import *\nG, c = unknown('G'), unknown('c')\n"
        "N = unknown('2^n', above=0)\n"
        "@theorem\ndef it():\n"
        "    if G > 0:\n"
        "        return for_each_n(N, G <= 0, each=[G * N <= c], "
        "large=[G * N - 2 * c >= 0])\n"
        "    return show(G <= 0)\n"
    )
    data = _written(source)
    [statement] = [one for one in data["statements"] if one["rule"] == "each_n"]
    [record] = [one for one in statement["construction"] if one[0] == field]
    assert not certificates.check(data).problems
    record[2][-1] = ["number", "17"]

    [problem] = certificates.check(data).problems
    assert "construction does not match the written polynomial" in problem


@pytest.mark.parametrize("rule", ["lasts", "hits", "settles", "reaches", "encloses"])
def test_constant_rate_certificates_agree_with_exact_trajectories_and_reject_a_reversal(
    rule: str,
) -> None:
    """Solve x' = a exactly, then ask the checker about the written rate and its reverse."""
    random_ = random.Random(263)
    for _ in range(5):
        speed = Fraction(random_.randint(1, 9), random_.randint(1, 9))
        distance = Fraction(random_.randint(1, 9), random_.randint(1, 9))
        starts = distance if rule in ("lasts", "settles") else -distance
        crossing = distance / speed
        time = crossing + 1
        times = [time * i / 8 for i in range(9)]
        positions = [starts + speed * t for t in times]
        rate = f"exact({str(speed)!r})"
        motion = f"[(x, {rate})]"
        start = f"[x == exact({str(starts)!r})]"
        duration = f"exact({str(time)!r})"
        body = f"return {rule}({motion}"
        if rule == "lasts":
            body += ", always=[], never_falls=[x >= 0])"
            assert all(position >= 0 for position in positions)
        elif rule == "hits":
            body = f"return hits(x, {motion}, rising_by={rate})"
            assert starts < 0 and starts + speed * crossing == 0
        elif rule == "settles":
            body = (
                "with given(x > 0):\n"
                f"        return settles(1 / x, {motion}, at=limit, within=margin, "
                "never_below=0, throughout=[x > 0])"
            )
            values = [1 / position for position in positions]
            assert values == sorted(values, reverse=True) and values[-1] > 0
            # The same motion is inside a sampled positive margin at this later exact time.
            margin = Fraction(1, random_.randint(1, 9))
            later = time + 1 / (speed * margin)
            assert 0 < 1 / (starts + speed * later) < margin
        elif rule == "reaches":
            body += f", start={start}, goal=[x > 0], within={duration})"
            assert positions[-1] > 0
        else:
            body += f", start={start}, time={duration}, steps=8, goal=[x >= 0])"
            assert positions[-1] >= 0

        source = (
            'x = unknown("x")\nlimit = unknown("limit")\nmargin = unknown("margin", above=0)\n'
            f"@theorem\ndef it():\n    {body}\n"
        )
        data = _written(source)
        [statement] = data["statements"]
        assert statement["rule"] == rule
        [[_, [term]]] = statement["rates"]
        term[0] = str(-speed)
        assert certificates.check(data).problems


@pytest.mark.parametrize("rule", ["reaches", "encloses"])
def test_tubes_agree_with_exact_quadratic_paths(rule: str) -> None:
    """Follow x' = a + b*t and t' = 1 from several exact rational starts."""
    random_ = random.Random(290)
    for _ in range(5):
        a = Fraction(random_.randint(1, 5), random_.randint(1, 5))
        b = Fraction(random_.randint(1, 5), random_.randint(1, 5))
        initial = Fraction(random_.randint(2, 5), random_.randint(1, 5))
        exact_end = initial + a + b / 2
        # Midpoint integration of this affine rate is exact at each rational time.
        step = Fraction(1, 8)
        path = [initial]
        for index in range(8):
            path.append(path[-1] + step * (a + b * (index * step + step / 2)))
        assert path[-1] == exact_end

        def code(value: Fraction) -> str:
            return f"exact({str(value)!r})"

        rates = f"[(x, {code(a)} + {code(b)} * t), (t, 1)]"
        start = f"[x == {code(initial)}, t == 0]"
        if rule == "reaches":
            threshold = (initial + exact_end) / 2
            assert path[0] < threshold < path[-1]
            claim = f"reaches({rates}, start={start}, goal=[x >= {code(threshold)}], within=1)"
        else:
            floor = initial / 2
            assert all(point > floor for point in path)
            claim = f"encloses({rates}, start={start}, time=1, steps=8, goal=[x > {code(floor)}])"
        data = _written(
            f"x, t = unknown('x'), unknown('t')\n@theorem\ndef it():\n    return {claim}\n"
        )
        [statement] = data["statements"]
        assert statement["rule"] == rule
        [rate] = [
            rate for atom, rate in statement["rates"] if statement["atoms"][atom]["name"] == "x"
        ]
        for term in rate:
            term[0] = str(-Fraction(term[0]))
        assert certificates.check(data).problems
