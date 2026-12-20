"""Try to fool the search for proofs: random claims, with random things given, on exact fractions.

A claim is made of what is given, so that it is often true, and is then often spoilt. Each one that
is shown is tried on every point of a grid of fractions that meets what is given. Run it from the
repository root:

    uv run python docs/research/proof-search/random_claims.py --seed 1 --count 300

To try another checkout, put its `src` first: `PYTHONPATH=/path/to/other/src uv run python ...`.
A claim is stopped after `--limit` seconds, and counted as slow.
"""

import argparse
import itertools
import json
import random
import signal
import time
from fractions import Fraction

from totum import given, show, unknown
from totum.errors import ChemError
from totum.checking.evidence import gather
from totum.prover import nothing_given

NAMES = ["x", "y", "z"]
UNKNOWNS = {name: unknown(name) for name in NAMES}
GRID = [Fraction(n, 2) for n in range(-6, 7)]
POINTS = [dict(zip(NAMES, values, strict=True)) for values in itertools.product(GRID, repeat=3)]


def linear(chance: random.Random) -> str:
    """A sum of one to three names, each times a small number, at times with a number more."""
    names = chance.sample(NAMES, chance.choice((1, 1, 2, 2, 3)))
    terms = [f"{chance.choice((1, 1, 1, 2, 3, -1, -1, -2))} * {name}" for name in names]
    if chance.random() < 0.3:
        terms.append(str(chance.choice((1, -1, 2, -2, 3))))
    return "(" + " + ".join(terms) + ")"


def a_goal(chance: random.Random, forms: list[tuple[str, str]]) -> str:
    """A claim made of products of what is given, of squares, and of what has no reason to hold."""
    parts = []
    for _ in range(chance.choice((1, 1, 2, 3))):
        how = chance.random()
        if how < 0.45 and forms:
            picked = [chance.choice(forms) for _ in range(chance.choice((1, 2, 2, 3)))]
            turned = sum(kind in ("<=", "<") for _, kind in picked) % 2
            factors = [text for text, _ in picked]
            if chance.random() < 0.3:
                factors.append(linear(chance) + "**2")
            parts.append(("- " if turned else "") + " * ".join(factors))
        elif how < 0.8:
            parts.append(f"{chance.choice((1, 2, 3))} * {linear(chance)}**2")
        else:
            parts.append(f"{chance.choice((1, -1, 2))} * {linear(chance)} * {linear(chance)}")
    if chance.random() < 0.2:
        parts.append(str(chance.choice((1, -1, 2))))
    return " + ".join(parts) + f" {chance.choice(('>=', '>=', '>', '==', '<='))} 0"


def answer(known: list[str], goal: str, limit: int) -> str:
    """What the prover says: shown, fails in a case, no case for what is given, refused, or slow."""

    def run() -> None:
        with given(*(eval(text, {}, UNKNOWNS) for text in known)):
            show(eval(goal, {}, UNKNOWNS))

    def stop(*_: object) -> None:
        raise TimeoutError

    signal.signal(signal.SIGALRM, stop)
    signal.alarm(limit)
    try:
        with gather("a claim", run.__code__), nothing_given():
            run()
    except ChemError as error:
        text = str(error)
        if "no case was found" in text:
            return "no case"
        return "fails" if "it fails for" in text else "refused"
    except TimeoutError:
        return "slow"
    finally:
        signal.alarm(0)
    return "shown"


def main() -> None:
    """Make the claims, ask for each, and count."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--count", type=int, default=300)
    parser.add_argument("--limit", type=int, default=20, help="seconds for each claim")
    parser.add_argument("--out", help="a file for each claim and its answer, as JSON")
    asked = parser.parse_args()
    chance = random.Random(asked.seed)
    results = []
    for _ in range(asked.count):
        kinds = [
            chance.choice((">=", ">=", ">", ">", "<=", "<", "==", "!="))
            for _ in range(chance.choice((0, 1, 1, 2, 2, 3)))
        ]
        forms = [(linear(chance), kind) for kind in kinds]
        known = [f"{text} {kind} 0" for text, kind in forms]
        goal = a_goal(chance, [form for form in forms if form[1] != "!="])
        start = time.perf_counter()
        said = answer(known, goal, asked.limit)
        took = time.perf_counter() - start
        met = [point for point in POINTS if all(eval(text, {}, point) for text in known)]
        false_at = next((point for point in met if not eval(goal, {}, point)), None)
        results.append(
            {
                "given": known,
                "goal": goal,
                "answer": said,
                "seconds": round(took, 3),
                "cases": len(met),
                "false": false_at is not None,
            }
        )
    if asked.out:
        with open(asked.out, "w") as file:
            json.dump(results, file, indent=1)
    shown = [one for one in results if one["answer"] == "shown"]
    true = [one for one in results if one["cases"] and not one["false"]]
    print(f"claims: {len(results)}, of which true in every case tried: {len(true)}")
    print(f"shown: {len(shown)}, on {sum(one['cases'] for one in shown)} cases")
    print(f"shown and false: {sum(one['false'] for one in shown)}")
    print(f"true and not shown: {sum(one['answer'] != 'shown' for one in true)}")
    print(f"slow: {sum(one['answer'] == 'slow' for one in results)}")
    print(f"seconds: {sum(one['seconds'] for one in results):.0f}")


if __name__ == "__main__":
    main()
