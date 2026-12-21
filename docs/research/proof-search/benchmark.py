"""Claims that the search for proofs was slow on, or refused, with the time that each one takes.

Run it from the repository root:

    uv run python docs/research/proof-search/benchmark.py

To time another checkout, put its `src` first: `PYTHONPATH=/path/to/other/src uv run python ...`.
Each claim runs in a process of its own, and is stopped after `--limit` seconds.
"""

import argparse
import subprocess
import sys
import time
from textwrap import dedent, indent

HEAD = """
from totum import *
x, y, z, w = unknown("x"), unknown("y"), unknown("z"), unknown("w")
a, b, c, d = unknown("a"), unknown("b"), unknown("c"), unknown("d")
p, q, r = unknown("p", above=0), unknown("q", above=0), unknown("r", above=0)
P1, V1, P2, V2 = (unknown(name, above=0) for name in ("P1", "V1", "P2", "V2"))
n, R, T = unknown("n", above=0), unknown("R", above=0), unknown("T", above=0)
K, Ka, conc, split = (unknown(name, above=0) for name in ("K", "Ka", "conc", "split"))
dH, dT = unknown("dH", "J"), unknown("dT", "K")
q1, q2 = unknown("q1", "C"), unknown("q2", "C")
v, u, m = unknown("v", "m/s"), unknown("u", "m/s"), unknown("m", "kg", above=0)
l1, l2, l3 = unknown("l1", "m"), unknown("l2", "m"), unknown("l3", "m")
"""

SCHUR = "p * (p - q) * (p - r) + q * (q - p) * (q - r) + r * (r - p) * (r - q) >= 0"
BOYLE = "P1 * V1 == n * R * T, P2 * V2 == n * R * T, V2 == 2 * V1"
NARROW = ", ".join(f"w - {k} > 0" for k in range(30))
TRIANGLE = """
@theorem
def two():
    return show(abs(a) + abs(b) >= abs(a + b))

@theorem
def it():
    return show(
        abs(x) + abs(y) + abs(z) >= abs(x + y + z),
        using=[two.where([(a, x), (b, y)]), two.where([(a, x + y), (b, z)])],
    )
"""


def one(claim: str, *given: str) -> str:
    """A program with one theorem: the claim, inside a `given` block for each thing given."""
    body = f"return show({claim})"
    for known in reversed(given):
        body = f"with given({known}):\n" + indent(body, "    ")
    return "@theorem\ndef it():\n" + indent(body, "    ") + "\n"


CASES: list[tuple[str, str]] = [
    ("1 two numbers below zero", one("x * y >= 0", "x <= 0, y < 0")),
    ("1 three numbers below zero", one("x * y * z < 0", "x < 0, y < 0, z < 0")),
    ("1 two given gaps", one("(a - b) * (c - d) >= 0", "a >= b, c >= d")),
    ("2 not zero, so its square is above", one("x**2 > 0", "x != 0")),
    ("3 equal, so equal squares", one("x**2 == y**2", "x == y")),
    ("4 a square of three terms", one("(x + y + z) ** 2 >= 0")),
    ("4 the same and one more", one("(x + y + z) ** 2 + 1 > 0")),
    ("4 the triangle inequality for three", TRIANGLE),
    ("5 a division that is given", one("abs(x) + abs(y) >= abs(x + y)", "y < 0", "x / y <= 2")),
    ("6 false in a narrow gap", one("w - 30 > 0", NARROW)),
    ("7 Schur's inequality", one(SCHUR)),
    ("8 Boyle: three equalities given", one("P2 == P1 / 2", BOYLE)),
    (
        "two charges of one sign",
        one("q1 * q2 > quantity('0 C^2')", "q1 < quantity('0 C'), q2 < quantity('0 C')"),
    ),
    ("what moves has energy", one("m * v**2 / 2 > quantity('0 J')", "v != quantity('0 m/s')")),
    ("equal speeds, equal energies", one("m * v**2 / 2 == m * u**2 / 2", "v == u")),
    ("three lengths", one("(l1 + l2 + l3) ** 2 >= quantity('0 m^2')")),
    (
        "cooling what gives off heat",
        one("dH * dT > quantity('0 J K')", "dH < quantity('0 J'), dT < quantity('0 K')"),
    ),
    (
        "one constant, two vessels",
        one("c * b * d == a * p * q", "K * p * q == c, K * b * d == a"),
    ),
    (
        "a weak acid is never all split",
        one("split**2 < Ka * conc", "Ka * (conc - split) == split**2"),
    ),
    (
        "false, and far from what is given",
        one(
            "3 * y**2 - (2 * x + 2 * z) + 2 * (2 * x + y + z) ** 2 == 0",
            "2 * z + y + x > 0, 2 * x + 2 * z < 0",
        ),
    ),
]


def answer(program: str) -> str:
    """What the checker says of a program, in a few words."""
    from totum.checking.checker import check

    result = check(dedent(HEAD) + dedent(program), "benchmark.totum.py")
    if result.ok:
        return "shown"
    message = str(result.problems[0].message)
    if "it fails for" in message:
        return "fails for " + message.split("it fails for ")[1]
    if "no case was found" in message:
        return "no case found for what is given"
    return "refused" if "cannot show" in message else message[:60]


def main() -> None:
    """Time each claim, and print a row of a table for it."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--limit", type=float, default=60, help="seconds for each claim")
    parser.add_argument("--case", type=int, help="run this claim only, in this process")
    asked = parser.parse_args()
    if asked.case is not None:
        start = time.perf_counter()
        said = answer(CASES[asked.case][1])
        print(f"{time.perf_counter() - start:.2f} s | {said}")
        return
    print("| Claim | Time | Answer |\n| --- | --- | --- |")
    for number, (label, _) in enumerate(CASES):
        try:
            ran = subprocess.run(
                [sys.executable, __file__, "--case", str(number)],
                capture_output=True,
                text=True,
                timeout=asked.limit,
            )
            said = ran.stdout.strip() or ran.stderr.strip().splitlines()[-1]
        except subprocess.TimeoutExpired:
            said = f"over {asked.limit:.0f} s | none"
        print(f"| {label} | {said} |", flush=True)


if __name__ == "__main__":
    main()
