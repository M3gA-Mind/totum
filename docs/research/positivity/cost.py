"""How much the products of given facts slow a search that fails, and how many claims they win.

    uv run python docs/research/positivity/cost.py

Each claim is true. It is asked with the products and without them (`_found_by_products` as it is,
and as a function that gives up at once). The time is of one `show` that ends in a refusal or a
proof.
"""

import time
from collections.abc import Iterator
from contextlib import contextmanager

from totum import ChemError, given, show, unknown
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.core import search as prover_search

a, b, c, d, e, f, g, h = (unknown(n) for n in "abcdefgh")
P, Q, R = (unknown(n, above=0) for n in "PQR")

CASES = [
    ("cube", [a >= b], lambda: (a - b) ** 3 >= 0),
    ("three", [a >= b, c >= d, e >= f], lambda: (a - b) * (c - d) * (e - f) >= 0),
    ("four", [a >= b, c >= d, e >= f, g >= h], lambda: (a - b) * (c - d) * (e - f) * (g - h) >= 0),
    ("square times gap", [a >= b, c >= d], lambda: (a - b) ** 2 * (c - d) >= 0),
    (
        "four gaps and a sign",
        [a >= b, c >= d, e >= f, g >= h, P > 0],
        lambda: (a - b) * (c - d) * (e - f) * (g - h) * P >= 0,
    ),
    (
        "five gaps (not tried)",
        [a >= b, b >= c, c >= d, d >= e, e >= f],
        lambda: (a - b) * (b - c) * (c - d) * (d - e) * (e - f) >= 0,
    ),
    (
        "monotone product",
        [a >= b, b >= 0, c >= d, d >= 0, e >= f, f >= 0],
        lambda: a * c * e >= b * d * f,
    ),
    (
        "true, no proof (AM-GM of 3)",
        [P > 0, Q > 0, R > 0],
        lambda: P**3 + Q**3 + R**3 >= 3 * P * Q * R,
    ),
    ("true, no proof (degree 6)", [], lambda: a**6 + b**6 + c**6 >= a**2 * b**2 * c**2 * 3),
    ("true, no proof (Motzkin)", [], lambda: a**4 * b**2 + a**2 * b**4 + 1 >= 3 * a**2 * b**2),
    (
        "true, many facts",
        [a >= b, b >= c, c >= d, d >= e, e >= f, f >= g, g >= h],
        lambda: (a - h) * (a - b) * (b - c) + 1 > 0,
    ),
]


@contextmanager
def products(on: bool) -> Iterator[None]:
    """The search with the products, or without them."""
    original = prover_search._found_by_products
    if not on:
        prover_search._found_by_products = lambda *args: None  # type: ignore[assignment]
    try:
        yield
    finally:
        prover_search._found_by_products = original  # type: ignore[assignment]


def ask(known: list, claim) -> tuple[str, float]:
    """How one claim ended, and how long it took."""
    start = time.process_time()
    try:
        with gather("cost", ask.__code__), nothing_given(), given(*known):
            show(claim())
        word = "shown"
    except ChemError as error:
        word = "refused" if "fails for" in str(error) else "no answer"
        if "cannot show" not in str(error) and "fails for" not in str(error):
            word = str(error)[:80]
    return word, time.process_time() - start


def main() -> None:
    """Print one line for each claim."""
    total = {True: 0.0, False: 0.0}
    for name, known, claim in CASES:
        line = [name]
        for on in (False, True):
            with products(on):
                word, seconds = ask(known, claim)
            total[on] += seconds
            line.append(f"{'with' if on else 'without'}: {word} {seconds:.2f}s")
        print(" | ".join(line), flush=True)
    print(f"total without {total[False]:.2f}s, with {total[True]:.2f}s")


if __name__ == "__main__":
    main()
