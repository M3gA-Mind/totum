# Staying exact without paying for it

Totum's rule is that numbers are exact or carry a guaranteed bound, and floats are
banned ([ADR 0004](../../adr/0004-bound-the-error-of-inexact-numbers.md)). The measurements
in [`measurements.md`](measurements.md) say this rule, as implemented, is where all the time
goes: `Fraction` plus `units._round` are roughly 57% of profiled self time, and
`Quantity.bounded` is 38% of cumulative time. This page collects what is known about making
exact and bounded arithmetic fast, and what each option would cost Totum.

## Why `fractions.Fraction` is slow

`Fraction` is a pure-Python class in the standard library. Three properties of it show up
directly in the Totum profile.

**It normalises on every result.** `math.gcd` was called 6,751,781 times in one corpus run.
`Fraction._from_coprime_ints` was called 5,118,183 times. A rational's canonical form is a
coprime pair, so every add, multiply, and compare pays a gcd whether the caller wants the
canonical form or not. Half of Totum's values are already dyadic (denominator a power of
two) after `_round`, so for those the gcd finds nothing and still costs.

**Every operator goes through a Python-level dispatch wrapper.**
`fractions.py:613 forward`, the `_operator_fallbacks` closure, was called 3,524,866 times
for 1.02 s of self time and 5.31 s cumulative. That is pure interpreter overhead per
arithmetic operation.

**Mixed-type checks reach the ABC machinery.** `abc.__instancecheck__` was called 2,349,057
times, partly from Totum's own `as_quantity` (`isinstance(value, int | Fraction)` is an
ABC check because `Fraction` registers with `numbers.Rational`) and partly from `Fraction`'s
own fallbacks.

Measured against the same algorithm in GMP rationals (`gmpy2.mpq`), the pure-Python
`Fraction` path is 5.2x slower; against an integer-mantissa representation it is 43x slower.

## Denominator blow-up, and why Totum mostly dodges it

Exact rational arithmetic has a well-known pathology: the intermediate values grow far
larger than the input or the answer. The computer-algebra literature calls this
**intermediate expression swell**. The standard reference is von zur Gathen and Gerhard,
*Modern Computer Algebra*, chapter 5 ([DOI
10.1017/CBO9781139856065.007](https://doi.org/10.1017/CBO9781139856065.007)). Arnold's
modular Gröbner-basis paper (DOI
[10.1016/S0747-7171%2802%2900140-2](https://doi.org/10.1016/S0747-7171%2802%2900140-2))
gives the cleanest illustration: for a system whose reduced Gröbner basis is `x`,
`y^3 + 1/4`, `z^2`, an intermediate polynomial carries a coefficient with "roughly 80,000
digits" in both the numerator and the denominator. Lobachev's thesis ([DOI
10.17192/z2011.0650](https://doi.org/10.17192/z2011.0650)) states the underlying point
plainly: "small-valued fractions might still be large expressions. For instance,
9999999999/10000000000 is a very small fraction, near to 1. However its representation is
quite large."

I measured the same effect at Totum's scale: 300 additions of random 80-bit coprime
fractions produce a denominator of 21,974 bits; 80 unrounded products produce a 1,828-bit
numerator over a 1,018-bit denominator.

Totum is largely protected, because `Quantity.bounded` calls `_round(value, PRECISION)`
on every *inexact* result and counts the rounding as error. That is the right discipline
stated generally: **normalise to a fixed precision at every step, and pay for it in the
error bound rather than in the representation.** It is the same move ball arithmetic makes
(below), done by hand in Python.

The protection has two holes:

1. **Exact values are never rounded.** `bounded` returns early when `error` is zero. An
   exact chain can grow without limit, and does: the largest value seen during
   `double_slit.totum.py` was 1,660,949 bits, from `Fraction(2) ** (doublings - bits)` inside
   `functions._exp`. Nothing is wrong with it mathematically; nothing bounds it either.
2. **Rounding costs two more `Fraction` operations.** `_round` builds `Fraction(2) ** shift`
   and then does a multiply, a `round`, and a divide — 357,490 calls, 3.41 s cumulative. The
   mitigation is itself a third of the cost.

The literature's other mitigations do not apply. Modular arithmetic with rational
reconstruction (von zur Gathen and Gerhard §5.10; Steffy's output-sensitive lifting, [DOI
10.1145/1940475.1940513](https://doi.org/10.1145/1940475.1940513)) solves a different
problem: it needs an a-priori bound on the *final* answer so the whole computation can be
lifted into a residue ring, which fits linear algebra and Gröbner bases, not a program that
prints intermediate results and compares quantities as it goes. Say so and move on.

## Ball arithmetic: the same idea, done properly

Totum's `Quantity(value, dimension, error)` is midpoint-radius interval arithmetic,
reinvented. The canonical implementation is Arb, now merged into FLINT. Johansson's paper
([DOI 10.1109/TC.2017.2690633](https://doi.org/10.1109/TC.2017.2690633); preprint
[arXiv:1611.02831](https://arxiv.org/abs/1611.02831)) states the design, and it is almost
word for word Totum's:

> In midpoint-radius arithmetic, or ball arithmetic, a real number is represented by an
> enclosure `[m ± r]` where the midpoint `m` and the radius `r` are floating-point numbers.
> The advantage of this representation over the more traditional endpoint-based intervals
> `[a, b]` used in MPFI is that only `m` needs to be tracked to full precision; a few digits
> suffice for `r`.

Totum already does the "few digits suffice for `r`" part: `bounded` rounds the error to
32 bits while keeping the value at 160. Arb's radius is a 30-bit mantissa ([FLINT ball
arithmetic docs](https://flintlib.org/doc/guide/types/ball-arithmetic.html)). The agreement
is a good sign that ADR 0004 picked the right representation.

What Arb does that Totum does not:

- **The midpoint is a binary floating-point number (`arf_t`), not a rational.** No
  denominators, no gcd. This is the single biggest difference, and it is available in pure
  Python as an integer mantissa plus an exponent.
- **Cost parity with non-interval arithmetic.** The paper's Table II gives Arb's ball
  multiply at 0.99–1.23x the cost of an MPFR float multiply across 64 to 32,768 bits, and
  about half the cost of MPFI's endpoint intervals, because only the midpoint needs full
  precision. Tracking a rigorous bound is close to free once the representation is right.
- **A stated contract.** "Every operation returns a ball that contains all possible exact
  results for inputs in the input balls." Totum's docstrings claim the same thing
  informally; the FLINT docs call it the inclusion principle and make it the documented
  contract of every function.
- **Ziv's strategy for honest failure.** The docs recommend increasing precision in
  exponential steps when an enclosure is too wide, and note that "an iteration that
  converges in floating-point arithmetic may fail to converge in ball arithmetic" and that
  "ball arithmetic is not a substitute for numerical analysis." That is the same failure
  ADR 0004 records under Consequences — "long calculations can end with bounds too wide to
  decide anything" — but with a remedy attached.

The honest counterpoint, from the same paper: automating error analysis does not make
software correct. Testing Arb against MPFR 3.1.3 "revealed cases where MPFR 3.1.3 gave
incorrect results for square roots, Bessel functions, and the Riemann zeta function",
caused by bit-level mantissa bugs and incorrect error analysis in a mature, widely deployed
library. A hand-rolled bound in `units.py` and `functions.py` is not safer for being small;
it is safer only for being tested.

## The three candidate representations for Totum

### 1. Dyadic: integer mantissa plus binary exponent (pure Python, no dependency)

Represent a value as `(m, e)` meaning `m * 2**e` with `m` an `int`. The error likewise.
`_round` becomes a right shift; addition becomes aligning exponents and adding ints;
multiplication becomes an int multiply and an exponent add. CPython's `int` is already a
well-optimised arbitrary-precision integer.

Measured: 294 ns per multiply-and-bound op against 12,725 ns for the `Fraction` version,
and 15–20x on raw adds and multiplies. The 43x figure is an upper bound because my
prototype simplified the error update; a faithful implementation will be slower. Even a
quarter of it would turn 4.75 s into something near 1 s.

Risks and costs, stated plainly:

- `Quantity.value` is public and typed `Fraction`; `to()` returns a `Fraction`. Changing the
  representation is an API change, so either `value` becomes a property that reconstructs
  the `Fraction` on demand (cheap: one shift) or the change is breaking.
- Exact non-dyadic values are real and must stay exact. `quantity("1/3 m")` and
  `Fraction(1, 1000)` (the gram) cannot be dyadic. So the type has to carry both cases —
  exact `Fraction` for exact values, dyadic ints for inexact ones — which is a union, and
  unions in a hot path cost branches. The measured 51% dyadic share says that split already
  exists in practice; making it explicit is the work.
- Every error-bound argument in `units.py` and `functions.py` was written against
  `Fraction` semantics and would need rewriting and re-proving. `tests/test_error_bounds.py`
  exists and is the thing that makes this tractable rather than reckless.

This is the recommendation. It is the only option that is both large and compatible with
"no runtime dependencies".

### 2. An optional accelerator: `gmpy2` or `python-flint`

Both are on PyPI and installed cleanly here (`gmpy2` 2.3.2, `python-flint` 0.9.0, December
2026). `gmpy2.mpq` is a drop-in rational and gave 5.2x on the real algorithm with no
semantic change at all. `python-flint`'s `arb` is the real thing — correct ball arithmetic
in C — and would delete `functions.py` entirely, but it changes the semantics: `arb`'s
midpoint is a binary float of fixed working precision, so "exact" would mean "exact in the
binary sense", and `Fraction(1, 3)` would stop being exact.

Shape of the compromise, as a proposal, not a feature:

```python
# totum/accelerate.py  -- PROPOSAL, does not exist
try:  # optional, never required
    from gmpy2 import mpq as _Rational
except ImportError:
    from fractions import Fraction as _Rational
```

This keeps one code path and one set of semantics (`mpq` and `Fraction` agree on value), and
it degrades to today's behaviour when the package is absent. It conflicts with the
no-dependency rule only in spirit, since nothing *requires* the package; see
[`caching-plan.md`](caching-plan.md) for what an ADR would have to say.

`python-flint`'s `arb` is a different proposition and should wait. It would be a second
numeric semantics in the language, and the first thing a reader of a Totum program needs
to know is which one a theorem was checked under.

### 3. A compiled extension of our own (mypyc, Cython, PyO3)

The precedent is strong. Mypy compiles itself with mypyc and reports that this "makes mypy
3-5x faster than when interpreted with pure Python", with "existing code with type
annotations … often 1.5x to 5x faster when compiled"
([mypyc docs](https://mypyc.readthedocs.io/en/stable/introduction.html)). Totum is
already fully annotated and `mypy --strict` clean, which is mypyc's precondition. Ruff's
story is the other end of the scale: rewriting Python tooling in Rust bought 10–100x
([Astral](https://astral.sh/ruff)), and Charlie Marsh's original post measured Ruff at
"~150x faster than Flake8 on macOS (~25x faster if you hack Flake8 to enable
multiprocessing)" ([notes.crmarsh.com, 30 August
2022](https://notes.crmarsh.com/python-tooling-could-be-much-much-faster)).

But both of those sped up the *tool*. Totum's cost is inside the user's program, which is
Python by construction (ADR 0002). Compiling `units.py` would speed up `Quantity`
operations, not the `for` loop in `rutherford_scattering.totum.py` that calls them. Based on
the profile — about 57% of self time in `fractions` and `units` internals — a mypyc build of
`units.py` and `functions.py` might plausibly take 4.75 s to somewhere near 2 s. That is
less than the dyadic rewrite offers, for a wheel-building pipeline, a per-Python-version
build matrix, and the end of `pip install totum` from source on an unsupported platform.
PyO3's own docs describe the ABI maze this opens (`abi3`, `abi3t`, `abi3-pyXY`, free-threaded
builds) at [pyo3.rs/main/features](https://pyo3.rs/main/features).

Do the algorithmic work first. Compilation is the move you make when the algorithm is
right and you still want 3x.

## Python-level levers, ranked by measured value

| Lever | Expected | Evidence |
| --- | --- | --- |
| Dyadic representation for inexact values | large (target 3–10x) | 294 ns vs 12,725 ns per op, measured here |
| Share one result cache between the CLI and `use` | ~19% of a cold run | 5.59 s vs 4.53 s, measured here |
| Type-based fast paths in `as_quantity`, drop ABC checks | ~4% | 3.036 s to 2.924 s, measured here |
| Cache `least`/`most` on construction instead of recomputing | small, untested | 1.48 M property calls, 1.8 s cumulative |
| `__slots__` on `Quantity` | memory, not time, untested | frozen dataclass, no `__slots__` today |
| Process-parallel checking | 2.4x on this corpus, falling as the slow pair stays slow | measured here |
| CPython 3.14 over 3.12 | nothing | 4.98 s vs 4.75 s, measured here |
| Free-threaded CPython | not applicable yet | 1–8% single-thread penalty per [the HOWTO](https://docs.python.org/3/howto/free-threading-python.html); checking already parallelises by process |
| Subinterpreters (`concurrent.interpreters`, 3.14) | not yet | ["starting each interpreter has not been optimized yet"](https://docs.python.org/3/library/concurrent.interpreters.html) |

The 3.14 result deserves a line of its own because the release notes are encouraging —
a tail-call interpreter worth "a geometric mean of 3-5% faster on the standard
`pyperformance` benchmark suite" when built with Clang 19+ ([What's New in Python
3.14](https://docs.python.org/3/whatsnew/3.14.html)) — and it bought Totum nothing. The
corpus is dominated by big-integer arithmetic inside C functions, which no interpreter
improvement touches. Measure before porting.

## Hash consing: the trap

Totum's `Quantity` is immutable and frozen, and a chemistry program evaluates the same
constants over and over. Interning them so that structurally equal values share one object
is the classic move (Filliâtre and Conchon, "Type-safe modular hash-consing", [DOI
10.1145/1159876.1159880](https://doi.org/10.1145/1159876.1159880); and maximal subterm
sharing in the ATerm library, reported in van den Brand et al., ["Compiling Language
Definitions: The ASF+SDF Compiler"](https://homepages.cwi.nl/~paulk/publications/TOPLAS02.pdf),
*ACM TOPLAS*, 2002).

Read Filliâtre and Conchon's own numbers before copying it. On their λ-term benchmark:

| Configuration | Time | Memory |
| --- | --- | --- |
| no hash consing, no memoisation | 91.5 s | 1,680 kb |
| hash consing alone | 195 s | 480 kb |
| hash consing **with** memoisation | 5.06 s | 720 kb |

Hash consing alone made it **2.1x slower**. The 18x win came from memoising the four
recursive functions, which hash consing made possible by reducing deep structural equality
to a pointer comparison. Steindorfer and Vinju's study of maximal sharing in Java ([DOI
10.1145/2851553.2851566](https://dl.acm.org/doi/10.1145/2851553.2851566)) found the same
asymmetry — mean 64% object redundancy, but memory *losses* on some benchmarks where the
redundant objects were small and the global cache overhead dominated — and "we do not see
significant gains in use of equality".

So: do not intern `Quantity` values as a speed measure. Intern them only if Totum grows
a memo table over pure functions of quantities, where the interning turns a `Fraction`
comparison into an `is`. Dimension tuples are a different and safe case: there are a few
dozen distinct ones in the whole library, they are already tuples of small ints, and a
module-level dict of them would cut allocation with no semantic risk.

## What the sources settle, and what they do not

Settled: midpoint-radius is the right representation; the midpoint should be a binary
float, not a rational; normalising to fixed precision at every step is the way to stop
blow-up; tracking a rigorous radius costs about 1x over not tracking one, once the
representation is right.

Not settled: nothing in this literature covers a bounded-error numeric tower *inside an
embedded DSL whose host language is interpreted*. Arb assumes you control the inner loop in
C. Totum's inner loop is a `for` statement in a `.totum.py` file. Every speedup discussed
here reduces the constant on each operation; none reduces the number of operations a
program performs, and `rutherford_scattering.totum.py` performs a great many.
