# What Totum costs today

Every number here was measured in this worktree on 2026-12-10, not taken from a source.
Repeat them before trusting them: the box is shared, so wall times move by a few percent.

- Machine: AMD EPYC 9455, 48 cores / 96 threads, 125 GB RAM, Linux 7.0.
- Interpreter: CPython 3.12.16 from `uv run` (the project's `.venv`). A system CPython
  3.14.4 was used only for the version comparison below.
- Corpus: 58 programs — 46 in `src/lib/`, 12 in `examples/` (`find src/lib examples -name
  '*.totum.py' | wc -l`).

## The headline numbers

| What | Command | Result |
| --- | --- | --- |
| Check the whole corpus | `uv run totum src/lib examples` | 4.83 s, 4.76 s, 4.71 s wall; 28.5 MB max RSS |
| Full test suite | `uv run pytest -q` | 196 passed in 5.74 s (6.05 s wall) |
| Slowest single test | `uv run pytest -q --durations=8` | `test_checker.py::test_the_examples_check` 4.53 s |
| Import the package | `uv run python -c "import totum"` | 0.04 s wall (bare `python -c pass`: 0.01 s) |
| Import cost, detailed | `uv run python -X importtime -c "import totum"` | 21.5 ms cumulative for `totum` |
| Hash every program | `blake2b` over all 58 files | 0.6 ms |
| Check all 58 in parallel | `ProcessPoolExecutor(max_workers=96)` | 1.96 s (2.4x, not 58x) |
| Same corpus on CPython 3.14.4 | `PYTHONPATH=src python3 -m totum ...` | 4.98 s (no gain over 3.12) |

Two facts fall straight out of this.

**Startup and imports are not the problem.** `import totum` costs 40 ms of a 4,750 ms
run, under 1%. Nothing in the Python-startup literature helps here. The cost is arithmetic
inside programs.

**The work is wildly uneven.** Per-file timings, taken in one process after the library was
already loaded:

| Program | Time | Share |
| --- | --- | --- |
| `examples/experiments/double_slit.totum.py` | 1.572 s | 33% |
| `examples/experiments/rutherford_scattering.totum.py` | 1.370 s | 29% |
| `examples/experiments/blackbody_radiation.totum.py` | 0.295 s | 6% |
| `src/lib/bulk/gases.totum.py` | 0.241 s | 5% |
| `src/lib/bulk/statistical_mechanics.totum.py` | 0.237 s | 5% |
| median of all 58 | 0.0060 s | — |
| total | 4.78 s | 100% |

Two programs are 61% of the run. The median program takes 6 ms. This is why the 96-way
parallel run only reached 2.4x: Amdahl's law with a 1.57 s serial floor. It also means
"make the checker faster" and "make `double_slit` faster" are different projects.

## Where the time goes

`cProfile` over `cli.main(['src/lib', 'examples'])`: 15.04 s and 60,675,870 calls, against
4.75 s unprofiled, so the profiler costs about 3.2x and inflates call-heavy code most. Read
the shape, not the absolute seconds.

Cumulative time, the entries that matter:

| Function | Calls | Cumulative | Share of 15.0 s |
| --- | --- | --- | --- |
| `checker.check` | 89 (58 primitive) | 15.16 s | 100% |
| `units.Quantity.bounded` | 273,293 | 5.73 s | 38% |
| `fractions.py:613 forward` (the `_operator_fallbacks` wrapper) | 3,524,866 | 5.31 s | 35% |
| `units.Quantity.__mul__` | 119,885 | 4.64 s | 31% |
| `units._round` | 357,490 | 3.41 s | 23% |
| `units.Quantity.__eq__` | 481,758 | 3.26 s | 22% |

Self time, the top entries:

| Function | Calls | Self time |
| --- | --- | --- |
| `math.gcd` | 6,751,781 | 1.393 s |
| `fractions._from_coprime_ints` | 5,118,183 | 1.243 s |
| `fractions.forward` | 3,524,866 | 1.018 s |
| `builtins.isinstance` | 7,173,873 | 0.773 s |
| `fractions._add` | 1,516,483 | 0.728 s |
| `fractions._mul` | 1,197,040 | 0.718 s |
| `units._round` | 357,490 | 0.639 s |
| `abc.__instancecheck__` | 2,349,057 | 0.340 s (+0.278 s in `_abc_instancecheck`) |

Adding the `fractions` module's own self time to `math.gcd` comes to roughly 8.6 s of
15.0 s, about 57% (my arithmetic over the profile table, not a measured figure).
`Quantity.bounded` alone accounts for 38% of cumulative time, and `_round` inside it for
23%. **Totum's compile time is `fractions.Fraction` plus `units._round`.** Everything
else — parsing, the AST float scan, `exec`, `use` resolution, the solver — is noise.

Three specific, cheap findings inside that:

1. `math.gcd` is called 6.75 million times. Every `Fraction` result normalises, whether or
   not the caller needs a normal form. See [`exact-arithmetic.md`](exact-arithmetic.md).
2. 2.35 million calls reach `abc.__instancecheck__`. `as_quantity` tests `isinstance(value,
   int | Fraction)`, and `Fraction` registers with `numbers.Rational`, so this is an ABC
   check, not a C-level type check. Replacing it with `type(value) is …` fast paths took the
   three slowest programs from 3.036 s to 2.924 s, a 1.04x win. Small, certain, one commit.
3. `least` and `most` are properties that each build a new `Fraction` on every read;
   together they were called 1.48 million times (0.905 s + 0.893 s cumulative). Each
   comparison reads both of both operands.

## The duplicate-execution bug

`check_file` ran **89 times for 58 files**. The CLI loops over files and calls `check_file`
directly; `use` keeps its own memo dict (`library._loaded`) keyed by resolved path. So a
library program that something `use`s is executed once as a dependency and again when the
CLI reaches it as a top-level file — the two paths do not share a cache.

Measured in one process:

| Pass | Time |
| --- | --- |
| First pass over all 58 (`_loaded` empty) | 5.59 s |
| Second identical pass (`_loaded` holds 31 programs) | 4.53 s |

So roughly 1.0 s, about 19% of a cold run, is spent re-executing programs whose result the
process already has. Routing the CLI through `use`'s memo would recover it with no new
machinery and no new trust assumptions. That is the cheapest real win available.

`use` has a second, smaller cost: each call does `LIBRARY.rglob("*.totum.py")` and sorts the
result to resolve one name. With 212 `use` calls over 46 library files it does not show in
the profile, but it is O(library) filesystem work per import and will.

## Exact arithmetic: how big do the numbers get?

Instrumenting `Quantity.bounded` during `double_slit.totum.py` (76,378 calls):

| Measure | Value |
| --- | --- |
| Values whose denominator is a power of two | 38,670 of 76,378 (51%) |
| Value size, median (max of numerator/denominator bit length) | 162 bits |
| Value size, 95th percentile | 341 bits |
| Value size, maximum | 1,660,949 bits |

`PRECISION` is 160 bits, so the median is exactly where the design intends. The 1.66-million
bit value is a single outlier: `functions._exp` builds `Fraction(2) ** (doublings - bits)`,
and for a large negative exponent that is an exact power of two with a denominator of a
million-plus bits. It is correct and it is not where the time goes, but it shows that
nothing in the current design bounds the size of an *exact* intermediate.

Half the values being dyadic matters: for those, `Fraction`'s gcd is pure waste. A dyadic
representation — an integer mantissa plus a binary exponent — would give the same values
with none of the normalisation.

## Microbenchmark: the inner loop in four representations

The script is at `/tmp/claude-1000/s/337556202735/scratchpad/arith_bench.py`. One "op" is
what `Quantity.__mul__` does: multiply two inexact quantities, propagate the error bound,
round the value to 160 significant bits, and round the error to 32 bits. 50,000 ops each.

| Representation | ns per op | Relative |
| --- | --- | --- |
| `fractions.Fraction` (what Totum does today) | 12,725 | 1.0x |
| `gmpy2.mpq` (GMP rationals, same algorithm) | 2,455 | 5.2x |
| Integer mantissa + binary exponent, pure Python | 294 | 43x |
| `python-flint` `arb` ball, multiply only | 61 | 208x |

Read the last two rows with care: the int-ulp row implements a simplified error update and
the `arb` row does only the multiplication, because `arb` tracks the radius itself rather
than letting the caller compute it. They are **upper bounds on the available win**, not
drop-in measurements. The `gmpy2` row runs the same algorithm as the `Fraction` row and is
a fair comparison.

Plain operations, 200,000 each, on 160-bit dyadic values:

| Operation | CPython 3.12 | CPython 3.14 |
| --- | --- | --- |
| `Fraction.__add__` | 0.137 s | 0.140 s |
| `Fraction.__mul__` | 0.113 s | — |
| `int.__add__` | 0.007 s | — |
| `int` multiply then `>>` | 0.015 s | — |

Integer arithmetic on the same values is 15 to 20 times cheaper than `Fraction`
arithmetic, and CPython 3.14 did not change this.

## Denominator growth, measured

| Expression | Result |
| --- | --- |
| `sum(Fraction(1, k) for k in 1..59)`, unrounded | denominator 82 bits |
| the same, with `_round(..., 160)` after each add | denominator 158 bits |
| 80 products of `Fraction(10**9+k, 7**7+k)`, unrounded | numerator 1,828 bits, denominator 1,018 bits |
| 300 adds of random 80-bit coprime fractions | denominator 21,974 bits |
| `measured("9.1093837139(28)e-31 kg", ...)` value | denominator 2^258, numerator 159 bits |

The small-integer harmonic sum behaves well because the denominators share factors. Random
coprime denominators are the disaster case: 300 additions and the denominator is 22,000
bits, with every gcd along the way paying for it. Totum is partly protected because
`bounded` rounds every *inexact* result back to 160 bits, which is exactly the
"normalise early" discipline the computer-algebra literature prescribes. It has no such
protection for exact values.

## A benchmark harness CI could run

CI today runs `uv run totum src/lib examples` as a correctness gate. It records no
timing, so a 3x regression would land silently. Proposal (not an existing feature):

1. **A `tests/bench/` harness, stdlib only.** A script that, for each program in a fixed
   list, runs `check_file` in a fresh subprocess, takes the minimum of three runs, and
   writes one JSON line per program: `{"program", "seconds", "bounded_calls",
   "gcd_calls", "max_value_bits"}`. Counters come from `sys.monitoring` or from a
   debug-only counter in `units`, so they are deterministic and machine-independent in a
   way wall time is not.
2. **Gate on the counters, report the seconds.** Wall time on a shared GitHub runner is too
   noisy for a hard threshold; operation counts are not noisy at all. Fail the job when
   `bounded_calls` for any program rises more than, say, 20% above the committed baseline,
   and when total wall time exceeds a generous ceiling (3x baseline) that only catches
   catastrophes. Print the seconds either way.
3. **Commit the baseline as data.** `tests/bench/baseline.json`, updated in the same commit
   that changes it, so the diff shows the cost of every change. This is what makes a
   regression a review conversation instead of a mystery.
4. **Keep the slow pair separate.** `double_slit` and `rutherford_scattering` dominate;
   report them as their own line items so an improvement to the other 56 programs is
   visible rather than buried.
5. **One extra job, not a matrix.** The harness adds minutes, so run it on pushes to `main`
   and on pull requests that touch `src/totum/numbers/units.py`, `functions.py`, `checker.py`,
   `library.py`, or `src/lib/`.

The honest caveat: an operation-count gate measures the thing we believe causes the time,
not the time. If a future change makes each operation 2x more expensive while halving the
count, the counters will say "better". Keeping the wall-time ceiling alongside them covers
that case loosely; nothing covers it tightly on shared CI hardware.
