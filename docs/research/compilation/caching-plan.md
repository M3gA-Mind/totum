# Caching a checked result, soundly

Totum checks a program by running it ([ADR
0002](../../adr/0002-embed-the-language-in-python.md)). Running it again from scratch when
nothing has changed is the largest avoidable cost after arithmetic. This page takes the
caching designs that work in other languages, says which transfer, and ends with a staged
plan and the ADR changes it would need.

## What other systems key a cache on

### Content addressing: Unison

Unison hashes each definition's syntax tree, with dependencies replaced by *their* hashes,
and uses that hash as the definition's identity ([The big
idea](https://www.unison-lang.org/docs/the-big-idea/)). Names are separate metadata. The
consequence the project claims:

> Because Unison definitions are identified by their hash, they never change. … we can parse
> and typecheck definitions once, and then store the results in a cache which is never
> invalidated. Moreover, this cache is not just some temporary state in your IDE or build
> tool … it's part of the Unison codebase format.

And for tests specifically: "There's no need to rerun a deterministic test if none of its
dependencies have changed", enforced by the type system refusing I/O inside a watch
expression.

This is the exact shape Totum wants. A Totum program is a *file* rather than a set of
definitions, so the per-definition granularity does not transfer, but the key does: the
hash of the source plus the hashes of everything it `use`s. Hashing all 58 programs took
0.6 ms, so the key is free.

Where Unison stops: purity is enforced by the language. Totum's purity is a convention,
and the checker docstring says a program "is executed with full privileges". A Totum
program can read the clock, call `random`, or import `os`. Unison's cache is sound because
the language makes it so; Totum's would be sound only as far as its programs behave.
That is the central design problem, addressed below.

### Content addressing: Bazel

Bazel's action key is a digest over the action's inputs, command line, and environment; the
Action Cache maps keys to results and the Content Addressable Storage maps digests to
bytes. Merino's walkthrough ([5 September
2025](https://jmmv.dev/2025/09/bazel-remote-caching.html)) is clear about the failure mode
and it is the one that matters here:

> This can happen if the cache keys fail to capture some detail of the execution
> environment. For example: if we have different glibc versions on the machines that store
> action results into the remote cache, we can end up with object files that are
> incompatible across machines because the glibc version is not part of the cache key.

For Totum the analogues of glibc are: the Totum version, `units.PRECISION`, the
CPython version (big-integer behaviour is stable, but `functions.py` uses `math.isqrt` and
`round`), and the platform. All must be in the key or the cache can serve a result that the
current code would not produce.

Bazel's second lesson is about trust, not correctness: write access to the Action Cache is
"precious", and the recommendation is to let only trusted CI populate it. Any Totum cache
that is shared between machines inherits that problem whole.

### Query memoisation: rustc and Salsa

rustc stores the results of queries and the query DAG, and colours each node red or green
on the next run ([rustc dev
guide](https://rustc-dev-guide.rust-lang.org/queries/incremental-compilation.html)). Two
refinements are worth stealing even at Totum's scale.

**Early cutoff / backdating.** "Even if some inputs to a query changes, it may be that it
still produces the same result … Therefore, after executing a query, we always check whether
it produced the same result as the previous time. If it did, we can still mark the query as
green." Salsa calls it backdating ([Salsa
book](https://salsa-rs.github.io/salsa/reference/algorithm.html)). Applied to Totum: edit
a comment in `src/lib/foundations/probability.totum.py` and the 18 programs that `use` it do
not need rechecking, because the *names it exports* are unchanged even though the file hash
is not. That requires hashing the exported values rather than the source, which Totum
cannot do today because exported values include arbitrary Python objects.

**Durability.** Salsa groups inputs by how often they change and keeps a version per group,
so a change to a volatile input skips revalidating the whole subgraph of durable ones. The
rust-analyzer post explaining it ([24 July
2023](https://rust-analyzer.github.io/blog/2023/07/24/durable-incrementality.html)) reports
that before durabilities, "any change to `src/lib.rs` necessitates checking all queries
related to standard library (which adds up to about 300ms)". Ruff/ty applies the same idea,
marking third-party and vendored files HIGH durability
([PR 12566](https://github.com/astral-sh/ruff/pull/12566)). For Totum the split is
obvious and free: `src/lib/` is durable, the user's own programs are volatile.

The caution: rust-analyzer's post also warns that the work of such a system is "introducing
effective early cutoff shields and preventing volatile details like positions from
accidentally sneaking in". A Totum cache keyed on anything that includes a line number
will invalidate on every edit.

### Separate compilation: Lean 4

Lean is the closest relative — a checker whose cost is elaboration, with a persistent
import format (`.olean`). Its 2025–2026 work shows where the money is, and all of it is
about *not paying for what you import*:

- **Don't export what the importer cannot see.** `def` bodies stopped being exported by
  default unless marked `@[expose]` ([PR 8221](https://github.com/leanprover/lean4/pull/8221),
  merged 15 May 2025), and imported IR was restricted to signatures except for `meta`
  definitions ([PR 8664](https://github.com/leanprover/lean4/pull/8664), merged 27 June
  2025), reported as `.olean.server` size down 99.5% and `import Lean` instructions down
  7.1%.
- **Make the import itself cheap.** Per-module constant prefix trees written into the
  `.olean` and merged lazily on first access ([PR
  14362](https://github.com/leanprover/lean4/pull/14362), merged 23 October 2026): Mathlib
  build 3.0% less wall time, importing all of Mathlib 3.4% less CPU and 128 MB less memory,
  "time spent importing during the build drops by 36%", at 1.1% larger files. The PR also
  lists its costs honestly: core-library wall clock +0.5%, instructions +2.4%, lint run
  +15% CPU.
- **Cache post-import state across invocations.** Lean 4.32.0 (13 July 2026) added
  experimental `--incr-save` / `--incr-load` / `--incr-header-save` flags that snapshot
  elaboration state and reuse it "up to the first point of syntactic difference just like
  incrementality in the language server" ([release
  notes](https://lean-lang.org/doc/reference/latest/releases/v4.32.0/)). A follow-up fixed
  an O(N²) in the loader and took warm load of an `import Mathlib` snapshot "from ~30 s to
  ~0.8 s" ([commit 693e86e](https://github.com/leanprover/lean4/commit/693e86edcd)).
- **Algorithmic wins beat everything.** The same release notes credit a single
  `DiscrTree`-insertion fix with reducing `import Mathlib` time "by approximately 10% by
  eliminating a non-linearity in the insertion algorithm".

The directly transferable lessons: a reusable post-import snapshot is worth building; the
granularity of what you export matters as much as the format; and look for a non-linearity
before you look for a cache. Totum's `use` doing `rglob` over the whole library on every
call is exactly such a non-linearity, waiting for the library to grow.

### What bought the speed elsewhere

Worth stating, because the obvious inference from these projects is wrong.

- **TypeScript's Go port.** Reported 10x on `tsc` across six real codebases — VS Code 77.8 s
  to 7.5 s ([Hejlsberg, 11 March
  2025](https://devblogs.microsoft.com/typescript/typescript-native-port/)). But in the
  launch talk Hejlsberg attributes "about half of the performance gain … from moving to
  native code, the other half … from our ability to use concurrency", demonstrated live: the
  old compiler 7 s, the new one single-threaded 2 s, concurrent under 1 s. Parsing and
  binding are "embarrassingly parallelizable"; type checking is not, so they run four type
  checkers over quarters of the files "at the cost of maybe consuming 20 to 25% more
  memory". TypeScript 7.0 Beta (21 April 2026) repeats the ~10x claim. These are vendor
  measurements, consistently reported, with the method described; I have not seen an
  independent reproduction.
- **Ruff.** 10–100x, and the original post's "~150x faster than Flake8 … (~25x faster if you
  hack Flake8 to enable multiprocessing)" — note how much of the headline number is Flake8
  being single-process. Two of Ruff's three stated reasons are not about Rust at all:
  caching, so "if you edit a single file in CPython and re-run `ruff`, it's 60ms total", and
  a single pass that reads and parses each file exactly once. Later, replacing the generated
  parser with a hand-written recursive-descent one gave ">2x faster" parsing and "a 20-40%
  speedup for all linting and formatting invocations" ([Ruff
  v0.4.0](https://astral.sh/blog/ruff-v0.4.0)).
- **ty.** Astral's type checker claims "consistently between 10x and 60x faster than mypy
  and Pyright" without caching, and in the editor, after editing a load-bearing PyTorch
  file, "ty recomputes diagnostics in 4.7ms: 80x faster than Pyright (386ms)"
  ([ty](https://astral.sh/blog/ty), beta 16 December 2025, 1.0 on 1 December 2026). The
  architecture is Salsa, "built around incrementality". Vendor claims.
- **Zig.** The self-hosted x86_64 backend gave "around a 5x decrease compared to LLVM in
  most cases" ([0.15.1 release
  notes](https://ziglang.org/download/0.15.1/release-notes.html)), and incremental
  compilation with `-fno-emit-bin` turns a half-million-line rebuild from 14 s into 63 ms
  ([0.14.0 release notes](https://ziglang.org/download/0.14.0/release-notes.html)) — while
  still being experimental and able to "lead to miscompilations or incorrect compile
  errors". The Zig combination is the one Totum should notice: **check-only mode plus
  incrementality plus a file watcher** is where the 200x lives, not in the backend.
- **mypy.** The in-family comparison. Its incremental cache went to a binary fixed-format
  one that "makes incremental builds up to twice as fast", and `--sqlite-cache` became the
  default because "slow file system operations used to be a bottleneck"
  ([changelog](https://mypy.readthedocs.io/en/stable/changelog.html)). Many small files is a
  real cost; Totum has 58 and will have hundreds.

## The staged plan for Totum

Each stage is independently shippable and ordered by measured value per unit of risk. None
of this exists today; all of it is a proposal.

### Stage 0 — remove the waste (no new concepts, no ADR)

1. Route the CLI through `use`'s memo so a program is executed at most once per process.
   Measured: 5.59 s to 4.53 s, about 19% of a cold run.
2. Build the library's name index once instead of `rglob`-ing per `use` call. Removes an
   O(library) scan per import before it matters.
3. Type-based fast paths in `as_quantity`; stop routing 2.35 M checks through the ABC
   machinery. Measured ~4% on the slow programs.
4. Store `least` and `most` instead of recomputing them; add `__slots__` to `Quantity`.

Expected together: 4.75 s to about 3.6 s. Risk: near zero. Every one of these is a local
change with existing tests over it.

### Measured library replay partitions

The opt-in proof-replay test run uses `--write-library-profile` output and balances root programs
by the measured time of their full `use` closures. Each partition runs in a fresh Python process,
checks its roots and dependencies, writes a proof file, then checks that file again. Every library
program is a root in exactly one partition. The normal whole-library test, and the full range and
truth-value tests, stay in place; the partition run is opt-in and does not reuse a verdict cache.

On 2026-12-19, the 226-program profile in `/tmp/totum-epic-321/library-dependency-profile.json`
summed to 545 seconds of exclusive check time. Four measured closure partitions passed in 166.57
seconds with four pytest workers. The whole-library test's recorded duration is 328.4 seconds in
`tests/durations.json`. These were not run as a controlled before/after on an idle machine, so the
result demonstrates a passing parallel replay path, not yet a CI default or a firm speedup claim.
Run it with:

```sh
uv run pytest tests/test_library.py -n 4 --dist loadgroup \
  --library-replay-profile /path/to/library-dependency-profile.json \
  --library-replay-partitions 4 -k test_library_proof_replay_partition
```

### Stage 1 — the dyadic representation

Replace the `Fraction` midpoint of an *inexact* quantity with an integer mantissa and a
binary exponent, keeping `Fraction` for exact values. See
[`exact-arithmetic.md`](exact-arithmetic.md) for the measurements (294 ns vs 12,725 ns per
bounded multiply) and the risks (public `value` type, two-case union, every error bound
re-argued).

Expected: the dominant win, plausibly 3x on the arithmetic-heavy programs. Risk: high, and
concentrated in exactly the code that ADR 0004 exists to protect. This is the change that
needs a failing-test-first discipline and a reviewer who reads error bounds.

### Stage 2 — a result cache on disk

Cache the *verdict* of checking a program, not its values.

```python
# PROPOSAL -- totum/cache.py does not exist
Key = blake2b(
    b"totum-cache-v1",
    totum.__version__,  # the checker that produced it
    f"{sys.version_info[:2]}",  # the interpreter it ran on
    str(units.PRECISION),  # the arithmetic it ran under
    source_bytes_of(program),  # the program itself
    *sorted(key_of(d) for d in direct_uses),  # recursively, its dependencies
)
Value = {"ok": bool, "problems": [(line, message)], "theorems": int, "assertions": int}
```

Four properties this must have, each taken from a failure above:

- **Keyed on content, not timestamps.** Bazel's point. Hashing is 0.6 ms for the corpus.
- **Transitively keyed.** The key of a program includes the keys of its dependencies, which
  include theirs. Unison's point, and it is what makes invalidation correct rather than
  hopeful.
- **The toolchain is part of the key.** Totum version, CPython minor version,
  `PRECISION`. Bazel's glibc lesson. Omitting any one of these gives a cache that is right
  until someone upgrades.
- **A verdict is not a value.** Cache "this program checked clean, with these 3 theorems and
  these 0 problems". Do **not** cache the `SimpleNamespace` that `use` returns: that is live
  Python objects, and reconstituting them means pickling arbitrary user data — slow,
  version-fragile, and a code-execution surface. A dependency that is cache-clean still has
  to be executed to supply its names; the cache saves the *re-check*, which is the
  verdict-level work: the top-level CLI pass, and CI.

What it buys, concretely: `uv run totum src/lib examples` with nothing changed goes from
4.75 s to the cost of reading 58 files and hashing them, a few milliseconds. On a one-file
edit it goes to the cost of that file and its dependents. In CI, `test_the_examples_check`
(4.53 s of a 6.05 s suite) disappears on an unchanged tree.

### Stage 3 — watch mode and a language server

Zig's numbers say this is where the user-visible win is: 14 s cold, 63 ms on an edit, with
`--watch` and check-only. Ruff shipped `--watch` in its first release for the same reason. A
long-lived process keeps the library in memory, so an edit costs one program plus its
dependents — for the median program, 6 ms.

A language server is the same engine with a different front end. The protocol's
`Diagnostic` type carries range, severity, code, source, message, and `relatedInformation`
([LSP
3.19](https://microsoft.github.io/language-server-protocol/specifications/lsp/3.19/specification/)),
which is strictly more than Totum's `Problem(line, message)` can fill. Widening `Problem`
to a range plus a code plus related locations is a prerequisite, and is worth doing anyway:
see the diagnostics section of the [README](README.md).

### Stage 4 — compile or accelerate, if still needed

Only after Stages 0–2. Options and evidence in
[`exact-arithmetic.md`](exact-arithmetic.md): mypyc on `units.py` and `functions.py`
(mypy's own 3–5x precedent, Totum is already `--strict` clean), or an optional
`gmpy2` accelerator (measured 5.2x on the real algorithm, zero semantic change). Both touch
the no-dependency rule; neither should be reached for first.

## Keeping a cached result trustworthy

This is the part that cannot be solved by engineering alone, and it should be stated in the
documentation rather than hidden in the implementation.

**The hazard.** A verdict cache is sound only if checking a program is a pure function of
its source and its dependencies. Totum's checker runs arbitrary Python. A program that
reads the clock, uses `random` without a seed, reads an environment variable, or writes to a
file is not such a function, and caching its verdict means reporting a result that was never
obtained under the current conditions. Unison closes this with a type system; Totum has
no such lever, because ADR 0002 chose Python precisely so that programs need no new syntax.

**What can be done, in order of strength.**

1. **Make the cache opt-in and off in CI by default.** CI's job is to establish that the
   tree checks, from nothing. A cache in CI trades the one guarantee CI provides for
   minutes. If it is enabled there, it must be read-only against a cache that only a
   trusted, post-merge job populates — Bazel's conclusion exactly.
2. **Detect the obvious impurities and refuse to cache.** A static scan of the program's AST
   for imports outside an allowlist (`time`, `os`, `random`, `pathlib`, `urllib`,
   `subprocess`, `socket`), and for `__import__`, `open`, and `eval`. This is a heuristic,
   not a guarantee — `getattr(__builtins__, "op" + "en")` defeats it — but it catches
   everything an honest program does by accident. State in the message that it is a
   heuristic.
3. **Record the counters in the cache entry, and make a mismatch loud.** Store the theorem
   and assertion counts. On a hit, nothing is re-run, so they cannot be checked; but on the
   next miss, a count that moved without a source change is evidence of non-determinism and
   should be reported, not swallowed.
4. **`--no-cache` must exist and be documented in the same breath as the cache.** The
   message on a cache hit should say so: `gases.totum.py: ok (cached)`. A reader who cannot
   tell a cached "ok" from a fresh one has lost something that matters more than the
   seconds.
5. **Nothing about the cache may make a program *pass* that would otherwise fail.** Cache
   hits reproduce stored problems as well as stored successes. A corrupt or unreadable cache
   entry is a miss, never a pass.

## Where this conflicts with the current rules

| Proposal | Rule it touches | What an ADR would have to say |
| --- | --- | --- |
| On-disk verdict cache | "Checking a program runs it" (ADR 0002); the checker's trust model | That a cached "ok" is a claim about a *past* run of this program under a recorded toolchain, not a fresh one; that the cache is off by default in CI; that `--no-cache` is the authority; and that output marks cached results. |
| Dyadic mantissa for inexact values | "Stay exact, or bound the error"; ADR 0004's "Inexact values are rounded to a fixed precision" | Nothing in the *decision* changes — a binary mantissa is still exact rounding at fixed precision. But `Quantity.value: Fraction` is public and would become derived, so the ADR needs a Consequences note, and `exact("…")`'s guarantee must be restated for the exact/inexact split. |
| Optional `gmpy2` accelerator | "No runtime dependencies"; ADR 0002's "There are no runtime dependencies" | That an *optional* accelerator is not a runtime dependency: `pyproject.toml` stays empty, the pure-Python path stays supported and tested, and CI runs both. It must also say that both paths give identical values — true for `mpq`, and the reason to prefer it over `python-flint`'s `arb`, which would introduce a second numeric semantics. |
| mypyc or a Rust extension | "No runtime dependencies"; "the checker is easier to trust when it is all in this repository" (comment in `pyproject.toml`) | The comment, not the rule, is the real obstacle: a compiled artefact is not auditable by reading the repository. An ADR would have to accept that, commit to the pure-Python source remaining the normative definition, and require that the two agree test-for-test. |
| Process-parallel checking | nothing | No conflict, but worth recording that programs print to stdout, so parallel output must be buffered per program to stay readable and deterministic. |
| Watch mode / language server | nothing | No conflict. Needs `Problem` widened to a range, which is a language-surface change and belongs in `docs/specs/`. |

One rule that should *not* be relaxed: the ban on floats. Nothing in this research argues
for it. Arb's own documentation is the strongest available statement that rigorous error
tracking costs about 1x over unchecked floating point once the representation is right —
which means the ban costs Totum almost nothing that better engineering cannot recover,
and buys it the property that a passing theorem means something.
