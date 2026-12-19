# 100. Reuse program verdicts from earlier runs

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

A command checking unchanged programs can spend minutes repeating the previous check.
The checker runs ordinary Python with the user's privileges. A program may observe things
outside its source tree and its live exports can contain any Python object.

## Decision

Let the user opt in to a local cache with `--program-cache DIR`. Store CLI summaries and
diagnostics as JSON. Key a verdict on the file, its resolved transitive `use` closure, and the
toolchain, including the checker source so that development builds invalidate old verdicts.
Keep CI on fresh checks. Read and write no verdict files with `--no-cache`.

A source scan bypasses programs with common external inputs and effects. This is a
heuristic because ordinary Python has no purity check. The user opts in for programs whose
results and behavior rely only on the keyed inputs and must trust the cache directory.

## Consequences

- A cached verdict describes a previous run. The output identifies it as such.
- A `use` call needs the imported program's live definitions. Requests for proof output and
  detailed reports also run the checker. Storing live definitions would need a way to
  reconstruct arbitrary Python objects, so we store only verdicts.
- Default caching could change the behavior of arbitrary Python programs without their
  authors knowing. Caching therefore needs explicit opt-in.
