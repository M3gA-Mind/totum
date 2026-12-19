# 2. Embed the language in Python

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

The project needs a simple language for stating and checking chemistry that people and
AI agents can both write. It could be a new language with its own parser, or a
vocabulary inside Python.

## Decision

Programs are Python files named `*.totum.py`. Chemical notation is read from strings,
and theorems are functions checked by exact computation. The core has no runtime
dependencies. Optional third-party packages may help find candidate answers, but the
core and proof checker do not import them; see [ADR 76](0076-say-what-a-claim-rests-on.md).

## Consequences

- Programs need no new syntax. Agents already know Python, and its editors, libraries,
  and tools just work.
- Theorems written as ordinary Python still cover the concrete cases they compute. ([ADR 18](0018-prove-every-case-in-python.md) later added proofs about unknown numbers, and [ADR 22](0022-write-proofs-down.md) added an independent certificate checker for supported proof rules.)
- A fresh check executes the program, which can alter the checker from within. A successful
  check is only as trustworthy as the program's author. An opt-in cached verdict reports an
  earlier run under recorded inputs. See [ADR 101](0101-reuse-program-verdicts.md).
- Optional external tools may find candidates, but their results do not certify a claim.
  Totum checks a candidate independently before treating it as a result.
