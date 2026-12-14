# 2. Embed the language in Python

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

The project needs a simple language for stating and checking chemistry that people and
AI agents can both write. It could be a new language with its own parser, or a
vocabulary inside Python.

## Decision

Programs are Python files named `*.totum.py`. Chemical notation is read from strings,
and theorems are functions checked by exact computation. There are no runtime
dependencies.

## Consequences

- Programs need no new syntax. Agents already know Python, and its editors, libraries,
  and tools just work.
- There is no proof kernel. ([ADR 18](0018-prove-every-case-in-python.md) later added proofs about unknown numbers.) Theorems cover the concrete cases they compute, not
  statements about all reactions.
- Checking a program executes it, and a program can alter the checker from within.
  A successful check is only as trustworthy as the program's author.
