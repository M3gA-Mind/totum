# 3. Describe the physical world, not only chemistry

- **Status:** Accepted. [ADR 51](0051-describe-the-chemistry-of-life.md) brings biochemistry and
  genetics into the library.
- **Date:** 2026-12-10

## Context

Chemlean began as a language for checking chemistry. Its library already reaches into
mechanics and light, because chemistry rests on them. The goal is now wider: describe the
physical world from particles to the cosmos, then run experiments on it as programs.

No single theory covers all of that. Each one holds within a range, and quantum mechanics
and gravity have not been unified.

## Decision

- The library covers physics and chemistry. Biology, geology, and weather stay out.
- It is a map of theories, kept in [`docs/specs/world.md`](../specs/world.md). Each theory
  states its range and names the deeper theory it must agree with inside that range.
- A program goes on the map before it is written, and experiments wait until every program
  they need is defined.
- Laws stay in `src/lib/`. The language in `src/chemlean/` gains only words that many laws need.
- The package keeps the name Chemlean.

## Consequences

- The finish line is concrete: the listed experiments have everything they need.
- A program picks its level of theory. Nothing simulates large objects from quantum parts.
- The library is checked for consistency and against cited measurements. That does not show
  that nature obeys it.
- The name undersells the scope. Renaming would break every program for little gain.
