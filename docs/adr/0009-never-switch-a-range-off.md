# 9. Never switch a range off

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

A law can compute its own range, with `@law(when=...)`, and refuses cases outside it. Other
systems have had parts of this idea, and
[the research notes](../research/physics/validity-and-error.md) record how it went wrong there:

- **Ranges drift.** A gas library for Modelica claimed to hold from 200 to 6000 K, while one of
  its formulas gave a negative viscosity above about 1560 K.
- **Ranges get switched off.** CoolProp and Cantera can skip their range checks or turn them into
  warnings.

Totum had started to drift as well. One law said its orbits took "over a thousand times as
long as light would need", but its code asked for about 73 times. Of the 32 laws with a range,
14 had never been shown to refuse a case, so a range that always said yes would have passed.

## Decision

- The map lists every computed range, in the words of the code. A test compares the two.
- The library must try each of these laws on both sides of its range. A test checks that too.
- There is no option, argument, or setting that skips a range or turns it into a warning, and
  none will be added. A program that needs a case outside the range needs the deeper law.
- `law.applies(...)` lets a program ask first, and choose another law.

## Consequences

- Changing a range means changing the code, the map, and perhaps a theorem together.
- The tests do not show that the words describe the code, or that the law is accurate right up to
  its edge. A reviewer still has to read both, which is how the wrong text above was found.
- Programs are ordinary Python, so one can still reach around a law on purpose.
