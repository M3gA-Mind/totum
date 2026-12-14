# 6. Keep division exact

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

[ADR 0004](0004-bound-the-error-of-inexact-numbers.md) bans floating point, and the checker
rejected float literals. But Python also makes a float from `1 / 10` and from `10 ** -1`, with
no literal in sight. So `1 / 10 + 2 / 10 > 3 / 10` passed, though it is false, and
`mass(water) == 18015 / 1000` failed, though it is true.

Rejecting such a division would be safe, but the failure appears only once both sides turn out
to be whole numbers, which depends on the inputs. It would make a program with `total / n`
break for some values of `total`.

## Decision

- Before a program runs, each `/` and `**` in it is replaced with one that gives a fraction
  where Python would round two whole numbers to a float.
- Each comparison in a program rejects floats, whatever made them.
- A power with no exact answer, such as `2 ** (1 / 2)`, is an error that names `sqrt` and `exp`.
  Since [ADR 61](0061-a-power-that-is-not-a-whole-number.md) the same holds of a quantity, where it was an error
  of Python, and a power of an unknown is what that message names: a root, or `exp(y * log(x))`.
- Floats may still be made and printed.

## Consequences

- A program means something slightly different under `totum` than under plain `python`,
  which [ADR 0002](0002-embed-the-language-in-python.md) otherwise avoids. The `totum`
  command is the one that decides whether a program is right.
- `4 / 2` is the fraction 2, not the whole number 2. Use `//` to count things.
- Python code that a program imports is not rewritten. A float it returns is caught when the
  program compares it, but not if that code makes the comparison and returns `True` or `False`.
- `/=` and `**=` work only on plain names.
