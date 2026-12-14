# 62. Programs are given Totum without importing it

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

Every program started with the same line, `from totum import *`. It said nothing about the program, and a
program without it failed on its first word. In the library alone that was 249 copies of one line, and
every example on the site and in the documentation opened with it, above the line a reader came for.

The line also did one useful thing. It told Python, editors, and Ruff where `molecule`, `H`, and `water`
come from, so they could complete those names and flag a misspelt one.

## Decision

- **The checker gives every program Totum's names,** exactly as `from totum import *` did: everything
  in the `__all__` of `src/totum/__init__.py` is among the program's own names before its first line runs.
  That is every word of the language, every element, and every common molecule.
- **A program's own names come after.** A program that defines `water` or `mass` uses its own from then
  on, as it would after the import.
- **The line is still allowed.** A program that starts with `from totum import *` is checked as before,
  so programs already written keep working, and so can anyone who wants their editor to know the names.
- **Programs in this repository drop it,** in `src/lib/`, `examples/`, the documentation, and the site.
- **Markdown marks a whole program in its fence:** three backticks, then `python totum`. The site gives
  such a block a Check button, and the tests run the ones in `README.md` and `docs/learn.md`. The import
  was what marked them before.

## Consequences

- Programs are a line shorter, and start with what they are about.
- Ruff cannot see where the given names come from, so `*.totum.py` files ignore its rule F821 (an
  undefined name). A misspelt name is still found: the checker reports it with its line when it runs the
  program, and CI runs every program.
- `python file.totum.py` no longer runs a program that has no import line. Programs were always meant to
  be run by `totum`, which checks them.
- An editor that is not told about Totum does not complete its names in a program without the line.

## Alternatives

- **Keep the line.** It costs one line in every program, and every reader of every example skips it.
- **Give the names as builtins, beside `print` and `abs`.** Then `use("gases")` would offer only what
  `gases` defines, and not `molecule` and the 118 elements beside it. It was tried, and it broke
  `isotopes.totum.py`, which finds every element by looking through its own names with `vars()`. A program
  with the line and one without would differ in what they see, so the names go where the import put them.
- **Refuse the line.** That would break every program already written, for no gain.
