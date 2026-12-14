# 54. Programs end in `.totum.py`

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

[ADR 53](0053-call-it-totum.md) named the language Totum, but kept `.chem.py` as the end of every
program's name, so as not to break programs. That left the old name in the one place a reader sees
on every file. The library covers far more than chemistry, so `.chem.py` also says less than it
used to.

## Decision

- **Programs end in `.totum.py`.** The command looks for them in folders, and `use("gases")` looks
  for `gases.totum.py`. Every program in `src/lib/` and `examples/` is renamed.
- **This is a hard break.** A file that ends in `.chem.py` is not checked. It is refused with the
  name to give it:

  ```text
  burn.chem.py:1: error: programs end in '.totum.py' now: rename 'burn.chem.py' to 'burn.totum.py'
  ```

- **Old files are refused, not passed over.** The command lists `*.chem.py` files in a folder with
  the others, so each is refused, and `use` finds one beside the program that asks for it. Passing
  over them would let a folder of old programs look checked, or let `use("gases")` fall through to
  the library's own `gases` in place of the program beside it.

We decided against accepting both suffixes. Two names for one kind of file would stay in every
tool, and in every search for programs, for good.

## Consequences

- To bring an older program over, rename the file, and write `from totum import *` in place of
  `from chemlean import *`.
- `ChemError` keeps its name. It is a word of the language that programs catch, not the name of
  the file.
