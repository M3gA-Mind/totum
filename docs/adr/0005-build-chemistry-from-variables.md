# 5. Build chemistry from variables

- **Status:** Accepted; [ADR 11](0011-draw-molecules-with-bonds.md) replaces what it says about
  the order of atoms, and lets SMILES and InChI text be imported
- **Date:** 2026-12-10

## Context

[ADR 2](0002-embed-the-language-in-python.md) had programs write chemistry as text, such as
`reaction("2 H2 + O2 -> 2 H2O")`. That is compact, but Python sees only a string. Editors
cannot complete it, type checkers cannot check it, and parts cannot be named and reused. It
also needed a second grammar with its own rules.

## Decision

This replaces the part of ADR 2 that reads notation from strings.

- Every element is a variable named by its symbol.
- `+` and `*` on atoms join them. `+` and `*` on substances make a mixture. `>>` makes a
  reaction.
- `molecule(...)` and `ion(...)` turn joined atoms into a substance. Joined atoms cannot react
  before that, because `H * 2 + O * 2` could mean peroxide, or hydrogen and oxygen.
- Text is rejected, so there is one way to write a reaction. Results still print as formulas.
- Numbers with units stay text, as in `quantity("5 N")`. Decimals must avoid floating point,
  and units such as N, C, K, and F share their names with elements.
- A top-level `assert` is checked like a theorem.

## Consequences

- A typo in an element is an undefined name, and type checkers reject most malformed reactions.
- Programs define a substance before they use it, so short ones are a few lines longer.
- Every program written with text notation must change. The language is days old, so few exist.
- `from totum import *` brings in 118 element names, some of them one letter long.
