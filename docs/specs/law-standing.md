# Law standing

- **Status:** Accepted. [ADR 81](../adr/0081-state-core-laws-and-check-what-follows.md) decided it.

Every `@law` in [`src/lib/`](../../src/lib) says what it rests on. This page tells you how to pick
the word, and what a test refuses.

## The three standings

| Standing | Declare it with | Meaning |
| --- | --- | --- |
| core | `source="..."` | A premise. The source says where it comes from. Nothing in the library proves it. |
| empirical | `fitted_on="..."` | Fitted to observations. The text names the data. |
| derived | `from_=[...]` with `over=` | Proved from other laws, for every case in its range. `certificates.py` checks the proof. |

A law takes exactly one of the three. `totum --laws` prints the standing of each law.

## How to choose

- Use `from_=` only when a checked derivation exists. Never claim one that is not checked, and
  never write `from_=` to say "this follows from" in words. If the derivation is a loose theorem
  about private helpers, the law stays core or empirical until the theorem becomes its proof.
- Use `fitted_on=` when the numbers came from a fit. Name the data, not the paper that cites it.
- Use `source=` for everything else. Cite a textbook section, a paper or a standard, specific
  enough to find the statement. A law that is a theorem of mathematics (such as the normal
  equations of least squares) is `source=` with the text that states it.
- A law that waits for prover support, such as Maxwell's relations, slow-speed Larmor radiation
  and Fermi's golden rule (issue [#321](https://github.com/tinyhumansai/totum/issues/321)), keeps
  `source=` or `fitted_on=` until the proof exists. Say in its docstring what the proof needs.
- A `@law` that only does bookkeeping, such as counting an allele in a genotype file, claims
  nothing about nature and has no source, fit or derivation to give. None of the three standings
  fits it, so it waits in `DEFERRED` with that reason (`variants.carries`). The way out is to make
  it a plain function with its own check, which is a change to the program and not to this page.
- A law that restates a consequence of another law, without deriving it, is a candidate for
  `from_=`. `tests/test_law_inventory.py` lists those with `check_law_inventory`.

## What a test refuses

`test_every_law_in_the_library_has_a_standing` in `tests/test_law_inventory.py` refuses a law with
none of the three, in each folder that is not in `UNREVIEWED_LAYERS`. Each change that gives the
laws of one folder a standing removes the folder from that set, and the test then refuses the
folder if a law goes bare again. `DEFERRED` names a law that cannot have a standing yet, by
program and name, with the reason. A law with no verified source yet waits there, and each
entry in the test says why.
