# 76. Say what a claim rests on

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

Totum runs programs as Python. A program can import modules, call arbitrary code, and
change the checker. Its current exact-number safeguards catch some floats only when
they reach a comparison. The evidence report says whether measurements or assumptions
were involved, but not whether a theorem rests on a replayable proof or ordinary code.

Proof assistants make this boundary visible. Lean's `#print axioms` lists the axioms a
declaration depends on ([Lean reference](https://lean-lang.org/doc/reference/latest/));
Rocq's `Print Assumptions` reports assumptions used by a theorem
([Rocq reference](https://rocq-prover.org/refman/vernacular-commands.html#command-print-assumptions));
Isabelle's `thm_oracles` identifies theorems depending on oracles, which can assert
arbitrary theorems ([Isabelle reference](https://isabelle.in.tum.de/website-Isabelle2026-RC0/dist/library/Doc/Isar_Ref/Spec.html#sec:oracles)).
Totum has no proof kernel, so it cannot claim the same guarantee. It can report the
source of a claim and identify the narrow subset whose written proof is checked again.

## Decision

Every theorem claim receives one or more trust labels:

- **certified**: its proof is directly expressed in the supported proof form, without
  Python control flow or extra assertions, and the independent certificate checker
  accepts the written certificate on replay. This describes the certificate's checking
  boundary; it does not make the Python interpreter or certificate checker formally
  verified.
- **computed**: established by executing Python or Totum code, without a replayable
  certificate for the claim.
- **outside**: its result depends on a module outside the documented standard-library
  allowlist. Such a package may be installed optionally and used to search, fit, or
  simulate. It may not be imported by Totum core or `certificates.py`, and cannot by
  itself establish a claim.
- **law**: rests on a library law, reduction, or measured value. This label describes
  the premise, not a guarantee that nature follows it.
- **open**: depends on an unfinished step such as `sorry` or `stated`.

The labels describe provenance, not a total ranking. In particular, a theorem may be
certified and also rest on a law or measurement. Exact arithmetic is limited to
operations Totum controls; standard-library imports are not all equally safe. The
documented allowlist is the set of exact, deterministic helpers permitted without an
outside label. `random`, `math` floating point, and `decimal` are not on it. A narrow
exception permits integer-valued `math` operations only when their returned value is
an exact integer and does not enter a proof as an approximation.

By default, checking reports trust labels and continues under the existing execution
model. `--certified` rejects theorem claims that do not meet the certified definition.
It does not sandbox a program and does not certify assertions or external premises.

## Consequences

- Users can distinguish a replayed certificate from a result obtained by running code,
  and can identify external dependencies and premises.
- Optional packages can improve search without entering Totum's checker or becoming
  proof steps. Totum must verify their candidate with its own exact check.
- A certified result remains conditional on the Python runtime, Totum implementation,
  certificate checker, and any stated assumptions. This is less than a proof assistant
  kernel guarantee.
- The allowlist and proof syntax are part of the documented interface. Changes to them
  must update the command and language limits pages along with this decision.
