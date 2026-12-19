# 81. State core laws and check what follows

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

A library law tests a concrete case. The library can also prove claims about unknowns, but
it has no record connecting those proofs to the laws they establish. For example,
`heat_and_pressure` proves the ideal gas relation from a Helmholtz energy, while
`gases.ideal_gas` states that relation separately. A change to either statement can leave
the other one behind.

The [world map](../specs/world.md) describes the range and deeper theory of each program.
[ADR 8](0008-say-what-a-result-rests-on.md) describes the evidence behind a result, and
[ADR 9](0009-never-switch-a-range-off.md) makes ranges enforceable. A derivation should make
both its evidence and its range visible.

## Decision

- A **core law** is a premise about nature. The declaration names its source and gives its range.
- A **derived law** has a proof attached to its declaration. The declaration names the laws used
  and gives its own range. Each dependency is a law application with a definite correspondence
  between its arguments and the arguments of the derived law. An application may refer to an
  earlier derived law, which in turn identifies the premises it uses. Dependencies must be acyclic.
- An **empirical law** is fitted to observations. The declaration cites the fitted data and gives
  the conditions covered by the fit. Evidence from the fit and evidence from independent checks
  are reported separately.

Standing describes the role of a law. Evidence describes what a particular result rests on.
A checked derivation can be certified as an implication while its physical conclusion still
rests on core or empirical premises. A fit keeps its evidence and conditions when a later
derivation uses it.

A symbolic law application supplies the proposition and the range for its arguments. An ordinary
call must establish the range in its context before returning the proposition. A derivation
declares its dependencies, for example with `from_=[core]` on the law. The checker works over
symbolic arguments of the declared types and units. With the derived range as a given, it first
proves that every dependency's range applies to the corresponding arguments. It then proves the
derived proposition under the applicable dependency propositions. Both obligations cover every case
in the derived range. A sampled bool is insufficient as evidence for either symbolic obligation.

A definition may be expanded in the formula. An approximation may be used when the proof has an
explicit error bound and the derived range includes the conditions needed for it. List those
conditions and bounds in the law's range documentation. A reduction checked only against
examples supplies evidence about those examples. An all-cases bound can enter the derivation
when that bound itself has a checkable proof under the required conditions.

The proof file records the standing, the dependency identities and argument correspondences,
and the actual propositions, ranges, and proofs. The independent checker verifies both
obligations from those encoded formulas with standard-library code. It checks that the proof
uses the dependency propositions for the stated argument bindings and concludes exactly the
declared proposition. Names and docstrings identify declarations for readers. The truth of
the core and empirical premises still comes from their stated sources.

The law's docstring describes the result. The world map adds a marker for programs with
classified laws and links to the details. The site uses the recorded dependencies to show why a
law follows, including its premises and source links. The ranges page records each computable
range and each certified approximation used by a derivation. The coverage audit counts a law
once regardless of how many other laws use it.

## What was decided against

- Prose links leave the argument correspondence and proof obligations unchecked.
- A separate registry duplicates declarations and can disagree with the program.
- A derivation inside a docstring cannot be checked when its formula or range changes.
- A free-standing theorem can explore a relationship, but the declaration is where the checked
  derivation belongs. That ties the theorem's goal to the proposition exposed to callers.

## Consequences

Issue [#349](https://github.com/tinyhumansai/totum/issues/349) implements the language and
proof-file support. The standing remains visible in the program once a law is migrated.
Migrating a law preserves its concrete callers and its underlying range.
