# 87. Use certified box roots in proofs

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

A Krawczyk certificate identifies a unique solution of a fixed polynomial system in a rational
box. The returned bounds enclose it, but a free unknown with those bounds can take other values.
Treating the equations as facts of that free unknown would let a theorem substitute any other
value and claim it is a solution.

## Decision

Give each root coordinate a fixed atom. Its identity in a proof is the ordered equations, the
box, and the coordinate index. The preconditioner proves that this definition has a value.
Two successful preconditioners for the same equations and box identify the same root.

Store the witness on the first coordinate in each statement. Other coordinates refer to it.
The checker replays the strict inclusion test before accepting the atoms, then reconstructs
the strict bounds and zero equalities from that checked system. The checker matches a cited
coordinate by its full identity. A display name or an interval alone is insufficient.

The public certificate is a dictionary for callers to inspect and recheck. The proof writer
keeps a snapshot of the witness so later changes to that dictionary cannot change a formula.

## Alternatives

Using midpoint values would discard exact equations for irrational roots. Adding bounds and
equations to the input variables would change the meaning of formulas that already mention them.
The fixed atoms give a separate symbolic value for each coordinate.

The parameterized scalar statement in [ADR 80](0080-one-root-between-two-ends.md) binds its
root inside an existential claim. Reusing those roots would require tracking the parameters
and the conditions under which each such root exists. Fixed rational systems have a checked
value without premises, so this decision applies to those systems.

## Sources

- [Krawczyk, Newton-Algorithmen zur Bestimmung von Nullstellen mit Fehlerschranken](https://doi.org/10.1007/BF02234767)
- [Moore, Kearfott and Cloud, Introduction to Interval Analysis, chapter 8](https://epubs.siam.org/doi/10.1137/1.9780898717716.ch8)
- [Rump, Verification methods, section 13](https://www.tuhh.de/ti3/rump/intlab/ActaNumerica2010.pdf#page=91)
