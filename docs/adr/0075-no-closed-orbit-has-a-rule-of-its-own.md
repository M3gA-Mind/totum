# 75. No closed orbit has a rule of its own

- **Status:** Proposed
- **Date:** 2026-12-19

## Context

An issue asked for the theorem of Bendixson and Dulac, so that a formal goal can say that two species cannot settle
into a rhythm of fixed size. Totum could say that something lasts, or happens, or settles, but not that no path of a
motion closes. Saying "there is no X" was missing.

A first try, a library law that took a count of closed orbits and returned `count == 0` after the divergence was
checked, proved the divergence and trusted the rest. That fits one use, in a program, and nothing in the second checker
said what it rested on. Two earlier library programs were rejected for the same fault: their theorems were checked
for none of what their words said.

## Decision

**One word, `no_closed_orbit(rates, weight=1, where=[...])`,** for rates of two unknowns, and **one rule of that name
in `certificates.py`**. It does not write a `lasts`, as nothing in `lasts` holds Green's theorem. The statement keeps the
rates, the weight, the region, and the claim that the divergence has one sign. The checker works the divergence out
again, and reads the one proof of the claim, as `_check_lasts` reads the change of a formula.

**The region is a set of half-planes.** A closed curve bounds a patch inside a convex region, so no hole needs to be
argued. A ring is refused, not guessed at. A claim about the places is not allowed among what is given, so that no
region is hidden there.

**The weight need not be above zero.** The flux of any multiple of the field across a path that goes along it is zero.

## What was decided against

- A law with a count of closed orbits: it plugs numbers into `count == 0` and leaves the claim to its docstring.
- A rule about patches that follow the motion: a loop is many small patches, and that is the argument in words that
  `hamiltonian_motion` states without a proof here. Green's theorem is a smaller thing to trust, and one that is named.
- Regions of any shape, such as discs or ranges with `x**2`: it needs a proof that the region has no hole, which
  nothing here has.

## Consequences

A theorem that uses it rests on Green's theorem for a convex region, and says so in the page and in the checker. Any
planar system with a known divergence, as `bendixson_dulac` shows for prey and predators and for a spring with
drag, can use it. It does not find a weight: the author gives one. Rates that are not smooth, a floor or an
integral, are refused.
