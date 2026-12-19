# Conclusions: what the literature tells Totum to do

- **Status:** Draft. Stages marked done are implemented. Nothing here overrides an ADR.
- **Date:** 2026-12-10

Nine reviews, about ten thousand lines, roughly three hundred sources. This page is what
they agree on, what they disagree on, and the order in which the work should be done. Each
claim links to the page that carries the evidence.

## The six things the literature agrees on

**1. The reproducibility problem is real, and it is measurable.** Cronin's "data cemetery"
is rhetoric, but the numbers behind it are not. Of 455 curated ODE models in BioModels, 51%
reproduced directly from their paper and 37% could not be rescued at all, with missing
parameters and initial conditions the leading causes, and 70% of contacted authors never
replying ([biology](biology/README.md)). In synthesis, the open XDL code has been frozen at
tag 2.1.0 since May 2023, with newer features "available to collaborators upon request", and
independent replication amounts to one co-authoring lab and one other group
([synthesis](synthesis/README.md)). This is Totum's reason to exist, and the three leading
causes of irreproducibility are all *type errors* in a language where every quantity must
exist, carry a unit, and cite its source.

**2. Every claim of universality in this field is weaker than it sounds.** XDL's Turing
completeness was demonstrated with an eight-vial tape of coloured water; it is a fact about
control flow, not chemistry ([synthesis](synthesis/README.md)). Reaction networks are
Turing-universal only if a small error probability is allowed; error-free computation gets
you semilinear functions, and rate-independent computation only piecewise-linear ones
([reaction-networks](reaction-networks/README.md)). SELFIES' "100% robust" decoding works by
silently rewriting the molecule ([molecules](molecules/README.md)). The lesson is not that
these projects are dishonest. It is that *the interesting guarantees come from restricting a
language, never from making it more powerful.*

**3. "Turing complete, therefore formally verifiable" is backwards.** Rice's theorem says a
checker cannot decide non-trivial semantic properties for every program in a
Turing-complete language. The claim as stated in the interview is wrong, and three separate
reviews reached that conclusion independently
([synthesis](synthesis/README.md), [formal-science](formal-science/README.md),
[narrative.md](narrative.md)). What buys checkability is a restricted fragment: a finite
tree with bounded loops, where both arms of a branch can be checked.

**4. Exactness is affordable — but not the way Totum currently does it.** The successful
compilers in computational chemistry all generate code from exact algebra: the Tensor
Contraction Engine, SeQuant with its `rational(1, 2)` coefficients, Libxc writing every
functional in Maple ([quantum-chemistry](quantum-chemistry/README.md)). So the exact-first
instinct is vindicated. The cost is in the representation: 57% of Totum's profiled self
time is in `fractions` and `units._round`, with `math.gcd` called 6,751,781 times in one run
of the library, while 51% of inexact values are already dyadic and so pay those gcds for
nothing ([compilation](compilation/README.md)).

**5. Delegate and certify; never trust an engine.** DFTK solves in floating point and then
re-checks the residual in interval arithmetic
([quantum-chemistry](quantum-chemistry/README.md)). Nuskell checks each compiled DNA design
against its specification instead of trusting the compiler
([reaction-networks](reaction-networks/README.md)). Giallar verified 44 of 56 Qiskit passes
and found three bugs ([quantum-computing](quantum-computing/README.md)). This is exactly the
project's existing rule, "do not trust the solver", and it generalises: a fast float backend
may *propose* an answer, which an exact check then confirms. Nothing unconfirmed may reach a
theorem.

**6. Canonical forms are a trap; checkable witnesses are not.** The two leading molecular
identity systems are still buggy after decades. RDKit keeps an open "mega issue" of canonical
SMILES that oscillate between passes, and InChI fails on one PubChem compound for 793 of 1000
random atom orderings ([molecules](molecules/README.md)). Totum should not try to win that
race. Graph isomorphism that returns an atom mapping anyone can re-verify is a better answer
than a canonical string you have to trust.

## What appears to be genuinely new

Totum's distinctive idea is `@law(when=...)`: a law that knows its own range. The physics
review went looking for prior art and found the parts, but not the whole.

The parts are old. Falkenhainer and Forbus gave model fragments "operating conditions" in
1991, including laminar flow only below Reynolds 2300. Modelica's `assert` exists expressly
"to avoid evaluating a model outside its limits of validity". Geant4 joins physics models by
energy range ([physics/validity-and-error.md](physics/validity-and-error.md)).

What was found nowhere is the combination of three things: a range attached to each law,
*decided by numbers that carry guaranteed error bounds*, and each approximate law required to
agree with a named deeper law inside that range. That combination is what
[`docs/specs/world.md`](../specs/world.md) already encodes. The search was broad but not
exhaustive, so this is a claim to defend, not a trophy.

It also comes with a warning from the same literature: **ranges drift away from the code they
describe.** Modelica's gas library claimed validity over 200–6000 K while one viscosity fit
went negative above about 1560 K. Both CoolProp and Cantera offer ways to downgrade range
checks to warnings or switch them off ([physics](physics/README.md)). Two consequences for
Totum: test the map's "Holds when" column against the actual `when=` docstrings so they
cannot diverge, and **never add a switch that disables a range check.**

## Where the reviews disagree

- **How much a proof kernel buys.** [formal-science](formal-science/proof-paths.md) says do
  not build one, and export goals to Lean 4 instead. [reaction-networks](reaction-networks/README.md)
  says structural checks — conservation invariants, deficiency theory — already give theorems
  true of *every* initial state and every rate constant, from one finite exact computation, no
  kernel involved. Both are right, and together they contradict `ROADMAP.md`, which lists
  "proving statements for all reactions" as out of scope pending a proof kernel. A useful
  class of universally quantified theorems is reachable now.
- **Whether bounds should always be two-sided.** ADR 0004 assumes a symmetric bound.
  [quantum-chemistry](quantum-chemistry/error-bounds.md) wants three separate error terms, one
  of which is a benchmarked statistic rather than a bound, and some rigorous results in
  electronic structure are one-sided. That does not fit the current model.
- **Whether exactness survives contact with biology.** [biology](biology/README.md) finds
  `kcat` known for about 9% of *E. coli*'s enzyme–reaction pairs, with guesses erring by more
  than tenfold on average. Exact arithmetic over numbers nobody has measured is false
  precision.

## Discovery: what the competitors teach

A later review looked at [programs that discover things](competitors/README.md). It is not one of the nine
above, and it changes no stage below. It adds an aim: Totum should find things, with creativity first and
scale second, and leave speed to others.

- **Proposing is cheap, and judging is scarce.** Several of the best known claims of discovery by software turned
  out to be wrong or not new. The ones that held had a compact language, an exact judge, and a list of what was
  known. Totum has the judge, and much of the language.
- **The first step is a record** in which each candidate holds, is rejected for a reason that can be checked
  again, or is undecided. It never says "new". It [is built](../specs/records.md), and
  [a first search](flat-molecules/README.md) with it led to six laws. An AI wrote proofs of them, which no
  mathematician has checked. Five related claims are still open.
- **Then two searches:** [conjectures about molecules as graphs](competitors/directions.md#2-conjectures-about-molecules-as-graphs),
  which can end in a proof, and [invented forces](competitors/directions.md#1-invent-forces-and-rules) in a world,
  which have the best chance of something unknown. The second [was done once](invented-forces/README.md) for two bodies. It
  led to an old open problem of mathematics, and to a force with three rhythms that broke our own guesses.
- **The limit:** a search inside our own simulations finds consequences of known laws, and not new laws.

## The honest limits, which belong in the map

Three reviews independently concluded that parts of the owner's goal are not computable
today, and the map should say so rather than leaving the impression that effort would close
the gap. For [`docs/specs/world.md`](../specs/world.md):

- **Sequence to phenotype.** 53.4% of roughly 4 million ClinVar variants are classified as of
  uncertain significance, and only about 2% of possible missense variants have been
  interpreted at all ([biology](biology/README.md)). "Reverse engineer a disease" is not one
  computation; it is a research programme.
- **Whole-cell prediction.** The *M. genitalium* model matched 84% of 86 viable knockout
  growth rates against a 94% null baseline ([biology](biology/README.md)). These models are
  hypothesis generators, and the review says so plainly.
- **Rates are mostly unmeasured**, which bounds every kinetic model regardless of language.
- **Quantum chemistry's accuracy spans seven orders of magnitude in cost**, from 0.7 kcal/mol
  for a double hybrid to 27 kcal/mol for a general force field on one benchmark
  ([quantum-chemistry/methods-and-accuracy.md](quantum-chemistry/methods-and-accuracy.md)).
  A language must make the reader say which they are buying.

## What to do, in order

Each stage is useful alone, and earlier stages do not depend on later ones. Costs are rough.

### Stage 0 — Fix the soundness hole (hours)

*Done: see [ADR 0006](../adr/0006-keep-division-exact.md). The text below describes the bug as
it was found.*

The checker rejects float *literals*, but `int / int` still produces a float at runtime.
`assert 1 / 10 + 2 / 10 > 3 / 10` passes though it is false of rationals, and
`assert mass(water) == 18015 / 1000` is reported false though it is true
([formal-science/error-bounds-audit.md](formal-science/error-bounds-audit.md); reproduced
independently). Nothing in `src/lib/` or `examples/` uses the pattern, so no published result
is affected. Reject floats wherever a number enters the language, not only at parse time.
This is a bug fix and ships with a regression test written first.

### Stage 1 — Say what a result actually means (days)

*Implemented items are marked below. The remaining items are still open.*

*The first two items are done: see
[ADR 0008](../adr/0008-say-what-a-result-rests-on.md).*

- **Weaken ADR 0004's three-sigma claim.** *Done: ADR 0004 states the assumption behind measured bounds.* Treating three standard uncertainties as a
  guaranteed bound is an assumption, not a guarantee. Before CODATA stretched the
  uncertainties on *G* by a factor of 3.9, one measurement sat 7.7 of its own standard
  uncertainties from the consensus ([formal-science/error-bounds-audit.md](formal-science/error-bounds-audit.md)).
  The ADR's wording is stronger than the evidence. A new ADR should state the assumption as an
  assumption and say what follows if it fails.
- **Label theorems by what they rest on**: *Done: ADR 0008 added evidence tracking.* exact, measured, or passing only through `agrees`.
  The library calls `agrees` 131 times, and `agrees` gets *easier* to pass as error grows — so
  a widening bound silently weakens a check rather than failing it.
- **Test the ranges against the map**, so "Holds when" and `when=` cannot drift.
  *Done: see [ADR 0009](../adr/0009-never-switch-a-range-off.md).*
- **Add quantity kinds**, so `Hz` and `Bq` — currently defined identically — are not
  interchangeable, following the C++ units proposal's distinction
  ([physics/units-and-dimensions.md](physics/units-and-dimensions.md)).

### Stage 2 — Make it fast without giving up exactness (1–2 weeks)

*Implemented items are marked below. The remaining items are still open.*

*Dyadic midpoints and the shared check cache are described in
[ADR 0007](../adr/0007-hold-inexact-numbers-as-balls.md). The exact size limit is described in
[ADR 0089](../adr/0089-refuse-oversized-exact-results.md).*

The cost is the representation, not Python and not exactness. In measured order of value
([compilation/measurements.md](compilation/measurements.md), [compilation/caching-plan.md](compilation/caching-plan.md)):

- **Dyadic midpoints.** *Done: ADR 0007 introduced bounded balls with dyadic midpoints.* This is Arb's design: its ball midpoint is a binary float, which is
  why a ball multiply costs about the same as an MPFR float multiply. A prototype measured
  294 ns against 12,725 ns for the current `Fraction` path. Needs a note on ADR 0004, since
  `Quantity.value` becomes derived.
- **Share one check cache.** *Done: the command and `use` share results through `check_once` in `library.py`.* `check_file` currently runs 89 times for 58 files because the CLI
  and `use` do not share a cache — about 19% of a cold run.
- **Bound or reject oversized exact intermediates.** *Done for checked scalar division and powers,
  exact quantities, and their unit conversions.* One historical `exp` intermediate was measured
  at 1,660,949 bits. `exp` now retains its binary exponent separately.
- **Better diagnostics**: a range rather than a line, an error code, related locations, and
  `--output json` for agents.

Two cautions from the same review. Hash consing is a trap: Filliâtre and Conchon's own
benchmark went from 91.5 s to 195 s without memoisation. And a cache must key on content
*plus* toolchain and must cache verdicts rather than values, because ADR 0002 lets a program
alter the checker — Unison's never-invalidated cache is sound only because its types forbid
I/O. Keep the float ban.

### Stage 3 — Molecules as structures (weeks; the big one)

*Done, except for geometry: see [ADR 0011](../adr/0011-draw-molecules-with-bonds.md). Equality
goes further than proposed, and also ignores where a drawing puts its charges. The text below
describes the language as it was.*

Today a species is an ordered atom list, so `H * 2 + O` and `O + H * 2` differ while
`H * 2 + O * 2` is ambiguous between peroxide and a mixture. The proposal is a graph with
bonds, charge, stereo parity and optional geometry, with equality by isomorphism returning a
re-verifiable atom mapping; two Kekulé forms equal by exact graph test, so no aromaticity
model is needed; stereo stored as SMILES-style parity rather than CIP labels; and comparing a
formula with a graph an error rather than letting equality become non-transitive
([molecules/design-proposal.md](molecules/design-proposal.md)).

This is the stage with the most consequences. It supersedes part of ADR 0005: reading SMILES
needs text, which that ADR rejected. It breaks the documented `assert water == H * 2 + O`.
And generating standard InChI in pure Python is not realistic — that is about 8.4 MB of C —
so InChI should be read, not written. Several later stages need geometry, which only arrives
here.

### Stage 4 — Reaction networks with rates and real theorems (weeks)

Give `network` three separate semantics — rate-free as today, stochastic, deterministic — and
add structural checks before rates: conservation invariants, deficiency, the noncompetitive
test, coverability ([reaction-networks/simulation-and-verification.md](reaction-networks/simulation-and-verification.md)).
These yield theorems about every initial state from one exact finite check. Kappa-style rules
need bonds, so this follows Stage 3. Note the cautionary tale: a 2026 Lean formalisation of
chemical reaction network theory found, in its own audit, definitions that did not match the
published mathematics — a kernel-checked proof can still state the wrong thing.

### Stage 5 — Export targets, never dependencies (weeks, incremental)

XDL, Opentrons, PyLabRobot, the Open Reaction Database, QCSchema and OpenQASM 3 should all be
things Totum *prints*, with engine adapters living outside the core package and every
returned result certified on the way back
([synthesis/static-checks.md](synthesis/static-checks.md),
[quantum-chemistry/error-bounds.md](quantum-chemistry/error-bounds.md),
[quantum-computing](quantum-computing/README.md)). Before any synthesis runs, a compiler can
check amounts, mass balance, vessel capacity, device ranges and transfer paths — and the
review found capacity checking weak or absent in every existing system, with floats
throughout. Restrict OpenQASM export to exact-angle circuits.

An exact cyclotomic number type would let the interferometer and Tsirelson theorems state
equalities instead of `agrees`, since Clifford+T unitaries are exactly those with entries in
Z[1/√2, i]. One catch the review found: spin states use half angles, so the spin program
needs sixteenth roots of unity, not eighth
([quantum-computing/simulation-and-exactness.md](quantum-computing/simulation-and-exactness.md)).

### Stage 6 — One honest step into biology (weeks)

Not a genome type, and not organisms. A `src/lib/biochemistry/` layer of four rows —
`metabolites`, `pathways`, `bioenergetics`, `enzymes` — built on the existing `kinetics` and
`thermodynamics`, with sourced test values, and flux balance used only as an infeasibility
theorem, which is the direction that is actually sound
([biology/biochemistry-layer.md](biology/biochemistry-layer.md)). `measured` should be
extended to require organism, temperature and pH. This conflicts with ADR 0003, which keeps
biology out, so it needs a new ADR that says what changed and where the new boundary is.

### In parallel — Checkable outside Python (optional CI job)

Export closed theorems as Lean 4 goals and check them in an optional CI job. Mathlib already
has the needed pieces, confirmed by name: `dyadic_interval` with interval `exp`, `log` and
`sqrt`, `Real.exp_bound`, `Real.sum_range_sub_log_div_le` bounding the same series Totum's
`log` uses, and `CHSH_inequality_of_comm`
([formal-science/proof-paths.md](formal-science/proof-paths.md)). **Do not build a proof
kernel of our own.** Note that PhysLean is now Physlib under `leanprover-community`, and that
LeanLJ proves results about real numbers while running on `Float`, linked by a type class
nothing checks — a mistake worth not repeating.

## Decisions this needs from a human

Seven ADRs are implied. They are listed here so the choices are explicit rather than
accumulating silently:

| # | Decision | Affects |
| --- | --- | --- |
| 1 | Three standard uncertainties is an assumption, not a bound | amends ADR 0004 |
| 2 | Dyadic midpoints; `Quantity.value` becomes derived | amends ADR 0004 |
| 3 | Molecules as graphs; text accepted for import | supersedes part of ADR 0005 |
| 4 | Export targets and engine adapters, with results certified | new; no-dependency rule |
| 5 | An optional accelerator is not a runtime dependency | new; no-dependency rule |
| 6 | A biochemistry layer | amends ADR 0003 |
| 7 | Lean export as an optional check | new |

The one with the widest blast radius is 3. The one most worth doing first is none of them:
it is Stage 0, which is a bug.

## What this research does not settle

- Whether the `@law(when=...)` combination is really novel. The search was broad, not
  exhaustive.
- Whether worst-case bound widening makes long calculations unusable in practice. The
  audit found no unsound results in 3000 random arguments checked against 1200-bit mpmath,
  but soundness is not the same as usefulness.
- Where exactness should stop. Nobody has measured enzyme rate constants to the precision
  exact arithmetic implies, and no review resolved what a language should do about that.
- Whether molecules-to-organisms is one language. The biology review says it is several, and
  SBML's own package list — `fbc`, `qual`, `multi`, `spatial` — is the field admitting the
  same thing.
