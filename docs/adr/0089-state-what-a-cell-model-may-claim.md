# 89. State what a cell model may claim

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

[ADR 51](0051-describe-the-chemistry-of-life.md) left out flux balance analysis (FBA)
because it needs a linear programming solver and because its optimum depends on a chosen
objective. Totum already has an exact rational simplex with Bland's rule in
[`solve_nonnegative`](../../src/totum/prover/polynomials.py). It can look for witnesses without
adding a runtime dependency. As its docstring says, “Nobody has to trust it: whoever asks
can add up the columns.” An infeasibility witness can also be checked by exact arithmetic
with no search. The independent checker checks the contradiction in the supplied witness.
[Linear programming certificates](../../src/totum/certificates.py).

The reporter measured sparse stoichiometry-shaped systems on one machine:

> 72 metabolites × 95 reactions — about the size of a textbook *E. coli*
> core model — solves exactly in 0.028 s; 150 × 200 takes 3.1 s; 300 × 400 takes 255 s; and 600 × 800
> did not finish in 30 minutes.

These are timings for the reporter's systems. They support planning at core scale and
give no performance guarantee for another matrix. Genome-scale solving is outside this
plan. [Issue 328](https://github.com/tinyhumansai/totum/issues/328).

[The review of constraint-based metabolism](../research/biology/README.md#constraint-based-metabolism-what-flux-balance-can-and-cannot-conclude)
distinguishes outcomes the constraints rule out from optima that depend on a modeller's
choice. It gives no basis for inferring concentrations, time courses, or regulation from
such optima. The [biochemistry proposal](../research/biology/biochemistry-layer.md#what-this-deliberately-does-not-do)
already identified the infeasibility half of FBA as a possible theorem.

## Objective-free rule

A theorem about what a cell network forces may rest only on its stoichiometric matrix
(the amounts each reaction uses and makes), its medium (what can cross the network's
boundary), and its flux bounds (the allowed rates of the reactions), under the stated steady-state
assumption. It may prove that a stated flux pattern is impossible or that a ceiling
holds for every feasible flux. The claim names the conditions under which the conclusion holds.
A failed search alone gives no proof of infeasibility.

If a cell-model result needs a chosen objective, report it as `computed` and name the
objective in the claim. An FBA optimum gives no law of cell behaviour. The generic
mathematical claim that a stated linear program attains its optimum can still have a
replayable certificate under [ADR 76](0076-say-what-a-claim-rests-on.md). That certificate
checks the optimum for the supplied objective. Evidence that a cell follows that objective
would have to come from outside the calculation.

## Decision

The Cells layer includes constrained models of core metabolism, growth models under stated
conditions, and hypothetical cell populations under stated equations.
[Planned cell programs](../specs/world/gaps.md#planned-cell-programs).

A reaction network and, where needed, a set of genes suffice for the planned
work. Associations between proteins and reactions enter as cited evidence.
We follow the [research recommendation](../research/biology/README.md#what-totum-should-take)
to avoid new `genome` and `organism` types. Whether an organism is itself a level of
theory stays [open](../research/biology/README.md#open-questions).

[ADR 51](0051-describe-the-chemistry-of-life.md) governs personal data. Totum reads a genome
on the user's machine and keeps it there. A genotype stays out of proof files, records
of guesses, and error messages. An error may name the variant's rsid. The library makes
no diagnosis or disease risk score. A listed variant is in scope only for its supported
molecular effect.

### Network boundaries

The language supplies `exchange` and `medium` so construction can check which columns cross
the boundary, whether their units agree, and whether the internal reactions balance. A named
medium is an input to a model and can be named in a theorem. Specific medium recipes and the
sources of their bounds belong in library programs. Putting individual recipes in the language
would tie its checks to particular experimental conditions.

The matrix follows the [BiGG convention](https://bigg.ucsd.edu/models/iML1515/reactions/EX_glc__D_e).
An exchange is written as removal of one unit of a species, so negative flux adds it to the
network. See the [network reference](../specs/networks.md#a-network-with-a-boundary) for the
required composition and units.

## What was decided against

- **Whole-cell simulation.** The [review of whole-cell models](../research/biology/README.md#whole-cell-models-the-honest-ones)
  found models that help investigators find missing processes or suspect constants.
  In its growth-rate example, assigning every viable strain the wild-type rate matched
  more measured rates than the simulation did. A whole-cell simulator needs evidence for
  its predictions and a range that says where they hold.
- **Predicting a patient's course.** A molecular effect or a result about a hypothetical
  cell population gives no prognosis, prediction of treatment response, or clinical advice.
  A patient-level prediction would require independent clinical evidence for that use.
