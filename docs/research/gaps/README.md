# Gaps in Totum

This page records the capability audit made for [issue 321](https://github.com/tinyhumansai/totum/issues/321)
on 2026-12-19. It describes the repository at the audit point, `main` commit `7c9c5039`.

## Current size

The library contains 215 programs, 418 laws, 2,235 theorems, 143 reductions, and 764 measured
values. Of 418 laws, 217 have no computed range. Of 215 programs, 113 contain no measured value.
The library checker takes about 328 seconds, which is the unsplittable CI floor.

## What can be proved

The prover handles polynomial and rational inequalities, facts combined by products, cases at an
`if`, induction, repeated steps, one-variable integrals, exponentials and logarithms of unknowns,
waves, Taylor bounds, invariants, events, Gronwall bounds, first hits, settling, box reachability,
motion enclosures, periodic returns, and composed methods.

The independent certificate checker uses only the Python standard library and performs no search.
Its rule set is narrower than all the operations performed while checking a Totum program. Python
execution, laws, measured values, and unfinished steps can still be part of a claim's basis.

## What is missing

The prover lacks general rules for roots that exist, existence claims and refutations, stability,
linear algebra, linear programming, finite-state systems, Markov chains, symbolic-length sums,
partial derivatives, PDEs, geometry, and special functions. The language lacks tables, structured
sources, offset and logarithmic units, and general reaction-network values. Dedicated library
layers for life science, Earth science, and statistics are also absent.

These counts describe the audited revision and will change as issues close. The [capability page](../../specs/capabilities.md)
provides the shorter list of language names. The [world map](../../specs/world.md) lists library
programs and their current status.
