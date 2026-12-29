---
description: The foundations layer of the world map: what each program claims, where it holds, and what lies deeper.
---
# The world: foundations

This page is part of [the world](../world.md), which says [how to read it](../world.md#how-to-read-it). The programs are in [`src/lib/foundations/`](../../../src/lib/foundations).

## Foundations

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `constants` | the exact SI constants, the gas and Faraday constants, gravity, CODATA reference values, the nominal solar temperature, the parsec and arcsecond, and Earth's distinct radii, WGS 84 spin and flattening, sidereal day, and axial inertia | how the constants fix one another | always | `sources` | defined |
| `sources` | registered publications and editions used for measurements, including CODATA, Planck, AME, and NUBASE | one stable citation for each referenced edition | sources are registered when the library is checked | - | defined |
| `counting` | numbers of things | 0 and 1 are numbers, and `False` and `True` are not, though Python takes them for such | always; how large a number may be is for each program to say | - | defined |
| `crystals` | a rotation in the basis of a two- or three-dimensional periodic lattice, with its Gram matrix and a proposed order | the exact rotation has order 1, 2, 3, 4, or 6 | an integer transform of determinant one preserving a matching positive definite rational Gram matrix, with a positive integer proposed order | - | defined |
| `probability` | outcomes and their chances | chances add to 1; independent chances multiply; mean and spread; the union bound; the first-moment bound P(N >= 1) <= E[N] | always; the two bounds take chances between 0 and 1, and a count never negative | - | defined |
| `statistics` | exact observations, finite hypotheses, and event counts | least-squares lines checked by their normal equations, proved for named aggregate moments with positive count and determinant; finite Bayesian updates; exact one- and two-sided binomial tests; binomial and Poisson tail chances | exact finite data and stated sampling models; Poisson answers carry the error bound of `exp` | `probability` | defined |
| `errors` | readings, each off by a scatter of its own and an offset that all share | independent errors add as squares; repeating shrinks the scatter and not the offset; errors pass through a formula by its slope, refused where the slope bends over the spread; the best mean; readings that disagree | the spreads are known, and say how errors are spread, not how far off one can be | `probability`, `sources` | defined |
| `calculus` | functions as series around a point | slopes and areas of any formula, with guaranteed bounds | smooth functions | - | defined |
| `columns` | many numbers at once, one for each place, with the steps that led to them | any formula of them, and how fast its result changes with each number that went in | rounded to 2^-160, with no bound kept, so for searches and estimates | `calculus` | defined |
| `simulation` | events picked by dice, and motion in small steps | repeatable integer dice; paths that follow any rule of change; means and how far luck moves them | estimates without a bound, so enough events and small enough steps | `counting`, `oscillations` | defined |
| `matrices` | square tables of amplitudes | observables, unitary changes, eigenstates, and energy levels including a certified Rayleigh–Ritz bound; a whole that remembers the order of its parts | a finite number of states | - | defined |
| `tensors` | tables of numbers with any number of indices | sums of products over shared indices, however they are grouped | entries stay below 2^7, and are rounded to 2^-56 | `matrices` | defined |
| `variation` | a state as a mixture of chosen functions | every state has at least the lowest energy (Ritz); a search for the lowest one, whose result is computed again with bounds, from every digit that was found | the functions are not too much alike | `matrices` | defined |
| `random_matrices` | the levels of a large random matrix, or of a chaotic or an integrable quantum system | the ratio of neighbouring level gaps: 1/(1 + r)^2 for Poisson levels and the Wigner-like surmise of three levels for the orthogonal, unitary and symplectic ensembles; its symmetry under r to 1/r, level repulsion, and the mean of min(r, 1/r), 2 ln 2 - 1 against 4 - 2 sqrt 3 | exact for three levels, within about 1% of large matrices; levels in the bulk of one symmetry class | `calculus` | defined |
| `spacetime` | events, frames, and intervals | axial Lorentz boosts; the interval is the same in every frame; time dilation, length contraction, and adding speeds | gravity is negligible | `curved_spacetime` | defined |
