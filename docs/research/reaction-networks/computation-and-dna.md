# Computation with reactions, and its realisation in DNA

This file backs the summary in [the README](README.md). It covers what chemical reaction
networks can compute, how they are compiled to DNA and what happened in the lab, the older use
of chemistry as a metaphor for computing, and, briefly, algorithmic self-assembly.

## Three readings of one network

A CRN is a finite set of species and reactions such as `A + B → 2C`. It can be read three ways:

| Reading | State | Step | Used by |
| --- | --- | --- | --- |
| Rate-free (Petri net) | whole counts | any applicable reaction fires | reachability, population protocols, Totum's `simulate` |
| Stochastic (CTMC) | whole counts | reaction `j` fires at rate `k_j` times a count product | Gillespie's SSA, PRISM |
| Deterministic (mass action) | real concentrations | polynomial ODE | Catalyst, CRN++, most of systems biology |

Kurtz proved that, as volume grows with counts scaled by it, the stochastic process converges to
the ODE on bounded time intervals ([Kurtz 1972](https://doi.org/10.1063/1.1678692), not opened;
the statement is as formalised by [Ripple](https://arxiv.org/abs/2607.13531)). Ripple's
authors note that this says nothing about time going to infinity, and their Lean development
keeps the missing uniform-in-N hypothesis explicit rather than assume it.

The point for a language: theorems differ by reading. "Species X is never produced" in the
rate-free reading implies it in the other two. "The output converges to 12" in the ODE reading
says nothing about a finite population.

## Computational power

### Stochastic CRNs: universal, but only with error

Soloveichik, Cook, Winfree and Bruck
([2008](https://doi.org/10.1007/s11047-008-9067-y);
[preprint](https://www.dna.caltech.edu/Papers/sCRN_computation_2008.pdf)) showed that a fixed,
finite stochastic CRN can simulate any Turing machine "with an arbitrarily low error
probability". The error is set "by the initial molecular count of an 'accuracy' species", not by
rates or volume, and every reaction is bimolecular with one shared rate constant. Their Theorem 2
gives a polynomial slowdown (about sixth order) for bounded computation, and Theorem 3 a
twelfth-order slowdown for unbounded computation, in a model where volume grows with the
molecule count.

The other half of the result matters as much. Whether some state at or above a given one is
reachable is decidable (Karp and Miller), so error-free Turing-universal computation is
impossible: "the question of whether a stochastic chemical system can eventually reach a certain
state is always decidable, the question of whether this is likely to occur is uncomputable in
general". Reachability itself is decidable but Ackermann-complete
([Czerwiński and Orlikowski 2021](https://doi.org/10.1109/focs52979.2021.00120)).

### Deterministic function computation: semilinear sets

If a CRN must reach the right answer whatever order reactions fire in, it decides exactly the
semilinear predicates, as population protocols do
([Angluin, Aspnes and Eisenstat 2007](https://doi.org/10.1007/s00446-007-0040-2), not opened).
Chen, Doty and Soloveichik extended this to functions: `f : N^k → N^l` is computed this way "if
and only if its graph ... is a semilinear set", and every such function can be computed in
expected time polylogarithmic in the input ([arXiv:1204.4176](https://arxiv.org/abs/1204.4176)).
`X1 + X2 → Y` computes `min`; `X → 2Y` computes doubling; division by two or `max` need more
care. Semilinear means, informally, piecewise linear with periodic exceptions.

### Rate-independent computation over the reals

Chen, Doty, Reeves and Soloveichik asked which real functions a CRN computes "no matter the rate
at which reactions proceed" ([J. ACM 2023](https://doi.org/10.1145/3590776),
[arXiv](https://arxiv.org/abs/2107.13681)). The answer: exactly the continuous, piecewise
rational linear functions in dual-rail form (a value is the difference of two concentrations),
or positive-continuous ones in direct form. Their definition of reachability uses straight-line
segments and covers mass action, Michaelis–Menten and Hill kinetics as special cases.

Vasic, Chalk, Luchsinger, Khurshid and Soloveichik made this programmable
([PNAS 2022](https://doi.org/10.1073/pnas.2111552119)). A CRN is *noncompetitive* if "every
species which is decreased in a reaction is a reactant in only that reaction". That is a
syntactic check, and it implies that the output is reached under any reasonable rate law. They
translate ReLU neural networks into such CRNs; with binary weights, one bimolecular reaction is
one ReLU node. All results are simulations; no wet-lab test is reported in the excerpts I read.

### Real computation with mass action

Polynomial ODEs are Turing-complete over the reals, and mass-action CRNs with dual-rail
encoding inherit this. BIOCHAM implements the construction as a compiler: an elementary
function becomes a polynomial ODE, then a quadratic one, then a CRN, with quadratisation solved
by MAX-SAT because the optimal version is NP-hard
([Fages, Hemery and Soliman 2024](https://doi.org/10.1145/3712023.3712024)). Ripple formalised
the computable-real side in Lean and found that a published compilation step "can transiently
leave the unit interval", repaired with a saturating filter
([Chen, Huang et al. 2026](https://arxiv.org/abs/2607.13531)). Ripple was written mainly by AI
agents; its authors report this as a feature (reproducible workflow). I did not build it.

### What this means for Totum

- Rate-free theorems are the strongest and cheapest kind. Totum already has a rate-free
  semantics.
- A language that promises "the answer, whatever the rates" can only promise piecewise linear
  answers. It can check the noncompetitive condition syntactically.
- Anything needing rates is an approximation at some level, and needs an error statement.

## CRN++ in more detail

The [README](README.md#crn-imperative-programs-compiled-to-reactions) gives the idea. Details from
the [paper](https://arxiv.org/abs/1809.07430):

| Module | Reactions | Result at steady state |
| --- | --- | --- |
| `ld[A,B]` | `A → A + B`, `B → ∅` | `B := A` |
| `add[A,B,C]` | `A → A + C`, `B → B + C`, `C → ∅` | `C := A + B` |
| `sub[A,B,C]` | `A → A + C`, `B → B + H`, `C → ∅`, `C + H → ∅` | `C := max(A - B, 0)` |
| `mul[A,B,C]` | `A + B → A + B + C`, `C → ∅` | `C := A · B` |
| `div[A,B,C]` | `A → A + C`, `B + C → B` | `C := A / B` |
| `sqrt[A,B]` | `A → A + B`, `B + B → ∅` (rate 1/2) | `B := √A` |

- The `sub` module was found by an evolutionary search; "neither we nor Buisman et al. found the
  analytical solution". Its convergence is shown by simulation only.
- Modules may not read and write the same species in one step, and may not form cycles within a
  step. These are compile-time checks: the first static analysis a network language needs.
- Each step uses three clock species, six for `cmp`. Steps repeat because the clock oscillates,
  so every program is an infinite loop.
- The authors' list of error sources: asymptotic convergence, modules that cannot be fully
  switched off, and comparisons of nearly equal values. They planned runtime assertions for
  close subtractions.

Independent reimplementations exist, for example an F# interpreter and compiler with property
tests ([tjarker/molecular-programming](https://github.com/tjarker/molecular-programming), not
run). ChemComp's authors criticise CRN++ for not describing how its one-way reactions would be
realised in chemistry ([Agostini et al. 2025](https://doi.org/10.1145/3658617.3703315)).

## DNA as a universal substrate

Soloveichik, Seelig and Winfree showed that strand displacement cascades can be made to have
effectively unimolecular and bimolecular kinetics, so "arbitrary systems of chemical equations
can be compiled into real chemical systems"
([PNAS 2010](https://doi.org/10.1073/pnas.0909380107)). Correctness is proved by singular
perturbation in a limit of large buffer concentration. The paper already names the main threat:
leak reactions, with rate constants "up to a million times slower than the fastest desired
reactions", which matter for some target CRNs.

### What was built

| Work | What ran | Scale and time | Problems reported |
| --- | --- | --- | --- |
| [Adleman 1994](https://doi.org/10.1126/science.7973651) | Hamiltonian path on a 7-vertex graph | one instance; standard lab protocols | Scaling is exponential: a 70-node instance would need about 10^25 kg of DNA ([Rozen et al. 1996](https://www.cell.com/current-biology/fulltext/S0960-9822(02)00471-2)) |
| [Qian and Winfree 2011](https://doi.org/10.1126/science.1200520) | seesaw logic; 4-bit square root | 130 strands; delay grows linearly with layers | spurious binding expected to limit scale-up |
| [Qian, Winfree and Bruck 2011](http://www.nature.com/articles/nature10262) | 4-neuron Hopfield memory | 112 strands; 8 hours to answer | larger networks need lower concentrations, so are slower |
| [Chen et al. 2013](https://doi.org/10.1038/nnano.2013.189) | catalytic and autocatalytic modules built from plasmid-derived gates | rate laws confirmed for `A + B → C` | leak below 2% but "exponentially amplified" by autocatalysis |
| [Srinivas et al. 2017](https://doi.org/10.1126/science.aal2052) | rock-paper-scissors oscillator | oscillates until fuel runs out | leak, 20% substoichiometric yield, rates within a factor of 20 |
| [Cherry and Qian 2018](https://www.nature.com/articles/s41586-018-0289-6) | winner-take-all network on 10x10 digit patterns | 9 categories, up to 30 of 100 bits flipped | use-once circuits |

The oscillator paper is the best evidence of what a CRN compiler is worth. The first
oscillator needed debugging and a model with three fitted non-ideality parameters. The second,
designed by Piperine with independent sequences, "worked the very first time", from sequence
design to demonstration in four weeks. Nothing has been independently reproduced at larger
scale in the sources I read.

### Visual DSD and Microsoft's CRN tools

Visual DSD ([Lakin et al. 2011](https://doi.org/10.1093/bioinformatics/btr543)) implements the
DSD language: strands and complexes written with domains, toeholds marked `^`, and `new` to
generate fresh domains. It compiles to a CRN and simulates it stochastically or with ODEs, builds
CTMCs, and exports to PRISM. The open-source release, crn-engine, also contains GEC (genetic
devices) and a CRN language, with simulation by SSA, ODE, chemical master equation, linear noise
approximation and moment closure, a Z3-based stability analysis, and MCMC parameter inference
([repository](https://github.com/microsoft/CRN)). It was archived; the last commit is from
September 2021.

The PRISM study ([Lakin et al. 2012](https://doi.org/10.1098/rsif.2011.0800)) checked two CTL
properties of two transducer gates in series: every deadlock state is "all done", and some path
reaches "all done". The first was false. PRISM produced a five-step counterexample: two gates
shared a recognition domain `a`, so crosstalk could leave reactive species behind. Adding
`new a` fixed it. The flaw had been found by hand before; the model checker found it
automatically.

### Nuskell, Peppercorn, Piperine

- **Nuskell** ([Badelt et al. 2017](https://www.dna.caltech.edu/Papers/Nuskell-LNCS2017.pdf),
  [docs](https://www.dna.caltech.edu/~badelt/nuskell/)) has a language for *translation
  schemes*, so many CRN-to-DNA methods from the literature can be compared on one CRN by size,
  network size or simulated behaviour. It verifies each compiled system with two
  notions that apply to all initial counts:
  - *Pathway decomposition* ([Shin, Thachuk and Winfree 2019](https://doi.org/10.1016/j.tcs.2017.10.011))
    breaks implementation trajectories into indivisible pathways between formal species. It
    handles "delayed choice" (`A → i; i → B; i → C` implementing `A → B; A → C`).
  - *CRN bisimulation* ([Johnson, Dong and Winfree 2019](https://doi.org/10.1016/j.tcs.2018.01.002))
    maps each implementation species to a multiset of formal species. Checking an
    interpretation is PSPACE-complete in general and polynomial under a common assumption.
  The two notions disagree on some cases, which the Nuskell paper lists.
- **Peppercorn** ([Badelt et al. 2020](https://doi.org/10.1098/rsif.2019.0866)) enumerates
  domain-level reactions (binding, unbinding, 3-way and 4-way branch migration, remote toeholds)
  and condenses them under a low-concentration assumption. No pseudoknots, no zero-toehold leak.
- **Piperine** ([README](https://github.com/DNA-and-Natural-Algorithms-Group/piperine)) chains
  Pepper, StickyDesign, SpuriousSSM and NUPACK, and ships two translation schemes (Chen2013,
  Srinivas2017). It needs NUPACK 3.0.4 or 3.0.6.

### Kaemika

Kaemika ([Cardelli 2020](https://arxiv.org/abs/2005.08097)) is a functional language in which
reactions are values that loops and recursion can generate, with "nominal semantics" for fresh
species and an output monad that collects the generated network. A Lotka–Volterra example from
Cardelli's [APLAS 2020 keynote](https://conf.researchr.org/getImage/aplas-2020/orig/2020-11-30+Integrated+Scientific+Modeling+and+Lab+Automation+%28APLAS+Keynote+Virtual%29.pdf):

```text
species x1 @ x1₀ M // prey
species x2 @ x2₀ M // predator
x1 -> x1 + x1 {1}
x1 + x2 -> x2 + x2 {1}
x2 -> Ø {1}
equilibrate for 40
```

Its distinctive idea is that lab protocols (mix, split, heat) are part of the program, so a
simulation follows a sample through an experiment. This is the closest of these tools to
Cronin's call for executable chemistry, though it simulates; it does not drive hardware.

## The chemical metaphor in computer science

These are models of computation borrowed from chemistry, not models of chemistry.

- **Gamma** (Banâtre and Le Métayer, from 1986;
  [1990](https://doi.org/10.1016/0167-6423(90)90044-e)): a program is a set of rules that
  rewrite a multiset until nothing reacts. From the
  [fifteen-year retrospective](https://pop-art.inrialpes.fr/~fradet/PDFs/Gamma15.pdf):
  `max : x, y → y ⇐ x ≤ y` leaves the maximum; a sort rule swaps ill-ordered pairs. The
  "locality principle" forbids global conditions on the multiset. This is exactly the
  rate-free reading of a CRN, with data in the molecules.
- **Chemical abstract machine** ([Berry and Boudol 1990](https://doi.org/10.1145/96709.96717),
  [1992](https://doi.org/10.1016/0304-3975(92)90185-i)): adds membranes that enclose
  sub-solutions and "heating and cooling" to split and rebuild molecules. Used for the semantics
  of process calculi.
- **P systems** ([Păun and Rozenberg 2002](https://doi.org/10.1016/s0304-3975(02)00136-6)):
  nested membranes with rules applied in a "maximally parallel, nondeterministic manner"; most
  variants are universal, and some trade exponential space for time.

What carries over: multiset rewriting as the core semantics, membranes as compartments. What
does not: maximal parallelism and abstract data in molecules have no physical counterpart, so
results about P systems say little about real chemistry.

## Algorithmic self-assembly and tile languages

- **aTAM.** Winfree's thesis ([1998](https://www.dna.caltech.edu/Papers/winfree_thesis.pdf))
  defined the abstract tile assembly model: square tiles with labelled glues of integer
  strength attach when matching strength reaches a threshold ("temperature"). At temperature 2 it
  is Turing-universal, and an `N × N` square needs `O(log N)` tile types instead of `N^2`
  ([Rothemund and Winfree 2000](https://doi.org/10.1145/335305.335358)). The model is
  intrinsically universal ([Doty et al. 2012](https://doi.org/10.1109/focs.2012.76), abstract).
- **Tile Automata** ([Chalk et al. 2018](https://par.nsf.gov/biblio/10099117-freezing-simulates-non-freezing-tile-automata))
  add cellular-automaton state changes to two-handed assembly.
- **cadnano and scadnano.** cadnano ([Douglas et al. 2009](https://doi.org/10.1093/nar/gkp436),
  not opened) is the standard origami editor. scadnano
  ([Doty, Lee and Stérin 2020](https://arxiv.org/abs/2005.11841)) runs in the browser, has a
  documented Python scripting library, and a human-readable file format, so designs are
  programs.

For Totum these matter mainly as a contrast: they describe *geometry and binding*, which
Totum's species lack. The kinetic tile model is a CRN over assemblies; the abstract one is
not about rates at all.

## Sources

Opened unless marked. Sources also cited in the README are not repeated there.

- Angluin, Aspnes, Eisenstat. The computational power of population protocols. Distributed
  Computing 20 (2007). [doi:10.1007/s00446-007-0040-2](https://doi.org/10.1007/s00446-007-0040-2) (not opened).
- Czerwiński, Orlikowski. Reachability in vector addition systems is Ackermann-complete. FOCS
  2021. [doi:10.1109/focs52979.2021.00120](https://doi.org/10.1109/focs52979.2021.00120).
- Adleman. Molecular computation of solutions to combinatorial problems. Science 266 (1994).
  [doi:10.1126/science.7973651](https://doi.org/10.1126/science.7973651) (abstract).
- Rozen, McGrew, Ellington. Does DNA compute? Current Biology 6 (1996).
  [link](https://www.cell.com/current-biology/fulltext/S0960-9822(02)00471-2).
- Qian, Winfree. Scaling up digital circuit computation. Science 332 (2011).
  [doi:10.1126/science.1200520](https://doi.org/10.1126/science.1200520).
- Qian, Winfree, Bruck. Neural network computation with DNA. Nature 475 (2011).
  [doi:10.1038/nature10262](http://www.nature.com/articles/nature10262).
- Chen et al. Programmable chemical controllers made from DNA. Nature Nanotechnology 8 (2013).
  [doi:10.1038/nnano.2013.189](https://doi.org/10.1038/nnano.2013.189) (read via PMC).
- Cherry, Qian. Winner-take-all neural networks. Nature 559 (2018).
  [doi:10.1038/s41586-018-0289-6](https://www.nature.com/articles/s41586-018-0289-6) (abstract).
- Banâtre, Fradet, Le Métayer. Gamma and the chemical reaction model: fifteen years after (2001).
  [doi:10.1007/3-540-45523-x_2](https://doi.org/10.1007/3-540-45523-x_2).
- Berry, Boudol. The chemical abstract machine. POPL 1990.
  [doi:10.1145/96709.96717](https://doi.org/10.1145/96709.96717).
- Păun, Rozenberg. A guide to membrane computing. TCS 287 (2002).
  [doi:10.1016/s0304-3975(02)00136-6](https://doi.org/10.1016/s0304-3975(02)00136-6).
- Winfree. Algorithmic self-assembly of DNA. PhD thesis, Caltech (1998).
  [pdf](https://www.dna.caltech.edu/Papers/winfree_thesis.pdf).
- Rothemund, Winfree. Program-size complexity of self-assembled squares. STOC 2000.
  [doi:10.1145/335305.335358](https://doi.org/10.1145/335305.335358) (abstract).
- Chalk et al. Freezing simulates non-freezing Tile Automata. DNA 24 (2018).
  [doi:10.1007/978-3-030-00030-1_10](https://doi.org/10.1007/978-3-030-00030-1_10).
- Doty, Lee, Stérin. scadnano. DNA 26 (2020). [arXiv:2005.11841](https://arxiv.org/abs/2005.11841).
