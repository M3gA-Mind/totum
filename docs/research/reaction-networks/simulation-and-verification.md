# Running reaction networks fast, and proving things about them

This file backs the summary in [the README](README.md). It covers how simulators get their
speed, what that costs in accuracy, and which statements about a network can be proved for
every initial state. It ends with a catalogue of theorems Totum could check.

## How simulators get fast

### Exact stochastic simulation

Gillespie's direct method ([1977](https://doi.org/10.1021/j100540a008)) samples the next
reaction and its waiting time from the propensities. It produces exact samples of the chemical
master equation, so all exact variants are directly comparable; they differ only in data
structures. StochKit2 picks the variant automatically: the direct method for small models, the
optimised direct method, and composition–rejection, whose cost per step does not grow with the
number of reactions, for large ones ([Sanft et al. 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3157925/)).
Catalyst gets its stochastic speed from the same idea: JumpProcesses.jl offers Direct, Sorting
Direct, RSSA and RSSA-CR, while most competitors offer only the direct method
([Loman et al. 2023](https://doi.org/10.1371/journal.pcbi.1011530)).

The cost of exactness is one event at a time. When counts are large, most of the time goes on
reactions whose effect is tiny.

### Batching without approximation: ppsim

Berenbrink et al. found that a population protocol can be advanced many interactions at once
*exactly*: sample how many interactions occur before some molecule is picked twice (about
`√n` by the birthday paradox), apply them as a random disjoint matching in one batch, then
handle the collision ([ESA 2020](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ESA.2020.16)).
Their implementation ran 2^50 interactions in under 400 seconds. ppsim implements this in
Cython and compiles any CRN with only 1-in-1-out and 2-in-2-out reactions into a continuous-time
protocol that samples the same distribution as Gillespie; its authors checked the distributions
against GillesPy2 ([Doty and Severson 2021](https://arxiv.org/abs/2105.04702)). From the
[README](https://github.com/UC-Davis-molecular-computing/ppsim):

```python
a, b, c, d = species("A B C D")
crn = [(a + b | 2 * c).k(0.5).r(4), (c >> d).k(5)]
sim = Simulation({a: 2000, b: 1000}, crn)
```

This is the strongest result here for Totum: speed from a better algorithm, not from giving
up exactness. Its limit is the reaction shape. Reactions such as `A → ∅` or `A + B → C` change
the number of molecules and must be padded with inert species.

### Approximate leaps

Tau-leaping ([Gillespie 2001](https://doi.org/10.1063/1.1378322)) fires each reaction a Poisson
number of times over a step `τ`, assuming propensities barely change. Poisson samples can drive
counts negative; the fix is to mark reactions near exhaustion as critical and fire them one at a
time ([Cao, Gillespie and Petzold 2005](https://cse.cs.ucsb.edu/sites/default/files/publications/ModTau052.pdf)).
Error analysis exists but gives orders, not bounds you could print: under a realistic scaling,
midpoint tau-leaping is more accurate than Euler, with error `O(V^-κ)` for a constant `C(T)` that
is not computed ([Anderson, Ganguly and Kurtz 2011](https://arxiv.org/abs/0909.4790)). GillesPy2
adds a "tau-hybrid" method that treats some species as continuous
([Matthew et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10470263/)). The linear noise
approximation used by Kaemika is a further step from exact.

### Generated code, GPUs and ensembles

- Catalyst builds a symbolic system and generates code with symbolic Jacobians and sparsity
  ([README](https://github.com/SciML/Catalyst.jl)). In the authors' ODE benchmark on five models
  from 9 species to 3,744 species and 58,276 reactions, Catalyst's Julia solvers were usually
  fastest, "often by at least an order of magnitude"; the numbers are the authors' own.
- GPUs help when many independent trajectories are needed. GPU-SSA in PySB reported about three
  orders of magnitude over BioNetGen's sequential SSA for many runs, but CPUs were faster below
  roughly 1,000 simulations ([Pino et al. 2020](https://www.biorxiv.org/content/10.1101/2020.02.14.948612v1.full.pdf));
  cuTauLeaping reported the same pattern for tau-leaping
  ([Nobile et al. 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC3963881/)).
- Network-free simulators (KaSim, NFsim) avoid the species list; they are fast when the
  network is huge and slow per event.
- Exact model reduction shrinks the problem before simulating. ERODE finds the coarsest
  forward or backward differential equivalence by partition refinement, with Z3 for general
  rational right-hand sides ([Cardelli et al. 2017](https://doi.org/10.1007/978-3-662-54580-5_19)).
  The quotient is exact, so it fits ADR 0004.

### Validated integration

None of the tools above bounds its error. Validated ODE solvers do: the Lohner method and
Taylor models return a set guaranteed to contain the true solution. CAPD::DynSys computes such
enclosures and has handled systems of up to about 80 variables over short times
([Kapela et al. 2021](https://doi.org/10.1016/j.cnsns.2020.105578)); Flow* does the same with
Taylor models ([Chen, Ábrahám and Sankaranarayanan 2013](https://link.springer.com/chapter/10.1007/978-3-642-39799-8_18), abstract).
Both use floating-point intervals with outward rounding. Totum could use exact dyadic
rationals instead, as its `functions.py` already does, at a cost in speed. I found no study of
validated integration on stiff biochemical networks.

### A speed plan that keeps the rules

My own synthesis, not from any single source:

| Layer | Exact or bounded? | Fast technique |
| --- | --- | --- |
| Structure: invariants, deficiency, noncompetition | exact (integers) | fraction-free elimination; sparse matrices |
| Rate-free reachability | exact | integer vectors; Karp–Miller for coverability |
| Stochastic paths | event sequence exact in distribution; times bounded | composition–rejection SSA; ppsim batching |
| Deterministic time course | enclosure | validated Taylor or Lohner steps, or exact closed forms for linear networks |
| Steady state | enclosure | float Newton to find, interval Newton (Krawczyk) to verify |

One caution about the stochastic row. `sample` today draws a 64-bit dyadic fraction, so each
draw can miss a non-dyadic probability by up to 2^-64. That bias is tiny but it is not zero, so
a "bounded" stochastic simulator would have to state it.

## What can be proved for every initial state

### Linear invariants

Write `S` for the stoichiometric matrix: one row per species, one column per reaction, entries
products minus reactants. Any row vector `w` with `w · S = 0` gives a quantity `w · x` that no
reaction changes. So it is constant along every trajectory, from every initial state, under the
rate-free, stochastic and mass-action readings, and under any rate law at all, because each
semantics changes `x` only by columns of `S` ([Mahdi et al. 2017](https://doi.org/10.1137/17m1138418)).
The number of independent laws is the number of species minus the rank of `S`.

Atom balance is a special case. For a network of real molecules, the vector "number of carbon
atoms in each species" is in the left null space exactly when every reaction is balanced in
carbon. Totum's `reaction()` already checks this per reaction; a network adds laws that atoms
do not give. Michaelis–Menten (`E + S ⇌ ES`, `ES → E + P`), worked out by hand and checked by
computing the null space:

```text
         E+S→ES  ES→E+S  ES→E+P
E          -1      +1      +1
S          -1      +1       0
ES         +1      -1      -1
P           0       0      +1
```

The rank is 2, so there are 4 - 2 = 2 laws: `E + ES` (total enzyme) and `S + ES + P` (total
substrate). Both hold for every starting amount and every rate, and neither follows from atom
counts alone, since an enzyme here has no formula.

Useful refinements:

- *Semi-positive* laws (no negative weights) bound every count, so the reachable set from any
  start is finite. All conservative systems have the maximal number of independent semi-positive
  laws ([Schuster and Höfer 1991](https://doi.org/10.1039/FT9918702561)).
- Finding minimal semi-positive integer laws is a Petri-net P-invariant problem. BIOCHAM solves
  it as constraint satisfaction with symmetry breaking ([Soliman 2012](https://doi.org/10.1186/1748-7188-7-15)).
  For genome-scale networks, finding all moiety laws is NP-hard, and heuristics with a
  certificate of completeness exist ([De Martino et al. 2014](https://doi.org/10.1371/journal.pone.0100750)).
- The dual, T-invariants (`S · v = 0`), are combinations of firings that return to the start:
  cycles and steady-state flux modes.

### Integer methods for balancing

Balancing a reaction is the same linear algebra: find a positive integer vector in the null
space of the element-by-species matrix (with a row for charge, if any species is an ion). The null space dimension sorts reactions into
infeasible (0), unique up to scale (1), and non-unique (2 or more)
([Sen, Agarwal and Sen 2006](https://doi.org/10.1016/j.mcm.2006.02.004)). The dimension is
only a first sort, since a null space vector helps only if every entry can be above 0. The
reaction `H2 -> H2 + O2` has a one-dimensional null space, spanned by `(1, 1, 0)`, yet it cannot
be balanced with every species present, and `solve` refuses it. So a reaction is balanceable only
if the null space also holds a strictly positive vector. That is a feasibility problem of its own,
a linear program in general, and for a dimension of 1 a check that every entry is nonzero and all
have the same sign. Methods:

- exact elimination over the rationals, then clearing denominators (Totum's `solve`);
- Hermite or Smith normal forms, which work over the integers and give a lattice basis of all
  integer solutions ([Bradley 1971](https://doi.org/10.1090/s0025-5718-1971-0301909-x), abstract);
- integer linear programming, minimising the sum of coefficients, which picks one answer when
  the null space is larger ([Sen et al. 2006](https://doi.org/10.1016/j.mcm.2006.02.004));
- the Hilbert basis of the monoid of valid balancings, which gives a unique finite set of
  elementary reactions from which every valid balancing is a sum
  ([Zhang et al. 2025](https://doi.org/10.46793/match.95-3.24225), abstract and introduction).

Pseudoinverse methods (Moore–Penrose, Drazin; Risteski 2008, 2009) appear often in the
literature but work in floating point; they add nothing Totum needs. The Hilbert basis is the
natural answer to `solve`'s current error "the coefficients are not unique": instead of
refusing, return the elementary reactions and let the program choose.

### Deficiency theory

For a network, count the distinct complexes `n` (the sides of reactions), the linkage classes
`ℓ` (connected components of the complex graph), and the rank `s` of `S`. The deficiency is
`δ = n − ℓ − s`. The deficiency zero theorem ([Horn and Jackson 1972](https://doi.org/10.1007/BF00251225);
[Feinberg 1987](https://doi.org/10.1016/0009-2509(87)80099-4); both not opened, statements as
in [Feinberg 2019](https://doi.org/10.1007/978-3-030-03858-8) and the crnt-lean documentation):

- if `δ = 0` and the network is weakly reversible, then for **every** choice of positive rate
  constants there is exactly one positive equilibrium in each compatibility class, and it is
  locally asymptotically stable;
- if `δ = 0` and the network is not weakly reversible, there is no positive equilibrium for any
  rates.

Examples. `N2O4 ⇌ 2 NO2` has two complexes, one linkage class and rank one, so `δ = 0`, and it is
reversible: one equilibrium per total nitrogen, whatever the rate constants. Michaelis–Menten has
three complexes, one linkage class and rank two, so `δ = 0`; it is not weakly reversible, so no
positive equilibrium exists for any rates, which matches the substrate being used up.

Global convergence (the global attractor conjecture) was long open. In December 2026 a Lean
proof of global convergence for weakly reversible deficiency-zero systems appeared, built by
connecting crnt-lean with another Lean development
([Liu and Huang 2026](https://arxiv.org/abs/2612.13307)). Its authors state that it rests on an
upstream boundedness-and-persistence formalisation that "has not appeared in a refereed venue",
trusted through the kernel check rather than a review. Treat it as new and unreviewed.

### crnt-lean and crnt-gym

[crnt-lean](https://github.com/marpaia/crnt-lean) formalises the Feinberg–Horn–Jackson theory in
Lean 4 with Mathlib, and CI checks that headline results use only Lean's three standard axioms.
Its design is directly reusable: each structural notion has a propositional definition and a
computable companion "related by a theorem", and the computation runs in the kernel where it
can, avoiding `native_decide` ([decidability notes](https://github.com/marpaia/crnt-lean/blob/master/docs/decidability.md)).
An `analyze` executable reads a network as JSON and reports about two dozen invariants.
[crnt-gym](https://github.com/marpaia/crnt-gym) wraps it in Python and returns verdicts over all
rate constants, tagged with the crnt-lean commit that decided them. Its README is candid that the
power is asymmetric: `excluded` is a proof, while "not excluded" only means plausible.

The library's own semantic audit is the most useful document in this review for anyone who
wants proofs. Of 99 claims it found 44 matching the literature, 30 qualified, 20 partial and 5
mismatched, and concluded: "Passing the build and axiom audit does not resolve those
discrepancies" ([audit](https://github.com/marpaia/crnt-lean/blob/master/docs/semantic-audit.md)).
One example: a predicate named MESSI meant something different from the published MESSI class.
Another: a claimed parity theorem for fully open networks was false, with a three-reaction
counterexample. The audit is a historical snapshot; later fixes are recorded in the repository.
There are other 2026 Lean projects in this area
([DefectCRN](https://doi.org/10.5281/zenodo.18403968), which reports 22 axioms of its own;
[crnt-open-problems](https://github.com/elie-baaklini/crnt-open-problems)); I did not check
them.

### Equivalence and implementation

- **CRN bisimulation** and **pathway decomposition** decide whether an implementation network,
  with extra intermediate species, behaves like a formal one for all initial counts (see
  [computation and DNA](computation-and-dna.md#nuskell-peppercorn-piperine)). For chemistry, the
  same question is whether a proposed mechanism of elementary steps implements an overall
  reaction without leaving intermediates behind.
- **Differential equivalences** (forward and backward bisimulation for ODEs) decide when species
  can be lumped exactly, independent of initial values for the forward kind
  ([Cardelli et al. 2016](https://popl16.sigplan.org/details/POPL-2016-papers/27/Symbolic-Computation-of-Differential-Equivalences)).

### Model checking

PRISM builds the CTMC of a network for a fixed initial state and checks CTL or CSL properties,
with counterexamples ([Lakin et al. 2012](https://doi.org/10.1098/rsif.2011.0800)). Cardelli,
Kwiatkowska and Whitby used it to check asynchronous logic circuits built from CRNs at low
molecule counts ([2018](https://link.springer.com/article/10.1007/s11047-017-9665-7)). Storm is a
second checker with recent releases; I found no CRN study using it. The limit is the state
space: the check covers one initial state and small counts. Lathrop et al. showed networks whose
behaviour changes sharply at population thresholds large enough to "thwart attempts to use
simulation, model checking, or approximation by differential equations"
([2021](https://doi.org/10.1007/s11047-021-09877-9)), and their group built reusable Isabelle
proofs for semilinear-function CRNs instead
([Lathrop et al. 2023](https://doi.org/10.1109/allerton58177.2023.10313474), abstract).

## A catalogue of theorems Totum could check

Each row is a statement over **all** initial states (and, where stated, all rates), with the
finite check that establishes it. Every check is exact integer or rational arithmetic. Names
are a **proposal**.

| Proposed check | Statement it establishes | Finite certificate | Source of the meta-theorem |
| --- | --- | --- | --- |
| `invariant(net, w)` | `w · x` never changes, any start, any rates | `w · S = 0` | linear algebra |
| `bounded(net)` | every reachable set is finite | a strictly positive invariant | Schuster and Höfer 1991 |
| `never_produced(net, X, start)` | species `X` never appears | Karp–Miller tree, or a siphon argument | Karp–Miller; SCWB 2008 |
| `unique_equilibrium(net)` | one stable positive equilibrium per class, any rates | `δ = 0` and weak reversibility | Feinberg 1987 |
| `no_equilibrium(net)` | no positive equilibrium, any rates | `δ = 0`, not weakly reversible | Feinberg 1987 |
| `rate_independent(net)` | outputs do not depend on the rate law | the noncompetitive condition | Vasic et al. 2022 |
| `implements(mechanism, overall)` | the mechanism behaves as the overall reaction | a bisimulation interpretation | Johnson et al. 2019 |
| `lumpable(net, partition)` | aggregated ODE is exact | the forward equivalence conditions | Cardelli et al. 2016 |

A sketch of how a program might read, as a **proposal only**:

```python
# Proposal, not an existing feature. Species without formulas are also a proposal.
binding = network(E + S >> ES, ES >> E + S, ES >> E + P)


@theorem
def enzyme_is_never_used_up():
    """For every start and every rate law, free plus bound enzyme stays the same."""
    return invariant(binding, E + ES)


@theorem
def substrate_is_never_at_rest():
    """Deficiency zero without weak reversibility: no positive equilibrium, any rates."""
    return deficiency(binding) == 0 and not weakly_reversible(binding)
```

The meta-theorems in the last column are where trust lives. Totum has no proof kernel, so it
would trust them as it trusts `imbalances`: by keeping the checking code small and its
statement precise. crnt-lean shows the route to more trust later: export the certificate, and
let a kernel check both the certificate and the meta-theorem.

## Sources

Opened unless marked. Sources already cited in the README are not repeated.

- Gillespie. Exact stochastic simulation of coupled chemical reactions. J. Phys. Chem. 81
  (1977). [doi:10.1021/j100540a008](https://doi.org/10.1021/j100540a008) (not opened).
- Gillespie. Approximate accelerated stochastic simulation. J. Chem. Phys. 115 (2001).
  [doi:10.1063/1.1378322](https://doi.org/10.1063/1.1378322) (abstract).
- Cao, Gillespie, Petzold. Avoiding negative populations in explicit Poisson tau-leaping.
  J. Chem. Phys. 123 (2005). [doi:10.1063/1.1992473](https://cse.cs.ucsb.edu/sites/default/files/publications/ModTau052.pdf).
- Anderson, Ganguly, Kurtz. Error analysis of tau-leap simulation methods. Ann. Appl. Probab.
  21 (2011). [doi:10.1214/10-AAP756](https://arxiv.org/abs/0909.4790).
- Sanft et al. StochKit2. Bioinformatics 27 (2011). [PMC3157925](https://pmc.ncbi.nlm.nih.gov/articles/PMC3157925/).
- Matthew et al. GillesPy2. Letters in Biomathematics 10 (2023). [PMC10470263](https://pmc.ncbi.nlm.nih.gov/articles/PMC10470263/).
- Berenbrink et al. Simulating population protocols in sub-constant time per interaction. ESA
  2020. [doi:10.4230/LIPIcs.ESA.2020.16](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ESA.2020.16).
- Doty, Severson. ppsim. [arXiv:2105.04702](https://arxiv.org/abs/2105.04702).
- Nobile et al. cuTauLeaping. PLoS ONE 9 (2014). [doi:10.1371/journal.pone.0091963](https://pmc.ncbi.nlm.nih.gov/articles/PMC3963881/) (abstract).
- Pino et al. GPU-SSA (2020). [bioRxiv](https://www.biorxiv.org/content/10.1101/2020.02.14.948612v1.full.pdf).
- Cardelli, Tribastone, Tschaikowski, Vandin. ERODE. TACAS 2017.
  [doi:10.1007/978-3-662-54580-5_19](https://doi.org/10.1007/978-3-662-54580-5_19);
  Symbolic computation of differential equivalences. TCS (2019),
  [link](https://www.sciencedirect.com/science/article/pii/S0304397519301719).
- Kapela, Mrozek, Wilczak, Zgliczyński. CAPD::DynSys. CNSNS 101 (2021).
  [doi:10.1016/j.cnsns.2020.105578](https://doi.org/10.1016/j.cnsns.2020.105578).
- Chen, Ábrahám, Sankaranarayanan. Flow*. CAV 2013.
  [doi:10.1007/978-3-642-39799-8_18](https://link.springer.com/chapter/10.1007/978-3-642-39799-8_18) (abstract).
- Mahdi, Ferragut, Valls, Wiuf. Conservation laws in biochemical reaction networks. SIAM J.
  Appl. Dyn. Syst. (2017). [doi:10.1137/17m1138418](https://doi.org/10.1137/17m1138418) (excerpts).
- Schuster, Höfer. Extreme semi-positive conservation relations. J. Chem. Soc. Faraday Trans.
  87 (1991). [doi:10.1039/FT9918702561](https://doi.org/10.1039/FT9918702561) (abstract).
- Soliman. Invariants as a constraint satisfaction problem. Algorithms Mol. Biol. 7 (2012).
  [doi:10.1186/1748-7188-7-15](https://doi.org/10.1186/1748-7188-7-15).
- De Martino et al. Moiety conservation laws in genome-scale networks. PLoS ONE 9 (2014).
  [doi:10.1371/journal.pone.0100750](https://doi.org/10.1371/journal.pone.0100750).
- Sen, Agarwal, Sen. Chemical equation balancing: an integer programming approach. Math. Comput.
  Model. 44 (2006). [doi:10.1016/j.mcm.2006.02.004](https://doi.org/10.1016/j.mcm.2006.02.004).
- Bradley. Hermite and Smith normal forms. Math. Comp. 25 (1971).
  [doi:10.1090/s0025-5718-1971-0301909-x](https://doi.org/10.1090/s0025-5718-1971-0301909-x) (abstract).
- Zhang et al. Balancing chemical equations: the Hilbert basis. MATCH 95 (2025).
  [doi:10.46793/match.95-3.24225](https://doi.org/10.46793/match.95-3.24225).
- Horn, Jackson. General mass action kinetics. Arch. Rational Mech. Anal. 47 (1972).
  [doi:10.1007/BF00251225](https://doi.org/10.1007/BF00251225) (not opened).
- Feinberg. Foundations of Chemical Reaction Network Theory. Springer (2019).
  [doi:10.1007/978-3-030-03858-8](https://doi.org/10.1007/978-3-030-03858-8) (not opened).
- Liu, Huang. Global convergence of weakly reversible deficiency zero mass action systems (2026).
  [arXiv:2612.13307](https://arxiv.org/abs/2612.13307); [code](https://github.com/hllqkb/deficiency-zero-gac).
- Cardelli, Kwiatkowska, Whitby. CRN designs for asynchronous logic circuits. Natural Computing
  (2018). [doi:10.1007/s11047-017-9665-7](https://link.springer.com/article/10.1007/s11047-017-9665-7) (abstract).
- Lathrop et al. Population-induced phase transitions. Natural Computing (2021).
  [doi:10.1007/s11047-021-09877-9](https://doi.org/10.1007/s11047-021-09877-9) (abstract).
- Lathrop, Osera, Schmidt, Slater. Verifying CRNs with Isabelle. Allerton 2023.
  [doi:10.1109/allerton58177.2023.10313474](https://doi.org/10.1109/allerton58177.2023.10313474) (abstract).
