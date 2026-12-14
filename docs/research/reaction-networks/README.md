# Chemistry as a programming language: reaction networks

This review covers chemical reaction networks (CRNs) used as a programming language: molecular
programming, the theory of what CRNs can compute, the compilers that turn CRNs into DNA, the
rule-based languages of systems biology, the simulators that run CRNs fast, and the methods
that prove things about them. Two companion files go deeper:
[computation and DNA](computation-and-dna.md) and
[simulation and verification](simulation-and-verification.md).

## Summary

- **A CRN is already a programming language, and its semantics come in layers.** The same list
  of reactions can be read as a rate-free rewriting system (which states are reachable), as a
  stochastic process (Gillespie), or as mass-action ODEs. Kurtz proved the ODE is the limit of
  the stochastic process ([Kurtz 1972](https://doi.org/10.1063/1.1678692)). Totum's
  `simulate` is the first layer. The tools that last keep one network and offer each layer as
  a separate semantics (Catalyst, BIOCHAM, LBS).
- **The theory says exactly what each layer can do.** Stochastic CRNs are Turing-universal
  only if a small error probability is allowed; error-free computation is limited to
  semilinear functions; rate-independent computation of real numbers is limited to piecewise
  linear functions ([computation and DNA](computation-and-dna.md)). These are guarantees
  about *all* inputs, proved once, and they tell a language designer which promises are
  possible.
- **Any CRN can be compiled to DNA, but the hardware leaks.** Soloveichik, Seelig and Winfree
  showed in 2010 that DNA strand displacement can approximate any CRN. Experiments since then
  (oscillators, controllers, neural networks) work, but leak, substoichiometric yield and
  wrong rates are the norm ([Srinivas et al. 2017](https://doi.org/10.1126/science.aal2052)).
  The best compilers (Nuskell) check each compiled network against its specification with
  CRN bisimulation or pathway decomposition, instead of trusting the compiler.
- **Rules beat species lists once molecules have structure.** Kappa and BioNetGen write
  patterns over molecules with binding sites; one EGF model of 71 rules would expand to
  10^19 species ([Feret et al. 2009](https://doi.org/10.1073/pnas.0809908106)). Totum
  cannot use rules yet, because its species have no bonds or sites.
- **Fast simulation is a solved engineering problem, with floats.** Catalyst.jl compiles a
  network symbolically and beat four other tools, often by an order of magnitude, in its
  authors' benchmark ([Loman et al. 2023](https://doi.org/10.1371/journal.pcbi.1011530)).
  ppsim simulates the exact stochastic process with batching. None of these tools bounds its
  error in the sense of ADR 0004.
- **Linear invariants give theorems about every initial state for a finite check.** If a
  vector `w` satisfies `w · S = 0` for the stoichiometric matrix `S`, then `w · x` is constant
  along every trajectory, under every semantics and every rate law. Checking that is exact
  integer arithmetic. Deficiency theory adds rate-independent verdicts (one equilibrium per
  class, no oscillation), and in 2026 those verdicts became kernel-checked Lean theorems
  ([crnt-lean](https://github.com/marpaia/crnt-lean)). An audit of the same library also
  showed how a kernel-checked theorem can still state the wrong thing.

The recommendation, in one line: give Totum a `network` value with exact structural
analysis first (invariants, deficiency, reachability), rates second, and fast simulation last,
with fast results accepted only when an exact check confirms them.

## Comparison

"Maintained" is judged from the repository on 10 December 2026: latest release or last push.

| System | Year | Describes | Runs or compiles by | License | Maintained (evidence) | Link |
| --- | --- | --- | --- | --- | --- | --- |
| CRN++ | 2018 | imperative programs over concentrations | compiles to mass-action CRN; Mathematica simulation | Apache-2.0 | no: last push 2022-03, no releases | [repo](https://github.com/marko-vasic/crnPlusPlus) |
| Visual DSD, GEC, Visual CRN (crn-engine) | 2011 | DNA strand displacement; genetic devices; CRNs | compiles to CRN; SSA, ODE, CME, LNA, Z3 stability, MCMC inference | MIT | no: archived, last commit 2021-09 | [repo](https://github.com/microsoft/CRN) |
| Nuskell + Peppercorn + crnverifier | 2017 | CRN-to-DSD translation schemes | enumerates DNA reactions, checks equivalence | MIT | weak: releases 2021 and 2023 | [repo](https://github.com/DNA-and-Natural-Algorithms-Group/nuskell) |
| Piperine | 2017 | CRN to DNA sequences | Pepper, StickyDesign, NUPACK 3 | MIT | weak: last push 2023-12 | [repo](https://github.com/DNA-and-Natural-Algorithms-Group/piperine) |
| Kaemika | 2020 | CRNs plus lab protocols | ODE, LNA, virtual microfluidics | MIT | app stores; repo last push 2020-12 | [site](http://lucacardelli.name/kaemika.html) |
| Kappa (KaSim, KaSa) | 2004 | rules over site graphs | network-free SSA; static analysis | LGPL-3.0 | yes: v4.1.3.1 2024-10, commits 2026-04 | [repo](https://github.com/Kappa-Dev/KappaTools) |
| BioNetGen (BNGL), NFsim | by 2009 | rules over molecules with components | network generation then ODE/SSA, or network-free | MIT | yes: 2.9.5 and NFsim 2.0.1, both 2026-11-25 | [repo](https://github.com/RuleWorld/bionetgen) |
| BIOCHAM 4 | 2002 | reactions, influences, temporal logic | ODE, SSA, Petri net, Boolean; compiles functions to CRNs | GPL-2.0 | yes: 4.7.0, April 2026 | [site](https://lifeware.inria.fr/biocham/) |
| LBS | 2008 | modular rule-based models | translation to Petri nets, ODE, CTMC | paper only | no software found | [paper](https://doi.org/10.1007/978-3-540-88562-7_9) |
| Catalyst.jl | 2017 | CRNs as symbolic Julia systems | ODE, SDE, jump, hybrid; generated code | MIT | yes: v17.2.0, 2026-12-09 | [repo](https://github.com/SciML/Catalyst.jl) |
| GillesPy2, StochKit2 | 2011 | CRNs for stochastic simulation | C++ SSA, tau-leaping, tau-hybrid | GPL-3.0 | GillesPy2 last push 2025-01; StochKit 2020-06 | [repo](https://github.com/StochSS/GillesPy2) |
| ppsim | 2021 | population protocols; bimolecular CRNs | exact batched simulation in Cython | MIT | some: last push 2025-05 | [repo](https://github.com/UC-Davis-molecular-computing/ppsim) |
| PRISM, Storm | not checked | Markov models, incl. CRN CTMCs | probabilistic model checking | GPL-2.0, GPL-3.0 | yes: PRISM 4.12 2026-12-05; Storm 2.0.0 2026-10-21 | [PRISM](https://github.com/prismmodelchecker/prism) |
| ERODE | 2017 | ODEs and CRNs | exact lumping by partition refinement and Z3 | not checked | repo last push 2017-03 | [paper](https://doi.org/10.1007/978-3-662-54580-5_19) |
| crnt-lean, crnt-gym | 2026 | CRN theory in Lean 4; verdicts over all rates | kernel-checked proofs; JSON analyzer | MIT | yes: v0.1.0 2026-07, push 2026-11 | [repo](https://github.com/marpaia/crnt-lean) |
| Ripple | 2026 | CRN computability in Lean 4 | kernel-checked proofs | Apache-2.0 | yes: push 2026-11-27 | [paper](https://arxiv.org/abs/2607.13531) |
| scadnano | 2020 | DNA origami and tile designs | Python scripts to design files | MIT | yes: v0.21.2, 2026-08 | [repo](https://github.com/UC-Davis-molecular-computing/scadnano) |
| ChemPy | 2015 | equations, balancing, kinetics | SymPy linear algebra | BSD-2-Clause | yes: v0.10.2, 2026-09 | [repo](https://github.com/bjodah/chempy) |

Gamma (1986), the chemical abstract machine (1990) and P systems (1998) are models of
computation rather than tools; they are covered in [computation and DNA](computation-and-dna.md).

## Accounts

### CRN++: imperative programs compiled to reactions

**Idea.** CRN++ ([Vasic, Soloveichik and Khurshid 2020](https://doi.org/10.1007/s11047-019-09775-1),
[arXiv](https://arxiv.org/abs/1809.07430)) is a language for programming mass-action kinetics.
Each command is a module of reactions whose steady state is the answer: `add[A,B,C]` is
`A → A + C`, `B → B + C`, `C → ∅`, so `[C]` converges to `[A](0) + [B](0)`. Sequencing comes from
a chemical oscillator: `Xi + Xi+1 → 2 Xi+1`, with every third clock species used as a catalyst
to switch steps on and off. Comparison uses a normalisation step followed by an approximate
majority network. Euclid's algorithm, from the
[repository](https://github.com/marko-vasic/crnPlusPlus/blob/master/examples/discrete_algorithms/gcd.m):

```mathematica
crn = {
  conc[a,a0], conc[b,b0],
  step[{ ld[a, atmp], ld[b, btmp], cmp[a,b] }],
  step[{ ifGT[{ sub[atmp,btmp,a] }], ifLT[{ sub[btmp,atmp,b] }] }]
};
```

**What it got right.** Two design rules that transfer to any network language: modules must
converge exponentially fast (so `A + A → C` is rejected for halving, because it converges only
linearly), and modules must be *composable*, using inputs only as catalysts. The paper cites a
proof that modules with catalytic inputs, exponential convergence and a unique stable steady
state compose with those properties intact. It also ships an error-evaluation tool that plots
the gap between the ideal and the simulated value.

**Where it stopped.** Error is built in and unbounded by the language: modules reach their
value only as time goes to infinity, a step that should be off can never be fully off, and
`sub` is worst when its inputs are close, so equality means "within 0.5". The authors measured
these errors by simulation; they did not bound them. The implementation needs Mathematica 11.2
and has not changed since 2022. The follow-up work changed direction: Vasic et al. later
programmed *rate-independent* networks, whose answers depend only on stoichiometry
([PNAS 2022](https://doi.org/10.1073/pnas.2111552119)).

### The theory of what CRNs compute

Covered in depth in [computation and DNA](computation-and-dna.md). The results a language
designer needs:

- Stochastic CRNs with a fixed set of species are Turing-universal with any error probability
  above zero, set by the initial count of an "accuracy" species; with zero error they are not,
  because reachability is decidable
  ([Soloveichik et al. 2008](https://doi.org/10.1007/s11047-008-9067-y)).
- Functions computed with certainty, whatever the order of reactions, are exactly those with
  semilinear graphs ([Chen, Doty and Soloveichik 2014](https://arxiv.org/abs/1204.4176)).
- Functions of real concentrations computed whatever the rates are exactly the continuous
  piecewise rational linear ones in dual-rail form
  ([Chen, Doty, Reeves and Soloveichik 2023](https://doi.org/10.1145/3590776)). A syntactic
  test, *noncompetitive*, guarantees the right answer under any reasonable rate law
  ([Vasic et al. 2022](https://doi.org/10.1073/pnas.2111552119)).
- Mass-action ODEs are Turing-complete over the reals, and BIOCHAM compiles functions given as
  polynomial ODEs into CRNs ([Fages, Hemery and Soliman 2024](https://doi.org/10.1145/3712023.3712024)).

### DNA as the substrate: Visual DSD, Nuskell, Peppercorn, Piperine

**Idea.** A strand displacement reaction behaves like one reversible reaction, so cascades of
them can implement any unimolecular or bimolecular CRN
([Soloveichik, Seelig and Winfree 2010](https://doi.org/10.1073/pnas.0909380107)). Visual DSD
([Lakin et al. 2011](https://doi.org/10.1093/bioinformatics/btr543)) is a language for DNA
species built from domains, with toeholds marked `^`, that compiles to a CRN. From the
`Catalytic.txt` example in [crn-engine](https://github.com/microsoft/CRN):

```text
directive simulation {initial=0; final=7000}
new 3@ 4.2E-4 , 4.0E-2
( 13 * <2 3^ 4>
| 10 * <4 5^>
| 10 * <1>[2]:<6>[3^ 4]{5^*} )
```

Nuskell ([Badelt et al. 2017](https://www.dna.caltech.edu/Papers/Nuskell-LNCS2017.pdf)) goes the
other way: it takes a formal CRN and a *translation scheme* written in its own language,
enumerates every reaction the resulting DNA can undergo with Peppercorn
([Badelt et al. 2020](https://doi.org/10.1098/rsif.2019.0866)), and then checks the result
against the formal CRN. Piperine turns a CRN file such as `-> B`, `B -> A`, `A + A -> A` into
candidate DNA sequences and scores them
([README](https://github.com/DNA-and-Natural-Algorithms-Group/piperine)).

**What they got right.** An abstraction hierarchy with a semantics at each level, and a
compiler whose output is checked per case. Nuskell's documentation states the goal plainly:
"our approach does not verify the general correctness of a particular scheme, but the
correctness of a particular implementation". Model checking found a real crosstalk bug in a
published transducer design ([Lakin et al. 2012](https://doi.org/10.1098/rsif.2011.0800)).
Piperine's second oscillator "worked the very first time"
([Srinivas et al. 2017](https://doi.org/10.1126/science.aal2052)).

**Where they stopped.** The semantics leave out the failures that dominate experiments. Peppercorn
cannot enumerate pseudoknots or zero-toehold leaks, and Nuskell "faithfully ignore[s]" leaks.
Visual DSD's repository was archived; Piperine needs NUPACK 3.0.4 or 3.0.6. Domain-level
correctness does not imply sequence-level correctness.

### Rule-based languages: Kappa and BioNetGen

**Idea.** A molecule is an *agent* with *sites*; a rule rewrites a pattern that mentions only the
sites it needs. From Kappa's
[`abc.ka`](https://github.com/Kappa-Dev/KappaTools/blob/master/examples/abc.ka):

```text
%agent: A(x,c)
%agent: C(x1{u p},x2{u p})
'a.b' A(x[./1]),B(x[./1]) @ 'on_rate'           // A binds B
'mod x1' C(x1{u/p}[1/.]),A(c[1/.]) @ 'mod_rate' // AB modifies x1
%init: 1000 A(),B()
```

BioNetGen's language is close. From `egfr_simple.bngl` in the
[BioNetGen repository](https://github.com/RuleWorld/bionetgen):

```text
EGFR(L,CR1) + EGF(R) <-> EGFR(L!1,CR1).EGF(R!1) kp1, km1
EGFR(CR1!+,Y1068~U) -> EGFR(CR1!+,Y1068~P)  kp3
```

**Why rules beat listing species.** The number of species grows combinatorially with sites. A
receptor with 10 phosphorylation sites has 2^10 = 1024 states, over 500,000 once it dimerises,
yet the model needs 22 rules ([Suderman et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6162171/)).
Kappa's static analyser computes over-approximations of reachable species: "A no is a no, and
a yes is a maybe" ([Boutillier et al. 2018](https://doi.org/10.1093/bioinformatics/bty272)).
Network-free simulators (KaSim, NFsim) never build the species list.

**Where they stopped.** Network-free simulation is stochastic and costly, and an ODE semantics
for rules needs extra work ([Feret et al. 2009](https://doi.org/10.1073/pnas.0809908106)).
Neither language has atoms, so neither checks mass balance. Rates are floats.

### Catalyst.jl and the fast simulators

**Idea.** Catalyst ([Loman et al. 2023](https://doi.org/10.1371/journal.pcbi.1011530)) turns a
reaction DSL into a symbolic system, then generates ODE, SDE, jump or hybrid code. From the
[README](https://github.com/SciML/Catalyst.jl):

```julia
model = @reaction_network begin
    kB, S + E --> SE
    kD, SE --> S + E
    kP, SE --> P + E
end
```

**What it got right.** One network, many semantics; symbolic Jacobians and sparsity; network
analysis (linkage classes, deficiency) on the same object. In the authors' benchmark, the
best Julia ODE solver took 0.107 against 154 for BioNetGen and 17.2 for GillesPy2 on the
smallest model (same units, their Table A); for stochastic runs it used faster exact SSA variants
than the others offered. Details of SSA, tau-leaping, ppsim batching and GPU ensembles are in
[simulation and verification](simulation-and-verification.md).

**Where it stopped.** Accuracy is set by tolerances (absolute 10^-9, relative 10^-6 in the
benchmark), not guaranteed. The benchmark is the authors' own; a correction in 2025 fixed a
duplicated panel in the figure ([correction](https://doi.org/10.1371/journal.pcbi.1013175)).

### Proofs about networks: invariants, deficiency, bisimulation, Lean

Covered in depth in [simulation and verification](simulation-and-verification.md). In short:

- Conservation laws are the left null space of the stoichiometric matrix; semi-positive ones
  are computed with integer methods ([Schuster and Höfer 1991](https://doi.org/10.1039/FT9918702561);
  [Soliman 2012](https://doi.org/10.1186/1748-7188-7-15)).
- Deficiency zero plus weak reversibility gives exactly one positive equilibrium per
  compatibility class, for every choice of rates ([Feinberg 1987](https://doi.org/10.1016/0009-2509(87)80099-4)).
- crnt-gym returns `excluded`, `guaranteed`, `possible` or `inconclusive` for a behaviour such
  as bistability, with every `excluded` or `guaranteed` backed by a Lean theorem
  ([crnt-gym](https://github.com/marpaia/crnt-gym)):

```python
crn = cg.CRN(
    species=["A", "B"], reactions=[cg.Reaction({"A": 1}, {"B": 1}), cg.Reaction({"B": 1}, {"A": 1})]
)
v = cg.diagnose(crn, "bistability", backend=backend)
v.verdict  # "excluded"
```

- CRN bisimulation ([Johnson, Dong and Winfree 2019](https://doi.org/10.1016/j.tcs.2018.01.002))
  and pathway decomposition ([Shin, Thachuk and Winfree 2019](https://doi.org/10.1016/j.tcs.2017.10.011))
  decide whether one network implements another, for all initial counts.
- Ripple formalised in Lean the Soloveichik–Cook–Winfree–Bruck universality theorem and Kurtz's
  limit theorem, and found real gaps in published proofs
  ([Chen and Huang 2026](https://arxiv.org/abs/2607.13531)).

### Shorter accounts

- **Kaemika** ([Cardelli 2020](https://arxiv.org/abs/2005.08097)) mixes chemical notation with a
  functional language that generates networks, and simulates lab protocols on a virtual
  microfluidic device. Its stochastic mode is the linear noise approximation, chosen for
  convenience; the author says it should be complemented with other techniques.
- **BIOCHAM 4** ([manual](https://lifeware.inria.fr/biocham4/doc/index.html)) reads one reaction
  model under differential, stochastic, Petri-net and Boolean semantics and checks temporal
  logic specifications. It is the oldest working example of "one network, many semantics".
- **LBS** ([Pedersen and Plotkin 2010](https://homepages.inf.ed.ac.uk/gdp/publications/Lang_Bio_Sys_Design_Spec.pdf))
  added parameterised modules, subtyping and compartments to rule-based models, with a semantics
  parametric in the target (Petri nets, ODEs, CTMCs). It was funded by a Microsoft Research
  scholarship but came from Edinburgh; I found no released implementation.
- **Reactamole** ([Klinge et al. 2024](https://doi.org/10.1007/s11047-024-09982-5)) embeds
  typed CRNs in Haskell as functional reactive signal functions. **MobsPy**
  ([Cravo et al. 2025](https://doi.org/10.1371/journal.pcbi.1013024)) builds "meta-species"
  as Cartesian products of characteristics in Python. **ChemComp**
  ([Agostini et al. 2025](https://doi.org/10.1145/3658617.3703315)) adds an MLIR dialect for
  abstract reactions. I did not run any of them.
- **Balancing tools.** ChemPy balances with SymPy and can return under-determined families.
  Totum's own solver already does exact elimination and rejects a null space of dimension
  above one. A 2025 paper shows the valid balancings form a monoid with a unique Hilbert basis
  of elementary reactions ([Zhang et al. 2025](https://doi.org/10.46793/match.95-3.24225)); see
  [simulation and verification](simulation-and-verification.md).

## What Totum should take

Each item is tied to the evidence above. Code in this section is a **proposal**, not an
existing feature.

1. **A `network` value with a stoichiometric matrix, separate from its semantics.** Today a
   reaction list is only an argument to `simulate`. Catalyst, BIOCHAM and LBS all keep one
   network and offer several readings. Proposal:

   ```python
   # Proposal, not an existing feature.
   burn = network(reaction(2 * hydrogen + oxygen >> 2 * water))
   reachable(burn, start, steps=10)  # today's simulate: exact, rate-free
   stochastic(burn, start, until=quantity("1 s"), seed=1)
   deterministic(burn, start, until=quantity("1 s"))  # an enclosure, never a float
   ```

2. **Structural theorems before rates.** These need no rates, no floats and no proof kernel,
   and they cover every initial state:
   - `invariants(net)`: an integer basis of conservation laws, checked as `w · S = 0`.
   - `deficiency(net)`, `weakly_reversible(net)`, and the deficiency-zero verdict.
   - `noncompetitive(net)`: answers that do not depend on rates.
   - coverability ("can this species ever appear from this start?"), decidable by Karp–Miller.

   The theorem catalogue in [simulation and verification](simulation-and-verification.md)
   gives the exact statements. This **conflicts with the roadmap's** "proving statements for
   all reactions or all step counts ... needs a proof kernel". It does not need one if the
   checker verifies a finite certificate and the meta-theorem (certificate implies the
   statement) is documented once, as `solve` is trusted only through `imbalances`.
3. **Rates as exact quantities on reactions, with the law named.** A `.rate(...)` that takes a
   `Quantity` with units, like ppsim's `.k(0.5)` but checked for dimension by molecularity. Mass
   action by default, other laws explicit, as in Kaemika and BIOCHAM.
4. **Fast paths that are checked, not trusted.** Simulate with machine numbers only to *find*
   a candidate (a steady state, a time course), then verify it exactly or with bounded error:
   an interval Newton step for a steady state, a validated enclosure for an ODE, an exact
   check of the jump chain for a stochastic path. This keeps ADR 0004 and follows the rule
   "do not trust the solver". A float backend whose numbers reach a theorem would **conflict
   with ADR 0004** and should not exist.
5. **Formal species.** CRN theory and molecular programming use species with no formula
   (`X`, `Clock3`, an enzyme). Totum's `reaction()` rejects anything unbalanced in atoms,
   which forbids `A → A + C`. Allowing formal species, whose conservation is checked through
   declared invariants instead of atoms, is needed for every system in this review. It
   **conflicts with the current rule** that `reaction` errors unless balanced; the rule could
   stay for species with formulas.
6. **Mechanism checking.** A mechanism of elementary steps should be checked against the
   overall reaction it claims to implement, by pathway decomposition or CRN bisimulation. This
   is the chemistry version of Nuskell's check.
7. **Rules only after bonds.** Kappa-style patterns need sites and bonds. Under ADR 0005 a species
   is atoms in order, so rules must wait for the bonded structures on the roadmap.

What **not** to copy:

- CRN++'s clock-driven imperative layer: its errors are inherent and unbounded, and its authors
  later moved to rate-independent designs.
- BioNetGen's habit of generating the full network before simulating; it explodes.
- Tolerances posing as accuracy (Catalyst, GillesPy2) and tau-leaping without a bound.
- Gamma's and P systems' semantics (one maximal parallel step at a time), which no chemistry obeys.
- Proof by headline. crnt-lean's own audit found definitions that did not match the papers
  behind kernel-checked theorems ([audit](https://github.com/marpaia/crnt-lean/blob/master/docs/semantic-audit.md)).
  A Totum certificate is only as good as the definition it certifies.

## Open questions

- How to bound the error of a whole stochastic simulation, not one step. Exact SSA is exact in
  distribution, but its waiting times need `exp` and `log`, so each carries a bound; how those
  bounds compose over millions of events is not settled in the literature I read.
- Whether validated ODE enclosures (Lohner, Taylor models) stay narrow enough for stiff
  networks. CAPD reports success up to about 80 variables for short times
  ([Kapela et al. 2021](https://doi.org/10.1016/j.cnsns.2020.105578)); stiff biochemistry may be
  worse.
- Which certificate formats a future proof kernel would accept, so that today's checks can be
  replayed in Lean (crnt-lean's JSON `analyze` contract is one candidate).
- How to model leak and other non-idealities as part of the network rather than as a footnote.
- Whether reachability questions of realistic size are practical: reachability is decidable but
  Ackermann-complete ([Czerwiński and Orlikowski 2021](https://doi.org/10.1109/focs52979.2021.00120)),
  and population thresholds can defeat simulation and model checking
  ([Lathrop et al. 2021](https://doi.org/10.1007/s11047-021-09877-9)).

## Sources

Opened and read in full or in large part unless marked.

- Vasic, Soloveichik, Khurshid. CRN++: Molecular programming language. Natural Computing 19
  (2020). [doi:10.1007/s11047-019-09775-1](https://doi.org/10.1007/s11047-019-09775-1),
  [arXiv:1809.07430](https://arxiv.org/abs/1809.07430); [code](https://github.com/marko-vasic/crnPlusPlus).
- Vasic, Chalk, Luchsinger, Khurshid, Soloveichik. Programming and training rate-independent
  CRNs. PNAS 119 (2022). [doi:10.1073/pnas.2111552119](https://doi.org/10.1073/pnas.2111552119).
- Soloveichik, Cook, Winfree, Bruck. Computation with finite stochastic chemical reaction
  networks. Natural Computing 7 (2008). [doi:10.1007/s11047-008-9067-y](https://doi.org/10.1007/s11047-008-9067-y).
- Chen, Doty, Soloveichik. Deterministic function computation with CRNs.
  [arXiv:1204.4176](https://arxiv.org/abs/1204.4176).
- Chen, Doty, Reeves, Soloveichik. Rate-independent computation in continuous CRNs. J. ACM 70
  (2023). [doi:10.1145/3590776](https://doi.org/10.1145/3590776).
- Soloveichik, Seelig, Winfree. DNA as a universal substrate for chemical kinetics. PNAS 107
  (2010). [doi:10.1073/pnas.0909380107](https://doi.org/10.1073/pnas.0909380107).
- Srinivas et al. Enzyme-free nucleic acid dynamical systems. Science 358 (2017).
  [doi:10.1126/science.aal2052](https://doi.org/10.1126/science.aal2052) (read excerpts).
- Lakin et al. Visual DSD. Bioinformatics 27 (2011). [doi:10.1093/bioinformatics/btr543](https://doi.org/10.1093/bioinformatics/btr543);
  [crn-engine](https://github.com/microsoft/CRN).
- Lakin, Parker, Cardelli, Kwiatkowska, Phillips. DSD devices and probabilistic model checking.
  J. R. Soc. Interface 9 (2012). [doi:10.1098/rsif.2011.0800](https://doi.org/10.1098/rsif.2011.0800).
- Badelt et al. Nuskell. DNA 23 (2017). [doi:10.1007/978-3-319-66799-7_15](https://www.dna.caltech.edu/Papers/Nuskell-LNCS2017.pdf).
- Badelt et al. Peppercorn. J. R. Soc. Interface 17 (2020). [doi:10.1098/rsif.2019.0866](https://doi.org/10.1098/rsif.2019.0866) (not opened; cited by Nuskell).
- Johnson, Dong, Winfree. CRN bisimulation. TCS 765 (2019). [doi:10.1016/j.tcs.2018.01.002](https://doi.org/10.1016/j.tcs.2018.01.002) (abstract).
- Shin, Thachuk, Winfree. Pathway decomposition. TCS (2019). [doi:10.1016/j.tcs.2017.10.011](https://doi.org/10.1016/j.tcs.2017.10.011) (abstract).
- Cardelli. Kaemika app. CMSB 2020. [arXiv:2005.08097](https://arxiv.org/abs/2005.08097).
- Danos, Laneve. Formal molecular biology. TCS 325 (2004). [doi:10.1016/j.tcs.2004.03.065](https://doi.org/10.1016/j.tcs.2004.03.065) (not opened).
- Boutillier et al. The Kappa platform. Bioinformatics 34 (2018). [doi:10.1093/bioinformatics/bty272](https://doi.org/10.1093/bioinformatics/bty272).
- Feret et al. Internal coarse-graining of molecular systems. PNAS 106 (2009). [doi:10.1073/pnas.0809908106](https://doi.org/10.1073/pnas.0809908106).
- Faeder, Blinov, Hlavacek. Rule-based modeling with BioNetGen (2009). [doi:10.1007/978-1-59745-525-1_5](https://doi.org/10.1007/978-1-59745-525-1_5) (not opened).
- Sneddon, Faeder, Emonet. NFsim. Nature Methods 8 (2011). [doi:10.1038/nmeth.1546](https://doi.org/10.1038/nmeth.1546) (not opened).
- Suderman et al. Generalizing Gillespie's direct method (2018). [PMC6162171](https://pmc.ncbi.nlm.nih.gov/articles/PMC6162171/).
- Pedersen, Plotkin. A language for biochemical systems (2008). [doi:10.1007/978-3-540-88562-7_9](https://doi.org/10.1007/978-3-540-88562-7_9).
- Fages, Hemery, Soliman. BIOCHAM compilation pipeline. ACM CCA 58 (2024). [doi:10.1145/3712023.3712024](https://doi.org/10.1145/3712023.3712024).
- Loman et al. Catalyst. PLoS Comput. Biol. 19 (2023). [doi:10.1371/journal.pcbi.1011530](https://doi.org/10.1371/journal.pcbi.1011530).
- Klinge et al. Reactamole. Natural Computing (2024). [doi:10.1007/s11047-024-09982-5](https://doi.org/10.1007/s11047-024-09982-5) (abstract).
- Cravo et al. MobsPy. PLoS Comput. Biol. 21 (2025). [doi:10.1371/journal.pcbi.1013024](https://doi.org/10.1371/journal.pcbi.1013024) (abstract).
- Agostini et al. ChemComp. ASP-DAC 2025. [doi:10.1145/3658617.3703315](https://doi.org/10.1145/3658617.3703315) (abstract).
- Arpaia. crnt-lean (2026). [doi:10.5281/zenodo.21288080](https://doi.org/10.5281/zenodo.21288080);
  [repo](https://github.com/marpaia/crnt-lean); [crnt-gym](https://github.com/marpaia/crnt-gym).
- Chen, Huang et al. Ripple (2026). [arXiv:2607.13531](https://arxiv.org/abs/2607.13531).
- Kurtz. Stochastic and deterministic models for chemical reactions. J. Chem. Phys. 57 (1972).
  [doi:10.1063/1.1678692](https://doi.org/10.1063/1.1678692) (not opened).
- Feinberg. Deficiency zero and deficiency one theorems. Chem. Eng. Sci. 42 (1987).
  [doi:10.1016/0009-2509(87)80099-4](https://doi.org/10.1016/0009-2509(87)80099-4) (not opened).
- Further sources for the two companion files are listed in each.
