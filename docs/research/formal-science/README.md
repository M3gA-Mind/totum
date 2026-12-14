# Proving things about the physical world

Proof assistants, solvers and verified numerics applied to physics and chemistry: what they
prove, how they bound error, and what Totum should take from them.

## Summary

- **Lean 4 has won the physics library race.** PhysLean (formerly HepLean) was renamed
  Physlib in 2026, absorbed Lean-QuantumInfo, and moved under `leanprover-community`. It has
  units, thermodynamics, stat mech, QFT and quantum information, and found a real error in a
  20-year-old physics paper ([Tooby-Smith 2026](https://arxiv.org/abs/2603.08139)). Isabelle,
  Coq/Rocq and HOL Light did earlier, narrower work that is mostly dormant.
- **Chemistry is thin everywhere.** The only sustained chemistry effort is Josephson's group
  (Langmuir and BET adsorption, gas laws, Lennard-Jones energies, dimensional analysis). Their
  executable code runs on floats that the proofs never cover.
- **Every system that both proves and computes has two halves**: exact real numbers in the
  proofs and some rounded type when running. The bridge between them is the weak point:
  LeanLJ trusts a hand-written type class; VeriPhy uses machine-word intervals; Arb, Gappa,
  CoqInterval and Mathlib's `dyadic_interval` use proved interval enclosures.
- **Totum's ball arithmetic is sound in its arithmetic.** I fuzzed `exp`, `log`, `sin`,
  `cos`, `sqrt` and `pi` against 1200-bit mpmath on 3000 random arguments, each exact and
  with an error, and found no escapes. It
  is about 30 times slower than Arb at the same precision, and its bounds are a little
  tighter. The soundness hole is elsewhere: plain Python `/` on two ints makes a float the
  checker never sees, so `assert 1 / 10 + 2 / 10 > 3 / 10` passes. See
  [error-bounds-audit.md](error-bounds-audit.md).
- **Treating three standard uncertainties as a hard bound is a modelling choice, not a
  guarantee.** CODATA itself had to stretch the uncertainties of G by a factor of 3.9; before
  that, one measurement sat 7.7 of its own standard uncertainties away. Say so on every
  theorem that uses a measured number.
- **Recommendation:** stay computational, but make results checkable outside Python. Stage 1:
  fix the float hole and audit the arithmetic against an independent library. Stage 2: export
  closed theorems as Lean 4 goals over the reals and discharge them with Mathlib's
  `norm_num` and interval tactics, in an optional CI job. Stage 3: prove laws for all inputs
  in a range, with interval certificates checked in Lean. Do not build a kernel of our own.
  Details and costs are in [proof-paths.md](proof-paths.md).

## Systems compared

"Maintained" is judged from the last push or release I could see on 2026-12-10.

| System | Year | Describes | Runs as | License | Maintained | Link |
| --- | --- | --- | --- | --- | --- | --- |
| Physlib (was HepLean, PhysLean) | 2024 | HEP, QFT, units, thermo, stat mech, quantum info | Lean 4 + Mathlib proofs; little is executable | Apache-2.0 | Yes: pushed 2026-12-10; Lean v4.35.0 badge | [repo](https://github.com/leanprover-community/physlib) |
| Lean-QuantumInfo | 2024 | finite-dimensional quantum information | Lean 4 proofs | Apache-2.0 | Merged into Physlib, March 2026 | [repo](https://github.com/Timeroot/Lean-QuantumInfo) |
| LeanChemicalTheories | 2022 | adsorption, gas laws, kinematics | Lean 3 proofs | none stated | No: Lean 3, last push 2024-03-12 | [repo](https://github.com/ATOMSLab/LeanChemicalTheories) |
| LeanLJ | 2024 | Lennard-Jones energies in a periodic box | Lean 4 proofs over ℝ, execution over `Float` | Apache-2.0 | Quiet: last push 2025-07-14 | [repo](https://github.com/ATOMSLab/LeanLJ) |
| LeanDimensionalAnalysis | 2025 | dimensions, SI units, Buckingham Pi | Lean 4 | Apache-2.0 | Quiet: last push 2025-09-12 | [repo](https://github.com/ATOMSLab/LeanDimensionalAnalysis) |
| SciLean | 2021 | AD, arrays, ODEs, optimisation | Lean 4, compiled, OpenBLAS | Apache-2.0 | Slow: last push 2026-02-18; "early stage" | [repo](https://github.com/lecopivo/SciLean) |
| ThermodynamicsLean | 2025 | Lieb-Yngvason axioms, entropy | Lean 4 proofs | Apache-2.0 | One author; last push 2026-01-01 | [repo](https://github.com/or4nge19/ThermodynamicsLean) |
| LeanCert | 2026 | interval bounds, roots, integrals | Lean 4 tactic, certificate checker | Apache-2.0 | Yes: pushed 2026-12-04 | [repo](https://github.com/alerad/leancert) |
| Isabelle `Physical_Quantities` | 2020 | ISQ and SI as types | Isabelle/HOL | BSD | Kept building with AFP (document dated 2026-02-06) | [AFP](https://isa-afp.org/entries/Physical_Quantities.html) |
| Isabelle Marries Dirac, CHSH, Tsirelson | 2020-23 | quantum circuits, Bell, Tsirelson | Isabelle/HOL | BSD | Kept building with AFP | [AFP](https://isa-afp.org/entries/Isabelle_Marries_Dirac.html) |
| Schutz spacetime; Stannett-Németi | 2014-22 | axiomatic special relativity | Isabelle/HOL | BSD | Finished research artefacts | [JAR](https://doi.org/10.1007/s10817-022-09643-1) |
| Wave equation proof | 2013 | 1D wave equation C program, method and round-off error | Frama-C, Coq, Gappa | research code | Finished | [JAR](https://doi.org/10.1007/s10817-012-9255-4) |
| Flocq, Gappa, CoqInterval | 2010-16 | IEEE floats; bounds with proofs | Coq/Rocq libraries and tactic; Gappa emits Coq proofs | LGPL family | Release dates not checked | [ARITH 2021](https://doi.org/10.1109/ARITH51176.2021.00031) |
| coq-robot | 2017 | rigid-body kinematics | Rocq + MathComp | LGPL-2.1+ | Yes: supports Rocq 9.0 | [repo](https://github.com/affeldt-aist/coq-robot) |
| Concordia HOL Light optics, biology | 2009-17 | ray, wave, EM and quantum optics; reaction kinetics | HOL Light | research code | No activity found after 2017 | [MCS 2014](https://doi.org/10.1007/s11786-014-0175-z) |
| KeYmaera X | 2015 | hybrid systems in differential dynamic logic | Scala prover with small LCF kernel | open source | Yes: 5.1.2, 2025-07-03 | [repo](https://github.com/LS-Lab/KeYmaeraX-release) |
| Flow* | 2013 | nonlinear hybrid reachability | C++, Taylor models | open source | Not checked | [CAV](https://doi.org/10.1007/978-3-642-39799-8_18) |
| CORA | 2015 | reachability, zonotopes | MATLAB | GPL-3.0 | Yes: v2026.1.0, 2026-06-09 | [repo](https://github.com/TUMcps/CORA) |
| JuliaReach | 2019 | reachability, lazy sets | Julia | MIT | Yes: v0.33.2, 2026-12-08 | [repo](https://github.com/JuliaReach/ReachabilityAnalysis.jl) |
| dReal | 2013 | nonlinear real SMT with δ | C++ | Apache-2.0 | Weak: last release 2021-06 | [repo](https://github.com/dreal/dreal4) |
| Z3 | 2008 | SMT incl. nonlinear real arithmetic | C++ | MIT-style | Yes: nightly 2026-12-10 | [repo](https://github.com/Z3Prover/z3) |
| Arb (now in FLINT) | 2012 | arbitrary-precision ball arithmetic | C | LGPL-3.0 | Yes: FLINT 3.6.0, 2026-06-29 | [repo](https://github.com/flintlib/flint) |
| IEEE 1788 | 2015 | interval arithmetic standard | specification | IEEE | 1788-2015 inactive since 2026-03-26; 1788.1-2017 active | [IEEE](https://standards.ieee.org/ieee/1788/4431/) |
| Herbie | 2015 | rewrites floats for accuracy | Racket | MIT-style | Yes: v2.3, 2026-07-31 | [repo](https://github.com/herbie-fp/herbie) |
| FPTaylor | 2015 | rigorous round-off bounds | OCaml; HOL Light certificates | MIT | No: last release 2020 | [repo](https://github.com/soarlab/FPTaylor) |
| Daisy | 2018 | float and fixed-point error analysis | Scala | Apache-2.0 | Some: pushed 2026-09-03 | [repo](https://github.com/malyzajko/daisy) |
| CompCert | 2008 | verified C compiler | Coq-extracted OCaml | non-commercial | Yes: v3.18, 2026-08-30 | [repo](https://github.com/AbsInt/CompCert) |

## The systems that matter most

### Physlib (HepLean, then PhysLean)

Joseph Tooby-Smith started HepLean in 2024 to "digitalise" high energy physics in Lean 4
([CPC 2024](https://doi.org/10.1016/j.cpc.2024.109457)). It became PhysLean, and in March
2026 merged with Lean-QuantumInfo to become Physlib under `leanprover-community`
([Lean-QuantumInfo README](https://github.com/Timeroot/Lean-QuantumInfo)). The repository now
has folders for classical mechanics, electromagnetism, fluids, optics, QFT, relativity,
statistical mechanics, thermodynamics and units, plus a `PhyslibAlpha` area with lighter
review for "human- or AI-generated contributions"
([README](https://github.com/leanprover-community/physlib)).

Its units are a theorem about rescaling, not a runtime tag. A statement is "dimensionally
correct" if it is unchanged when every unit is changed
([`Physlib/Units/Examples.lean`](https://github.com/leanprover-community/physlib/blob/master/Physlib/Units/Examples.lean)):

```lean
def EnergyMassWithDimNot (m : WithDim M𝓭 ℝ) (E : WithDim (M𝓭 * L𝓭 * L𝓭 * T𝓭⁻¹ * T𝓭⁻¹) ℝ)
    (c : WithDim (L𝓭 * T𝓭⁻¹) ℝ) : Prop :=
  E.1 = m.1 * c.1

lemma energyMassWithDimNot_not_isDimensionallyCorrect :
    ¬ IsDimensionallyCorrect EnergyMassWithDimNot := by
```

**Got right.** One shared library, reviewed like Mathlib, instead of many one-off proofs
([Tooby-Smith 2025](https://doi.org/10.1002/advs.202517294)). Results that matter to
physicists: Wick's theorem in 52 files with 929 lemmas
([arXiv:2505.07939](https://arxiv.org/abs/2505.07939)), index notation
([arXiv:2411.07667](https://arxiv.org/abs/2411.07667)), and a counterexample showing that the
main stability theorem of a widely cited 2006 two-Higgs-doublet paper is false
([arXiv:2603.08139](https://arxiv.org/abs/2603.08139)). That paper calls it, as far as the
author knows, the first non-trivial error in a physics paper found by formalization.

**Where it stops.** It works over ℝ and is mostly not executable. The units file says so
directly: other Lean unit libraries "allow for or work in Floats, allowing computability and
the use of `#eval`. This is currently not possible with the more theoretical implementation
here." Chemistry is absent. A 2026 position paper by its lead and collaborators names the
deeper limit: "a checked proof does not establish that its definitions faithfully capture
the intended physics" ([arXiv:2610.14059](https://doi.org/10.48550/arxiv.2610.14059), abstract
read).

### Josephson's group: chemical physics, LeanLJ, dimensional analysis

[Bobbin et al. (Digital Discovery 2024)](https://doi.org/10.1039/d3dd00077j) formalized the
Langmuir and BET adsorption isotherms and built gas laws and kinematics on shared
definitions, in Lean 3. Lean wrote the hidden assumptions down
([`langmuir_kinetics.lean`](https://github.com/ATOMSLab/LeanChemicalTheories/blob/main/src/adsorption/langmuir_kinetics.lean)):

```lean
theorem Langmuir_single_site_old
(Pₐ k_ad k_d A S : ℝ)
(hreaction : let r_ad := k_ad*Pₐ*S, r_d := k_d*A in r_ad = r_d)
(hS : S ≠ 0)
(hk_d : k_d ≠ 0)
```

The file header lists `S ≠ 0` and `k_d ≠ 0` as "Constraints generated by Lean".

LeanLJ ([Ugwuanyi et al., Mol. Phys. 2025](https://doi.org/10.1080/00268976.2025.2539421))
then computed Lennard-Jones energies in periodic boxes and matched the NIST benchmark. Each
function is written once over a `RealLike` type class and instantiated for `ℝ` (proofs) and
`Float` (execution) ([`Instance.lean`](https://github.com/ATOMSLab/LeanLJ/blob/main/LeanLJ/Instance.lean)).
The authors list what is still trusted: Lean "does not check to ensure that RealLike links
the correct Float- and Real-type functions", and input parameters are unchecked. Rounding
error is not bounded at all. The 2025 dimensional analysis preprint
([arXiv:2509.13142](https://arxiv.org/abs/2509.13142)) adds dimensions as maps from base
dimensions to exponents, proves they form an abelian group, and proves Buckingham Pi. Their
lab lists a 2026 follow-up, LeanBET ([publications](https://atomslab.github.io/publications/);
not opened).

**Got right.** Chemistry as a network of definitions, and proofs that expose assumptions.
**Where it stops.** Small scope, a Lean 3 codebase left behind, and an unverified bridge from
ℝ to `Float`. Totum already does better on that bridge: its numbers carry proved-by-design
bounds. It does worse on the other side: it proves nothing about all inputs.

### Lean-QuantumInfo and the generalized quantum Stein's lemma

Meiburg, Lessa and Soldati formalized the Hayashi-Yamasaki proof of the generalized quantum
Stein's lemma, a theorem whose original 2010 proof had a gap
([arXiv:2510.08672](https://arxiv.org/abs/2510.08672)). The paper's arguments were done in
October 2025 with a few standard facts left as axioms; the repository says those were
finished in April 2026 ([README](https://github.com/Timeroot/Lean-QuantumInfo)), with about
2143 theorems in 38,105 lines. I did not check the final proof for remaining `sorry`.

**Got right.** Picking one hard, contested theorem as a target, which forced a usable
library. **Where it stops.** Finite dimensions only, by choice.

### Interval and ball arithmetic: Arb, IEEE 1788, Taylor models

Arb stores a real as a midpoint and a radius: `[m ± r]`, with only `m` at full precision
([Johansson, arXiv:1611.02831](https://arxiv.org/abs/1611.02831)). That is the same design as
Totum's `Quantity(value, dimension, error)`. Arb was merged into FLINT 3.0 in 2023
([FLINT 3.0 notes](https://flintlib.org/doc/history/flint3/v3-0.html)). Its README's
example shows the habit Totum lacks: retry at doubled precision until the answer is
accurate enough ([flintlib/arb](https://github.com/flintlib/arb)):

```c
for (prec = 64; ; prec *= 2)
{
    arb_const_pi(x, prec);
    ...
    if (arb_rel_accuracy_bits(y) >= 53)
        break;
}
```

IEEE 1788-2015 standardised endpoint intervals with "decorations" that record whether a
function was defined and continuous on its input. It went inactive on 2026-03-26; the
simplified 1788.1-2017 remains active ([IEEE SA](https://standards.ieee.org/ieee/1788/4431/)).
Taylor models (Berz and Makino; used by Flow*, CORA and FPTaylor) and affine arithmetic keep a
polynomial or linear part plus an interval remainder, so `x - x` is exactly zero. Plain
balls cannot do that.

**Got right.** Guarantees that compose, cheaply. **Where it stops.** Balls lose correlation
between variables (the dependency problem), so bounds widen on long calculations. Arb's
answer is more precision; Taylor models' answer is to carry symbols.

### Coq/Rocq: Flocq, Gappa, CoqInterval and the wave equation

The most complete verified scientific program is still the 1D acoustic wave equation solver
of [Boldo et al. (JAR 2013)](https://doi.org/10.1007/s10817-012-9255-4). It proves three
things about one C program: the numerical scheme converges at order 2 (about 5000 lines of
Coq), the round-off error stays bounded (with Gappa called from Coq), and the program has no
overflow or out-of-bounds access (Frama-C). One lemma about Jacobi polynomials remained an
axiom. Gappa emits a Coq proof for each bound it finds
([de Dinechin et al., IEEE TC 2011](https://doi.org/10.1109/TC.2010.128)); CoqInterval proves
bounds on univariate expressions with Taylor models computed inside Coq's logic
([Martin-Dorel and Melquiond, JAR 2016](https://doi.org/10.1007/s10817-015-9350-4)).

**Got right.** Method error and round-off error are separate, and both are proved.
**Where it stops.** It took six experts to verify one small solver. That is why nobody has
repeated it for a chemistry code.

### KeYmaera X and VeriPhy

KeYmaera X proves safety of hybrid systems in differential dynamic logic. All soundness
rests on a kernel of "about 1700 lines of Scala" with 49 axioms and uniform substitution;
tactics outside it cannot break soundness
([Fulton et al., CADE 2015](https://doi.org/10.1007/978-3-319-21401-6_36)). VeriPhy carries a
proof down to machine code: the model's reals become machine-word intervals, a verified
monitor checks at runtime that the physical world still matches the model, and KeYmaera X
itself was cross-verified in Isabelle ([Bohrer et al., PLDI 2018](https://doi.org/10.1145/3192366.3192406)).

**Got right.** A small kernel with untrusted search around it, and a runtime monitor for the
one thing that cannot be proved: that the model fits the world. **Where it stops.** Control
and safety, not chemistry; proofs still need human loop invariants.

### Mathlib's own numerics

Mathlib now has the pieces a Totum exporter would need. I confirmed these declarations in
the lemmagraph index of Mathlib (revision `e47bb54`):

- `Real.exp_bound`, `Real.sin_bound`, `Real.cos_bound`: Taylor remainders for |x| ≤ 1.
- `Real.sum_range_sub_log_div_le`: the error of the series for ½ log((1+x)/(1−x)), which is
  the series that Totum's `log` uses.
- `Real.pi_gt_d6`, `Real.pi_lt_d20`, `Real.exp_one_lt_d9`, `Real.log_two_near_10`.
- `Mathlib.Meta.NormNum.evalRealSqrt`: `norm_num` evaluates `Real.sqrt`.
- `Inclusion.dyadicInterval`: the `dyadic_interval` tactic, which "proves real number
  equalities, inequalities and interval memberships by approximating as an interval of
  dyadic rational numbers", with `Inclusion.IntervalDyadicReal.exp`, `.log` and `.sqrt`.
- `CHSH_inequality_of_comm` and `tsirelson_inequality`: Bell's bound of 2 for commuting
  observables and Tsirelson's 2√2, for all CHSH tuples in an ordered *-algebra.

Outside Mathlib, LeanCert (2026) proves bounds such as `Real.log 2 < 7 / 10` and
`∀ x ∈ Set.Icc 0 1, Real.exp x * Real.cos x ≤ 3` by checking an untrusted certificate, with a
choice of kernel-only or `native_decide` trust ([README](https://github.com/alerad/leancert)).
FloatLib (2026) adds IEEE formats and an `interval` tactic that uses affine arithmetic to get
`x * (1 - x) ≤ 1/3` where plain intervals fail ([arXiv:2609.19352](https://arxiv.org/abs/2609.19352)).
I could not run any of these tactics here: no local Mathlib build has them.

### Isabelle, HOL Light and older formal physics

Isabelle's `Physical_Quantities` puts the ISQ and SI into the type system: quantities are
indexed by dimension types, so only quantities of one dimension can be equated
([Foster and Wolff, AFP 2020](https://isa-afp.org/entries/Physical_Quantities.html)). Isabelle
Marries Dirac formalized no-cloning and teleportation; Echenim and Mhalla formalized the
CHSH inequality, its violation and Tsirelson's bound ([JAR 2023](https://doi.org/10.1007/s10817-023-09689-9)).
Schutz's axioms for Minkowski spacetime were mechanised, with corrections to Schutz's prose
([Schmoetten et al., JAR 2022](https://doi.org/10.1007/s10817-022-09643-1)).

Concordia's Hardware Verification Group formalized ray, wave, electromagnetic and quantum
optics in HOL Light, with Snell's law, Fresnel's equations and resonator stability
([Khan-Afshar et al., MCS 2014](https://doi.org/10.1007/s11786-014-0175-z)). Rashid, Hasan,
Siddique and Tahar formalized reaction kinetics and the Zsyntax pathway logic, ported from
HOL4 to HOL Light ([PLOS One 2017](https://doi.org/10.1371/journal.pone.0180179)). Their
method is the one Totum should note: a kinetic model's ODEs are built from stoichiometric
matrices, and a proposed closed-form solution is proved to satisfy them. I found no later
releases.

### Real-number SMT and reachability

dReal answers `unsat` or `δ-sat`: either the formula is false, or a version of it loosened by
δ is satisfiable ([Gao, Avigad, Clarke, IJCAR 2012](https://doi.org/10.1007/978-3-642-31365-3_23)).
Only `unsat` is a proof, which is the right shape for "no state breaks this law". Its last
release was in 2021. Z3 decides polynomial real arithmetic exactly but not `exp` or `sin`.
Flow*, CORA and JuliaReach over-approximate the states an ODE can reach, with Taylor models,
zonotopes and support functions ([Flow*](https://doi.org/10.1007/978-3-642-39799-8_18),
[CORA](https://mediatum.ub.tum.de/download/1280439/1280439.pdf),
[JuliaReach](https://doi.org/10.1145/3302504.3311804)). This is what a rate-based `simulate`
would need in order to stay inside Totum's rules.

### Floating-point analysis: Herbie, FPTaylor, Daisy, CompCert

These matter if Totum ever compiles to floats for speed. Herbie rewrites expressions to
be more accurate but estimates error by sampling, so it proves nothing
([PLDI 2015](https://doi.org/10.1145/2737924.2737959)). FPTaylor bounds round-off with
symbolic Taylor expansions and emits HOL Light certificates, and was tighter than Gappa and
four other tools on most of 24 benchmarks ([TOPLAS 2018](https://doi.org/10.1145/3230733)).
Daisy gathers these analyses in one framework ([TACAS 2018](https://doi.org/10.1007/978-3-319-89960-2_15)).
CompCert guarantees that compilation preserves meaning, so a bound proved on source code
holds for the binary.

### Briefly

- **Lieb-Yngvason.** Entropy derived from six axioms about adiabatic accessibility
  ([Phys. Rep. 1999](https://doi.org/10.1016/S0370-1573(98)00082-9)). A one-author Lean 4
  project claims the cancellation law and entropy construction are done
  ([ThermodynamicsLean](https://github.com/or4nge19/ThermodynamicsLean)); its README says
  "partial/ongoing", and I did not check for `sorry`.
- **Hilbert's sixth problem.** Deng, Hani and Ma derived the Boltzmann equation from hard
  spheres for long times and then the Euler and Navier-Stokes-Fourier equations
  ([arXiv:2503.01800](https://arxiv.org/abs/2503.01800)); the Boltzmann part is to appear in
  Annals ([Annals](https://annals.math.princeton.edu/articles/22284)). Kenig's 2026 survey
  says Deng received a Fields Medal at ICM 2026 ([arXiv:2609.14766](https://arxiv.org/abs/2609.14766)).
  Nothing of it is formalized. It shows how far "derive the macroscale from the microscale"
  is from Totum's map, where each layer's law is taken as given.
- **No-go theorems.** Bell/CHSH and Tsirelson exist in Mathlib and Isabelle. Kochen-Specker
  and Gleason appear only in 2026 Zenodo preprints by single authors who say they worked with
  language models ([Gleason](https://doi.org/10.5281/zenodo.21323680),
  [Bell/KS](https://doi.org/10.5281/zenodo.24027301)); unreviewed.
- **Units-of-measure types.** Kennedy's dimension types infer units with unification over
  abelian groups ([ESOP 1994](https://doi.org/10.1007/3-540-57880-3_23)) and give theorems
  for free about scaling ([POPL 1997](https://doi.org/10.1145/263699.263761)); F# ships them.
  A survey of 38 unit libraries found people avoid them as "cumbersome" and slow
  ([McKeever et al. 2021](https://doi.org/10.1002/spe.2926)).
- **Coq robotics.** Rigid-body transformations, screw motions and SCARA kinematics in Rocq
  with MathComp ([Affeldt and Cohen, CPP 2017](https://doi.org/10.1145/3018610.3018629)).
- **SciLean.** Lean as a fast scientific language with symbolic AD; still "a proof of
  concept" by its README. Its lesson is that Lean can be the runtime, not only the checker.

### AI provers applied to science

AlphaProof reached silver-medal level at IMO 2024 with days of test-time RL per problem, and
its authors say extending it to research mathematics "requires moving beyond pure problem
solving to theory building" ([Nature 2025](https://doi.org/10.1038/s41586-025-09833-y)). In
physics the numbers are lower and the benchmarks young:

- LeanPhysBench (200 statements): best pass@16 was 40.0% for Gemini 2.5 Pro with its own
  library in context, 6.67% without; math-specialised provers did worse than general models
  ([Lean4PHYS, ICLR 2026](https://proceedings.iclr.cc/paper_files/paper/2026/file/2821de2dc3501f55732e59d053e9e0cb-Paper-Conference.pdf)).
  Its library is also called "PhysLib", unrelated to `leanprover-community/physlib`.
- PhysProver, trained on PhysLean theorems, reached 36.4% pass@16 on its own test set, 2.4
  points over its base model ([EMNLP Findings 2026](https://aclanthology.org/2026.findings-emnlp.565.pdf)).
- AxQM: 1019 tasks from Nielsen and Chuang, graded by the Lean kernel
  ([arXiv:2609.05157](https://doi.org/10.48550/arxiv.2609.05157), abstract only).
- FormalScience names the failure that matters for physics: "semantic drift", where a
  statement compiles but no longer says what the physics said
  ([arXiv:2604.23002](https://arxiv.org/abs/2604.23002)).

None of these reports independent replication. Everything above is the authors' own
measurement.

## What Totum should take

1. **Fix the float hole before anything else.** Integer `/` makes floats the literal check
   cannot see; a false claim about rationals passes. Reproduction and options are in
   [error-bounds-audit.md](error-bounds-audit.md#a-soundness-hole-floats-from-integer-division).
   This conflicts with nothing; it enforces the existing "a float may only appear when
   printing" rule.
2. **Keep ball arithmetic; borrow Arb's habits, not its code.** Retry at higher precision when
   a comparison is undecided, before raising. Report bits of accuracy. Arb as a dependency
   would break the no-runtime-dependency rule and needs an ADR; as an optional test-only
   oracle it does not.
3. **Separate the two meanings of a theorem.** Say in the output whether a theorem used
   measured numbers, and so holds only "if every true value is within 3 standard
   uncertainties". ADR 4 already says results are conditional; the checker does not show it.
   Evidence: CODATA's expansion factor of 3.9 for G ([CODATA 2022](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf)).
4. **Make `agrees`-based laws visible.** 131 calls to `agrees` in `src/lib/` and `examples/`
   mean many laws pass more easily as error grows. A theorem that passes only by `agrees`
   should be reported as "consistent", not "true". Proposal, not a feature:

   ```python
   @theorem(consistent=True)  # proposal: the checker labels this result "consistent with"
   def the_bohr_radius_follows():
       return agrees(bohr_radius, measured("5.29177210544(82)e-11 m", "CODATA 2022"))
   ```

5. **Export, do not re-implement, proof.** Follow LeanLJ's split, done more safely: one
   Totum theorem becomes one Lean statement over ℝ, closed by `norm_num` and
   `dyadic_interval`. The ball computation already done in Python can become the certificate
   that LeanCert-style checkers verify. See [proof-paths.md](proof-paths.md).
6. **Dimensional correctness is the cheapest "for all" theorem.** Physlib and Kennedy define it
   as invariance under change of units. Totum could check it itself, symbolically, by
   evaluating a law once with each base unit rescaled by a fresh prime factor. That proves
   homogeneity of the computation path taken, not of every branch, so say which.
7. **Do not copy:** Physlib's ℝ-only units (not executable), LeanLJ's unchecked `RealLike`
   bridge, Herbie's sampled error (unsound for Totum's purpose), dReal's `δ-sat` as if it
   were a proof, and a home-made kernel (KeYmaera X's is small only because the logic is
   narrow; a real-analysis kernel needs Mathlib-sized libraries).

## Open questions

- How to bound **model error**, not only arithmetic error. The wave equation proof did it for
  one scheme; nothing does it for the approximations in `src/lib/` (ideal gas, Bohr model).
  A law's `when=` range is the place, but no system shows how to attach a proved error to it.
- What a measured constant **is** in a proof. Options: a hypothesis (`G ∈ [a, b]`), a
  probability statement, or an axiom. None of the surveyed systems handles CODATA
  correlations, which matter when two correlated constants meet.
- Whether a Python-to-Lean exporter can be trusted more than Python. The exporter becomes
  part of the trusted base, as LeanLJ's `RealLike` did.
- Whether AI provers will close the gap. Benchmarks are about a year old, saturate on easy
  items, and score low on hard ones; none tests chemistry.
- How to prove things about `simulate` with rates. That is reachability for an ODE: Flow* or
  CORA can over-approximate it, but certificates from them are not checked by any kernel.

## Sources

Primary sources opened unless marked.

- Tooby-Smith, HepLean, CPC 2024, [doi:10.1016/j.cpc.2024.109457](https://doi.org/10.1016/j.cpc.2024.109457); index notation, [arXiv:2411.07667](https://arxiv.org/abs/2411.07667); Wick's theorem, [arXiv:2505.07939](https://arxiv.org/abs/2505.07939); 2HDM error, [arXiv:2603.08139](https://arxiv.org/abs/2603.08139); perspective, [doi:10.1002/advs.202517294](https://doi.org/10.1002/advs.202517294).
- Krippendorf, Sarra, Tooby-Smith, AI-assisted physics and formalization, [arXiv:2610.14059](https://doi.org/10.48550/arxiv.2610.14059) (abstract only); SU(5) model building, [arXiv:2603.28406](https://arxiv.org/abs/2603.28406) (abstract only).
- Physlib repository, [github.com/leanprover-community/physlib](https://github.com/leanprover-community/physlib).
- Bobbin et al., Digital Discovery 3 (2024) 264, [doi:10.1039/d3dd00077j](https://doi.org/10.1039/d3dd00077j); dimensional analysis, [arXiv:2509.13142](https://arxiv.org/abs/2509.13142).
- Ugwuanyi et al., LeanLJ, Mol. Phys. 2025, [doi:10.1080/00268976.2025.2539421](https://doi.org/10.1080/00268976.2025.2539421), [arXiv:2505.09095](https://arxiv.org/abs/2505.09095).
- Meiburg, Lessa, Soldati, generalized quantum Stein's lemma, [arXiv:2510.08672](https://arxiv.org/abs/2510.08672).
- Johansson, Arb, [arXiv:1611.02831](https://arxiv.org/abs/1611.02831); FLINT 3.0 notes, [flintlib.org](https://flintlib.org/doc/history/flint3/v3-0.html).
- IEEE 1788-2015 and 1788.1-2017, [standards.ieee.org](https://standards.ieee.org/ieee/1788/4431/).
- Boldo et al., wave equation, JAR 50 (2013) 423, [doi:10.1007/s10817-012-9255-4](https://doi.org/10.1007/s10817-012-9255-4).
- Boldo and Melquiond, Flocq, ARITH 2011, [doi:10.1109/ARITH.2011.40](https://doi.org/10.1109/ARITH.2011.40); Flocq and Gappa, [doi:10.1109/ARITH51176.2021.00031](https://doi.org/10.1109/ARITH51176.2021.00031).
- de Dinechin, Lauter, Melquiond, Gappa, IEEE TC 60 (2011), [doi:10.1109/TC.2010.128](https://doi.org/10.1109/TC.2010.128).
- Martin-Dorel and Melquiond, CoqInterval, JAR 57 (2016), [doi:10.1007/s10817-015-9350-4](https://doi.org/10.1007/s10817-015-9350-4).
- Affeldt and Cohen, CPP 2017, [doi:10.1145/3018610.3018629](https://doi.org/10.1145/3018610.3018629).
- Foster and Wolff, Physical_Quantities, [AFP](https://isa-afp.org/entries/Physical_Quantities.html); Bordg et al., [AFP](https://isa-afp.org/entries/Isabelle_Marries_Dirac.html); Echenim and Mhalla, [doi:10.1007/s10817-023-09689-9](https://doi.org/10.1007/s10817-023-09689-9); Schmoetten et al., [doi:10.1007/s10817-022-09643-1](https://doi.org/10.1007/s10817-022-09643-1); Stannett and Németi, [doi:10.1007/s10817-013-9292-7](https://doi.org/10.1007/s10817-013-9292-7) (abstract only).
- Khan-Afshar et al., MCS 8 (2014) 39, [doi:10.1007/s11786-014-0175-z](https://doi.org/10.1007/s11786-014-0175-z) (preprint); Rashid et al., PLOS One 2017, [doi:10.1371/journal.pone.0180179](https://doi.org/10.1371/journal.pone.0180179).
- Fulton et al., KeYmaera X, CADE 2015, [doi:10.1007/978-3-319-21401-6_36](https://doi.org/10.1007/978-3-319-21401-6_36); Bohrer et al., VeriPhy, PLDI 2018, [doi:10.1145/3192366.3192406](https://doi.org/10.1145/3192366.3192406).
- Gao, Avigad, Clarke, δ-complete procedures, [doi:10.1007/978-3-642-31365-3_23](https://doi.org/10.1007/978-3-642-31365-3_23); Gao, Kong, Clarke, dReal, CADE 2013, [doi:10.1007/978-3-642-38574-2_14](https://doi.org/10.1007/978-3-642-38574-2_14).
- Chen, Ábrahám, Sankaranarayanan, Flow*, CAV 2013, [doi:10.1007/978-3-642-39799-8_18](https://doi.org/10.1007/978-3-642-39799-8_18); Althoff, CORA 2015, [PDF](https://mediatum.ub.tum.de/download/1280439/1280439.pdf); Bogomolov et al., JuliaReach, HSCC 2019, [doi:10.1145/3302504.3311804](https://doi.org/10.1145/3302504.3311804).
- Panchekha et al., Herbie, [doi:10.1145/2737924.2737959](https://doi.org/10.1145/2737924.2737959); Solovyev et al., FPTaylor, [doi:10.1145/3230733](https://doi.org/10.1145/3230733); Darulova et al., Daisy, [doi:10.1007/978-3-319-89960-2_15](https://doi.org/10.1007/978-3-319-89960-2_15).
- LeanCert, [github.com/alerad/leancert](https://github.com/alerad/leancert); George, Adkisson, Anandkumar, FloatLib, [arXiv:2609.19352](https://arxiv.org/abs/2609.19352); DSLean and a `gappa` tactic for Lean, [arXiv:2602.18657](https://arxiv.org/pdf/2602.18657v2).
- Lieb and Yngvason, Phys. Rep. 310 (1999) 1, [doi:10.1016/S0370-1573(98)00082-9](https://doi.org/10.1016/S0370-1573(98)00082-9).
- Deng, Hani, Ma, [arXiv:2503.01800](https://arxiv.org/abs/2503.01800) and [arXiv:2408.07818](https://arxiv.org/abs/2408.07818); Kenig, [arXiv:2609.14766](https://arxiv.org/abs/2609.14766).
- Kennedy, [doi:10.1007/3-540-57880-3_23](https://doi.org/10.1007/3-540-57880-3_23), [doi:10.1145/263699.263761](https://doi.org/10.1145/263699.263761) (abstracts); McKeever et al., [doi:10.1002/spe.2926](https://doi.org/10.1002/spe.2926).
- Hubert et al., AlphaProof, Nature 2025, [doi:10.1038/s41586-025-09833-y](https://doi.org/10.1038/s41586-025-09833-y); Lean4PHYS, [ICLR 2026](https://proceedings.iclr.cc/paper_files/paper/2026/file/2821de2dc3501f55732e59d053e9e0cb-Paper-Conference.pdf); PhysProver, [doi:10.18653/2026.findings-emnlp.565](https://doi.org/10.18653/2026.findings-emnlp.565); AxQM, [arXiv:2609.05157](https://doi.org/10.48550/arxiv.2609.05157); FormalScience, [arXiv:2604.23002](https://arxiv.org/abs/2604.23002); TNLean, [arXiv:2607.07857](https://doi.org/10.48550/arxiv.2607.07857) (abstract only).
- CODATA 2018, [Tiesinga et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9890581/); CODATA 2022, [Mohr et al.](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf); GUM JCGM 100:2008, [Annex G](https://www.iso.org/sites/JCGM/GUM/JCGM100/C045315e-html/C045315e_FILES/MAIN_C045315e/AG_e.html).
