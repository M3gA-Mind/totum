# Error bounds in electronic structure, and how Totum could carry them

Part of the [quantum chemistry review](README.md). Totum's rule is "stay exact, or bound
the error" ([ADR 4](../../adr/0004-bound-the-error-of-inexact-numbers.md)). This file asks
what that rule can mean for a quantum-chemistry result.

## Four kinds of error

A computed molecular energy differs from nature for four separate reasons.

1. **Model error.** The Hamiltonian itself is approximate: fixed nuclei (Born-Oppenheimer),
   no relativity, pseudopotentials. This is the "range" that `world.md` already asks each
   law to state.
2. **Method error.** The method approximates the exact solution of the model: Hartree-Fock
   ignores correlation, DFT uses an approximate functional, CCSD(T) truncates excitations.
3. **Discretisation error.** The finite basis (Gaussians, plane waves, grids) approximates
   the infinite-dimensional problem.
4. **Algorithmic and arithmetic error.** Iterations stop at a threshold, integrals are
   screened, and floating point rounds.

Numerical analysts can sometimes bound 3 and 4 rigorously. Item 2 is known only from
benchmarks ([methods-and-accuracy.md](methods-and-accuracy.md)), except where a variational
principle gives a one-sided bound. Item 1 is a scientific judgement. The Chemist paper draws
the same line between a "correct" answer with secondary approximations removed and the
uncertainty those approximations introduce
([Waldrop et al. 2025, section 4.3](https://doi.org/10.1021/acs.jpca.5c02993)).

## The variational principle and its limits

For the exact Hamiltonian of a model, the energy of any trial wave function is at least the
ground-state energy. So Hartree-Fock, configuration interaction and variational Monte Carlo
(FermiNet, PauliNet) give **upper bounds** on the exact energy of their model, whatever the
basis. This is the one guarantee that comes free with standard methods. Its limits:

- It holds only when the energy is evaluated exactly for that trial function. Screened
  integrals, unconverged iterations and rounding can push the number below the true
  variational value. Monte Carlo energies carry statistical error.
- Coupled cluster and perturbation theory are not variational, so their errors can have
  either sign.
- Exact DFT is variational in the density, but the exact functional is unknown; approximate
  functionals give no bound. The mathematical foundation of the exact functional is Lieb's
  ([Lieb 1983](https://doi.org/10.1002/qua.560240302), title only).
- An upper bound alone does not say how far off it is. For that one needs a lower bound.

## Lower bounds

Lower bounds are much harder, and rarely used.

- **Temple-type bounds** for eigenvalues need the variance of the Hamiltonian and a lower
  bound on the next eigenvalue. Pollak and Martinazzo note that lower bounds "are not a
  staple of quantum chemistry computations and for good reason"
  ([Pollak, Martinazzo 2021](https://pubs.acs.org/jctcce/article/17/3/1535/576674/Lower-Bounds-for-Coulombic-Systems),
  abstract only). Their method, with explicitly correlated Gaussians, reached lower bounds
  with parts-per-million to parts-per-billion relative precision, as tight as the upper
  bounds, for He, Li and Be; molecules are "further work"
  ([Rontó et al. 2023](https://doi.org/10.1103/physreva.107.012204)).
- **Semidefinite relaxations of N-representability** give rigorous lower bounds for whole
  molecules. Using verified semidefinite programming (VSDP, Rump's group), Chaykin et al.
  report bounds "lower than full CI energies reported with an accuracy of 0.1 to 0.01
  mhartree" on two test libraries. The abstract also reports "violations within one
  mhartree" for six molecules without saying more in the part read
  ([Chaykin et al. 2020](https://doi.org/10.1021/acs.jctc.0c00497), abstract only). These are
  bounds within a fixed basis, not on the true energy.
- **Bounds on parts of DFT energies.** Gill and coworkers construct rigorous lower and upper
  bounds for nth-order energies of "monotonic" functionals
  ([Gill, Tsoukalas, Mrovec 2025](https://doi.org/10.1016/j.cplett.2025.142071), abstract
  only).

## Exact constraints on functionals (Lieb-type bounds)

Some rigorous inequalities constrain the exact functional rather than bound a computed number.
The Lieb-Oxford bound is a lower bound on the indirect Coulomb (exchange-correlation) energy
([Lieb, Oxford 1981](https://doi.org/10.1002/qua.560190306), title only). Functional designers
use such results as constraints: SCAN is "the first meta-GGA ... obeying all 17 known exact
constraints that a meta-GGA can"
([Sun, Ruzsinszky, Perdew 2015](https://doi.org/10.1103/PhysRevLett.115.036402)). Satisfying
the constraints does not bound the functional's error on any molecule. For a language, these
are natural `@law` statements with checkable consequences, not error bars.

## DFTK and the Paris group

The most complete work on guaranteed bounds for real electronic-structure codes comes from
Cancès, Levitt, Herbst, Dusson, Kemlin and colleagues, mostly implemented in
[DFTK.jl](https://github.com/JuliaMolSim/DFTK.jl).

**Non-self-consistent Kohn-Sham, fully guaranteed (2020).** For fixed-potential problems in
plane waves, they bound discretisation, solver and rounding error together. Eigenvalue error
is bounded by the residual (Bauer-Fike: |ε̃ − ε| ≤ ‖r̃‖) or by its square over a spectral gap
(Kato-Temple: |ε̃ − ε| ≤ ‖r̃‖²/δ). The out-of-basis residual is bounded analytically, the gap
is bounded from below, and the in-basis residual is re-evaluated in interval arithmetic
(IntervalArithmetic.jl), after the eigenproblem itself was solved in ordinary floats. The
result is band structures of silicon with guaranteed error bars
([Herbst, Levitt, Cancès 2020](https://doi.org/10.1039/d0fd00048e),
[arXiv:2004.13549](https://arxiv.org/abs/2004.13549)). Limits stated by the authors: no
self-consistency, no Brillouin-zone sampling error, Kato-Temple fails for degenerate
eigenvalues, and doing the same in Gaussian bases "is a major research challenge".

The pattern matters more than the result: **solve fast and inexactly, then certify cheaply
and rigorously.** Running the whole eigensolver in intervals was "impractical" because the
bounds blow up.

**Forces, practical but not guaranteed (2022).** For self-consistent DFT, a linearisation
and a Schur-complement correction give error estimates for energies, density matrices and
interatomic forces at about twice the cost of the calculation. The authors are explicit that
this "does not yield a guaranteed estimator", and that naive guaranteed operator-norm bounds
overestimate by "several orders of magnitude"
([Cancès, Dusson, Kemlin, Levitt 2022](https://doi.org/10.1137/21m1456224)).

**Energy, fully guaranteed for convex models (2024).** For Kohn-Sham models with a convex
functional, including reduced Hartree-Fock, the true ground-state energy is certified to lie
in an interval

  E(γ★) ∈ [E(γ) − err_disc − err_SCF, E(γ)],

with the error split into a discretisation part and an SCF part, demonstrated on silicon and
an HF molecule. For usual non-convex functionals (LDA, GGA) the bounds remain accurate in
tests "although not anymore guaranteed", and eigensolver error is not yet included
([Bordignon et al. 2024](https://doi.org/10.1137/25m1735676),
[arXiv:2409.11769](https://arxiv.org/abs/2409.11769)).

**Atomic-orbital bases, linear problems (2024).** Guaranteed and computable bounds for linear
Schrödinger operators discretised with atomic orbitals, with the error split per atom, which
suggests adaptive basis sets. Hartree-Fock and Kohn-Sham are "left for future work"
([Dupuy, Dusson, Lygatsika 2024](https://doi.org/10.1137/24m1700697)).

## QCUP (2026): a whole SCF with propagated uncertainty

The NWChemEx team, building on the Chemist proof of concept, ran a complete Gaussian-basis
SCF with uncertainty-carrying numbers from their Sigma library, using intervals and
"thresholded affine" forms
([Diaz Farias et al. 2026](https://doi.org/10.1021/acs.jpclett.6c02837),
[open copy](https://pmc.ncbi.nlm.nih.gov/articles/PMC13656777/)). Findings:

- Sources tracked: floating point, primitive-Gaussian screening (the largest) and incomplete
  SCF convergence.
- Predictions were "typically within 1 kcal/mol compared to analytic error bars and within an
  order of magnitude of the true error". Predicted uncertainty was typically one to two orders
  of magnitude larger than the actual error.
- Affine forms beat intervals because they capture cancellation, notably between Coulomb and
  exchange matrices. This is exactly the weakness ADR 4 records: worst-case bounds "ignore
  that errors can cancel".
- Cost: under a second for a water dimer SCF/STO-3G; about 10 s with intervals and about 300
  s with affine forms.
- Not rigorous: the screening model "is not a rigorous upper-bound", because Libint
  "consciously chose to sacrifice rigor" in its estimates, and the convergence term is the
  difference between successive energies, a heuristic. Only small systems are feasible.

QCUP is the nearest existing system to what Totum's rule asks for, and it shows the price:
about 300 times the cost for an estimate, not a guarantee.

## What Totum can prove today

The variational principle already gives theorems Totum can check with its current words.
For a hydrogen atom and a single normalised Gaussian e^(−αr²), the energy in hartree is
3α/2 − 2√(2α/π); it is smallest at α = 8/(9π), where it equals −4/(3π) ≈ −0.424, above the
exact −1/2. The program below is the reviewer's own illustration. It ran and passed with the
current checker (`uv run totum`, 2026-12-10).

```python
from totum import *


def trial_energy(alpha):
    """Energy in hartree of a hydrogen atom with one Gaussian of exponent alpha (1/bohr^2)."""
    return 3 * alpha / 2 - 2 * sqrt(2 * alpha / pi)


best = 8 / (9 * pi)


@theorem
def one_gaussian_lies_above_the_exact_energy():
    return trial_energy(best) > -exact("0.5")


@theorem
def the_minimum_is_minus_four_over_three_pi():
    return agrees(trial_energy(best), -4 / (3 * pi))
```

Small problems of this kind (hydrogen-like atoms, H2+ in a tiny basis, two-level models)
can be solved and checked exactly. Anything with two-electron integrals over several centres
needs the Boys function, built on `erf`, which Totum does not have; a bounded `erf` would be
the first new word such programs need.

## A proposal for Totum

Everything in this section is a proposal, not an existing feature.

**Three error terms, three types.** A result imported from an engine should carry its error
terms separately:

```python
# Proposal.
e = computed(
    record=load("water-ccsdt-ccpvtz.json"),  # QCSchema-like record with provenance
    numerical=bounded(...),  # guaranteed, or absent
    method=benchmarked("0.743 kcal/mol", statistic="RMSD", source="W4-11, Karton 2011"),
    model=assumes(born_oppenheimer, nonrelativistic),
)
```

- `numerical` is an ADR 4 bound and may decide comparisons. It exists only when someone
  proved it: a convex-model DFTK bound, an interval-checked residual, or an exact small
  calculation.
- `method` is a benchmark statistic with its test set. It cannot decide a theorem. At most it
  supports a weaker question, like `agrees`, and the result should say that it rests on a
  statistic. Multiplying an RMSD by three and calling it a bound would misuse ADR 4, which
  was written for measured numbers with standard uncertainties.
- `model` names assumptions, each of which should be a row in `world.md` with its range.

**Certify, do not trust.** Following DFTK and the project's own rule that `solve` must check
its answer, an engine result should come with something Totum can check: a residual it
can re-evaluate in bounded arithmetic, or for variational methods the bare fact that the
reported energy is an upper bound if all integrals were exact. The record should say which
check passed.

**Prefer one-sided statements when only those are proved.** A variational energy supports
`E_exact <= e` and nothing more. Totum's comparisons should be able to say "at most"
without inventing a lower edge.

**What would conflict.** ADR 4 treats every inexact number the same way, with a symmetric
bound. One-sided bounds and benchmark statistics are new kinds of number. They need an ADR of
their own before any of this is built.

## Sources

- Herbst, Levitt, Cancès. A posteriori error estimation for the non-self-consistent
  Kohn-Sham equations. Faraday Discuss. 224, 227 (2020).
  [10.1039/d0fd00048e](https://doi.org/10.1039/d0fd00048e)
- Cancès, Dusson, Kemlin, Levitt. Practical error bounds for properties in plane-wave
  electronic structure calculations. SIAM J. Sci. Comput. (2022).
  [10.1137/21m1456224](https://doi.org/10.1137/21m1456224)
- Bordignon, Cancès, Dusson, Kemlin, Lainez Reyes, Stamm. Fully guaranteed and computable error
  bounds on the energy for periodic Kohn-Sham equations with convex density functionals. SIAM J.
  Sci. Comput. [10.1137/25m1735676](https://doi.org/10.1137/25m1735676)
- Dupuy, Dusson, Lygatsika. A posteriori error estimates for Schrödinger operators
  discretized with linear combinations of atomic orbitals. SIAM J. Numer. Anal.
  [10.1137/24m1700697](https://doi.org/10.1137/24m1700697); preprint hal-04723742
- Diaz Farias, Jayasekara, Waldrop, Weber, Windus, Richard. Does your self-consistent field
  program know how wrong it is? J. Phys. Chem. Lett. 17, 11413 (2026).
  [10.1021/acs.jpclett.6c02837](https://doi.org/10.1021/acs.jpclett.6c02837)
- Waldrop et al. Chemist. J. Phys. Chem. A 129, 7964 (2025).
  [10.1021/acs.jpca.5c02993](https://doi.org/10.1021/acs.jpca.5c02993)
- Chaykin et al. Rigorous lower bounds for the ground state energy of molecules by employing
  necessary N-representability conditions. J. Chem. Theory Comput. (2020).
  [10.1021/acs.jctc.0c00497](https://doi.org/10.1021/acs.jctc.0c00497) (abstract)
- Pollak, Martinazzo. Lower bounds for Coulombic systems. J. Chem. Theory Comput. 17, 1535
  (2021). [journal page](https://pubs.acs.org/jctcce/article/17/3/1535/576674/Lower-Bounds-for-Coulombic-Systems)
  (abstract)
- Rontó, Jeszenszki, Mátyus, Pollak. Lower bounds on par with upper bounds for few-electron
  atomic energies. Phys. Rev. A 107, 012204 (2023).
  [10.1103/physreva.107.012204](https://doi.org/10.1103/physreva.107.012204)
- Gill, Tsoukalas, Mrovec. Upper and lower bounds for nth-order DFT energies. Chem. Phys.
  Lett. (2025). [10.1016/j.cplett.2025.142071](https://doi.org/10.1016/j.cplett.2025.142071)
  (abstract)
- Lieb, Oxford. Improved lower bound on the indirect Coulomb energy. Int. J. Quantum Chem.
  (1981). [10.1002/qua.560190306](https://doi.org/10.1002/qua.560190306) (title only)
- Lieb. Density functionals for Coulomb systems. Int. J. Quantum Chem. (1983).
  [10.1002/qua.560240302](https://doi.org/10.1002/qua.560240302) (title only)
- Sun, Ruzsinszky, Perdew. SCAN. Phys. Rev. Lett. 115, 036402 (2015).
  [10.1103/PhysRevLett.115.036402](https://doi.org/10.1103/PhysRevLett.115.036402) (abstract)
