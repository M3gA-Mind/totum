# From checked cases to proofs: four paths

Totum has no proof kernel. A `@theorem` is a Python function that returns `True` once, on
the inputs it was written with ([ADR 2](../../adr/0002-embed-the-language-in-python.md)).
The roadmap lists "proving statements for all reactions or all step counts" as out of scope
because it "needs a proof kernel" ([ROADMAP](../../../ROADMAP.md)). This file compares four
ways to go further, with what each would cost, and recommends one staged path. Evidence for
each claim is in the [README](README.md) and [the audit](error-bounds-audit.md).

## What Totum already proves

It proves more than "one concrete case". When a theorem uses a measured value, the ball
arithmetic computes a bound that holds for **every** true value inside the input balls. So

```python
@theorem
def the_bohr_radius_follows():
    return agrees(bohr_radius, measured("5.29177210544(82)e-11 m", "CODATA 2022"))
```

already means: for all values of the electron mass, ħ, c and α within their stated 3σ
balls, the computed Bohr radius lies within a ball that overlaps the measured one. That is a
universally quantified statement over a box, proved by interval evaluation. What is missing
is (1) a checker outside Python for that argument, and (2) any way to quantify over things
that are not inputs to one computation: all reactions, all temperatures in a range, all
step counts.

Today's trusted base is CPython, `fractions.Fraction`, about 2000 lines of `src/totum/`,
and the program itself, which ADR 2 notes can alter the checker.

## The four options

### (a) Stay computational

Keep theorems as checked cases and make them more trustworthy without new machinery: close
the float hole, test the arithmetic against Arb or mpmath in CI, label results that rest on
`measured` or `agrees`, retry undecided comparisons at higher precision.

- **Gains:** removes the one known soundness hole; catches bugs in `functions.py`.
- **Cost:** days. A test-only dependency (mpmath or python-flint) keeps runtime dependencies
  at zero.
- **Limit:** still no `for all` beyond input balls; still trusts Python.

### (b) Export goals to Lean 4

Translate each closed theorem into a Lean statement over `ℝ` and prove it there. Mathlib
already has what closed numeric goals need: `norm_num` (with `Real.sqrt`), `dyadic_interval`
with interval `exp`, `log` and `sqrt`, Taylor bounds such as `Real.exp_bound`, and constants
such as `Real.pi_gt_d6` (names confirmed in the lemmagraph index of Mathlib `e47bb54`).
LeanCert and FloatLib add certificate-checked interval tactics outside Mathlib.

A proposal, not a feature, and not compiled (no Lean build with these tactics was available):

```lean
-- proposal: what an exporter might emit for one measured-value theorem
-- h and c are exact in the SI; me and α are CODATA 2022 values widened to 3σ.
theorem bohr_radius_follows (me α : ℝ)
    (hme : me ∈ Set.Icc 9.1093837055e-31 9.1093837223e-31)
    (hα : α ∈ Set.Icc 7.2973525610e-3 7.2973525676e-3) :
    6.62607015e-34 / (2 * Real.pi) / (me * 299792458 * α)
      ∈ Set.Icc 5.2917720e-11 5.2917722e-11 := by
  dyadic_interval
```

The hypotheses are the measured balls. The conclusion is the ball Totum computed. Proving
it in Lean checks Totum's arithmetic independently. I have not checked that
`dyadic_interval` uses hypotheses about variables; if it does not, LeanCert's quantified form
(`∀ x ∈ Set.Icc a b, ...`) is the documented alternative.

Beyond closed goals, Lean is where true `for all` statements live: that `balance` always
returns a balanced reaction, that a law is dimensionally homogeneous, that Bell's bound holds
for every commuting CHSH tuple (`CHSH_inequality_of_comm` already does that last one).

- **Gains:** an independent kernel; access to Mathlib and Physlib; a path to quantified
  theorems; results that AI provers can work on, since they target Lean.
- **Cost:** weeks for a first exporter covering `+ − × ÷`, integer powers, `sqrt`, `exp`,
  `log`, `sin`, `cos`, `pi`, comparisons and `agrees` (my estimate, not measured). A Lean
  toolchain and Mathlib in CI only, with its build cache; minutes per run. An ADR, since it is
  a second checker and a development dependency.
- **Risks:** the exporter joins the trusted base, as LeanLJ's `RealLike` did. It must emit
  from a recorded trace, not from live Python objects that the program could have altered.
  Statement drift ("semantic drift" in FormalScience) is the main failure: a Lean goal that
  compiles but does not say what the Totum theorem said. Keep the translation dumb and
  syntactic so that it can be read.

### (c) SMT and interval certificates

Emit each computation as a certificate (inputs, operation, output ball) and have a separate
small program re-check it, or hand formulas to a solver.

- **Z3** decides polynomial real arithmetic exactly, so `∀ x ∈ [a, b], p(x) ≥ 0` for
  polynomial laws is in reach. It does not handle `exp` or `sin`.
- **dReal** handles transcendental functions but answers `unsat` or `δ-sat`. Only `unsat` is
  a proof, so it can show "no state in this box breaks the law" and never the reverse. Its
  last release was in 2021.
- **Gappa** proves bounds and emits Coq proofs; a Lean port of its certificates exists as a
  research prototype (DSLean, [arXiv:2602.18657](https://arxiv.org/pdf/2602.18657v2)).
- A **home-grown re-checker** of Totum's own ball trace is small (one rule per row of the
  audit's table) and could run in CI with no dependency at all.

- **Gains:** fast checks; quantified statements over boxes by branch and bound.
- **Cost:** low for the re-checker; medium for solvers, which are external binaries (a
  runtime dependency only if they run inside `totum`, so keep them in CI).
- **Limit:** a solver that returns only `sat`/`unsat` is trusted whole; a certificate is only
  as good as its checker. Without (b), the checker is again Python.

### (d) A small kernel of its own

An LCF-style kernel, as in KeYmaera X (about 1700 lines of Scala and 49 axioms). That is small
only because differential dynamic logic is narrow, and KeYmaera X still had itself
cross-verified in Isabelle for VeriPhy. A kernel for Totum would need real analysis,
series and special functions to prove anything about `exp` or `sin`. That is what Mathlib
spent years building.

- **Cost:** a person-year or more before it proves what Mathlib already does (my estimate).
- **Verdict:** do not do this. It would also be a second language with its own syntax, against
  [ADR 2](../../adr/0002-embed-the-language-in-python.md).

## Comparison

| | (a) computational | (b) Lean export | (c) certificates | (d) own kernel |
| --- | --- | --- | --- | --- |
| Proves `for all` beyond input balls | no | yes | boxes only | in principle |
| Independent of Python | no | yes | only with (b) | yes |
| Runtime dependency | none | none (CI only) | none if CI only | none |
| First useful result | days | weeks | days (re-checker) | over a year |
| New trusted code | none | exporter | checker or solver | kernel |
| Fits current rules | yes | needs an ADR | needs an ADR if solvers | conflicts with ADR 2 |

## Recommended path

**Stage 1: harden the computation (a + a small piece of c).** Days.

1. Close the float hole from the audit, starting with a failing test.
2. Add a CI-only test that checks every `functions.py` result against mpmath or Arb on random
   inputs, as done for this review.
3. Make the checker print, per theorem, whether it used `measured` values (conditional on 3σ)
   and whether it passed through `agrees` (consistency, not equality).
4. Record a trace of ball operations per theorem. It costs little and feeds Stages 2 and 3.

**Stage 2: export closed theorems to Lean (b).** Weeks, behind an ADR.

1. A syntactic exporter for the arithmetic fragment, producing one `.lean` file per program,
   in an optional CI job. Start with the `foundations` and `atoms` layers, which use only
   arithmetic, `sqrt` and measured constants.
2. Discharge goals with `norm_num` and `dyadic_interval`; fall back to LeanCert if needed.
3. Port the module docstring argument of `functions.py` as Lean lemmas, using
   `Real.exp_bound`, `Real.sin_bound`, `Real.cos_bound` and `Real.sum_range_sub_log_div_le`.
   That proves the arithmetic once instead of trusting each run.
4. Measure: how many library theorems export, and how long Lean takes. Stop if most goals time
   out.

**Stage 3: quantified laws (b + c).** Months, only if Stage 2 works.

1. Laws with a `when=` range become `∀` statements over that range, proved by interval
   branch and bound with a Lean-checked certificate.
2. Symbolic statements (balancing always conserves atoms, dimensional homogeneity) are stated
   once in Lean, building on Physlib's units where they fit, and proved by hand or with an AI
   prover, with a human checking the statement.
3. Keep Totum's own syntax for programs. Lean is the back end, never what users write.

## What this does not settle

- Whether to adopt Physlib's dimension types or keep Totum's 7-tuple and export to plain
  `ℝ`. Physlib's units are not executable; exporting plain reals is simpler and loses nothing
  if Totum checks dimensions itself.
- How to state a measured constant in Lean: a hypothesis per theorem (above), a global
  `axiom` (dangerous), or a probability statement. The hypothesis form is honest and composes.
- Whether model error (ideal gas versus real gas) can ever be a hypothesis with a proved bound.
  The wave equation proof did this for one numerical scheme; nobody has done it for a law.
