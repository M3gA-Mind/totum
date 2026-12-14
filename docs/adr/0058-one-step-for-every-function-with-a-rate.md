# 58. One step for every function with a rate

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

The second checker had two ways to say something about a function.

[ADR 36](0036-exp-and-log-of-an-unknown.md) gave e to a power and the log nine steps, one for each fact:
`exp_add` for `e^(a + b) = e^a e^b`, `exp_bound` for `e^x >= 1 + x`, and so on. A fact with no step could not
be shown. [ADR 55](0055-names-that-the-laws-of-e-and-log-need.md) lists four that were left so: `exp(x) >= 1 + x +
x^2 / 2`, that e is convex, `log(x) >= 1 - 1 / x`, and `exp(x) (1 - x) <= 1`. The tangent of a log at a point other
than 1 is a fifth, and bounds from a kept quantity, such as how far predator and prey can swing, need it.

[ADR 38](0038-intervals-and-taylor-bounds.md) gave polynomials one step, `increases`: a formula whose rate is not
below zero between two ends is not lower at the far end. It is the mean value theorem.
[ADR 50](0050-rational-and-wave-taylor-bounds.md) let it take waves, roots, and division. It refused e and log,
through a list of the kinds of atom that it takes. The checker already had the rate of both, from ADR 36.

So each new fact about e or a log asked for a new step in the file that has to be trusted. The question was
whether the checker should hold every rule that is true, or a few that the rest follows from.

## Decision

**The step `increases` takes e to a power and logs.** Three things in `certificates.py` change, and no step is
added:

- `_SMOOTH`, the kinds of atom that the step takes, has `exp` and `log`.
- `_at`, which writes a formula at an end of the interval, makes e to a power and a log again there, as it does a
  wave, a root, and one over something. The atom at the end has to be in the list. e to the power 0 is 1, and the
  log of 1 is 0. No other e or log of a number is worked out.
- Nothing else. The rate of each is the rule of ADR 36, in `_change`. That each atom has a value between the ends
  was asked already, for every kind.

**From now on, a function comes into the checker as an atom with a rate, with what gives it a value, and with its
value at a point.** A fact that follows from its rate is shown by this step. It does not get a step of its own.

The prover follows:

- `intervals.py` takes `exp` and `log` in `increases`, `mean_value`, `taylor_bound`, and `along_segment`.
- `prover._replaced` puts a point into e and a log, when `intervals.py` asks. It makes them again with the same
  words, so a log at a point needs what it is the log of to be shown above zero there. For a theorem
  (`where`, `repeats`, `joined`) it refuses as before.
- `witness.py` gives each atom of the formula a value in the proof of the rate, also where the rate does not name
  it: the rate of `log(u b) - log(u)` is zero. And it puts one over what a log is of in the list of atoms, as the
  checker's rate of a log is over that.

## Why it is sound

The step was sound for a formula that is differentiable between the ends, by the mean value theorem. So the
question is only whether a formula with e and logs is.

- **e to a power** is differentiable wherever its power is, with the rate `e^P P'`. It has a value by the step
  `exp`, which asks that its power has one.
- **A log** is differentiable where what it is the log of is above zero, with the rate `P' / P`. It has a value
  only by `exists` with a fact `>` about that same formula. In the proof inside the step, the only facts are that
  the unknown that runs is between the ends, and facts from outside that say nothing of it. So `P > 0` is shown
  for each point between the ends, and not only for the one number of the theorem.
- **At an end,** the atom is the one of the same kind and of the same formula there, and the step asks that it has
  a value outside. `e^0 = 1` and `log 1 = 0` hold. A log at an end where it has no value has no atom with one.
- **One over what a log is of** is asked for by `_change`, as before, and has to have a value inside.

Nothing is taken from the prover. If it writes an end, a rate, or a value that is not so, the step is refused.

## Consequences

- The four facts of ADR 55, and the tangent of a log at any point, are shown and checked again. Each takes under
  a second.
- Seven laws of ADR 36 are shown from the rate alone, and the file that the checker accepts for each has none of
  the eight steps that say a law: e to a sum, e to a larger power, the log of a product, a larger log, the log
  of e, e to a log, and `exp(b) >= 1` for `b >= 0`. The tests hold that.
- `taylor_bound` takes `exp`, with `exp` at the end as the bound on each derivative.
- `along_segment` takes them, so a law for two powers is one for a formula that moves from one to the other.
- You write the formula whose rate gives the claim. `show` does not look for it.
- The nine steps of ADR 36 stay. The search uses them, and they are short.

## What we decided against

- **A step for every fact that is true.** That list has no end, and each step is one more that has to be
  trusted. Laws of nature are not steps at all: they are programs in `src/lib/`, with a range each.
- **A small core that everything is proved from,** as Lean has. Proofs would be much longer, and the search for
  them much harder. A few steps that each cover a family is what is here.
- **Taking the nine steps out,** as they follow. Every proof that was written with them would change, and the
  search would have to find the formula for each law. They may go later, if that search is there.
- **A word that defines a new function by its differential equation.** A function is only there if the equation
  has a solution on the whole interval, and `f' = f^2` has none past a point. That needs a proof that it
  exists, such as the one of [`encloses`](0043-enclose-a-motion-in-boxes.md), and is left.
- **Putting e and a log in for another name in a theorem.** The checker has no step for it in `use`. Only a
  formula is written at a point here, before any claim is made.
- **A search for the formula in `show`.** It would try a tangent at each point that a claim names. It is left
  until the claims that need it are known.

## Left for later

- The strict form, as before: `f' > 0` and `start < end` give `f(end) > f(start)`.
- A power with an unknown above, `x ** k`, as `exp(k log(x))` for `x > 0`. Its laws would follow from this step.
- An integral with e in it. `integral` takes an antiderivative with waves, and not with e. Done in
  [ADR 60](0060-integrals-of-e-logs-division-and-roots.md), with logs, division, and roots.
- The exact log of a number as a word. At an end it is an atom already, such as `log(2)`.
- A word for bounds from a kept quantity, which would write the tangent of a log for you.
