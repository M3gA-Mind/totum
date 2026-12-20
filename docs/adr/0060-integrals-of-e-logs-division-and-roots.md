# 60. Integrals of e to a power, logs, division, and roots

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

`integral(F, rates, by=x, start=a, end=b)` is the fundamental theorem of calculus: you show an antiderivative
`F`, and the integral of its rate is `F(b) - F(a)`. [ADR 33](0033-definite-integrals-and-ftc.md) took `F` as a
polynomial, and [ADR 35](0035-wave-aware-ftc-composition.md) as a polynomial in `t`, `sin(t)`, and `cos(t)`.
So two claims that are true were refused before a search began:

- the integral of `e^(-x)` from 0 to `b` is `1 - e^(-b)`,
- the integral of `1 / x` from 1 to `b` is `log(b)`.

The refusal started in the trusted reader. `_read_integral` in `certificates/atom_reader.py` asked that every atom of the
integrand and the antiderivative is an unknown, and `integral` in `prover.py` copied it. It was that narrow on
purpose. An integral atom is checked when it is **read**, before any fact is known, and its value is then put in
for it everywhere, with no condition. That is sound only for a formula that has a value and a rate at every
number. ADR 33 left the rest for later: "Integrals of rational functions and roots, with a proved interval where
they are continuous."

Two things have changed since. e to a power is an atom with a rate ([ADR 36](0036-exp-and-log-of-an-unknown.md)),
and it has a value at every number. And there is a proof "for any one point between two ends": the one inside
`increases` ([ADR 38](0038-intervals-and-taylor-bounds.md), [ADR 50](0050-rational-and-wave-taylor-bounds.md)),
which [ADR 58](0058-one-step-for-every-function-with-a-rate.md) let take e and logs.

There is no way to these claims that leaves the checker alone. `change` shows `F' = f`, and `increases` shows
`F(b) - F(a) >= 0`. Neither names an integral, and only the steps `integral` and `window` say anything of one.

## Decision

**`integral` takes e to a power, logs, division, and roots, in two ways.** The trusted checker is widened in two
places. No step word is added, the format number stays 1, and no file that was accepted is read another way.

### e to a power, with no condition

An integral whose integrand and antiderivative are polynomials in unknowns and in e to a power of these (and of
another e) is read as a polynomial one is:

- the rate map is exactly `by' = 1`, as a name could change inside a power;
- the ends are polynomials in unknowns, as before;
- the rate of the antiderivative is compared with the integrand, by the rate of e in `_change` (ADR 36);
- the value is worked out with `_at`, which makes each e again at an end, from an atom that is in the list
  before the integral, or as 1 for the power 0 (ADR 58).

The step is `["integral", atom]`, as before. The atom stands for its value everywhere, and in a motion it moves
as its value does.

### A log, a division, or a root, with a proof between the ends

An integral with a log, one over something, or a root in its integrand or antiderivative is marked `between`
when it is read. The reader asks what it can with no facts: the kinds of atom are unknown, `exp`, `log`,
`inverse`, and `root`, and no other; the rate map is exactly `by' = 1`; the parameter has no bound; the ends are
polynomials in other unknowns; the rate of the antiderivative is the integrand; the value is made with `_at`.

Until its step, **nothing is known of such an atom**:

- `_vanishes` does not rewrite it as its value (`_is_opaque`);
- `_change` gives it no rate from its value. It may be in a motion only if nothing that it is made of moves,
  and then its rate is zero;
- `_unknowns` counts all that it is made of, and not what its value is made of;
- a claim about it that is taken for true gives a value to none of its parts (`_let_exist_with_parts`).

The step is `["integral", atom, fact, steps]`:

- `fact` is the number of a fact `>`, `>=`, or `==` about `end - start`, or about `start - end`. It gives the
  order of the ends;
- `steps` is a proof for any one number of the parameter between the ends. It begins with the two facts that say
  so. It may `import` only what says nothing of the parameter, and it takes nothing for true. It has to give a
  value to every atom of the antiderivative, of the integrand, and of what the rate needs (one over a root, one
  over what a log is of);
- the atoms of the value, at the two ends, have to have a value outside.

Then the fact `integral == value` is added. A polynomial, e, or wave integral with these parts is refused, and a
`between` integral without them is refused.

The set-up of a proof between two ends was in `_increases`. It is now `Run._between`, and both steps call it.

### The prover and the writer

- `prover.integral` takes these formulas. For a `between` integral the order of the ends has to be shown where
  the word is called, the integrand is worked out for a point between the ends, and each part has to be shown to
  have a value there. The fact that the integral is its value is known only where all of that is shown from what
  is given, so a claim made elsewhere knows nothing of it.
- `witness.py` writes e at each end before the atom, and for a `between` integral the order and the proof inside.
  `_Inside`, which wrote the proof inside `increases`, writes both.

## Why it is sound

**e to a power.** e to a polynomial has a value and a derivative at every real number, and so has a polynomial in
such. So `F` is differentiable everywhere, and its derivative is the integrand, which is continuous. The
fundamental theorem then holds between any two ends, in either order. This is the argument of ADR 33 for
polynomials and of ADR 35 for waves.

**A log, a division, or a root.** Fix every number but the parameter. The proof inside is for any one point from
the lower end to the upper one, from facts that say nothing of the parameter. So at each point of the closed
interval:

- every atom of `F` and of the integrand has a value;
- what `_change` needs has a value: one over a root, so the root is not zero and has a rate, and one over what a
  log is of.

So `F` is differentiable at each point, and its derivative is the integrand, as the reader compared. Each kind
of atom is continuous where it has a value, so the integrand is continuous on the interval, and its integral is a
number. The fundamental theorem gives `F` at the upper end less `F` at the lower one. With the ends turned, both
sides have the other sign, so the value is `F(end) - F(start)` either way. With ends that are the same it is 0.

The order has to be known, as "between" means nothing without it. The parameter has no bound, as a bound would
be a fact about one number and not about each point. Nothing is taken from the prover: an integrand, an order,
or a value that is not so is refused.

**Why the atom may not stand for its value before.** The integral of `1 / x` from -1 to 1 is no number, and the
reader would work out `-1/1 - (-1/(-1))`, which is -2. And the integral of `1 / x` from -2 to -1 is a number,
while `log(-1)` is not. So the value is given only by the step, and a claim about the atom gives a value to none
of its parts.

## Consequences

- The two claims pass, and the second checker accepts each in under a second. So do `x log(x) - x` from 1,
  `-1 / x` between two ends above zero, `2 sqrt(x)` from 1, and `-exp(-k x) / k` for `k > 0`.
- Every integral in `src/lib/` and `examples/` is a polynomial or wave integral. They are read on the same
  lines as before: `_at` is called only for an atom with e, a log, a root, or a division.
- A program with an integral of e gets the facts of each e in its value.
- **A `between` integral asks for more than is needed in some cases.** `2 sqrt(x)` from 0 is true and refused: the
  root has no rate at 0. `x log(x) - x` from 0 is an improper integral and refused. Ends in no known order are
  refused.
- A `between` integral has no number in an example, and is refused in a motion that moves what it is made of.
- `certificates/` is longer by about 200 lines, with their comments. Each of the four places that treat an
  integral as its value has a file changed by hand in the tests that has to be refused.

## What we decided against

- **The word gives `F(b) - F(a)` with no atom.** The checker would not change, and the proof would have no
  integral in it. What the word means would rest on `prover.py` alone.
- **One way for all, with e under the proof too.** Less code in the checker. But an integral of e would need an
  order of its ends and could not move in a motion, for no reason of soundness.
- **Every kind that `increases` takes, waves too.** A wave in a `between` integral would undo the limits of
  ADR 35 without saying so. The signed wave path was later extended narrowly: an explicit antiderivative may
  combine `sin(t)` or `cos(t)` with `exp(P(t))`, and the checker replays its derivative and endpoint values.
  It still refuses roots, logs, or formula denominators in that combination; see
  [definite integrals](../specs/integrals.md).
- **A new step word.** An integral by parts already adds a part to `integral`
  ([ADR 47](0047-integration-by-parts.md)). This follows it.
- **Asking only that the integrand has a value.** A root at 0 has a value and no rate, so `F` would not be known
  to be differentiable there. The rule asks for what `_change` needs, as `increases` does.
- **A bound on the parameter as the interval,** `unknown("p", above=0)`. It says where one number is. The ends
  say where every point is.
- **A search for the antiderivative, ends at infinity, substitution, `by_parts` and `abs_wave_integral` with e.**
  Each is another change.

## Left for later

- An end that is not a polynomial, such as `exact_log(2) / k` for a half-life. The exact log of a number
  ([ADR 56](0056-a-word-for-the-exact-log-of-a-number.md)) is an atom, and `_at` would find it at an end as
  written. Inside `F` it is taken already, as a log is.
- A power that is not a whole number, `x ** k` as `exp(k log(x))`. Its integral would be a `between` integral,
  with no further change to the checker. Whichever lands second should test it.
- A root or a log at an end where it has a value and no rate, and improper integrals.
- `by_parts` and `abs_wave_integral` with e, and an antiderivative with e and waves.
- Putting an integral in for another name, as in ADR 33.
