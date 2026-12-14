# 34. Exact waves at a symbolic angle

- **Status:** Accepted
- **Date:** 2026-12-13

## Context

The three-body work has an obligation (A15) about one full turn of a motion. Its proof needs
`s = sin u` and `c = cos u` for an angle `u` that is not a number, with the derivative of each,
the circle `s^2 + c^2 = 1`, the addition law, and the values at a whole turn:
`sin (2 pi k) = 0` and `cos (2 pi k) = 1` for a whole number `k`.

Chemlean already had two kinds of waves:

- `sin` and `cos` of a quantity, which use an error ball and are inexact. `pi` is of this kind.
- `turn(share)` and `phase(angle)`, which are exact amplitudes at a rational share of a turn.
  Neither takes a symbolic angle.

So `sin(unknown("u"))` was an error, and no exact `sin` of a symbolic angle existed. A15 cannot
be stated, let alone shown.

The design note `h5-mech-k7-a15.md` asks for a symbolic-angle atom, a sine and cosine pair, the
circle, an addition step, endpoints from an exact turn, rate rows, and a link to the builtins.
It also lists clause (U), that every point of the unit circle is `(cos t, sin t)`. That clause is
not needed for the antiderivative and is left out.

## Decision

A symbolic angle is an ordinary unknown used with exact waves. The interface is:

| Name | Meaning |
| --- | --- |
| `angle("u")` | an unknown angle in radians; the same as `unknown("u")`, named for reading |
| `sin(x)`, `cos(x)` | exact waves when `x` is a symbolic angle, and the old inexact waves otherwise |
| `pi_angle` | an exact angle `pi`, not the inexact `pi` |
| `integer("k")` | a whole number, for a whole turn |
| `whole_turn(k)` | the exact angle `2 pi k`, for a whole number or an `integer` |

`sin` and `cos` of a symbolic angle make one exact atom for each, with a pointer to the other and
to the angle. The atoms are constrained in three ways:

- **The circle.** `s^2 + c^2 = 1`. At construction a `sin^2` is written as `1 - cos^2`, so a sine
  that is left has power zero or one. The prover also offers both sides of the circle as facts,
  and `s^2 >= 0` and `c^2 >= 0`, so a claim written with one wave alone still sees it.
- **Whole turns and half turns.** The checker and the prover evaluate a wave of `q pi` when `q`
  is a whole number or a half, and a wave of a whole turn. `2 * pi_angle * k` is read as a whole
  turn too. Other rational shares stay atoms.
- **The addition law.** `sin(a + b)` and `cos(a + b)` are expanded as the sum of products of the
  waves of `a` and `b`. This happens when the formula is built, so it is arithmetic, not a new
  step of proof.

A rate is read by the chain rule: if the angle changes at `r` then `s` changes at `c r`, and `c`
changes at `-s r`. `pi_angle` and a whole turn have no rate.

Everything else is as it was. `show`, `given`, `using`, the written proof, and the checker's
steps and rules have no new case. The checker knows the five new atom kinds, the circle when it
settles a formula, and the rates of the two waves. Since `sin^2` is written as `1 - cos^2` by
both the prover and the checker, a written proof never carries that step.

## Why it is sound

The trusted reading of an atom `sin(angle)` is the value of the sine at that angle, and the same
for `cos`. All that the rules use is true of those values:

- At every angle, the two values are real, and their squares add to one.
- At a whole turn the sine is zero and the cosine is one; at a whole or half number of `pi`, the
  values are the usual ones. No other share of `pi` is given a value.
- The derivative of the pair is the chain rule at the angle.
- The addition law is a theorem about the sine and cosine, so expanding with it cannot make a
  false formula true.
- A formula that the prover reaches from these facts is a polynomial consequence of them. A
  polynomial identity that holds wherever `s^2 + c^2 = 1` holds is true of every real sine and
  cosine.
- A wave is not a free unknown when a theorem is placed. `theorem.where` refuses a formula for a
  sine, a cosine, `pi_angle`, a whole number, a whole turn, or an angle whose wave the theorem
  uses, so a proved `sin(u) <= 1` cannot become `y <= 1`. The checker enforces the same rule from
  the written proof: one of these atoms may stand only for the same atom, and an atom that makes
  up a wave's angle may not be replaced either. A forged `joined` that maps an angle `u` to `v`
  while leaving `sin(u)` in place is refused, as the wave would no longer be the one that was
  shown. The prover also refuses a wave-angle replacement before it writes a proof, in `joined`,
  in `repeats`, and in an event, so it does not accept a theorem that its checker would refuse.
  It reads every formula that a statement and its links make available by following their fields:
  the statement's claims, rates, counts, limits, steps, settling bound, and events, each link's
  given, throughout, start, rates, and bounds, and the claim, facts, and parts of every proof.
  A wave that enters only through fitting an earlier theorem is therefore seen before the theorem
  is placed again. It does not recompute the wave under the new angle; that would be a second
  rule, and is left for a later change.
- An opaque angle is keyed by its whole formula, including what it is divided by, so
  `sin(u / v)` and `sin(u / w)` are separate atoms. Neither the prover nor the checker can prove
  them equal with an empty certificate.
- A number made with `integer` is whole in every example and every case. An example that gives it
  a fraction is refused, and a case that would give it a fraction is not used.

The prover tries a case before a long search, and it drew `s` and `c` as independent numbers at
first. That was wrong: it rejected `c = -1 / 3` with `s = 0`, which no angle can give. A case now
draws the *angle* and works the waves out from it, so every case is one that an angle could give.
A claim that fails in such a case is refused with that angle, as `sin(u) != 0` fails for
`u = 0`. A `given` that no sampled angle meets is refused, rather than taken as true with
anything following from it. Drawing an angle can miss one that meets the claims, so the prover
may lose a proof; it cannot take a false case as true. A wave whose angle has an unread `pi` or
whole turn in it is not judged by a case, since a nearby number cannot tell that angle from it.

The inexact `pi` is not changed and is not accepted where an exact angle is needed. Comparing an
exact wave with an inexact number is an error, as any other exact and inexact comparison is.

## What is not here

- **Clause (U).** Nothing shows that every point of the unit circle is a wave of some angle.
- **A double angle or a multiple.** `sin(2 * u)` was a new atom, and so was `sin(-u)`. Since
  [ADR 53](0053-a-wave-of-a-multiple-is-made-of-the-waves-of-the-angle.md) a wave of the opposite
  angle or of a whole multiple is made of the waves of the angle itself. A half angle is still
  not related to the angle.
- **Other exact shares of `pi`.** `sin(pi_angle / 6)` is an atom, not `1 / 2`. Only whole and
  half multiples, and whole turns, have a value. A half of a whole turn, `pi_angle * k`, is also
  an atom: its sine is 0, but its cosine is 1 or -1 by the parity of `k`, which has no name here.
- **Angles that are not sums of one unknown, one `pi`, or a whole turn.** A product, a root, or
  a quotient is taken as one opaque base angle of its own.
- **A search for a substitution.** The addition law splits the terms that are already there. It
  does not look for a way to write an angle as a sum.
- **A rate on a wave itself.** `lasts([(s, c), (c, -s)], ...)` is refused. A rate is declared for
  the angle, as in `lasts([(u, 1)], ...)`, and `change(s, [(u, 1)])` gives the pair. That is the
  same motion, and the checker reads the wave rates by the chain rule.
- **A reach.** `reaches` refuses a statement with a whole number, an exact angle, or a wave. Its
  tubes are checked for unknowns, roots, and inverses, and the wave would need a rule of its own.
  A later change may add one.

## Consequences

- `show(sin(u)**2 + cos(u)**2 == 1)`, `show(change(s, [(u, 1)]) == c)`,
  `show(change(c, [(u, 1)]) == -s)`, `show(sin(whole_turn(k)) == 0)`,
  `show(cos(whole_turn(k)) == 1)`, `show(sin(2 * pi_angle * k) == 0)`, and
  `show(cos(2 * pi_angle * k) == 1)` all pass, with `u = angle("u")` and `k = integer("k")`.
- A theorem about a symbolic wave writes the atom kinds `whole`, `pi`, `whole_turn`, `sin`, and
  `cos`, and `certificates.py` checks it without the prover. A tampered value or circle is
  refused.
- `given(sin(u) == 1)` is refused, as no sampled rational angle has sine exactly 1. A sign or a
  bound, such as `given(sin(u) > 0)`, is found. So is the circle, as `given(s**2 + c**2 == 1)`
  is already true everywhere and needs no case.
- The tests are in `tests/test_waves.py`. There are 52, including the whole A15 ingredient
  program written and checked, a direct checker test of the circle, a circle claim about one
  wave, a whole-turn value, a written rate that needs the other wave, a tampered written proof, a
  given that no angle meets, a false claim refuted by an angle, a half turn left open rather than
  refuted, a hand-written false claim that the checker refuses, a regression for each of these
  three: a wave put in for another formula, two opaque angles with different divisors, and an
  `integer` example with a fraction, both joined exploits, the three wave-angle replacement paths and a wave angle at
  the start of a repeat, a repeated `integer` name, and a direct whole-turn claim. Two more cover a
  wave that appears only in a rate, directly and through a joined theorem: the prover refuses the
  substitution early, and an identity placement through the same path still writes a proof the
  checker accepts. Four more put the wave only in the proof that a link fits, for a link's start,
  given, throughout, and bounds, and check the same identity certificate. Five unit tests put it
  only in a link's rates, bounds, given, throughout, or start proof and check that the structural
  walk finds the angle. One more reads a raw polynomial key whose name hides a wave two roots deep,
  directly and through an inverse.
