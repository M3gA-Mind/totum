# 39. Whole numbers, floors, and divisors in the checker

- **Status:** Accepted for the checker. The prover and the language are not done. A later change
  ([ADR 108](0108-whole-numbers-in-motions.md), 2026-12-22): the prover writes the step `whole`, and a whole
  unknown may be a fixed number of a motion by some rules.
- **Date:** 2026-12-14

## Context

The three-body research needs whole numbers: separation of Diophantine terms, floored updates, and
questions about rational starts. Totum had none. Every unknown is a real number, so `n > 0` gave
nothing more, and `floor` had no meaning. `math.gcd` and `%` work in a Python program, but nothing of
them reaches a proof.

The wrong answers are plain. One is to treat an unknown as whole because the program says so, with no
proof. Another is to let `x > 0` give `x >= 1` for any unknown. A third is a divisor rule that takes
`a | b` without a witness.

## Decision

The file gets two atoms and three steps. Only the checker has them. The prover does not write them.

- `{"whole": "n"}` is an unknown that is a whole number. It has no bound.
- `{"floor": P}` is the greatest whole number not above `P`.
- `floor`, atom, side: `P - f >= 0`, or `f + 1 - P > 0`, where `P` has a value.
- `whole`, P, fact: `P - 1 >= 0`, from the fact `P > 0`, where `P` is a whole number.
- `multiple`, a, b, k, fact, fact: `b - a >= 0`, from `a > 0` and `b > 0`, where `a * k` is `b` and all
  three are whole numbers. `k` is the witness of `a | b`, and the file carries it.

A formula is a whole number if each number in it is whole and each atom in it is a `whole` unknown or a
`floor`.

## Why it is sound

- Sums and products of whole numbers are whole, and a floor is whole. So the test of a formula is
  complete for what it accepts, and it refuses `x`, `n / 2`, `1 / n`, and `sqrt(n)`.
- No whole number lies above 0 and below 1. So `P > 0` gives `P >= 1`. The step asks for the fact
  `P > 0` about the same formula. `P >= 0` gives nothing, as `P` may be 0.
- A floor step needs its formula to have a value, as a root does. Its two facts are what the greatest
  whole number not above `P` is.
- For `multiple`: `a > 0`, `b = a k > 0`, so `k > 0`, as `k <= 0` gives `a k <= 0`. `k` is whole, so
  `k >= 1`, and `b - a = a (k - 1) >= 0`.
- A `whole` unknown and a `floor` are left as free symbols when two formulas are compared. Two formulas
  that are the same polynomial in them are the same for every value. So `_vanishes` stays sound. It does
  not know that two floors of one formula are equal, which only makes it refuse more.
- They have no rate, no end of an integral, no bound, and no place in `repeats` or a motion. A statement
  with one is read only if its rule is `numbers` or `cases`, so no rule that moves them can meet them.
  `_change` refuses them as well.
- A statement with a `whole` unknown may be used with a formula in its place only if the formula is a
  whole number here. A statement with a floor cannot be used for another value yet, as that would need
  the floor facts to carry over.
- Main has since added the same `whole` atom for the counts of whole turns (ADR 35). They are one kind.
  A `whole` that a whole turn counts may stand only for itself when a statement is used, as the rule
  for waves needs. Any other `whole` may stand for a whole-valued formula. A floor is opaque to
  `_vanishes`, like a wave.

The tests are in `tests/test_whole_numbers.py`. They try `x > 0` for a real `x`, `n / 2`, `1 / n`,
`sqrt(n)`, `n >= 0` in place of `n > 0`, a witness that is not whole or does not make the multiple, a
divisor or multiple that is only not below zero, `x - floor(x) > 0`, a floor of what has no value, a real
formula put in for a whole unknown, and a whole unknown in a motion. Each is refused.

## What the words say

The words of a theorem name every whole unknown first: `n is a whole number`. Before this, a claim such
as `given: n > 0, so: n - 1 >= 0` read as a claim over every real number, which is false for `1/2`.
The proof rules were sound. The text was not. A floor shows as `floor(...)`, so it needs no line.

## What is not done

- `integer(name)` now names a whole-number unknown. The prover writes its atoms and proof steps, so programs can use it.
- No greatest common divisor in the file. For concrete numbers Python's `math.gcd` is exact, but a
  program that uses it is not checked by the file. A sound version would carry Bezout numbers
  `g = s a + t b` with `g | a` and `g | b`, and check them with exact whole arithmetic.
- No divisibility as a claim of its own, and no remainder. `multiple` is only what it says.
- No whole unknown in a motion or in `repeats`. A step `n -> n + 1` would be sound and needs its own rule.
- `x > 0` and `x < 1` do not give a whole number unless the formula is one.

## What we decided against

- **A flag on an ordinary unknown.** The checker would have to trust that every rule leaves the flag
  alone, including the ones that put a formula in for an unknown. A separate atom kind is refused by every
  rule that does not name it.
- **`P > 0` gives `P >= 1` for any formula the prover says is whole.** The checker works it out.
- **A divisor claim with no witness.** `a | b` is `exists k`, and the file has to name the `k`.
