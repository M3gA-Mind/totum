# 108. Whole numbers that never change, in motions

- **Status:** Accepted
- **Date:** 2026-12-22

## Context

[ADR 39](0039-whole-numbers-floors-and-divisors.md) gave the second checker whole numbers, floors and divisors, and
kept them out of motions: a statement with one was read only for the rules `numbers` and `cases`, and "No whole
unknown in a motion" was left undone. The prover had whole unknowns (`unknown("n", whole=True)`, `integer("n")`),
but it never wrote the step that only whole numbers have, so a program could not use it either.

Many claims about motions hold "for every whole n", and say something else for every real n:

- a start that is a fraction of bounded size: x0 = a/q with whole a and q, and q >= 1, which a real q need not be;
- a family of starts, or a mode, indexed by a whole number;
- a bound with a power that the claim chooses, for every whole N.

A real n in their place is another claim, and often a false one.

## Decision

**A whole unknown may be a fixed number of a motion** by `lasts`, `happens`, `hits`, `settles`, `eventually`,
`returns`, `joined` or `tells`. It never changes, and the words say so:

```text
a, q are whole numbers
x changes at the rate -x
a, q, H never change
given: q > 0 and -a**2 + H**2 >= 0
at first: x * q - a == 0
so, from then on: -x**2 + H**2 >= 0
```

That is `tests/test_whole_numbers_in_motions.py`: from x = a/q, with a and q whole, x^2 stays at most H^2. It is false
for q = 1/2.

- **Fixed.** Every whole number that a motion statement speaks of, also in the events of `lasts`, is in its
  `fixed`. When a statement is read, what it speaks of is read from the list that its words are made from
  (`_said`), so the deadline of `by` and the comparison of `first` ([ADR
  109](0109-moments-by-a-deadline-and-the-first-one.md)) count too. A list kept by hand once missed `first`, and a
  forged file then let k jump at the first moment of `x - k**2 >= 0`. What `lasts` reads with its rule is not read
  yet then: its events, the `when` of `so`, and the level of an event that has to happen. Those are asked by the
  rule, as each event is read (`_check_event`, and `_check_fixed` for the level). And as for a plain unknown, a whole
  number in a formula whose change is worked out, such as one put in for a link's fixed number, is fixed
  (`_check_fixed`). `fixed` used to hold plain unknowns only. A whole unknown with a rate is refused: "a whole
  number never changes: only an unknown has a rate".
- **Where it is put in for.** `Placed` already puts in for a whole unknown only a formula that is whole (ADR 39). That
  is right where another statement is used for other numbers: in a `joined` link, a `use`. It is wrong where the
  formulas say what a state becomes: an event of `lasts` and a step of a method leave a whole number of the start
  where it is, as they leave a plain one, and a method that goes by another one (`goes_by`) holds each whole number of
  its start to itself. Without these, an event could map n to n + 1, and a method shown for n > 7 could be used with
  n := 8 for every whole n > -100.
- **In `tells`,** a whole number of the start is an exact number: a method may compute with it.
- **The prover writes the step `whole`.** For each given `P > 0` in which P is a whole number (whole coefficients and
  whole unknowns, not the angle of a whole turn), it knows `P - 1 >= 0`, and writes the step that the checker has had
  since ADR 39.
- **In `goes`** ([ADR 111](0111-what-a-motion-does-for-the-rest-of-its-life.md)), added later: a whole number is
  fixed there too. Where `goes` asks what a formula is made of (its rates, start, `throughout`, ways and
  assumptions, a split, the formula of a way's number, what is put in for an assumption's `for_each`), a whole number
  counts as fixed, and has to be. The numbers of a way and of an assumption stay plain unknowns. With `exact`, a whole
  number is a fraction, as the words say.
- **Still refused:** floors in any motion (a floor of something that moves jumps), and whole numbers in `reaches`,
  `periodic_orbit`, `encloses`, `emerges`, `settles_at`, `no_closed_orbit`, `comes_back`, `handover`, `repeats`,
  `root` and `each_n`. These follow numbers in boxes, step, or read what they take in ways of their own, and are not
  argued for here.

## Why it is sound

A whole number that never changes is a fixed number with fewer values. A per-moment proof that holds for every real
value of a fixed number holds for every whole one. What only whole numbers have, that none lies above 0 and below 1,
is a fact about a fixed number, so it holds at every moment. `_change` gives a whole atom no rate, as it always has, so
each proof takes it for a number that does not change; that is why the statement has to have it in `fixed`, and the
words say that it never changes.

A whole atom that the statement does not speak of (one that only a proof, a count, a share or a number a method keeps
names) need not be fixed: each proof holds for every whole value of it, so it holds for any one.
What could break this is a whole number that moves, a floor of something that moves, a real formula put in for a whole
number, an event or a method step that changes one, or one method's number standing for another; each is refused, and
`tests/test_whole_numbers_in_motions.py` has a test for each.

## What was decided against

- **A real n where the claim holds for every real n.** Where it does, a goal can say so. But where a constant must be a
  formula of n, a formula for a real n may not be at hand, and a family of starts indexed by j is another family for a
  real j.
- **A flag on a real unknown,** for the reason that ADR 39 gave: every rule would have to leave the flag alone.
- **Every motion rule at once.** `repeats` would need a step n -> n + 1 of its own, and the rules that follow numbers
  in boxes have no use for a whole number yet.

## Consequences

- `fixed` may hold whole atoms. Rules that read it (`_check_fixed`, `_carried`, the words, the numbers a method has)
  are unchanged.
- No statement that the library or the examples print changes. A program that gave a whole unknown to a motion was
  refused before, by the second checker.
- The prover finds `q - 1 >= 0` from `q > 0` for a whole q by itself. Floors and `multiple` are still written by hand.

## What is not done

- The prover cannot put a whole number in for another one with `where`, so a `tells` whose start has a whole number
  cannot be used in a `joined` yet. The second checker would take whole constants there.
- `returns` takes no whole cycle length: its cycle is a plain unknown.
- `repeats` with a step n -> n + 1, and the rules that follow numbers in boxes.
- A number of `same_for_all` is no whole number ("there is a whole number C" is not designed), though a list may
  hold one ([ADR 110](0110-numbers-the-same-for-all.md)).
- `tangent` rates take no whole number ([ADR 116](0116-derivatives-in-the-start.md)).
