# 120. Numbers that a motion defines, in the rates of another motion

- **Status:** Accepted
- **Date:** 2026-12-23

## Context

[ADR 119](0119-numbers-a-motion-defines.md) gave numbers that a motion defines, such as how long a ball thrown at
u is in the air, to claims about numbers. Many motions have such a number in their rates: an averaged motion
whose rates are means over the fast orbit through the current state, or a slow drift driven by a time that a fast
motion takes. This is Decision 5 of the design note (`design-F9-numbers-a-motion-defines.md`).

## Decision

A number that a motion defines may be in the rates of `lasts`, `happens`, `hits`, `eventually` and `joined`, at
formulas of the state, by its value. A proof at one moment gets facts about it only by `ends` and `at_end` there,
whose given and start are shown from what is so at that moment. In the prover, `lasts` takes `ends(...)` in its
`using`, and each proof that a claim does not fall takes what it says at that moment:

```python
w, z = unknown("w"), unknown("z")


@theorem
def the_time_in_the_air_adds_up():
    with given(h > 0):
        return lasts(
            [(w, 1), (z, flight.end(s)(w, h))],
            always=[],
            never_falls=[w >= 0, z >= 0],
            using=[ends(flight, at=[w, h], first=where_it_lands, goes=it_is_down_in_time)],
        )
```

```text
... the two lines of the motion flight, as in ADR 119 ...
w changes at the rate 1
z changes at the rate flight.s(w, h)
h never changes
given: h > 0
at first: w >= 0 and z >= 0
so, from then on: w >= 0 and z >= 0
```

The second checker asks:

- the statement is of one of the five rules, and has the definitions of its numbers (`follows`), checked as in
  ADR 119, with no unknown of a definition in another part of the statement;
- such a number is in the rates alone: not in what is given, the start, what holds at every moment, the claims, the
  moment of `first` or `by`, an event, or what holds at every point, nor in what a rule reads beside its words,
  such as what counts down in `happens` and `eventually`, the level and rise of `hits`, a share that `lasts` adds
  up, or the level of an event that has to happen;
- no unknown or argument of a definition moves in the motion or is fixed in it;
- in a rate it is a value, not a derivative: a rate with a derivative of order j needs a motion of order j + 1 for
  the motion from a start to be one, and a definition has order 1 so far;
- where a statement with one is read with formulas put in (a link of `joined`, an event that keeps a claim),
  it stands only for the same number of a definition with the same key, at the arguments put in (`Placed`).

## Why it cannot let a false claim be checked

Each of the five rules argues for every motion that obeys its rates, from one moment to the next, with facts about
the numbers at that moment, as it does for a field ([ADR 112](0112-fields-in-motions.md)). Such a number has a
value on an open set D of its arguments and is C^1 there (ADR 119). So a rate with it, at formulas of the state, is
C^1 wherever it has a value, and the motion from a start is the only one (Picard and Lindelof); the rules that need
that get it. A motion obeys its rates only where they have a value, so at each moment the number has one, which is
what the step `moving` gives. Every other fact about it at a moment comes from `ends` or `at_end` there, which are
true of the number at that state, whatever motion the state is on. The number changes along the motion as its
arguments do, but nothing here differentiates it: it is in no claim, and no rate is differentiated, so `_change`
gives it no rate and refuses one whose arguments move. `_carried` takes it as not carried, so a `joined` with one in
its rates never says that its goal is sure to come. An event makes nothing of it and does not happen by it.

## What was decided against

- **Such a number in the claims of a motion.** The checker could differentiate it along the motion by the chain rule,
  with its derivatives in the arguments. But no exact start can be worked out at which a claim about it holds, which
  the prover asks so that a claim is not about no motion at all, so no such proof could be written or tested. It
  waits for a way to show that a start exists from `ends`.
- **`tells`.** A method works its numbers out exactly, and these numbers cannot be.
- **`ends` in the `using` of every rule at once.** `lasts` takes it now; the second checker takes the step in any
  proof at a moment, so a hand-written proof of the other four may use it too.

## What is not done

- These numbers in what a motion says, and their derivatives in rates (a definition of order 2).
- `ends` in the prover's `happens`, `hits`, `eventually` and `joined`; they take such a rate, and refuse what needs
  a fact about it.
- Every other rule refuses these numbers, as ADR 119 says.

## Consequences

- The five rules read `follows`; `_check_definitions` asks the rest at read time; `_check_event` refuses such a number
  in an event. Every statement without one reads and prints as before.
- [ADR 137](0137-numbers-a-motion-defines-in-the-rates-of-goes.md) adds the rates of `goes`, by the same argument.
