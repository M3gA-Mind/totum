# 137. Numbers that a motion defines, in the rates of `goes`

- **Status:** Accepted
- **Date:** 2026-12-26

## Context

[ADR 120](0120-numbers-a-motion-defines-in-rates.md) let a number that a motion defines be in the rates of `lasts`,
`happens`, `hits`, `eventually` and `joined`, by its value. [ADR 126](0126-numbers-a-motion-defines-in-claims.md)
let one be in what `goes` says, and left its rates out: they were not argued for yet. Physics needs them there. The
slow rates of an averaged motion are means over the fast motion through the current state: an oscillator whose
length changes slowly, or a satellite whose orbit drifts at the mean of a small pull over one turn. What such a motion
does for the rest of its life is a `goes`.

## Decision

`goes` takes such a number in its rates, by its value, at arguments that are polynomials in plain unknowns, moving or
fixed. A sum z that gathers how long a ball thrown at w from the height h is in the air never falls:

```python
rates = [(w, 1), (z, flight.end(s)(w, h))]
up = ending("the sum never falls", says(always=[z >= 0]))


@theorem
def the_sum_never_falls():
    with given(h > 0, w0 >= 0, z0 >= 0):
        return goes(rates, [w == w0, z == z0], [up], by=answers(up, [the_time_in_the_air_adds_up]))
```

`the_time_in_the_air_adds_up` is ADR 120's `lasts`, with `ends(flight, at=[w, h], ...)` in its `using`. The checker
prints, after the two lines of the motion `flight`:

```text
w changes at the rate 1
z changes at the rate flight.s(w, h)
h, w0, z0 never change
given: h > 0 and w0 >= 0 and z0 >= 0
at first: w - w0 == 0 and z - z0 == 0
for each motion from such a start, it goes one of these ways, which is then true of it:
the way 'the sum never falls' says that all of this is so
from the start on: z >= 0
```

There are no new words and no new field in a proof file. A stated `goes`, a split (`either_fixed`, `either`), a way
that takes an assumption or says `so` at the moments of `when`, `exact=True`, and `same_for_all` around such a `goes`
are all taken.

**This loosens the second checker.** `follows._ask_where_they_are` now takes a file with such a number in the rates
of `goes`, which it refused before. The argument for it is below. The change also adds two refusals, which take away
only what no file could hold before: such a number in the rates of `goes` at other arguments, and in the rates of
what a question asks (`motion_questions._ask_motion_question`), which a file written by hand could hold but which
the rate rule refused until now.

**What the second checker asks** (`follows._ask_where_they_are`, `motion_questions._ask_motion_question`):

- `goes` is among the rules whose rates may hold such a number (`follows._IN_RATES`), beside ADR 120's five.
- In the rates of `goes` it is at arguments that are polynomials in plain unknowns, moving or fixed, so far: "in the
  rates of goes, a number that a motion defines is at arguments that are polynomials in plain unknowns, moving or
  fixed, so far: make any other argument, such as a root, pi or a whole number, a plain unknown of its own, with its
  rate or what is given of it".
- A question about a motion ([ADR 132](0132-questions-about-how-a-motion-goes.md)) takes none in the rates of what
  it asks: "in a question, a number that a motion defines is in no rate, so far: the answer no needs a lasts_for,
  which takes none". It takes one in a way or an assumption, as before.
- All else is as ADR 126 has it. Nothing given holds one, nor a way's `by` or `first`, a moment's formula, a number of
  `some` or `for_each`, or `either_fixed`. No derivative of one is in a rate, and the rates of a derivative in the
  start take none (`tangents._check_in_start`).

**The prover** takes the second checker's own list of rules (`prover.motion.NUMBERS_IN_RATES`) and its words for
the arguments. A question is written and read as the file has it before it is kept, so the prover refuses one with
such a rate in the checker's own words.

## Why it cannot let a false claim be checked

Of the rules of `goes`, two read its rates for what they mean.

- **A way.** `_say` gives a way's `joined` the same rates and definitions (`rules_methods._Method._say`), and ADR 120's
  argument holds there. It argues from one moment to the next. Facts about the number come only from `ends` and
  `at_end` at that moment, which hold of the number at that state whatever motion it is on. And `moving` gives it a
  value at each moment, which is true, as a motion obeys its rates only where they have a value.
  - Two parts of that `joined` were never read with such a rate before, as only a way's `joined` has them.
  - **An assumption** (`assumed`) takes part of an assumption as a fact of the same motion. That motion obeys the
    same rates, and an assumption is true at every moment of every motion spoken of; a `once` part waits unless the
    motion ends first.
  - **`so` at the moments of `when`** is shown at moments of the motion, where `moving` gives the number its value.
    `when` holds none (ADR 126).
- **A side of a split.** `_side` keys the rates, each such number by its whole definition, its unknown and its
  arguments (`shapes._Keys`), so a side is about this motion. `either_fixed` is the excluded middle of a comparison
  of the fixed numbers, and `either` that of one claim with a value at every moment, along each motion. Neither
  reads the rates otherwise.

The other readers take nothing from a rate's value. `either` reads which unknowns move and that the clock's rate is
the number 1 (`rules_goes._sides`); `same_for_all` reads the rates for an atom made of a chosen number (ADR 126,
rule 2); the words print them; and a question reads the rates of what it asks, and refuses such a number there.

**No rule needs the motion to be the only one.** Each rule that shows a way argues for every motion that obeys the
rates, as ADR 120 says, and none needs a motion from a start to be unique, or the rates to be Lipschitz.

- In `lasts`, the change of each `>=` claim is shown not below zero wherever what is given, `throughout`, the `>`
  claims and the earlier `>=` claims hold. The claim itself is not among them (`rules_motion._check_lasts`), so it
  never falls along any motion, unique or not. Its rule with a share is Gronwall's, which also holds of every motion.
- The one reader of the checker that needs the motion to be unique is `_carried` (`rules_joined._carried`), which
  says that a motion goes on to a link's goal. It takes no rate that is not a polynomial in what moves and what is
  fixed, so it never takes a rate with such a number, and nothing says that such a motion goes on.

So a rate may hold `sqrt(F)`, `sqrt(sqrt(F**2))` or `sqrt(sqrt(x**2))`, which have no derivative where what is under
the root is 0, as any rate may today.

**Arguments are polynomials in plain unknowns, moving or fixed, so far.** This is a limit of scope, and the argument
above does not rest on it. The same motion can be written with any such argument as an unknown of its own, with its
rate, and that is taken. A root, one over something, a wave, pi or a whole number as an argument is taken by nothing
that needs it yet. A field, or another such number, as an argument would need an argument of its own: what a premise
at every point says at the number's arguments, and how a key and `_change` read a number of a definition inside
another one's arguments.

**First derivatives are enough.** No rule of `goes` differentiates a rate. A claim that holds the number is
differentiated with its first derivatives (ADR 126, Decision 2). A derivative of the number in a rate, the change of
a derivative whose arguments move, and the rates of a derivative in the start are refused, for every rule.

**Where the number has no value.** It has none where its definition never reaches its end, only touches it, or ends
first at a divisor. A motion that comes to such a state leaves every closed bounded set on which its rates have a
value, and ends. What a way says is so up to then: "unless the motion ends first" (ADR 111). No rule of `goes`
concludes that a motion goes on, and `lasts_for`, which does, takes no such number.

**Why a question takes none in its rates.** Its side no needs a `lasts_for` with the same rates, which takes none,
so such a question could be answered yes and never no. A number in a way has both sides, as ADR 132 has it.

## What a goal says: two limits that are not refused

Neither lets a false claim through. Each lets a goal say less than its words seem to.

- **Where the number loses its value on part of the starts.** An averaged motion ends wherever the mean loses its
  value, and each way says nothing past that moment, though the words print only the definition's own line about
  where its numbers have a value. Whoever writes such a goal should show, in its text, that the number has a value on
  the whole region of its starts, and check it numerically at many starts before posting it.
- **A pin, as [ADR 110](0110-numbers-the-same-for-all.md) knows it.** In `same_for_all`, what is taken for true of
  the motion holds no such number at a chosen number (ADR 126, rule 2), which is read as written. It does not catch
  `z' = top.s(p, y)` with y of rate 0 started at `y == C`: a choice of C at which `top.s` has no value would leave no
  motion. That is ADR 110's limit for a pin through a moving unknown, now in the rates too.

## What was decided against

- **Refusing every definition in what a question asks.** ADR 132 takes one in a way or an assumption, and both sides
  can be shown there. Only a rate leaves no side no.
- **Refusing `exact=True`.** In `goes` it says only that the fixed numbers are fractions. The words, the matching of a
  side, and the kinds of a formula in `same_for_all` read it, and none of them reads the rates.
- **A stated `joined`.** It takes such rates already, but it would be a new form of goal, while every goal of a motion
  is a `goes`.
- **A tied unknown in place of such a rate:** `z' = m`, m at the rate of any field G(t), and `m - F == 0` at every
  moment. It says the same of what holds from the start on and at a first moment, and less of what comes. Its meaning
  rests on F along the motion being C^2, which nothing argues. It needs an unknown, a field and a tie for each
  number, and a reader has to undo it.
- **Arguments of any formula, now.** Nothing needs them, and a field or another such number there needs an argument
  of its own (see above).

## What is not done

- These numbers in the rates of `tells` (a method works its numbers out exactly), of a question, or of a derivative
  in the start; a derivative of one in a rate.
- Arguments that are not polynomials in plain unknowns: a root, one over something, a wave, pi, a whole number, a
  field, another such number.
- Events in `goes`.

## Consequences

- `follows._IN_RATES` holds "goes", and the reader imports it, so the rules that may speak of these numbers are listed
  once. Two refusals print new words: the one for a rule whose rates take none, "... in the rates of lasts, happens,
  hits, eventually, joined, goes alone, so far", and the reader's, which lists the same rules.
- Two tests that pinned those words change. `test_refuses_such_a_number_in_the_rates_of_goes`, which pinned the
  refusal that this record lifts, now forges the same rate in `tells` and pins its refusal
  (`test_refuses_such_a_number_in_the_rates_of_tells`); and the `lasts_for` case of
  `test_the_second_checker_takes_these_numbers_only_in_claims_and_some_rates` pins the reader's new list.
  `tests/test_defined_numbers_in_goes_rates.py` holds the rest.
- A definition with names in its block ([ADR 136](0136-names-inside-a-definition.md)) is in the rates as any other:
  its block prints before the rates of `goes`, and a name that also holds an unknown of `goes` is refused as ADR 136
  says (`test_a_name_inside_a_definition_in_the_rates_of_goes`).
- A proof file has the same format. Every statement taken before is taken, and prints, as before.
