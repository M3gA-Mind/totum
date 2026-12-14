---
description: Write each proof down step by step, and check it with a small program that shares no code with the prover.
---

# Proofs that another program can check

Totum finds [proofs for every case](every-case.md). It can also write them down, with every step, so that
something that does not trust it can check them.

```sh
totum --proofs proofs.json src/lib examples    # check programs, and write their proofs
python -m totum.certificates proofs.json       # check the proofs, without the prover
```

The first does what `totum` always does. Then it writes each theorem about every case to the file, reads the
file back, and checks it. It exits with 1 if a proof cannot be written down, or is refused.

The second reads only the file. If you do not want to run any other part of Totum, copy `certificates.py` out of it
and run `python certificates.py proofs.json`, as it needs nothing but Python. It prints what each theorem says, made from the formulas that it checked:

```text
proofs.json: ok (4 theorems)

a_steady_climb_gets_to_any_height
  R changes at the rate v
  v changes at the rate -G * M * (1 / (R))**2
  G, M, w, L never change
  given: w > 0
  at every moment: -w + v > 0
  so, at some later moment: -L + R >= 0
```

**Read those lines.** The checker shows that what they say follows. Whether that is what you meant is up to you.

## Why there are two

The prover has to be clever, as it searches. The checker does not search. It is one file,
`src/totum/certificates.py`, it uses nothing else of Totum, and it can be read in one sitting. A mistake in
the prover gives a file that is refused, unless the checker has a mistake that fits it.

It has been of use. A review found that `joined` forgot a bound: for `p` above 0, with `p` only in what is
given, a theorem could be used for `p = -2`. So it was "shown" that a thing which falls stays up. The prover
had passed 11,721 random joins by then. The checker refused that one, without having been written for it.

## What is in the file

`format` is 1. `theorems` lists each theorem, with the numbers of the `statements` that it shows. A statement
builds only on those before it.

**Formulas.** Each statement has a table of *atoms*. An atom is one of these, and is made of earlier ones only:

| Atom | What it is |
| --- | --- |
| `{"name": "x"}`, `{"name": "w", "above": "0"}` | an unknown number, perhaps above a bound |
| `{"whole": "n"}` | an unknown that is a whole number, with no bound |
| `{"floor": P}` | the floor of the polynomial P: the greatest whole number not above it |
| `{"root": P}` | the square root of the polynomial P |
| `{"inverse": P}` | one over P |
| `{"exp": P}`, `{"log": P}` | e to the power P, and the natural log of P, which has a value only where P is above 0 |
| `{"least": [P, ...]}` | the least of one or more polynomials in unknowns: one of them, and not above any |
| `{"integral": {"of": P, "by": n, "antiderivative": P, "rates": [...], "at_from": [...], "at_to": [...]}}` | a definite integral, with its integrand, parameter, antiderivative, rates, and the parameter's values at the ends |
| `{"open_integral": {"of": P, "by": n, "rates": [...], "at_from": [...], "at_to": [...]}}` | an integral left open: a number with no value worked out, over a motion of the parameter and unknowns that change at one other unknown each, with the value of each at the ends |
| `{"whole": "k"}` | a whole number |
| `{"pi": []}` | the exact angle pi |
| `{"whole_turn": P}` | the exact angle `2 pi` times a whole number P, which has only whole atoms and whole numbers |
| `{"sin": P}`, `{"cos": P}` | the exact sine or cosine of the angle P, made of earlier atoms |

A polynomial is a list of terms, each a fraction with powers of atoms: `[["-1/2", [[0, 2], [1, 1]]]]` is
`-(1/2) x^2 y`. A claim is `[">", P]`, which says that P is above zero. The others are `>=`, `==`, and `!=`.

**The waves.** A sine and a cosine of the same angle are the two waves of that angle. Their
squares add to one, and at a whole turn they are 0 and 1. A wave of a whole or half multiple of
pi is also known: 0 and 1, or 0 and -1, or 1 and 0, or -1 and 0. No other share of pi has a
value here, and nothing says that every point of the circle is a wave of some angle. A sine
squared is one less the cosine squared, which both the prover and the checker write; a sine left
alone has power zero or one. The checker settles a formula with the circle and the known values
before it decides whether it is zero. It reads the rate of a wave by the chain rule: the sine
changes at the cosine times the rate of its angle, and the cosine at minus the sine times that
rate. A whole turn and pi do not change. The addition law is not a step either: the prover
expands `sin(a + b)` into waves of `a` and `b` when it makes the formula, so the checker only
sees the result. A wave of the opposite angle or of a whole multiple is made in the same way, so
`sin(2 u)` is in the file as `2 sin(u) cos(u)`, and its bound `sin(2 u) <= 1` as two squares that
add up by the circle of `u`. The one place where the checker makes a wave itself is the end of an
interval, and there it has these laws, as the step `increases` says below
([ADR 57](../adr/0057-a-wave-of-a-multiple-is-made-of-the-waves-of-the-angle.md)). A theorem with one of these atoms may be placed only with that same atom, and
not with another formula of the same kind. An angle whose wave the theorem uses may not be
replaced either, as the wave would then stand for one that was not shown.

**Steps.** A proof is a list of steps. Each adds one fact, apart from `moving`, and can use the facts before it by
number.

| Step | What it adds |
| --- | --- |
| `given`, kind, P, whole | something taken for true. The rule has to allow it. `whole` says that it also gives P a value |
| `moving` | that the rates have a value, as the motion goes on |
| `above`, atom | that an unknown is above its bound |
| `exists`, atom, fact | that a root, one over something, or a log has a value, as the fact is about what it is made of. A root takes `>`, `>=`, or `==`, one over `>` or `!=`, and a log only `>` |
| `sum`, kind, P, parts | P, as the sum of the parts. A part is a number times facts times squares |
| `absurd`, kind, P, parts | P, as the parts add up to `0 > 0` if it is false. The fact -1 is that it is false |
| `equal`, P, fact, fact | that P is zero, as neither P nor -P is below it |
| `nonzero`, P, Q, fact | that P is not zero, as P times Q is not |
| `factors`, P, facts | that P is not zero, as it is a product of what is not |
| `square`, fact | that the square of what is not zero is above it |
| `use`, statement, claim, formulas, facts, bounds | what an earlier statement says, with formulas in for its atoms |
| `kept`, statement, claim, at, names, given, each | in a proof of `repeats`, what an earlier `repeats` keeps, `at` the start, `now` before the step, or `next` after it |
| `integral`, atom | that the integral is its antiderivative at the end, less at the start |
| `integral`, atom, fact | for an integral by parts with a changing unknown: the same, with a fact that the ends differ |
| `integral`, atom, fact, steps | for an integral with a log, a root, or one over something: the same, with a fact that the ends are in order, and a proof that all of it has a value at any point between them |
| `window`, inner, outer, orders | that an integral of a factor not below zero times the size of a wave, over the inner ends, is at most that over the outer ends, from three facts that the ends are in order |
| `exp`, atom | that e to a power has a value, as the power has, and is above 0 |
| `exp_zero`, atom | that e to the power 0 is 1 |
| `exp_add`, atom, atom, atom | that e to a sum is the product of the e's of its parts |
| `exp_log`, atom, atom | that e to the power of a log is what the log is of |
| `log_exp`, atom, atom | that the log of e to a power is that power |
| `exp_mono`, atom, atom, fact | that e to a power is above (or not below) another, as the fact says that the power is |
| `log_mono`, atom, atom, fact | the same of two logs, which both have a value |
| `exp_bound`, atom | that e to a power is not below 1 more than the power |
| `log_bound`, atom | that a log is not above what it is the log of, less 1 |
| `least`, atom, which | with `which` below the number of members, that the member is not below the least. With `which` equal to it, that the product of each member less the least is 0, so that the least is one of them |
| `lower`, kind, P, atom, facts | P, which is the least and a rest without it. A fact for each member says that it plus the rest is `>` or `>=` 0, and then so is P |
| `increases`, atom, start, end, P, fact, steps | that the formula P at `end`, less at `start`, is not below zero. P is a polynomial in unknowns, the exact pi, waves, roots, one over a polynomial of these, e to a power, and logs. `steps` show that its change by the unknown `atom` is not below zero for any value between the ends, and that each root, each one over something, each e to a power, and each log in P, and in its change, has a value there. `fact` is that `start` is not above `end` |
| `import`, fact | only inside `steps` of `increases`: a fact of the proof around it that says nothing of the unknown that runs |
| `floor`, atom, `below` or `above` | that `P - f >= 0`, or that `f + 1 - P > 0`, for the floor `f` of P, where P has a value |
| `whole`, P, fact | that `P - 1 >= 0`, from the fact that `P > 0`, where P is a whole number |
| `multiple`, a, b, k, fact, fact | that `b - a >= 0`, from `a > 0` and `b > 0`, where `b` is `a * k` and all three are whole numbers |

**Whole numbers.** A formula is a whole number if each number in it is whole, and each atom in it is a
`whole` unknown or a `floor`. Sums and products of whole numbers are whole, so that is all the checker asks.
The one thing a whole number has that a number does not is that none lies above 0 and below 1. That is the
step `whole`, and nothing else uses it. A real unknown is never taken for a whole number: `x > 0` gives
`x >= 1` only for a `whole` unknown, and for `x` a refusal. `multiple` carries the witness `k` of
`a | b` in the file. The checker asks that `a * k` and `b` are the same formula, that the three are whole,
and that `a` and `b` are above 0. Then `k` is above 0, as `a * k` is, so it is not below 1, and
`b - a = a (k - 1)` is not below 0. A statement that has a `whole` or a `floor` is of the rule `numbers` or
`cases` only. A statement may be used for other formulas in its whole unknowns only if they are whole
numbers. A `floor` cannot be put in for another value yet.


**A definite integral.** An integral atom is not an axiom. Its declaration carries the exhibited
antiderivative, the parameter, and the rate of every name that changes. The integral is over the parameter
alone. The checker asks that the parameter changes at the rate 1 and that the rate of the antiderivative
along the rates is the integrand `of`. The only ends in the atom are the parameter's. The checker computes
the antiderivative at the end, less at the start, and the `integral` step puts that value in for the atom.

There are two conservative fragments. The original one has polynomials in the parameter and ordinary names
that do not change along it. The wave-aware one has exactly the rate map `t' = 1` and polynomials in `t`,
`sin(t)`, `cos(t)`, and fixed ordinary unknown coefficients. Its ends are only zero, one fixed ordinary
unknown angle, or a direct `whole_turn(k)`. Roots, inverses, nested integrals and waves, other angles, and
other rates are refused there.

The original fragment also takes e to a power of these, with exactly the rate map `t' = 1`. e to a
polynomial has a value and a rate at every number, so nothing else is asked. Each `exp` is made again at
each end, from an atom that is in the list before the integral, or as 1 for the power 0.

**An integral with a log, a root, or one over something.** These have no value at some numbers, and a root
has no rate where it is zero. So such an atom is read, but nothing is known of it until its step. When it is
read, the checker asks that its atoms are unknowns, e to a power, logs, roots, and one over these, that only
the parameter changes, at the rate 1, and has no bound, that the ends are polynomials in other unknowns,
and that the antiderivative changes at the integrand. It works out the value with each atom made again at
each end, as `increases` does. The atom is then opaque: it is not rewritten as its value, it may not be in a
motion that moves anything it is made of, and a claim about it that is taken for true gives a value to none
of its parts. The step `integral`, atom, fact, steps gives it its value. The fact says that the end is not
below the start, or that the start is not below the end. The steps are a proof for any one number of the
parameter between the two, set up as the proof inside `increases` is: two facts to begin with, `import` only
of what says nothing of the parameter, and no `given`. It has to give a value to every atom of the
antiderivative, of the integrand, and of the rate that the checker works out, with one over each root that
changes and one over what each log is of. Then all of it is differentiable and continuous on the closed
interval, and the fundamental theorem gives the value. See [definite integrals](integrals.md) and
[ADR 60](../adr/0060-integrals-of-e-logs-division-and-roots.md).

Endpoint substitution replaces the parameter and every wave together. At zero and whole turns the checker
uses the exact angle-level sine and cosine values. At a symbolic ordinary angle, each endpoint wave it needs
must already be an atom before the integral, with exactly the required kind and angle. There is no serialized
integral value or auxiliary endpoint wave value to trust. A changed end therefore gives a newly computed
value, not the old one.

**The size of a wave.** An integral atom with `"wave": "sin"` or `"cos"`, and a `"factor"`, is the
integral of `factor * |wave|`. The checker reads `of` as `factor` times the sine or cosine of the parameter,
and checks the antiderivative changes at `of`. With both ends a half number of pi, it sums over the stretches
between the quarters, the sign read off the exact wave values at their ends, which have one zero and one
unit. Otherwise it needs the antiderivative to be zero where the wave is, and then the value is
`|wave| R` at the ends, for the root atom of the genuine wave at each symbolic end. A constant that
makes `|wave| R` jump is refused. With `"opaque": true` there is no antiderivative and no value: only
`window` gives a fact about it, and its `integral` step, its change in a motion, and its putting in for
another atom are all refused. `window` checks that the two integrals have the same wave, parameter,
integrand, and a factor of nonnegative numbers times even powers of waves, and that each of the three
facts is the difference of the ends it names, at least zero.

The value is a formula in the state; it moves with any name in that formula that moves in the surrounding
motion, including by the wave chain rule. See [definite integrals](integrals.md). An integral cannot be put
in for another atom or used by another theorem yet.

**Integration by parts.** An `integral` atom may have `"against": n`, the index of an `open_integral` that comes
before it. Then the checker asks that both are over the same parameter, rates, and ends, that the rate of the
antiderivative along the rates is the sum of the two integrands, and that every rate of a changing unknown is
one other unknown that is not in the antiderivative and is nobody else's rate. The ends of each changing
unknown are names that do not change, and the ends of the parameter follow the wave rules above. The value
is the antiderivative at the end, less at the start, less the open integral, with every wave rebuilt at the
ends. Such an atom is opaque to the checker's own arithmetic, and not rewritten as its value. The `integral`
step adds that value as a fact, and when an unknown changes it names a fact that is `>` or `!=`, of the
end less the start of the parameter, or of its negative. An open integral that the motion of a `lasts` could
move is refused. See [integration by parts](integrals.md#integration-by-parts).
**E and log.** An `exp` or `log` atom is a name that `_vanishes` does not look inside: two formulas that have
them are the same only if they are the same with each as a name. What they are is said by the steps in
the table, each of which asks what its law needs. A log has a value only by `exists` with a fact `>` of what it
is the log of, by being taken for true with a value in a theorem, or by being in the rates of a motion, as a
root does. The change of `exp P` is `exp P` times the change of `P`, and that of `log P` is the change of `P`
times one over `P`, which has to be an atom of the statement. An `exp` or `log` atom is not put in for another
value by `use`, an event, or `repeats`, and `reaches` has no tube for one. A proof may have atoms that its claim
does not have, such as `{"exp": []}` for e to the power 0, or the log of e to a power: the prover makes them where a law
needs a name ([ADR 55](../adr/0055-names-that-the-laws-of-e-and-log-need.md)). The checker treats them as any other
atom, and each still gets its value from a step. See [exp and log](exp-log.md).
**The least of some numbers.** A `least` atom is a number like an unknown for every identity: `_vanishes` takes it for one
that nobody has chosen. It has a value in each state, and it is one of its members and not above any of them. Its
members are polynomials in unknowns, at least one. It has no rate, so a statement with one is refused unless its rule
is `numbers` or `cases`, and it cannot be put in for another atom or used by another theorem. See
[finite sets](finite-sets.md).
**An increase.** The step `increases` is the mean value theorem for a polynomial, a wave, a root, a quotient,
e to a power, or a log (see below). The checker works out the change of P by the unknown, and asks the proof inside for a run of its own. It starts with two facts: the unknown is
not below `start` and not above `end`. It may take, with `import`, only the facts around it that say nothing of the
unknown, also inside a root, below a line, or in the value of an integral. It may not use `given`, and the unknown
may have no bound. A fact about the unknown itself could be true only at its one value, and the proof is for each value
between the ends. See [intervals](intervals.md).
For waves, roots, quotients, e to a power, and logs the checker asks more. Every atom of P and of its change, and every atom that it is
made of, has to have a value in the proof inside, where the unknown is any number between the ends. For one over
something that is a step `exists` with the fact that it is not zero, and for a root of something it is the same for
one over the root, so that what is under the root is above zero. Then each of them is differentiable at each point
between the ends, and `_change` gives its rate by the chain rule. Then the checker writes P at the two ends itself:
each atom that is about the unknown becomes the atom of the same kind and of the same formula at the end, which has
to be in the list of atoms, or the exact value of a wave at a known angle, or the inverse of a number, or 1 for e
to the power 0, or 0 for the log of 1. It asks that every atom of what it adds has a value outside.
e to a power and a log are taken in the same way ([ADR 58](../adr/0058-one-step-for-every-function-with-a-rate.md)).
e to a power has a value wherever its power has, by the step `exp`. A log has one only by `exists` with a fact `>`,
so the proof inside shows that what it is the log of is above zero at each point between the ends. Its change is
over that, so one over it has to be an atom of the statement.
A wave whose angle at the end has no atom of its own is made from waves that are in the list, by three laws
(`_wave_by_laws`). The opposite angle turns the sine and keeps the cosine. The sum of two angles has the sine
`sin a cos b + cos a sin b` and the cosine `cos a cos b - sin a sin b`. A whole multiple of an angle is that
angle added up. So at the end `2 a + b` the sine of the unknown is made from the four waves of `a` and `b`, and
at `3 a / 2` from the two waves of `a / 2`. Each law holds for every angle, so the wave that is made is the wave
of the end, however the prover wrote it, and the two are the same up to the circle. Every wave that a law needs
has to be in the list, or the step is refused
([ADR 57](../adr/0057-a-wave-of-a-multiple-is-made-of-the-waves-of-the-angle.md)). A floor, a whole number, a whole turn, a least, and an integral are
refused.
**Boxes.** An `encloses` statement has `rates`, `fixed`, `start` (one `==` for each unknown), `goal`, `always`, a `time`,
and `steps`. Each step has a `time`, a `box`, and an `end`, as lists of `[low, high]` for the unknowns that have a
rate, in the order of their atoms. All numbers are strings that hold a whole number or a fraction. The checker works
out the interval of every rate over the box, and asks that the box holds the start and is mapped into itself, that
`time` times the size of the slopes is below 1, and that the `end` holds what a step of the first and of the second
order gives. Then it shows each claim from intervals. See [boxes](flows.md).

Something given as `!=` is used through its `square`. Something given as `==`, say `e == 0`, may be multiplied by
any monomial `m`, of either sign. That is written as a `sum` with two parts, `e (m + 1)^2 / 4` and
`(-e) (m - 1)^2 / 4`, which add up to `e m`. So neither needs a step of its own.

**Rules.** `rule` says what has to be shown. The checker works out the rates of change itself.

| Rule | What is shown |
| --- | --- |
| `numbers` | each claim, from what is given |
| `cases` | one claim twice: once with `on` given too, and once with its other side. `on` is a comparison whose formula has a value where the rest is given |
| `lasts` | that each claim with `>=` does not fall, and that each with `>` is not lost when it is only just true. Each claim of `always` after those of `start` follows from them at each moment. For each of its `events`, that each claim of `start` is true of what the event makes of a state in which they are, with its `when` |
| `happens` | that the count is not below zero, and falls at a fixed rate above zero, until the goal is met |
| `hits` | that the rise is above zero, that the level rises at least so fast while it is below zero, and that it has a value without that. The checker makes `start` and `goal` itself from the level, the rise, and the clock |
| `settles` | that the formula is never beyond its `bound`, and that it never turns back, with `falls` for which way it goes. The `margin` has to be above 0, and it and the limit may be in nothing that is assumed |
| `each_n` | each claim of `always` from `given`, `each`, and `large`, with no unknown of `varies` in `given` or `always`. Each claim of `large` is `grows * a + b >= 0`, with `a` and `b` of unknowns outside `varies`, and `a > 0` among `given`, or a constant above 0 |
| `repeats` | each claim for what the unknowns start at, and for what one step makes of them |
| `joined` | that each theorem speaks of this motion, and that what it needs is true at that moment |
| `reaches` | that no motion from the box can leave a tube, step by step, and that the goal is true at the end |
| `encloses` | that from an exact start there is one motion, for the `time`, that is in each step's box, and that `goal` is true at the end and `always` throughout. See [boxes](flows.md) |

The checker works out the other side of `on` itself: of `>` it is `<=`, of `>=` it is `<`, and `==` and `!=` are
each the other's. A number is on one side or the other, so the two are every case. The file does not say which
paths a theorem took at an `if`. It has what each path showed, with the sides of the path given.

The reason why each is enough is in [proofs for every case](every-case.md), for `cases` in [taking cases](cases.md),
and for `reaches` in [following motions](orbits.md), and for `encloses` in [boxes](flows.md).

`reaches` has tubes in place of steps. `many`, `most`, and `bits` say how many places and errors there are, which powers
are kept, and that all numbers are whole multiples of 1 / 2^`bits`. Each of its `steps` has its `time`, a tube for each
atom, how much each may `grow`, and how the errors are `turned` from the step before. A tube is a list of terms and a
width. A term has a power of time, then one for each place and error. `when` is the time in the last step at which an
equality comes true.

**In proportion to itself.** In `lasts`, the proof of a claim `p > 0` may be
`{"lasts": [">", p], "share": g, "rest": steps, "value": steps}` instead of a list of steps. Then `rest` has to show
that the change of `p`, less `g p`, is not below zero, from what is true while every claim of `start` is. And `value`
has to give each atom of `g` a value, from what is true where they are only just true. That is the rule of
[what never runs out](every-case.md#what-never-runs-out). Without `value`, `x' = -1` would pass with the share
`-1 / x`, and `x` reaches 0. Each unknown in `g` has a rate or is in `fixed`, as one that may be any number at each
moment could grow without bound. The proofs of claims with `>` come in the order in which they were shown, and each may
take those before it for true at that moment, but not those after it, so that no two lean on each other.

**Limits.** `limits` has a pair for each unknown that stands for where something settles: the atom, and the formula that
settles there. Only `settles` and `joined` may have it. In `joined`, each has to come from a statement before it, for
the same formula. Such an unknown has no bound, and is not in the rates. Until the link that shows that it is there, no
proof may use what is taken for true of it. So `w is where v settles`, as the checker prints it, is part of what is said:
the theorem is not about any other `w`. If a theorem shows several things, each is printed by itself, and `w` in one may
be another number than `w` in the next. The prover refuses such a theorem.

**One induction that rests on another.** A `kept` step names, for each atom of the earlier statement, the unknown
here that it is. The checker asks that each unknown that changes there changes here, from the same start by the same
step, and that what is fixed there is fixed here. Then it works out the claim at the start, now, or next by itself.
`given` are the facts that show what the earlier one was given, and `each`, at a step, what it takes at every step.
All of those have to come before the first `kept` fact of the proof, so that none rests on what is kept. Only an
earlier statement whose steps and claims are polynomials in unknowns can be kept. See
[one induction that rests on others](every-case.md#one-induction-that-rests-on-others).

**Sums of any length.** `geometric_sum` and `power_series_tail` have no rule of their own either. They write a
`repeats`, with the steps and the claims named, and the checker takes it as that. [How they are built](series.md).

**Gronwall.** `gronwall` has no rule of its own. It writes a `lasts` with the rates `E' = K E` and `W' = c E`, so the
checker works out their changes, and prints them: `E changes at the rate E * K`. [How it is built](growth.md).

**Lifting an angle.** `lift_angle` has no rule of its own either. It writes a `lasts` in which the angle changes at
`(x z' - z x') / (x^2 + z^2)`, and `never_falls` has both sides of `cos(a - theta) - 1` and `sin(a - theta)` as
formulas of the point and the waves of the angle. The checker works out their change itself, as 0, and asks for the
circle and the square of the root. See [the angle of a point](angle-lift.md).

## Using another prover

Nothing in the file is special to Totum or to Python, so a program in another language can check it. The step
that does nearly all the work is `sum`, and it only asks whether two polynomials are the same. For that, each
`inverse` is cleared by multiplying, and the square of each `root` is what is under it.

We have written no such program. Until someone does, what is checked twice is checked by two programs of the same
authors.

## How we tried to fool it

- Every claim that our tests of the prover show was written down and accepted, 227 in all, and so were the 372
  theorems of the research on three bodies. Those took 0.6 seconds to check, and finding them takes minutes.
- We changed 480,000 of these files at random, in one or two places. It took 102,771 of them. That can be right, as
  a theorem with one more or one less thing given may still follow. So we looked for a case in which such a
  theorem is false, with random numbers, motions in small steps, and repeated steps. There was none. This does not try
  out `happens`.
- For `reaches`, we changed another 196,000. It took 60,885, of which 6,077 said something else than before. We followed
  motions from each of those boxes in small steps, and all came to the goal. The same test found false statements among
  those that were refused.
- Facts that are products of given facts ([ADR 32](../adr/0032-multiply-the-given-facts.md)) are written as a step
  `sum` with one part. We broke 356 such steps in the proofs of eight claims, in six ways, and all were refused.
- An earlier version was caught in this way. It took `repeats` from a start that has no value, such as the root
  of a number below zero.
- A review found what these changes did not: a goal that `joined` took over from another theorem was not asked to
  have a value, so one with the root of -1 in it was accepted. Now each goal needs a proof of its own.
- For `hits`, the tests change the statement, the clock, the fixed names, and the proofs of a file, and each is refused.
  Motions were also followed in small steps, 300 of them, as a guess and not a proof: each hit zero by its deadline.
- For `settles`, we changed 1,948,047 files with limits in them. It took 36,250. We tried 30,323 of those against motions
  whose limits are known, in 528,108 runs, and none was false.

## Limits

- **What was simplified before is not seen.** Totum writes `x - x` as 0 when a formula is made, and
  `exp(x - x)` as 1 and `log` of 1 as 0, and `sin(2 * u)` as `2 * sin(u) * cos(u)`. So a theorem
  that the rate of an energy is 0 is written as `0 == 0`, and all of its work was in the arithmetic. Say it
  with `lasts` instead, and the checker works out the rate itself.
- Units are not in the file. The prover has checked them.
- It covers comparisons with an unknown in them, `show`, `lasts`, `happens`, `hits`, `settles`, `repeats`, `joined`, and
  `reaches`, where they are used in a theorem. What a theorem does with them in Python is not in the file. Nor are
  comparisons of numbers, measurements, and
  claims in an `assert`.
- If what is given can never be true, anything follows. The prover looks for a case, and the checker does not.
- Nor does it look for a state in which an event can happen, or from which a flight can follow it. An event
  that never happens keeps any claim, and the prover refuses one for which it finds no such state.
- A `reaches` statement has only unknown atoms, roots, and one over something. It refuses a whole
  number, an exact angle, or a wave, as its tubes are checked for those three only.
- A file says what follows from a law, and not that nature obeys it.
