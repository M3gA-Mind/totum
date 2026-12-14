# 53. Names that the laws of e and log need

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

[ADR 36](0036-exp-and-log-of-an-unknown.md) gave the prover the laws of e and log as facts between names, each
with a step in the second checker. Two things kept most of them out of reach.

**A law was only offered between names that are in the claim.** `e^(a + b) = e^a e^b` is a fact about three
names, and "a larger power gives a larger e" is one about two. `exp(-x) <= 1` has one name. So does each side
of `log(x * y) == log(x) + log(y)`: nothing in it is e to anything.
[ADR 59](0059-a-name-for-e-to-the-power-zero.md) made one name, e to the power 0, for one law.

**The order of two powers was looked up, and not shown.** `exp(x) < exp(y)` was found from `x < y`, given word
for word, and not from `x + 1 <= y`, nor from `x <= z` and `z <= y`.

Of 47 true claims that were written for this change, `main` shows 9. It refuses 24, after up to 37 seconds,
and 14 are not settled in 40. They are in the tests, and the numbers are below.

## Decision

**When a search finds nothing for a goal with e or a log in it, the prover makes the names that the laws
need, and looks once more.** `_names_that_help` in `prover.py` makes:

- e to the power 0, which is 1, so that e to a power can be held against 1;
- e to each log, which is what the log is of;
- e to each side of the goal, where a term of the goal is a log alone, and the log of e to that side. The
  goal `log(x y) - log(x) - log(y)` has the sides `log(x y)` and `log(x) + log(y)`. The log of e to a side is
  that side, and two logs are in the order of what they are logs of;
- e to the sum of the powers, for each product of e to some powers, with each sum on the way there.

At most 12 names are made for one search (`_HELPERS`), and a goal with more than 6 logs on its two sides,
counted with their numbers, gets no sides (`_LOG_TERMS`). The names are made after the quick search and the
search beside squares found nothing, and before the long ones. A claim that was shown before is shown as
before, and no name is made for it. A test holds that.

**The order of two powers is shown by a short search of its own** (`_order`), where it is not given word for
word: a sum of what is known, each times a product of names. The proof is a step of its own in the file, and
`exp_mono` or `log_mono` names it. Most pairs of powers are in no order, and a search that finds nothing is
the slowest. So each gap is first worked out in 12 cases that meet what is given, and is searched for only if
it is below zero in none. With no such case, no order is looked for.

**Two facts are added up by the prover, and not left to the search,** as the quick search has two rounds:

- `_e_to_logs`: e to a sum of logs is the product of what they are logs of, such as `e^(log x + log y) = x y`.
  It is one use of `exp_add` and one of `exp_log` for each log.
- `_as_powers`: where one log is above another, and one of them is the log of e to a power, the power is
  written for it. It is `log_mono` and `log_exp`.

Each is checked by `_adds_up` before it is offered, and nothing is offered if it does not add up.

**Cases for the orders are drawn where the names are known to be** (`_cases`, with `signs`). A name that a
fact holds above zero is drawn there. Without that, three names given above zero are all drawn so once in 27
tries, and what is given with an equality is met by almost none. `_a_case` is the first of `_cases` with no
signs, and draws as it did.

`certificates.py` is not changed. Every step that these proofs use was there: `exp_zero`, `exp_add`, `exp_log`,
`log_exp`, `exp_mono`, `log_mono`.

## Why it is sound

Each name is the name of a number that there is: e to any power has a value, and the log of e to a power has
one as e to a power is above zero. The file gives each its step: `exp` for e to a power, and `exists` for a log,
with the proof that what it is the log of is above zero. Nothing is taken to hold of a name but what a step
of the checker says, and the checker works each step out from the atoms. The cases only decide where a search
is made. A proof that is found goes to the checker like any other.

A file is changed in seven ways in the tests, and each is refused: the order of the powers pointed at another
fact, the two powers the other way round, the sum that shows the order changed, e to the power 0 changed to e
to another power, a log changed to the log of another number, e to a side changed to another side, and the
log of e to a power changed to the log of a name.

## Consequences

Measured on this change and on `main` (da3e0244), each claim alone with a limit of 40 seconds:

| | `main` | this change |
| --- | --- | --- |
| of 47 true claims, shown | 9 | 43 |
| refused | 24 | 3 |
| not settled in 40 s | 14 | 1 |
| of 14 false claims, shown | 0 | 0 |

All 43 are written to a file that `certificates.check` accepts. 38 take under a second, and the slowest takes
2.5. Some of them:

| Claim | `main` | this change |
| --- | --- | --- |
| `exp(-k * t) <= 1`, given `k > 0` and `t >= 0` | refused, 1.0 s | shown, 0.0 s |
| `exp(x) < exp(y)`, given `x + 1 <= y` | refused, 19.8 s | shown, 0.0 s |
| `exp(x) * exp(y) * exp(-x - y) == 1` | not in 40 s | shown, 0.2 s |
| `exp(3 * x) == exp(x) ** 3` | not in 40 s | shown, 0.1 s |
| `log(x * y) == log(x) + log(y)`, given both above zero | not in 40 s | shown, 0.6 s |
| `log(x ** 2) == 2 * log(x)` | refused, 2.5 s | shown, 0.3 s |
| `log(x.square_root()) == log(x) / 2` | not in 40 s | shown, 0.4 s |
| `log(x) >= 0`, given `x >= 1` | refused, 0.0 s | shown, 0.1 s |
| Arrhenius: `k * exp(-a / (b * z)) > k * exp(-a / (b * t))`, given `z > t` and all above zero | refused, 4.9 s | shown, 0.1 s |
| Henderson and Hasselbalch: `log(k) == log(x) + log(a) - log(y)`, given `k * y == x * a` | not in 40 s | shown, 2.5 s |

**A claim that is not shown takes a little longer to give up.** The four true claims that are still open took
0.9, 3.2, 30.3 and over 40 seconds on `main`, and take 0.9, 4.0, 33.4 and over 40 now.

**Still not shown:**

- `exp(x) * (1 - x) <= 1` for `x < 1`, and `log(x) >= 1 - 1 / x`. Each needs e to the opposite power, which is
  not made (see below). With `exp(-x)` in the claim the first is shown.
- `exp(x) >= 1 + x + x ** 2 / 2` for `x >= 0`, and `(exp(x) + exp(y)) / 2 >= exp((x + y) / 2)`. No step of the
  checker says either, so no name helps. They need a new fact about e, and its step.
- An order that takes more than a sum of facts, each times a product of names, and two rounds of those.
- An order where no case meets what is given in 400 tries. Then `given` itself asks for an `example`.

## What we decided against

- **Making the names before the first search.** A claim that is shown today would then be searched with more
  facts. The names come only after a search found nothing.
- **e to the opposite power, beside each e to a power.** It was written, and measured. With it,
  `exp(log(x) + log(y)) == x * y` had 62 facts, working them out took 3.6 seconds, and the quick search did
  not find the proof among them in 30. Without it there are 20 facts and the proof is found in 0.1 seconds.
  The 8 facts that the proof needs are found in under 0.01. It is the bound `e^x <= 1 / (1 - x)` that this
  would give, and that is left for a change of its own.
- **Searching for every order.** For Henderson and Hasselbalch there are 64 pairs. The search found nothing
  for 136 of 144 tries, which took 19.4 of 22.5 seconds. With the cases first it takes 2.4.
- **Cases drawn as `_a_case` draws them.** What is given there has an equality between two products, and no
  case was found for it in 5000 tries without the signs. It would change which case a refusal names if
  `_a_case` drew differently, so only the orders use the signs.
- **A longer search for an order, or for a product of what logs are of.** `log(1 / x) == -log(x)` needs three
  rounds, one fact at a time. The two facts that are added up here take none.
- **A new step in the checker** for the log of a product, or for e to a sum of three. The steps that are
  there show both, and the plan for this change was to ask before adding one.
- **Writing `exp(a) * exp(b)` as `exp(a + b)` in the formula.** ADR 36 decided against it, and that holds.

## Left for later

[ADR 56](0056-a-word-for-the-exact-log-of-a-number.md) adds two names to those above: e to the opposite
power where that is e to a sum of logs, and the log of e to the power 0 beside the log of a number.

- The bound `e^x <= 1 / (1 - x)` for `x < 1`, and with it `log(x) >= 1 - 1 / x`.
- A second-order bound on e, and that e is convex. Both need a rule in the checker.
- An exact log of an exact number, for a half-life at `log(2) / k`.
