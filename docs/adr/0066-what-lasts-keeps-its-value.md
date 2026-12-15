# 66. What lasts keeps its value

- **Status:** Accepted
- **Date:** 2026-12-15

## Context

`lasts` shows that claims true at the start stay true. It argues from the first moment T at which one fails. Until
T, each claim with `>=` does not fall, so it holds at T. At T each claim with `>` is at least zero, so it is above
zero by its proof. So all are true at T, and then, it says, for a while after T too.

That last step took two things for granted that nothing asked for: that each claim with `>` has a value just after
T, and that it changes without a jump. A root, one over something, and a log can stop having a value. An integral
whose value is not known can jump. A review found five false theorems through this:

- **A root that loses its value.** For `x' = 1` from 0, the claims `1 + sqrt(-x^2) > 0` and `-x^2 >= 0` were
  accepted, and with them `x == 0` for ever. The claim with `>=` did not fall, as its proof took the claim with `>`
  with its value, which makes `x` 0. The claim with `>` was shown from the one with `>=`, which gives the root its
  value. Each gave the other a value. Both are true at T = 0, and the root has none at any later moment.
- **One over something, or a log, in a claim that lasts in proportion to itself.** For `x' = -1`, `1 / x > 0` lasted
  with the share 0, as its change `1 / x^2` is not below zero. So did `-log(x) > 0`, and
  `sqrt(x) * (1 / sqrt(x)) > 0`. Only the share was asked to have a value at T, and not the claim.
- **An integral by parts in a share.** For `z' = 1` and `p' = A p`, with `A` the open integral of `t e'` from 0 to 1
  for a path `e` from 0 to `z`, `p > 0` lasted. Each moment has a path that makes `p = (1 - t)^2`, which reaches
  0 at t = 1, as `A` grows without bound. The reader refused such an integral in a rate that it works out, and
  nothing asked it of a share.
- **The same in a claim, by hand.** An open integral `A` that moves, with `A^2 >= 1` at every moment, was kept above
  zero, though it may jump from 1 to -1. So was an integral of one over something, which jumps where `k` is 0.
- **One over something inside e, in the prover only.** For `x' = -1`, `exp(1 / x) - 2 > 0` lasted, and with it
  `x > 0`. `_is_defined` looked at what a formula divides by, at roots and at logs, but not at one over something
  inside e. The checker refused the file. Plain `totum` said yes.

## Decision

**Each claim with `>` has a value from those before it.** A `lasts` statement has `values`: one proof for each
claim of `start` with `>`, in the order of `start`. It may take for true, with their values, what is given,
`throughout`, and the claims with `>` before it. It has to give each atom of the claim a value.

**Why that is enough.** `given` and `throughout` hold at every moment, so the first claim has a value at every
moment. Each kind of atom is continuous where it has a value: a root of what is not below zero, one over what is
not zero, a log of what is above zero, e, a wave, an unknown that moves at its rate, one that is fixed, and an
integral whose value is a formula of these. So the first claim is continuous near T. It is above zero at T, so it
is above zero for a while after T. There the second has a value, and the same holds for it, and so on. Then each
claim with `>=` has a value and does not fall a while after T, by its own proof, which takes only claims that are
then true. So no claim fails just after T, and there is no first moment at which one fails. The argument starts
again from the first moment of each flight after an event, which the event's proofs show to be true.

No claim gives a value to itself or to one before it, so there is no circle. A claim with `>=` gives none, as it
may hold at T only, as `-x^2 >= 0` does.

**An integral whose value is not known may not move in a claim with `>`, nor in a share.** These are an open
integral, an integral by parts, a window, and an integral with a log, a root, or one over something. The checker
asks it of every such atom in the claim or the share, and in what they are made of, by asking for its rate as
`_change` does. That is the one place where the rule is written. A share that jumps may be unbounded, and the
integral of the share would not be a number.

**The prover asks the same.** It puts the claims of `always` in an order in which each is `_is_defined` from those
before it, from `throughout`, and from what is given of what does not move, taking the first in `always` that can
come next. It refuses a claim that none gives a value. `_is_defined` now asks also that one over something has a
value where it is inside e, a log, or a root. The writer writes `values` from the same claims.

**A file of polynomials is as it was.** A claim whose atoms have a value whatever is true needs no steps: unknowns,
exact angles, whole numbers, open integrals, and waves and e of those. A file without `values` has no steps for any
claim. So `values` is written only where a claim with `>` has a root, one over something, a log, or an integral,
and a file that lacks it there is refused with `` `values` does not show that a claim with > has a value at every
moment ``.

**The format number stays 1.** [ADR 38](0038-intervals-and-taylor-bounds.md) and
[ADR 60](0060-integrals-of-e-logs-division-and-roots.md) kept it when the file got new steps and the checker
changed. Here the file gets one field, and the checker refuses more. A file that it took before and still takes is
read in the same way. A file that it refuses now is one that relied on what was not shown, and it is refused with a
message that names the field.

## What each rule about motions asks

| Rule | Values | No jump |
| --- | --- | --- |
| `lasts`, claims with `>=` | each proof gives the claim and its rate a value | its rate is worked out, which refuses a moving integral of unknown value |
| `lasts`, claims with `>` | **now asked**, by `values` | **now asked**, of the claim and of a share |
| `happens` | the count at every moment while the goal is not met | the rate of the count is worked out. No first moment is used |
| `hits` | the level at every moment, without its sign | its rate is worked out, and the level is continuous where it has a value |
| `settles` | the formula and its rate at every moment | its rate is worked out |
| `repeats` | each claim, at the start and after a step | steps, not moments |
| `joined` | each claim that it takes, before it takes it | builds on the others |
| `comes_back` | only plain unknowns | rates are polynomials |
| `gronwall`, `lift_angle` | they write `lasts`, so they ask what it asks | the same |

Only `lasts` argues from a first moment and then a moment later, and only it had the gap.

## Consequences

- The five false theorems above are refused, by the checker and by the prover. The tests in
  `tests/test_values_that_last.py` hold each, and claims that are true and still pass.
- No program of the library or the examples was refused. Their claims with `>` were already shown to have a value
  from all claims with `>`, which the prover asked before. The order now matters, and the prover finds it.
- `throughout` may now give a claim with `>` its value, in the prover. Before, only the claims with `>` could. So
  `lasts([(x, -x)], always=[1 / x > 0], throughout=[x > 0])` passes, where it was refused.
- A claim with `>` whose value comes only from a claim with `>=` is refused, though it may be true, as with
  `1 / x > 0` and `x - 1 >= 0` for `x' = 1`. The prover refused it before too. Say it with `x - 1 > 0` instead.

## Alternatives

- **Let a claim with `>=` give a value if its own proof takes none of the claims with `>`.** That is sound, as such a
  claim does not fall whether or not those hold. It needs the checker to follow which claims each proof took, in
  one order of all claims. Nothing in the library needs it, so it was left out.
- **Ask that each claim has a value from all of them, as the prover did.** That is the circle that let `x` stay at 0.
- **Ask it only at T.** The strict proofs already show the claims at T. The gap is a moment later.
- **A new format number.** It would refuse every file written before, also those that are right. See above.
