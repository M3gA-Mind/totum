# Proofs about rhythms under invented forces

Part of [the search for rhythms under invented forces](README.md), which explains the words.

**Who wrote and read these.** An AI agent, Claude, wrote them. A second agent was asked to find faults. It found missing cases and claims that were too
strong, which are corrected, and no step that fails. **No mathematician has read them.** Where a step is a theorem in
[`invented_forces`](../../../src/lib/motion/invented_forces.totum.py), Totum checks it each time.

Write `A1, Au, ...` for the parts of the push along the line and `S1, Su, ...` for those sideways. With free motion added, the rule is

```text
u' = A1 + Au u + Aw w + (Auu - 1) u^2 + Auw u w + (Aww + 1) w^2
w' = S1 + Su u + Sw w + Suu u^2 + (Suw - 2) u w + Sww w^2
```

## 1. The rule holds, and every such rule comes from a force

Let `x` be the line between the bodies and `v` its change. Then `v = u x + w Jx`, where `J` turns by a quarter. The change of `v` is
the push for each kilogram of shared mass: `along x + sideways Jx`. Compare this with the change of `u x + w Jx`, which is
`(u' + u^2 - w^2) x + (w' + 2 u w) Jx`. This is `growth_and_turning_follow_a_rule_of_their_own`.

The twelve numbers of the rule are the twelve of the force, shifted by -1, 1, and -2. So each rule with terms up to squares belongs
to exactly one force.

## 2. How a beat grows

Let the sideways push have only `w` and `uw`, and write `b = Sw` and `c = Suw - 2`, with `c` not 0. Then `w' = w (b + c u)`.

A path that starts with `w = 0` stays there, on a line, and cannot go around. So `w` keeps its sign in a beat, and `ln |w|` changes by
`b + c u`. It is back after the beat, so the average of `b + c u` is 0, and that of `u` is `-b / c`. The distance grows by `e` to
the average of `u` times the length of the beat.

With no sideways push, `b = 0`, and the distance is back too. Then `w r^2` stays as it is.

## 3. No twist, no rhythm

A force without twists has `u' = P = A1 + Au u + a u^2 + d w^2` and `w' = Q = w (b + c u)`, where `a = Auu - 1`.

If `c` is 0, then `w' = b w`. For `b` not 0, `w` never comes back unless it stays 0. For `b = 0`, `w` stays the same, and `u` alone can
not go there and back. So there is no beat. From here on, let `c` not be 0.
Beats have `w` of one sign, as in 2, and a mirror lets us take `w > 0`.

Weigh each place with `w^s`, where `s = -1 - 2 a / c`. The spread of the weighed rule is

```text
(w^s P)_u + (w^s Q)_w = w^s (Au + 2 a u + (1 + s)(b + c u)) = w^s (Au - 2 a b / c)
```

since `(1 + s) c = -2 a`. The bracket is one number, the `drift`. The prover checks this for every such force in
`a_mirror_leaves_one_drift`.

- **If the drift is not 0,** the weighed spread has one sign. Around a beat, the total spread inside equals what flows out, which is
  nothing, as paths do not cross it. So there is no beat.
- **If it is 0,** the weighed rule keeps area, so it comes from a function that stays the same along each path. Near a beat, such a function has
  closed lines on both sides. So no beat is alone.

One twist changes nothing here: `w` along the line. It adds `Aw w` to `P`, which does not depend on `u`, so the spread is the same. With it alone there is no
rhythm either.

## 4. Two fences show a rhythm

Let paths go around a steady pair. A fence is a closed curve that goes around it once, always in one direction, so it has one distance for each
direction. All paths cross it the same way, outwards or inwards, and go around the same way while they do.

**Between two fences nothing stands still.** Along a line from the centre, the rate of turning around it is `p + q r` at distance `r`, as the rule has
only squares. In the opposite direction it is `p - q r`. Both have one sign on a fence, so `p` has that sign too. Then both
fences share the sign of `p`, and what is linear has it everywhere between them.

**The fences cannot touch,** if paths cross them in opposite ways. Give the paths, and each fence, a slope: the change of distance with direction. Where the
fences meet, the slope of the path is above that of one and below that of the other, always the same two. But two closed curves that
pass through each other do so once from below and once from above. And where they only touch, their slopes are equal.

**So a path comes back.** Paths enter the ring between the fences and never leave it, or do so backwards in time. With no steady pair
inside, Poincare and Bendixson say that one of them closes.

**And it is alone.** Where a path comes back to on a line is a smooth function of where it starts, given by a power series. If infinitely many closed paths lay in the
ring, then all would be closed, up to the fences, and those are crossed. So only finitely many are.

`crossing` tests the three signs that this needs. On a curve with four marks, each is a sum of products of marks. Written in Bernstein's form, such a sum lies
between its smallest and largest number. So if those have one sign, it has it along the whole edge. An edge must have four marks and turn by less than a
quarter, so that its ends show how often the fence goes around.

## 5. One twist, and how many rhythms

`neutral_order` finds how many of Bautin's terms vanish. `one_twist` gives 2 at `(-2, 1)`, in exact arithmetic. By Bautin's theorem, two rhythms can then be
freed there by small changes to the twelve numbers. That changes to the parts that are already there are enough is shown only by the fences of
`three_rhythms`, and by a neighbour with two in the example.

Single twists, one by one. Each has the mirror parts beside it.

| Twist | Why |
| --- | --- |
| along `w` | None, by [3](#3-no-twist-no-rhythm). |
| along `uw` | The sideways push is as in 2, so the line `w = 0` is a path. At most one. |
| sideways `ww` | The same line, since `w' = w (b + c u + Sww w)`. At most one. |
| sideways `1`, `u`, `uu` | No such line. Order 2 was reached for each. |

"At most one" is a theorem of [Cherkas, Zhilevich, and Rychkov](https://doi.org/10.4249/scholarpedia.9648) about rules that have a straight path.

## 6. A rhythm that is a circle

For `three_beats`, `u' = 1 - 5 w + u^2 - 2 u w + w^2` and `w' = -3 + u + 2 u^2`. With `C = (u - 1)^2 + (w - 1)^2 - 4`, the prover finds
`C' = 2 (u - 1) C`. So a pair on the circle stays on it.

Put `u = 1 + 2 cos t` and `w = 1 + 2 sin t` into `w'`. It gives `2 cos t (5 + 4 cos t)`, so `t' = 5 + 4 cos t`, which is never 0. Three averages follow, with
the integral of `1 / (5 + 4 cos t)` around a circle, `2 pi / 3`:

- A beat takes `2 pi / 3` seconds.
- The integral of `cos t / (5 + 4 cos t)` is `-pi / 3`. So `u` adds up to `2 pi / 3 - 2 pi / 3 = 0`, and the distance is back.
- `sin t` adds up to nothing. So `w` adds up to `2 pi / 3`, a third of a turn, and three beats close the path.

A small `C` changes by `e` to the sum of `2 (u - 1) = 4 cos t`, which is `-4 pi / 3`. So paths close in on the circle, to 1.5% after one beat.

## 7. The same paths under a force that fades

Let the pair follow an invented force by a clock `s`, and look at it by another clock `t` that runs with `ds = r^(-q) dt`, for any number `q`. The path is the same,
and only its pace differs. The speed is `v = r^(-q) dx/ds`, so the change of the speed is

```text
dv/dt = r^(-2q) d2x/ds2 - q u v
```

with `u` by the new clock. So steady parts are now multiplied by `r^(-2q)`, the parts `u` and `w` by `r^(-q)`, and squares stay as they were, apart from the last term,
which adds `-q` to `uu` along the line and to `uw` sideways. For `q = 3/2`, the steady push falls as one over the square of the distance, as gravity does.

We followed `three_beats` this way with floats, for `q` of 0, 1, and 3/2. The places agreed to ten digits. The library does not have these forces.

## What was tested

- The rule of 1, against bodies followed by `moving_bodies`, which is not given the rule: back after three beats to within 1/100,000.
- The formula of 2, on a spring that drives itself, to a millionth.
- Claims 2 and 3, on the forces [drawn at random](README.md#how-it-was-done).
- `neutral_order`, against a program that measures how far paths drift, on three forces with one twist.
- Fences, against the same program. A fence with a dent, or one that goes around twice, shows nothing.
