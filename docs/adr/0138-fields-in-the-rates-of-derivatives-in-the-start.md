# 138. Fields in the rates of derivatives in the start

- **Status:** Accepted
- **Date:** 2026-12-26

## Context

[ADR 125](0125-higher-derivatives-in-the-start.md) gave derivatives of any order in the start, and
left out rates that hold a field: "They could be taken to the order they are declared through less
the order asked; that needs its own review." Physics asks it often. How does the swing of a
pendulum in any potential V, with |V''| <= 1 at every point, depend on its starting angle? How fast
can two neighbouring motions of any Hamiltonian with bounded second derivatives move apart? Each is
the variational equation of rates that hold a field and its slopes ([ADR 112](0112-fields-in-motions.md)).

## Decision

`tangent` takes rates that hold fields and their slopes (`partial`). `joined`, `tells` and `goes`
give it its meaning as before, and the words print in today's phrases:

```python totum
q, w, u, z, y = (unknown(n) for n in ("q", "w", "u", "z", "y"))
V = field("V", "1", of=[y], order=3)
swing = tangent([(q, w), (w, -partial(V(q), q))], along=[(q, u), (w, z)], direction=[1, 0])
CURVED = everywhere([partial(partial(V(y), y), y) ** 2 <= 1], at=[y], example=[(V, y**2 / 2)])


@theorem
def kept():
    with CURVED:
        return lasts(swing, [u**2 + z**2 + 1 > 0])


@theorem
def the_derivative_in_the_start_angle():
    with CURVED:
        return joined([kept], swing, always=[u**2 + z**2 + 1 > 0])
```

```text
field V of (y) through order 3, defined at every point
at every point y: -V(y) [jet y=2]**2 + 1 >= 0
q changes at the rate w
w changes at the rate -V(q) [jet y=1]
u, z change at the rates that make them the derivatives that the line after the start says (the checker works them out from the rates above)
at first: u - 1 == 0 and z == 0
so, at each moment, these are derivatives at h = 0 of q, w at the same time after a start moved by h times (1, 0) from where it is, with all else as it was: u, z once in h
so, from then on: u**2 + z**2 + 1 > 0
```

No line is new: the field line says the order that the meaning rests on. A field is among "all
else as it was": one function, also at an argument that holds a moved number, as `V(q, L)`.

**The order.** With r the order a field is declared through, j the order of one of its derivatives
in the rates, and K the order of the derivatives in the start:

| Where the field is | It needs | Why |
|---|---|---|
| at what the start moves, or at a moved number | r >= j + K + 1 | the rates of the derivatives of order K hold its derivatives of order j + K, and every rate needs one order more than the fields there (ADR 112) |
| at what the start does not move, such as a clock | r >= j + K | the check differentiates each atom of the rates K times along each unknown that it holds (ADR 125's step 8) |

Hamilton's rates of any H hold its first derivatives, so derivatives of order K need H of order
K + 2. The prover says so before the checker does: "derivatives of order 2 in the start need field
V of order 4, one more than its derivatives in their rates: declare it so".

## How the second checker checks it

One rule is loosened. Step 4 of `tangents._check_in_start` takes the kind `jet` in the rates
(`_smooth_whole_or_field`). Nothing else changes in what it takes: a moved start keeps
`_smooth_or_whole`, so `q == V(L)` with L moved is refused as before, and the shared
`formulas._is_smooth` is unchanged. The other steps were written for any atom that `_change`
differentiates, and now reach fields:

- step 7 works out the rates of the derivatives with `_change`, which differentiates a field by
  the chain rule, the jet one order higher in each slot whose argument moves ([ADR
  105](0105-fields-of-unknown-shape-and-first-order-parts.md)), and refuses past the declared order
  "even if it would cancel later";
- step 8 does so K times for each atom of the rates, along each unknown of the motion and each
  moved number that it holds, so j + K <= r for every field whose arguments move;
- the reader asks one declaration of each field in a statement, each index within it, and ADR
  112's rule of every rate, those of the derivatives too.

## Why it cannot let a false claim through

A field declared through order r has continuous partial derivatives through order r (ADR 105), at
every point. A derivative of order j of it, at arguments made of smooth atoms, is then C^(r - j)
wherever those have a value, and by step 8 r - j >= K for every field whose arguments move (one at
fixed arguments is a constant along the motion). So the rates are C^K on the open set where
their atoms have a value, as ADR 125 needs, and the theorem it cites applies: the flow is C^K in its
start and in the moved numbers, and its derivatives solve the variational equations that `_change`
works out (Hartman, *Ordinary Differential Equations*, chapter V, section 4). The theorem is local:
no bound on a field is used. Both orders of a mixed partial are one jet, as they are equal for an
index within r (Schwarz). Each block's rate is linear in it, with coefficients that are derivatives
of order at most j + K <= r, continuous along the motion, so each block is the one solution from
its start, as in ADR 125.

**The meaning rests on no premise.** The blocks are the derivatives for every field of the declared
order. A premise at every point ([ADR 113](0113-what-holds-at-every-point.md)) narrows which fields
a claim is about, and is used at the state as before. One that bounds only V' leaves V'' a free
number at each moment: no rule turns a bound on one derivative into a bound on another, so a claim
that needs it cannot be shown. A chosen field ([ADR 121](0121-fields-known-to-exist.md)) is its
witness, a polynomial, a field of every order.

## What is held where

- **A field is held, as all else is.** With a moved number, a claim that is taken for true and
  names it names nothing else (ADR 125). A field at the moved number, `given: V(L) == 0` or
  `throughout=[V(L) > 0]`, now counts as something else: it could be read as a field chosen again
  with L, so that V(L + h) = 0, as `given: c - L == 0` is read as moving c. Before this record a
  field could not be in the rates, so the case did not arise. The check sees a field by its kind,
  and not only through the unknowns in its arguments (`_ask_nothing_tied`).
- **Only the rates of `tangent`.** The prover's own predicate for them is
  `_smooth_whole_or_field`; a definition's rates, its start, its time and its names keep their
  own (ADR 119, 136), so a field there is refused as before.
- **A number that a motion defines** stays out of the rates of derivatives in the start, beside a
  field or not (ADR 126, 137).
- **The budget.** Each next jet is found in an index that ADR 125's budget holds, by its field,
  index and arguments, as waves and roots are, and not by a pass over the atoms. A statement with
  many fields of many arguments then does work linear in its atoms.

## Decided against

- **Taking K = r - j at what the start moves,** by leaving the rates of the derivatives out of
  ADR 112's rule. It would loosen a second rule, and need its own argument (rates whose top
  derivatives are only continuous), to save one declared order that costs a program nothing.
- **One predicate for the rates and the moved start,** or a wider `_smooth_or_whole` in the
  prover. Each would let a field into places that nothing needs it in yet: a moved start, a
  definition's rates and names.
- **An order rule of its own in the checker.** It would repeat the two guards above, which already
  hold every field to its order, and give a third place where the rule could drift from them.

## What is not done

- **A field in a moved start**, as `q == V(L)`. It would be sound by step 9's walk; nothing needs it.
- **A field inside a definition** (ADR 119, 126), and so the derivatives of a definition's end with
  a field in its rates.
- **Moments that move with the start**, as for every rate (ADR 125). Where the moving quantity grows
  steadily it can be made the clock, so that the moment is a time.
- **Over-refusals kept:** step 8 walks along what the start does not move, so a field at a clock
  needs r >= j + K, though its derivatives in the start do not hold it; and the rule r >= j + K + 1
  asks one order more than the meaning needs where the start moves the field's arguments.
- **Size.** Bounds on all the derivatives of a field of many arguments are long: through order 2,
  a field of twelve arguments has 90 of them, and through order 3, 454.
