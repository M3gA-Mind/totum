# 57. A wave of a multiple is made of the waves of the angle

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

[ADR 34](0034-exact-waves-at-a-symbolic-angle.md) made `sin` and `cos` of a symbolic angle exact, and
took a sum of angles apart with the addition law when the formula is made. It left one thing out, under
"What is not here": a double angle or a multiple was a new atom.

That was more than a missing convenience. An angle is split into terms, each a share of one name, and the
two waves of a term were named by the name **and the share**. So `u`, `-u`, and `2 u` gave three unrelated
pairs of atoms. With `u = angle("u")` and `v = angle("v")`, each of these was refused with "It may still
be true", after 2 to 11 seconds:

```python
show(sin(-u) == -sin(u))
show(sin(2 * u) == 2 * sin(u) * cos(u))
show(cos(u - v) == cos(u) * cos(v) + sin(u) * sin(v))  # the wave of -v was not that of v
show(sin(3 * u) == 3 * sin(u) - 4 * sin(u) ** 3)
```

No test caught it, because the tests of the addition law added two different names. A difference of two
names, the commonest sum in mechanics, was never tried.

## Decision

**A share of an angle is built from its smallest part.** The two waves of `(p / q) u` are made from
those of `u / q`: the opposite angle turns the sine and keeps the cosine, and a whole multiple is the
addition law, `p - 1` times. So `sin(2 * u)` is the polynomial `2 sin(u) cos(u)`, and `sin(3 * u / 2)`
is one in the waves of `u / 2`. This is in `_wave_of_share` in `prover.py`. As in ADR 34, it is arithmetic
when the formula is made, and no step of a proof.

**An angle that is kept whole is a share too.** A product or a quotient of unknowns was one opaque angle
with its number inside. Now it is a share of the angle whose first number is 1, so `-x y` and `2 x y`
are shares of `x y`.

**A large multiple stays one wave.** The terms of a wave multiply with each angle in a sum, and a
multiple counts as that many angles: `2 u + 3 v` is five. Beyond ten (`_MAX_WAVE_TERMS`, as before) each
share keeps one pair of atoms of its own, as all of them did. Its sign is still taken out, so
`sin(-40 * u)` is `-sin(40 * u)`.

**A plain number stays one wave.** `sin(2)` and `sin(-2)` are each one atom, as before, and a number
counts as one angle of a sum however large it is. A number is no share of a name.

**The second checker has the laws of waves at the end of an interval.** This is the one place where it
makes a wave itself ([ADR 50](0050-rational-and-wave-taylor-bounds.md)): for `increases`, `mean_value`,
and `taylor_bound` it puts the end into the angle of each wave, and looked for the atom of that angle in
the list. For the end `2 a` that is the atom `sin(2 a)`, which the prover no longer writes. So
`_wave_by_laws` in `certificates/formulas.py` now makes a wave that has no atom of its own from waves that are in
the list: the opposite angle turns the sine and keeps the cosine, the sum of two angles has the sine
`sin a cos b + cos a sin b` and the cosine `cos a cos b - sin a sin b`, and a whole multiple of an angle
is that angle added up. For a term such as `3 a / 2` it takes the waves of a part that the term is a whole
number of times, here `a / 2`, and of several the one that takes the fewest steps.

It is sound whatever the prover does. Each law holds for every angle, so what is made is the wave of the
end, and it differs from what the prover wrote only by the circle, which the checker settles as before. It
searches for nothing: a wave that a law needs is in the list or the step is refused. `witness.py` lists
both waves of each angle in what an interval claims, as the circle can leave only one of them there:
`cos(2 a)` is `2 cos(a)^2 - 1`, and the checker needs `sin(a)` to make it.

The user asked for this rule on 2026-12-14. Before it, the prover had to refuse the ends `-a` and `2 * a`
for a formula with waves, which `main` took.

**The bound of a multiple is given back to the search.** Taken apart, `sin(5 u)` is a polynomial of
degree 5 in the waves of `u`, and has no circle of its own. The search found `sin(5 * u) <= 1` at once
when it was an atom, and gave up after 437 seconds when it was not. So the prover now finds the waves
that a goal is a sum of, as a product of waves is a sum of waves (`_harmonics`), and makes four facts for
each: with S and C for the sine and cosine of that angle, `1 - S`, `1 + S`, `1 - C`, and `1 + C` are not
below zero. Each is proved by two squares, `1 - S = (1 - S)^2 / 2 + C^2 / 2`, which add up by the
circle of `u`. `_by_bounds` then looks for shares of these facts and a number that add up to the goal. It
multiplies nothing, so it is quick at any degree. For a goal of degree 4 or more it runs before any other
search. For one of less it runs after the quick search, so that what was found before is found as before.
If it fails, the facts stay for the quick search to multiply with names.

**The prover adds up by the circle, as the checker does.** `_adds_up`, the one step that a proof rests
on in the prover, compared the two sides term by term. The two squares above add up only once each
`sin^2` is written as `1 - cos^2`. The checker has always settled a sum this way (`_settle_waves`), and
the prover's formulas are made this way. So `_adds_up` now writes both sides so when they differ and
have waves.

**Every case is tried before a long search.** A failing claim was held against 20 cases, then searched
quickly, then held against 400. That order rests on the quick search being quick. For one false claim
of degree 6 it took 38 seconds, and the case that refutes it is found in 0.004. So a goal of degree 4 or
more is held against all 400 first, which took 0.001 to 0.1 seconds for the claims that were timed.

But for the end of an interval, `certificates/` is not changed. A proof never carries the addition
law as a step: every wave in a written proof about `sin(5 * u)` is a wave of `u`, and a sum of two squares
was already a step.

## Decided against

- **A step of proof for the addition law.** The multiple would stay an atom with a circle of its own, and
  a proof would say `sin(2 u) = 2 sin(u) cos(u)` where it needs it. Nothing that an atom shows today would
  be lost. It is a new kind of step for what is arithmetic, and ADR 34 decided that it is arithmetic. It
  stays open, and would mend the two losses below. The laws at the end of an interval are not such a
  step: there the checker makes the wave itself, and no proof says how.
- **Remembering which multiples were made,** and offering their bounds. This was tried first. It gave
  `sin(5 * u) <= 1` back, and lost 7 of 60 random claims that the atoms showed, each a product such as
  `cos(2 u)^4 <= 1`: a product of two multiples is the wave of neither. The waves that a goal is a sum of
  can be read from the goal, with no memory.
- **Offering the waves of a multiple as squares to try** (`using=`). The search then finds the two
  squares by itself, but `sin(4 * u) <= 1` took 50 seconds. A fact with its proof takes 0.01.
- **A formula for the whole multiple at once,** such as the Chebyshev polynomials. The result is the
  same polynomial, and the repeated addition is 6 lines.
- **Halving.** `sin(u)` is not rebuilt from the waves of `u / 2` when `u / 2` appears later, so the
  half-angle law is still out of reach. A name would need to know every share that will ever be taken.
- **Taking a number apart,** so that `sin(2)` is `2 sin(1) cos(1)`. It was written so at first, and
  `increases(u + sin(u), by=u, start=0, end=2)` then wrote a proof that the second checker refused: "an
  atom at an end is not in the list of atoms". A test of ADR 50 caught it, and that is how the mismatch at
  the ends was found. Nothing asked for it, so a number stays as it was.
- **Refusing the ends in the prover.** This was written first: an interval refused an end whose wave is
  taken apart, as it refused a sum. It was sound, and it took away ends that `main` took.
- **Whole turns of a share.** `pi_angle * k` is half of a whole turn and stays an atom, as ADR 34 says.
  Only its sign is taken out.

## Consequences

Measured on one core of an Apple M-series laptop, against `main` at `e7eb8693`.

- The four claims above, `cos(-u) == cos(u)`, `cos(2 * u) == 1 - 2 * sin(u) ** 2`, and
  `sin(u + v) * sin(u - v) == sin(u) ** 2 - sin(v) ** 2` are shown, each in under 0.01 seconds.
- `sin(n u)` has 1, 2, 2, 3, 3, 4, 4, 5, 5 terms for n from 2 to 10, and `cos(n u)` 2, 2, 3, 3, 4, 4, 5,
  5, 6. `sin(5 * u + 5 * v)` has 18. `sin(11 * u)` and `sin(5 * u + 6 * v)` stay one wave.
- An integral takes a wave of a whole multiple of its parameter, since that is a polynomial in
  `sin(t)` and `cos(t)`: `integral(-cos(2 * t) / 2, [(t, 1)], by=t, start=0, end=a) == sin(a) ** 2`.
  `sin(t / 2)` is still refused.
- **Random claims.** 240 claims were drawn, each that a sum of one to three products of one to three
  waves of `a u + b v` is at most some number. Held against floats at 300 angles, 39 are false. `main`
  shows 92 of them, and this change 189. Neither shows a false one. The 91 that both show take 73.6
  seconds in all on `main`, and 2.8 here.
- **One claim is lost.** `2 * cos(5 * u) * sin(3 * u) - 3 * cos(3 * u) <= 9 / 2` was shown in 0.02
  seconds, with the circle that `sin(3 u)` and `cos(3 u)` shared as atoms. The bounds of its waves add
  up to 5 and no lower, and the search does not find the squares. Naming them brings it back, in 1.0
  seconds: `using=[cos(5 * u) - sin(3 * u), sin(5 * u), 2 * cos(3 * u) + 3]`.
- **An interval takes more ends.** With a wave in the formula, `start=-a` and `end=2 * a` are taken as
  on `main`, and a sum such as `end=a + b` is taken where `main` refused it:
  `mean_value(sin(u), by=u, start=a, end=a + b, lower=-1, upper=1)`. For a formula that divides, a sum at
  an end is still refused.
- **A claim that is not shown takes longer to give up.** Where the bounds do not add up, the search is
  left with a polynomial of high degree. 11 of the 240 were still being searched after 150 seconds: the
  one above, 4 false claims that no tried case refutes, and 6 that may be true. `main` gives each of
  those up in 8 to 22 seconds, and had 1 of its own past 150. Of the 39 false claims, 35 are refused
  here in a median of 0.01 seconds and at most 46.
- A theorem such as `sin(2 * u) == 2 * sin(u) * cos(u)` is written to the proof file as `0 == 0`: all of
  its work was arithmetic. `docs/specs/certificates.md` says so under its limits.

**Tests that pinned the old limit.** Two tests used `sin(2 * t)` as a wave that an integral refuses:
`test_prover_refuses_waves_outside_the_exact_parameter_angle` in `tests/test_wave_integrals.py`, and
`test_the_prover_refuses_waves_of_another_angle_and_odd_wave_ends` in
`tests/test_integration_by_parts.py`. Both now use `sin(t / 2)`, which is still refused, and a new test
shows that the multiple is taken.

The tests are in `tests/test_waves.py`. They hold 400 random shares of angles against floats, check that
no random false claim about a multiple is shown, write proofs about multiples and their bounds and check
them with `certificates/` alone, and change one square in a written bound to see it refused.

The laws at an end are tested in `tests/test_intervals.py`: each law by itself on a list of atoms made by
hand, 300 random ends held against floats, a wave that is missing from the list, a root where a wave is
needed, a wave of another angle, a term with zero in front, and a written end that was changed. Two tests
of ADR 50 pinned the refusal of a sum at an end. One now shows that the sum is taken, and the other that a
sum is still refused for a formula that divides.
