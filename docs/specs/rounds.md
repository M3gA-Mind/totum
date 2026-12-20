---
description: Show that a motion goes round for ever, from a theorem that it is back exactly where it began.
---

# A motion that goes round

A spring swings, a planet goes round its sun, and predators and their prey rise and fall in turn. To say that such a
motion comes back *again and again, for ever*, it is not enough to follow it: each further turn costs digits, and no
number of turns is all of them. `comes_back` needs one turn only. If a motion is once back exactly where it began,
then what follows is what followed before.

```python totum
# A spring that pulls back with the cube of how far it is drawn out, and a clock.
x, v, t = unknown("x"), unknown("v"), unknown("t")
stiff = [(x, v), (v, -2 * x**3), (t, 1)]

# Where it is let go, at rest: drawn out by 1 to 1.01.
x0 = unknown("x0")
let_go, drawn_out = [x == x0, v == 0, t == 0], [x0 >= 1, x0 <= exact("1.01")]


@theorem
def its_energy_is_kept():
    """v^2 + x^4 stays what it was at the start."""
    energy = v**2 + x**4
    return lasts(
        stiff,
        always=[],
        never_falls=[energy >= x0**4, x0**4 >= energy],
        example=[x == 1, v == 0, x0 == 1, t == 0],
    )


@theorem
def it_is_at_rest_again():
    """Later it is at rest again, drawn out to the same side."""
    with given(*drawn_out):
        return reaches(stiff, start=let_go, goal=[v == 0, x > 0, t > 5, t < 6], within=6)


@theorem
def it_is_back():
    """At that moment it is exactly where it began."""
    with given(*drawn_out):
        return joined(
            [its_energy_is_kept, it_is_at_rest_again],
            stiff,
            once=[x == x0, v == 0, t > 0],
            start=let_go,
        )


@theorem
def it_goes_round():
    """So it goes round for ever."""
    return comes_back(it_is_back, stiff, clock=t)
```

All four take 2 seconds together, and the [second checker](certificates.md) accepts them.

| Write | What it does |
| --- | --- |
| `comes_back(theorem, rates, clock=t)` | shows that the motion goes round for ever, if `theorem` says that it is back where it began at a later moment |

- `theorem` is one about this motion that used [`joined`](every-case/joining.md) with `once`, or `reaches`. It is
  given by name, without calling it and without `where`.
- Its `start` says exactly where each unknown begins, with one claim such as `x == x0` or `v == 0` for each. The
  place is a number, or a formula of unknowns that never change. What it shows for the later moment has each of
  those claims again.
- `clock` is an unknown that changes at the rate 1 and is in no other rate. The theorem starts it at 0, and shows
  `t > 0` for the later moment. Without that, the later moment could be the start itself, and the theorem would
  say nothing. Nothing in its `throughout` is about the clock: a motion that goes round goes on for ever, and
  its clock with it.
- `rates` is as for [`lasts`](every-case/lasts.md), and the same as in the theorem. Each is a polynomial: sums
  and products of unknowns and exact numbers.

## Where the work is

`comes_back` is the last and smallest step. The work is to show that the motion is back *exactly*, and three things
that were there before do it:

1. [`reaches`](orbits.md) follows the motion for one turn, until it crosses a line again: here, until the spring is at
   rest on the side it began on. That needs few digits, as it only has to say on which side the spring is.
2. [`lasts`](every-case/lasts.md) shows what the motion keeps: here, the energy `v^2 + x^4`.
3. [`joined`](every-case/joining.md) puts them together. On that line the spring is at rest, so its energy is `x^4`.
   It is `x0^4` still, and `x` is above zero. So `x` is `x0`.

The third step works where each point of the line has another value of what is kept. A motion of two unknowns needs
one kept number for that, and one of `n` unknowns needs `n - 1`.

## A return map on a section

When the start is unknown, give `periodic_orbit` a line it must start on and an interval along that
line. Each start in the interval has a crossing in the last verified time step. The crossing defines
a return map from each start to its position along the line at that crossing.

Here the dimensionless Brusselator feeds are A = 1 and B = 11/5. The section is X = 1 and the
starting interval is 2.7267 ≤ Y ≤ 2.7268.

```python totum
x, y = unknown("X"), unknown("Y")
b = exact("11/5")
rates = [(x, 1 - (b + 1) * x + x**2 * y), (y, b * x - x**2 * y)]


@theorem
def it_returns():
    return periodic_orbit(
        rates,
        section=x,
        level=1,
        interval=(exact("2.7267"), exact("2.7268")),
        within=7,
        digits=6,
    )


@theorem
def it_repeats():
    return comes_back(it_returns, rates)
```

The return has positive time, and the normal rate has the specified strict sign on the starting
interval and throughout the final tube. The map is smooth there by the implicit function theorem.
The checker bounds its derivative by multiplying the ratio of the initial and final normal rates
by the exponential of the integral of the field's divergence. In the plane, Liouville's formula
gives the change in area of the flow, and dividing by the final normal rate accounts for returning
to the section. It encloses the map at the interval midpoint and checks that a scalar Krawczyk
step for `return - start = 0` lies strictly inside the interval. This proves a fixed point and
uniqueness for the selected crossing on that interval. See the method for validating return maps
and their derivatives. [Kapela, Wilczak and Zgliczyński](https://arxiv.org/abs/2104.08046)

The interval supplies possible starts for one orbit. The proof gives neither an exact coordinate
nor its least period. A crossing can be later than the first. `direction` is `"increasing"` by
default and can be `"decreasing"`. The two rates must be autonomous rational polynomials, and
`within`, `digits`, `bends`, and `steps` have the [verified path limits](orbits.md#limits).
A passing return requires a strict Krawczyk inclusion, so a continuous family of periodic orbits
such as those of a linear spring can use the exact-start technique above instead. To study how
orbits first appear as a parameter changes, see [Hopf bifurcations](hopf.md).

## What it says

The checker prints, for `it_goes_round`:

```text
x changes at the rate v
v changes at the rate -2 * x**3
t changes at the rate 1
x0 never changes
given: x0 - 1 >= 0 and -x0 + 101/100 >= 0
at first: x - x0 == 0 and v == 0 and t == 0
so, at some later moment: v == 0 and x > 0 and t - 5 > 0 and -t + 6 > 0 and x - x0 == 0 and t > 0
so, from that moment on: x and v are what they were one turn before, where a turn is as long as it took to that moment by the clock t
and then nothing ends it: one motion from that start goes on for ever
```

Here the theorem that it builds on waits for `reaches`, which follows each unknown of the motion, shows that the
motion gets back and does not end first, and neither has a claim in `throughout` that could end it before.
Built on one that waits for `happens` or `hits`, which do not show that, the last lines are conditional.
Take `x' = x^2` from `x = 1`, with a clock, and a theorem by `happens` that `x` is 1 again at `t = 5`:

```text
so, at some later moment, unless the motion ends first: 2 * x - x**2 + 10 * t - t**2 - 26 >= 0 and x - 1 == 0 and t > 0
if it gets there, then from that moment on: x is what it was one turn before, where a turn is as long as it took to that moment by the clock t
and if it gets there, nothing ends it: one motion from that start goes on for ever
```

That motion is `x = 1 / (1 - t)`. It ends at `t = 1` and never gets back, so the words have to allow that.

A turn is the time from the start to that later moment. The theorem says how long that is as closely as the
theorem that it builds on does: here, between 5 and 6. The exact time is `5.2441...` for a start at 1, and less for a
start further out, so each start has its own.

## Why it is so

Let the later moment be `T` after the start. From `T` on, the motion obeys the same rates, and none of them has the
clock in it. It begins where the motion began. Where the rates are polynomials, one start has one motion: that is
the theorem of Picard and Lindelof. So the motion from `T` on is the motion from the start on, a turn later. The
piece from the start to `T`, laid end to end, never ends, and by the same theorem every motion from that start is a
part of it.

`_check_comes_back` in `certificates/rounds.py` is the rule. It reads no proof and searches for nothing. It asks that:

- the statement that it builds on is about the same motion, takes nothing for true that this one does not, and shows
  all that this one says of the later moment;
- one unknown is a clock, as above, and nothing that is taken as true at every moment is about it;
- every other unknown that changes begins at a formula of what is fixed, and is said to be that again;
- everything in it is made of plain unknowns, so that the rates are polynomials;
- each unknown in it has a rate or never changes. One that may be another number at each moment would push the
  motion from outside, and then the same place at a later time is another start.

## Limits

- The clock form builds on one exact start, or on a box of them in which each one comes back to itself. That the motion
  is *near* its start again, as [`reaches`](orbits.md) alone shows, is not enough, and is refused.
- Polynomial rates only. A planet has a root and a division in its rates, and is refused, with
  "which is no polynomial".
- Where nothing is kept, or not enough, nothing pins the motion down on its line, and the third step above fails.
  Three bodies on the figure of eight are like that: they keep four numbers and have twelve unknowns.
- What is kept may have a log in it, as for predators and their prey. Then the third step is up to the prover,
  which has to show that the kept number rises along the line. For those two it did not: it gave up after 61
  seconds, and with four claims in `using` to help, it had found nothing after 7 minutes.
- A wide box of starts may be lost on the way. All motions of a box have to cross the line within one step of
  `reaches`, and a box from 1 to 1.1 of this spring does not. Split it.
- It takes for true what its theorem does: `totum --evidence` lists it. One line there is "the motion goes on
  until", as `joined` writes it for all that it waits for. `reaches` shows that the motion does go on. The second
  checker passes that on through `joined`, and prints the words without "if it gets there", but the evidence of
  the prover does not yet. It does so only where neither `joined` nor `comes_back` has a claim in `throughout`, as
  the motion ends where one of those stops being true.
- A chain in `joined` or motion `show` can use the return goal at the later moment. It must show the
  start and match the rates. The return is conditional if the proof it builds on is conditional.
  A claim about a particular time in a later turn needs its own proof.

[`a_spring_goes_round.totum.py`](../../examples/a_spring_goes_round.totum.py) has this proof, and prints when the spring
is first at rest. See [ADR 63](../adr/0063-a-motion-that-is-back-goes-round.md) for why it is built so.
