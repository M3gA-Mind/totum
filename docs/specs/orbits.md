---
description: Show a theorem about a motion with no formula, for every start in a box, by following it in steps with a bound on each error.
---

# Following every motion from a box

Most motions have no formula. A simulation follows one of them in steps, and what it says is nearly true.
`reaches` follows them in steps too, with a bound on each error. So it shows a theorem, and for every start in a box
at once.

```python totum
# A spring that pulls back with the cube of how far it is drawn out.
x, v = unknown("x"), unknown("v")
stiff = [(x, v), (v, -2 * x**3)]


@theorem
def it_comes_to_the_middle():
    """Let go between 1 and 1.1, it comes to the middle within 2 units."""
    return reaches(stiff, start=[x >= 1, x <= exact("1.1"), v == 0], goal=[x == 0, v < 0], within=2)


@main
def how_fast_it_is_there():
    """Print bounds on the speed in the middle, for a start at 1."""
    for claim in arrival(stiff, start=[x == 1, v == 0], goal=x == 0, within=2, of=[v]):
        print(claim)
```

It prints:

```text
10000000000013/10000000000000 + v >= 0
- 9999999999987/10000000000000 - v >= 0
```

This is a spring that pulls with the cube of how far it is drawn out. By its energy, the speed in the middle is
exactly -1, and the program found that to 12 digits without being told.

| Write | What it does |
| --- | --- |
| `reaches(rates, start=[...], goal=[...], within=2)` | shows that every motion that starts so comes to the goal |
| `arrival(rates, start=[...], goal=[...], within=2, of=[...])` | gives bounds that `reaches` can show for that moment, as a list of claims |

- `rates` is as for [`lasts`](every-case.md).
- `start` says where each unknown with a rate begins: between two numbers, or at a formula in unknowns that never
  change. Those need two numbers too, with `with given(x0 >= 1, x0 <= 2):` around it. Then the goal can speak of where
  a motion began, as in `x < x0 / 2`.
- `goal` has claims that are all true at one moment. One of them can be an equality, and then that is the moment. Each
  motion in the box may have its own.
- `within` is how long to look. To say *when*, add a clock: `(t, 1)` to the rates, `t == 0` to the start, and `t == 5`
  to the goal.
- `digits=12` is how exact each step is, and `bends=3` how well a wide box is followed. More of either takes
  longer.

`arrival` shows nothing by itself. It is for finding out what to claim. Its claims, or rounder ones, go into the goal of
`reaches`, and that is a theorem that [`joined`](every-case.md) can put together with others: until here it is followed,
and from here on an energy keeps it in.

It also shows that no motion in the box ends before the goal, as at a collision.

[`follow_an_orbit.totum.py`](../../examples/follow_an_orbit.totum.py) follows a hundredth of a unit of speeds of a planet to
the far ends of their orbits, and three bodies from a row to a triangle.

## How it works

Each number that changes is a polynomial in time, within one step, and in the place of the start within its box. Around
the polynomial is a tube, and the number never leaves that. A root, or one over something, is one more such number with
a rate of its own. So only sums and products are left, and those are done in whole numbers. What is rounded or left out
makes the tube wider.

Why a step is right. Take a width for each tube. Anywhere in all of them, no number moves away from its polynomial
fast enough to get out within the step. So none can be the first to leave.

Why it does not get lost at once. Two things would make a box grow without need:

- A box of starts is stretched and turned. As the polynomials keep where in the box a motion began, that costs nothing.
  Only what bends more than `bends` is an error. Makino and Berz call this a Taylor model.
- Errors are stretched and turned too. They have a box of their own, which is laid along the directions in which they
  grow, after each step. Lohner found this in 1987. Without it, errors around a planet grew 400 times in each
  unit of time.

The search is not trusted. The polynomials, the steps, and the widths are guesses. `reaches` writes them down as a
[certificate](certificates.md), and is true only if the checker accepts it, which it asks each time. The checker needs
about a tenth of the time.

## How exact it is

| Motion | What came out | Time |
| --- | --- | --- |
| the stiff spring above | when it is in the middle, 1.31102877714..., to 11 digits. It is half of a number of Gauss | 0.1 s |
| half an orbit, from one start | its far end, to 12 digits | 1 s |
| half an orbit, for speeds from 1.1 to 1.11 | a far end from 1.53 to 1.606. The exact ones go from 1.5316 to 1.6047 | 2 s |
| three bodies on the figure of eight, for all of its 6.3259 units of time | each is back where it began, with its speed, to within 0.0000001 | 2 min |

The far ends are known from energy and spin, which the program did not use.

## Limits

- It is about a box, and for a while. It does not say what comes after. If motions drift apart, errors grow as
  they do, so each further stretch of time needs more digits. For ever needs something else, such as `lasts`.
- It does not say that the goal is met for the *first* time.
- It says nothing of the time between. For one exact start and an interval, see [`encloses`](flows.md).
- It shows that each motion comes back to a place, if you ask for that, and how near to where it began. That it is
  back exactly, and then goes round again and again, takes something that the motion keeps, and
  [`comes_back`](rounds.md).
- All motions of a box have to pass an equality within one step. If the box is too wide for that, split it.
- It stops near a collision, and where a root gets to 0.
- Time goes up quickly with the number of unknowns that start between two numbers, and with `bends`.
- A root or a division in `rates` has to be allowed where you write it, with something like `with
  given(x**2 + y**2 > 0):` around it. `reaches` does not rely on that, and finds out for itself.
- Rates are made of sums, products, divisions, and roots. One with a sine needs two more unknowns, for the sine and
  the cosine, with rates of their own.
