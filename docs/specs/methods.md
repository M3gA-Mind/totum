---
description: Show with tells that one method says how a motion ends, for every exact start, and that it always stops.
---

# One method for every start

Throw a ball up from a planet. Does it come back? [`happens`](every-case/in-the-end.md) shows that a slow one does, and
[`lasts`](every-case/lasts.md) that a fast one does not. The question itself is another one. Its answer is not the same
for every start, and what it asks is whether there is *a way to find it*: one method, for all starts, that always stops,
and is never wrong. `tells` says that, and shows it.

```python totum
# A puck that slides at a steady speed w, from the place a.
place, speed, begins_at = unknown("x"), unknown("w"), unknown("a")
mark, size = unknown("N"), unknown("R")
slide = [(place, speed)]

# The two ways in which it can go, and what each of them means.
gets_away = ending(
    "it goes past every mark", says(once=[place > mark], always=[place > mark], for_each=[mark])
)
stays = ending("it stays behind a mark", says(always=[place <= size]), some=[size])


@theorem
def it_gets_past():
    with given(speed > 0):
        return happens(place > mark, slide, counts_down=mark + 1 - place, by=speed)


@theorem
def and_stays_past():
    with given(speed > 0):
        return lasts(slide, always=[place > mark])


@theorem
def it_stays_behind():
    with given(speed <= 0):
        return lasts(slide, always=[], never_falls=[place <= size])


@theorem
def one_look_at_the_speed_tells():
    """Ask whether the speed is above zero."""
    return tells(
        slide,
        start=[place == begins_at],
        endings=[gets_away, stays],
        method=asks(
            speed > 0,
            answers(gets_away, [it_gets_past, and_stays_past]),
            answers(stays, [it_stays_behind], some=[(size, begins_at)]),
        ),
    )
```

[`does_it_come_back.totum.py`](../../examples/does_it_come_back.totum.py) does this for the ball, and
[`do_they_part.totum.py`](../../examples/do_they_part.totum.py) for two bodies that pull on each other.

## What it says

The checker prints, for `one_look_at_the_speed_tells`:

```text
x changes at the rate w
w, a are exact numbers, fractions such as 3/7, and never change
at first: x - a == 0
there is one method of exact steps, the same for every such start, that always stops and gives one of these answers, which is then true of each motion from that start
the answer 'it goes past every mark' says that all of this is so
for each number N there is a moment, at the start or later, unless the motion ends first: x - N > 0
from that moment on, for that N: x - N > 0
the answer 'it stays behind a mark' says that there is a number R with which all of this is so
from the start on: -x + R >= 0
```

- **The method is not in the words.** Two methods that answer the same question show the same statement. So a question
  can be written down before anyone has a method for it.
- **Every start is one of exact numbers.** Every unknown that has no rate, in `start`, in the rates, or in what is given,
  is a fraction. A method can have all of a fraction. It cannot have all of any real number.
- **"Unless the motion ends first"** is as for `happens`. A motion that runs into a place where its rates have no value
  ends there. One can also end by going past every size in a finite time, as `x' = x^2` does. Then each `once` is
  right. So find out first how a motion can end, and say in the other endings what keeps it from that, as
  `says(always=[distance >= d])` does where it can only end in a collision.
- **"Of each motion from that start"** says nothing of a start from which there is none. That is one at which the rates
  have no value, such as a distance of 0 that a pull divides by. Any answer is right there. Leave such starts out with
  what is given of the exact numbers, as `a > 0` for a distance that starts at `a`. What is given of a thing that moves
  only lets the rates be written. It is not part of what is shown, and is not in the words.
- An ending that the method never gives may be in the list. It says nothing of whether some start ends so.

## What an ending is

| Write | What it does |
| --- | --- |
| `ending(name, says(...), ...)` | one way in which a motion can go. All of its `says` are so. The name is plain words, and is printed |
| `says(once=[...], always=[...], for_each=[N])` | all of `once` comes true together, at the start or later, and `always` is so from that moment on. Without `once`, it is so from the start on. It is said for each number `N` |
| `some=[R]` in `ending` | there is a number `R` with which all of the ending is so |

`R` is one number for all of an ending, and it is there before any `N` is chosen. So these say different things:

| What is meant | How to write it |
| --- | --- |
| it stays within some size | `ending("it stays near", says(always=[r <= R]), some=[R])` |
| it gets past any size, for good | `ending("it leaves", says(once=[r > N], always=[r > N], for_each=[N]))` |
| it gets past any size, again and again, with a clock `t` | `ending("it swings out", says(once=[t > T, r > N], for_each=[T, N]))` |

## What a method is

| Write | What it does |
| --- | --- |
| `asks(claim, yes, no)` | asks whether a comparison is true, and takes one of two ways |
| `goes_on([(n, n - 1)])` | changes what it keeps in mind, all at once, and begins again at the top |
| `goes_by(theorem)` | goes on as the method of another theorem does, and gives what that one gives |
| `answers(ending, [theorems], some=[(R, 2 * a)])` | stops, and gives an ending, which the theorems show |

A method has the exact numbers of the start, and what it keeps in mind. It can add, subtract, multiply, divide, and
compare. It cannot take a root: compare squares instead. With these steps, and as many numbers as it likes, a method can
work out whatever a computer can. So "there is a method" means that a program can do it.

- `begins=[(n, a**2)]` says what each number that it keeps in mind is at first.
- `keeps=[n >= 0]` holds claims about its numbers that are so at first, and that each step keeps.
- `counts_down=n, by=1` says why it stops: where it goes on, `n` is not below zero, and the step makes it less by 1 at least.
  How much is made of the numbers of the start, so it is the same at every step.
- In `answers`, the theorems are gone through as [`joined`](every-case/joining.md) does. What is known is all that was
  given and kept, and what was answered on the way. If an ending has several `says`, give a list of theorems for each.
- `using` in `answers`, `goes_on`, and `goes_by` holds claims and theorems about the numbers of the method, as for `show`.

## A question that is split

A hard question can be split by what a method can ask. Each side is a theorem of its own, with that side given:

```python totum
x, w, a = unknown("x"), unknown("w"), unknown("a")
N, R = unknown("N"), unknown("R")
slide = [(x, w)]
gets_away = ending("it goes past every mark", says(once=[x > N], always=[x > N], for_each=[N]))
stays = ending("it stays behind a mark", says(always=[x <= R]), some=[R])


@theorem
def it_gets_past():
    with given(w > 0):
        return happens(x > N, slide, counts_down=N + 1 - x, by=w)


@theorem
def and_stays_past():
    with given(w > 0):
        return lasts(slide, always=[x > N])


@theorem
def it_stays_behind():
    with given(w <= 0):
        return lasts(slide, always=[], never_falls=[x <= R])


@theorem
def for_a_fast_one():
    with given(w > 0):
        return tells(
            slide, [x == a], [gets_away], answers(gets_away, [it_gets_past, and_stays_past])
        )


@theorem
def for_a_slow_one():
    with given(w <= 0):
        return tells(slide, [x == a], [stays], answers(stays, [it_stays_behind], some=[(R, a)]))


@theorem
def for_all_of_them():
    """Nothing is left to join by hand: the two sides are every start."""
    sides = asks(w > 0, goes_by(for_a_fast_one), goes_by(for_a_slow_one))
    return tells(slide, [x == a], [gets_away, stays], sides)
```

The other theorem has to be about the same motion from the same start, with the same unknowns. Each of its endings has to
be one here, word for word. What it was given has to follow from what is known by then.

## Why it is so

Take fractions of which all that is given is true. The method begins with fractions, and makes only fractions, as none of
its steps makes anything else. It never divides by zero, as each formula that it gets to has a value there. So each of
its steps can be carried out exactly. What it keeps is so at first, and each step keeps it. What counts down is never below
zero where it goes on, and falls by a fixed number each time, so it goes on only so many times. Then it gets to an answer.
There, all that was given, kept, and answered is true of its numbers. The theorems show from that, for every motion from
that start, what the answer says. A number in `some` is made of numbers that are there by then, and nothing that the
theorems take for true is about a number in `for_each`. So the first is there before the second is chosen.

`_check_tells` in `certificates/rules_methods.py` is the rule. For each answer it makes the statement that a `joined` would show, and has
it checked as any other. Beside that it asks only for proofs about the numbers of the method, each made without a motion:
the method has to stop also where nothing moves.

## Limits

- **A method does not follow the motion.** What it knows is about its own numbers. It cannot yet say "by now the motion is
  here", so a method that takes steps along the motion until it sees how it ends cannot be shown to be right. The question
  can be written down, and a method that finds the answer from the numbers of the start can be shown. [ADR
  73](../adr/0073-one-method-for-every-start.md) says what following would take. It would change no words.
- That *no* method can tell is not something that Totum can say.
- `start` has one claim for each unknown that moves, such as `x == a`, with no division. Name the number instead.
- That the numbers of the start are fractions is in the words, and no proof can use it yet: one is for all real numbers.
  A whole number of the start is whole in a proof too: from `n > 0` it may take `n - 1 >= 0`
  ([ADR 108](../adr/0108-whole-numbers-in-motions.md)).
- It takes no `throughout`. What has to hold of the motion is shown, or is part of an ending.
- `says` has no `by` and no `first`, as `joined` has: an ending cannot yet say that its moment comes by a deadline,
  or that it is the first at which something is so.
- A number in `some` may have a root in it, as it is there and the method need not work it out. What `asks` compares may not.
- `joined` and motion `show` can use claims shared by every ending from the start onward. Put an
  exact rational constant in for each fixed unknown, and show the method's start and assumptions.
  The prover cannot do this yet for a method with a whole number of the start: `where` takes no
  whole number.
  A shared claim may refer to the motion and its fixed values. A claim about a number chosen
  inside an ending, or one stated only after a goal, stays in that ending. `goes_by` reuses the
  method itself and keeps its full set of possible answers.
- With long formulas the search takes long. Show what is hard for a few plain unknowns first, and put formulas in with
  `where`, as `do_they_part.totum.py` does. Two bodies in a plane then take about 20 seconds.
