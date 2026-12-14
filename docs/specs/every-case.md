# Proofs for every case

A theorem about methane says nothing about ethane. `unknown` gives a number that nobody has chosen, so what is
shown with it holds for every one:

```python
from chemlean import *

m, n = unknown("m", "kg", above=0), unknown("n", "kg", above=0)

assert m * n / (m + n) < m
assert (m + n) / 2 >= sqrt(m * n)
```

Unknowns go into the laws of the library like any other quantity, with their units.
[`every_case.chem.py`](../../examples/every_case.chem.py) uses the gravity of the library to show that three
bodies keep their energy, whatever they weigh and wherever they are.

## The words

| Write | Meaning |
| --- | --- |
| `unknown("m", "kg", above=0)` | a number with a name to print and a unit, above a bound if there is one |
| `with given(x > y, y > 0):` | what is assumed inside the block |
| `show(claim, using=[...])` | shows a claim, with formulas whose squares may help, or claims to show first |
| `if x > 0:` in a theorem | [takes cases](cases.md): the theorem has to hold where it is so, and where it is not |
| `change(formula, [(x, v), (v, a)])` | how fast a formula changes, if `x` changes at the rate `v`, and `v` at `a` |
| `lasts(rates, always=[...], never_falls=[...])` | what is true at the start is true at every later time |
| `event(steps, when=[...])` | a sudden change, such as a bounce, for `lasts` to take in `events=[...]` |
| `reasons(rates, always=[...], start=[...])` | [looks for](discovery.md) what `lasts` needs in `never_falls` |
| `reaches(rates, start=[...], goal=[...], within=2)` | [follows](orbits.md) every motion from a box, in steps with a bound on each error |
| `encloses(rates, start=[...], time=1, always=[...])` | [holds](flows.md) the one motion from an exact start in boxes, for a stretch of time |
| `happens(goal, rates, counts_down=..., by=...)` | the goal comes true in the end, if the motion goes on |
| `hits(level, rates, rising_by=..., clock=..., deadline=...)` | [a first hit](first-hits.md): what starts below zero comes to zero, and by when |
| `settles(formula, rates, at=w, within=e, never_below=...)` | what never rises and has a floor comes as near as you like to one number `w` |
| `joined([a, b], rates, start=[...], always=[...])` | theorems about one motion, put together, with each join checked |
| `theorem.where([(x, 2 * y)])` | a theorem with formulas in for its unknowns, for `joined` and for `using` |
| `gronwall(g, rates, grows_by=K, adds=c, starts_below=a, growth=E, total=W)` | [how fast two motions drift apart](growth.md): if `g' <= K g + c`, then `g < a E + W` |
| `lift_angle(x, z, rates, theta, throughout=[...])` | [an angle that moves with a point](angle-lift.md) that stays off the origin: a match `x = e cos theta`, `z = e sin theta` at the start lasts |
| `repeats(steps, start=[...], keeps=[...])` | what is true at the start, and is kept by each step, is true after any number of steps |
| `for_each_n(count, claim, each=[...], large=[...])` | [what holds for each n](each-n.md), and one n that is large enough, show a claim |

A comparison of unknowns is a claim, and asking whether it is true asks for a proof:

- **True** if it holds in every case.
- **False** if it fails in every case.
- **An error** otherwise. It names a case where the claim fails if it finds one, as in
  `'x^2 > 0' does not hold in every case: it fails for x = 0`. If not, it says that nothing was shown, which does
  not mean that the claim is false. In a theorem, an `if` does not stop there. It [takes cases](cases.md).

## What the search finds

A proof is a list of things that are not below zero, which add up to the claim. The search makes them from what
is given, from names whose sign is known, and from squares, and an exact linear program says how much of each to
take. It finds what follows in this way, which is not all that is true.

- **Signs.** A name that is below zero is used as one that is above it: from `x < 0` and `y < 0`, `x * y > 0`. Two
  things that are given are multiplied, whatever they are about: from `a >= b` and `c >= d`,
  `(a - b) * (c - d) >= 0`.
- **Not zero, and equal.** Given `x != y`, `(x - y)**2 > 0`. What is given as equal may be put in for either
  side: given `x == y + 1`, `x**2 == y**2 + 2 * y + 1`.
- **Squares.** A sum that is a square is found by completing the square, as in `(x + y + z)**2 + 1 > 0`.
- **Bigger term by term.** When a claim `x <= y` is refused, the search reads how the two sides were written
  and tries what Lean's `gcongr` does. Sums are larger if their parts are, products if their factors are and
  none is below zero, so are powers and roots, and a quotient is larger if its top is larger and its bottom is
  smaller and above zero. From `a >= 0`, `a <= b`, `c >= 0`, `c <= d`, `e >= 0` and `e <= f`, it shows
  `(a + c)**3 * (e + c)**3 <= (b + d)**3 * (f + d)**3`, which the multiplying of facts below does not reach. It comes
  last, and a refused claim pays for it with up to a minute. Each part is a claim of its own, shown by the
  same search, and then given, as if it stood in `using=[...]`. So the written proof has no new rule.
  [ADR 31](../adr/0031-bigger-term-by-term.md) says why, and where it stops.
- **Products of given facts.** If all else fails, up to four given facts are multiplied, and each product is one
  more fact. Given `x >= y`, `(x - y)**3 >= 0`; given `a >= b`, `c >= d`, `e >= f`, `(a - b) * (c - d) * (e - f) >= 0`.
  Five are not tried. `exp` and `log` of an unknown are not in the language.
- **A case first.** Before a long search, 400 cases are tried, and a claim that fails in one is refused with
  it. If none drawn at random fits, some are read from what is given: a number between the two ends that it
  leaves a name, and a name worked out from what it is equal to. So `P2 * V2 == n * R * T` can be given beside
  `P1 * V1 == n * R * T`, and nobody has to name an `example`.

[ADR 26](../adr/0026-search-further-for-proofs.md) and [ADR 32](../adr/0032-multiply-the-given-facts.md) say why, and
[a benchmark](../research/proof-search/README.md) has the times.

## What lasts

`lasts` is for motion, where nobody has a formula for the path. A body goes straight up from a planet, at a
speed whose square is above `2 G M / R` by at least `c`:

```python
from chemlean import *

pull = unknown("G M", "m^3 s^-2", above=0)
far, speed = unknown("R", "m"), unknown("v", "m/s")
start, slowest = unknown("start", "m", above=0), unknown("w", "m/s", above=0)
spare = unknown("c", "m^2 s^-2")


@theorem
def it_never_comes_back():
    with given(spare > slowest**2, far > 0):
        return lasts(
            [(far, speed), (speed, -pull / far**2)],
            always=[speed > slowest, far > start / 2],
            never_falls=[far >= start, speed**2 - 2 * pull / far >= spare],
        )
```

It shows two things. While all of `always` is true, nothing in `never_falls` falls. And if those in `always`
were only just true, then `never_falls` would make them true with room to spare. So there is no first time at
which one fails. All of them have to be true at the start, which is for you to check in a case of your own.

What is given about something that moves is not used, and neither is what it is `above`, as both may be true only
at the start. A fact of nature that holds at every moment, such as a bound on a force, goes in
`throughout=[...]`. **It is assumed, and not shown.**

## What never runs out

An amount that a reaction uses up shrinks more slowly as there is less of it. So it comes near zero and never
reaches it. Rule 2 cannot show that, as where `a` is only just zero its change is zero too, and not above it.
`lasts` has a second rule for a claim in `always` that something is above zero:

```python
from chemlean import *

a, b, c = unknown("a", "mol/L"), unknown("b", "mol/L"), unknown("c", "mol/L")
k = unknown("k", "L/mol/s", above=0)
flow = k * a * b


@theorem
def no_reactant_runs_out():
    return lasts([(a, -flow), (b, -flow), (c, flow)], always=[a > 0, b > 0], never_falls=[c >= 0])
```

The change of `a` is written as `a` times a *share*, plus a *rest*. Here `-k a b` is `a` times `-k b`, plus
nothing. The claim lasts if the rest is at least zero while all of `always` is true, and if the share has a value
even where they are only just true. Then `a` is at least what it was at the start, times e to the sum of its
share over the time so far, which is above zero. This is the Darboux rule of differential dynamic logic (Platzer
and Tan, J. ACM 67, 2020). [`nothing_runs_out.chem.py`](../../examples/nothing_runs_out.chem.py) proves it for a
reaction, for the SIR model of an epidemic, and for a cup of coffee that cools.

The claim may be about more than one unknown. A cup at `T` in a room at `room` cools at `-k (T - room)`, by
Newton's law of cooling. That is `T - room` times `-k`, so the gap between them never closes:

```python
from chemlean import *

hot, room = unknown("T", "K"), unknown("room", "K")
k = unknown("k", "s^-1", above=0)


@theorem
def coffee_is_never_colder_than_the_room():
    return lasts([(hot, -k * (hot - room))], always=[hot - room > 0])
```

For one unknown, the share is what is left of each term with it in it. For a formula such as `T - room`, no term
has it in it, and a share has to be found. The search for proofs looks for it, as one more column of each sign for
each monomial that it may have. What it finds is checked as any other proof is: the code that adds up the parts
also adds the share times the formula.

- What comes in may rest on other claims. For A and B that turn into each other, `a` gains `k2 b`, which is
  above zero while `b > 0` is in `always`.
- A rest that may be below zero is refused with a case. For an `x` that falls by 1 each second it says
  `cannot show that 'x > 0' lasts: its change is x times a share, plus - 1, which may be below zero, as for x = 1/5`.
  So is `x' = -sqrt(x)`, which empties `x` in a finite time.
- An unknown in the share that has no rate is taken as fixed, and `--evidence` names it. For `v' = -d v`, a `d` that
  may be any number at each moment could grow without bound, and bring `v` to zero: `v = (1 - t)^2` has
  `d = 2 / (1 - t)`. If it is not fixed, give it a rate, such as `(d, unknown("d'"))`. Then `d` changes without a jump.
- A share that has no value where the unknown is zero is refused, as the unknown may reach zero in a finite time.
  `x' = -x / x^2` is `x` times `-1 / x^2`, and empties `x` as `x' = -1 / x` does. Only tests check this, as the
  random motions below have no share without a value.
- Where a formula is 0 and its change can be below zero, the claim is refused with that case. A cup that cools
  towards 0 K, and not towards the room, says `cannot show that 'T - room > 0' lasts: where 'T - room' is 0, its
  change can be below zero, as for T = 2, k = 1/1000, room = 2`.
- A share for a formula is a polynomial, of degree up to that of the change less that of the formula, with no
  more than 120 terms. A claim that needs more is refused. So is one that holds for another reason, such as
  `x + 2 > 0` for a point that goes round a circle of radius 1. Say why in `never_falls`, here
  `x^2 + y^2 <= 1`, and rule 2 shows it.
- A claim that is `>=`, as in `never_falls`, still has to have a change of at least zero.

## Through sudden changes

A ball in flight moves without a jump, and then it bounces. `event` says what a sudden change makes of the
unknowns, and `lasts` takes any number of them in `events`. Here a floor gives back a share `e` of the speed:

```python
from chemlean import *

height, speed = unknown("x", "m"), unknown("v", "m/s")
pull, top = unknown("g", "m/s^2", above=0), unknown("top", "m")
share = unknown("e")

bounce = event([(speed, -share * speed)], when=[height == 0])


@theorem
def a_ball_never_rises_above_where_it_was_dropped():
    with given(share >= 0, share <= 1):
        return lasts(
            [(height, speed), (speed, -pull)],
            always=[],
            never_falls=[speed**2 + 2 * pull * height <= 2 * pull * top],
            throughout=[height >= 0],
            events=[bounce],
            so=[height <= top],
        )
```

The motion is a row of *flights*. In a flight the unknowns change at their rates. Between two flights one event
happens, and the next flight starts from what it makes of the last state. For each event, `lasts` shows one more
thing: if every claim is true just before the event, then it is true just after. So the claims hold in every
flight, after any number of events. [`bouncing_ball.chem.py`](../../examples/bouncing_ball.chem.py) has the
whole program.

- `when` holds what is true just before the event. **It is assumed, and not shown.** Nothing here says that the
  event happens, or when. The claims hold for every mix of flights and events.
- All of `throughout` is assumed at every moment of every flight, the first and the last too. So what keeps a
  flight inside its bounds, such as a floor, goes there. An event is refused if it can never happen with all of
  that true, and also if no flight could ever follow it.
- An unknown that an event changes needs a rate, which can be 0. What is given about it is not used.
- `so` holds claims that follow from the others at every moment, such as the height above. They do not have to be
  true with room to spare, or to never fall, and nobody has to check them at the start.
- If events pile up, as the bounces of a ball that comes to rest do, the claims hold at every moment before all
  of them have happened. Nothing is said about what comes after.
- An event that breaks a claim is refused with a case. For a floor that doubles the speed it says
  `'- 2 x g - v^2 + 2 g top >= 0' is not kept by the event 'v -> - 2 v': it fails if the event happens at x = 0,
  v = -5, g = 3, top = 5`.

## What happens in the end

`lasts` says that something stays true. `happens` says that something comes true. Two bodies close in on each
other, at a speed `v` that nobody knows, but that is at least `w`:

```python
from chemlean import *

gap, speed = unknown("s", "m"), unknown("v", "m/s")
least, push = unknown("w", "m/s", above=0), unknown("a", "m s^-2")


@theorem
def they_meet():
    return happens(
        gap <= quantity("0 m"),
        [(gap, speed), (speed, push)],
        counts_down=gap,
        by=least,
        throughout=[speed <= -least],
    )
```

`counts_down` is a formula of your choice. While the goal is not met, it has to be at least zero and to fall at a
rate of at least `by`, which is fixed and above zero. So if the motion goes on for longer than
`counts_down / by`, as it was at the start, the goal has been met. A goal with `<` may be met only just after
that time: with `y' = -1` from `y = 5`, `y < 0` is not yet true at 5. Falling is not enough: `x' = -x` falls
for ever and never gets to 0.

- `throughout` holds what is true at every moment until then. **It is assumed, and not shown.** Often `lasts`
  shows it, in a theorem of its own.
- **Some of what has no rate is taken as fixed,** here and in `lasts`: an unknown in a formula that is followed over
  time (`counts_down`, `always`, `never_falls`) or in `by`, one in the share of itself at which something in `always`
  shrinks, one that something is given about, and one that is `above` a number. `--evidence` names each of those. If one is not fixed, give it a rate, as the speed has above.
  A rate that nobody knows is an unknown too, such as `push`. Any other may be another number at each moment.
- There are two other ways out: the motion ends first, as at a collision, or something in `throughout` stops
  being true first. With a goal that no motion can meet, such as a gap below zero, one of these has to come.
- It does not say that the goal stays true after that.

## What it settles at

Some things come nearer and nearer to a number and never get there. `settles` is for a formula that only falls, and
has a floor. A puck slides on ice that slows it down by as much as it likes:

```python
from chemlean import *

speed, slowing = unknown("v", "m/s"), unknown("a", "m s^-2")
last, margin = unknown("w", "m/s"), unknown("e", "m/s", above=0)


@theorem
def the_speed_settles():
    return settles(
        speed,
        [(speed, slowing)],
        at=last,
        within=margin,
        never_below=0,
        throughout=[speed >= 0, slowing <= 0],
    )
```

It shows that `speed` never rises, and that it is never below 0. So there is one number `w`, at least 0, and for each
margin `e` there is a moment from which on `w <= v < w + e`. That is because the speeds of the puck have a floor, so they
have a greatest one, `w`. As `w + e` is no floor, the speed is below it at some moment, and then for good. For what
only rises, give `never_above`, and all of it is the other way round.

`joined` can then use `w` like any number that is fixed. With `given(w > 0)`, a theorem with `happens` and `by=w` shows
that the puck passes every mark. [`sliding_puck.chem.py`](../../examples/sliding_puck.chem.py) has that proof.

- **`w` is one number, and not any number.** So it is an unknown of its own, without a bound, and neither it nor
  the margin may be in the formula, the rates, or what is assumed. In one theorem it cannot stand for where
  something else settles too: `theorem.where([(w, w2)])` gives it another name, and only an unknown can be put in.
- In `joined`, something can be assumed of `w`, in `given` or `throughout`. That counts only after a theorem that
  shows that there is a `w` and needs nothing of it, so put that one first.
- What is assumed of `w` has to fit what was shown of it, such as that it is at least the floor, and one state where
  all of that is true is looked for. **That does not find every contradiction.** With `z` where `v - w` settles,
  `z > 0` can never be, and no single state shows it. From such an assumption anything follows.
- The moment depends on the margin, and **nothing says when it is**, or which number `w` is.
- It need not get to `w`. And `w` can be the floor, even if the formula is always above that: `1 / (1 + t)` is above 0
  and settles at 0. So `w > 0` does not follow from `v > 0`.
- The motion may end. Then `w` is what the formula comes near to at the end.
- `throughout` is **assumed, and not shown**, as in `happens`. `--evidence` says what settles at `w`.

## Joining theorems

`a() and b()` says that both theorems are true. It does not say that the second is about what the first has shown:
that was for the reader to check. `joined` checks it.

```python
from chemlean import *

far, speed = unknown("x", "m"), unknown("v", "m/s")
push, least = unknown("a", "m s^-2"), unknown("w", "m/s", above=0)
goal = unknown("L", "m")
motion = [(far, speed), (speed, push)]


@theorem
def it_stays_fast():
    return lasts(motion, always=[], never_falls=[speed >= least], throughout=[push >= 0 * push])


@theorem
def a_fast_one_gets_there():
    return happens(
        far >= goal, motion, counts_down=goal - far, by=least, throughout=[speed >= least]
    )


@theorem
def it_gets_there():
    return joined(
        [it_stays_fast, a_fast_one_gets_there],
        motion,
        once=[far >= goal],
        always=[speed >= least],
        start=[speed >= least],
        throughout=[push >= 0 * push],
    )
```

`a_fast_one_gets_there` assumes `speed >= least` at every moment. `it_gets_there` no longer does, as
`it_stays_fast` shows it. It goes through the theorems in order, and shows for each that:

- its unknowns change here as they do there, and what it takes as fixed is fixed here,
- what it was given, and what it assumes for every moment, is true at every moment here,
- what it needs at the start is true at the moment that has been reached.

Then what it says is known from there on. After `happens`, the moment at which the goal is met has been reached, and
what was true only before it is forgotten. So the order matters, and the two swapped are refused.

- `always` is what is then shown for every moment from the last one reached, and `once` for that moment itself.
- `start` and `throughout` are **assumed, and not shown**. `--evidence` lists them. Nothing else that the theorems
  assume is left over. A `sorry` in one of them is passed on.
- It also lists each goal that the motion has to go on for, as it may end before.
- A theorem that used `show`, or a comparison by itself, counts for every moment if what it was given is true at every moment, and otherwise
  for the one that has been reached.
- What a theorem showed is kept whole, whatever else the theorem says. If it showed several things, those that do
  not fit are left out, and at least one has to fit.

**Formulas for unknowns.** `theorem.where([(x, formula)])` uses a theorem with a formula in place of an unknown. If
that unknown moves there, the formula has to change here at that rate, which is worked out. If it is fixed there, the
formula has to stay the same here, as an energy does. A bound that it is `above` has to be shown.

For claims about numbers only, `show` takes theorems too, and shows what they were given:

```python
from chemlean import *

p, q = unknown("p"), unknown("q")


@theorem
def a_cube_is_larger():
    with given(p > 1):
        return show(p**3 > p)


@theorem
def for_any_q():
    return show((q**2 + 2) ** 3 > q**2 + 2, using=[a_cube_is_larger.where([(p, q**2 + 2)])])
```

`for_any_q` rests on nothing but its own numbers, as `q^2 + 2 > 1` was shown on the way.

## Any number of steps

A sum can have any number of terms. `repeats` says what one more step does, and what stays true:

```python
from chemlean import *

total, bound = unknown("total"), unknown("bound")
term, size = unknown("term"), unknown("size")


@theorem
def a_sum_is_at_most_the_sum_of_the_sizes():
    return repeats(
        [(total, total + term), (bound, bound + size)],
        start=[(total, 0), (bound, 0)],
        keeps=[total <= bound, -total <= bound],
        new=[term, size],
        each=[term <= size, -term <= size],
    )
```

It shows each claim in `keeps` at the start. Then it takes all of them as given, for numbers that nobody has
chosen, and shows each for what one step makes of those numbers. So they hold after one step, after two, and so
on. This is *proof by induction*. All the steps in the list happen at once.

- `new` names what is another number at each step, such as the next term. Anything else is the same all along.
- `each` holds what is true of those at every step. **It is assumed, and not shown.** It may speak of what
  changes too, so take care that it is not what you set out to show.
- What is given about a number that changes or is new is not used, and neither is what a changing one is `above`.
- A start or a step that may have no value is refused, such as a step to `1 / x` where `keeps` does not say that
  `x` is not 0.
- A true claim is refused if one step alone does not keep it. Then `keeps` has to say more. To show that
  `(x.y)^2` is at most `|x|^2 |y|^2`, it has to say too that both of those are at least 0.

### One induction that rests on others

A claim that one step alone does not keep may follow from invariants that were shown before, over the same steps.
Put those theorems in `using`. A ball dropped from `top` rises after each bounce to a share `r` of the height
before. Its way, down and up, is never more than `top (1 + r) / (1 - r)`, after any number of bounces:

```python
from chemlean import *

top, r = unknown("top", "m", above=0), unknown("r")
h, way = unknown("h", "m"), unknown("way", "m")
bounce = [(h, r * h), (way, way + 2 * h)]
dropped = [(h, r * top), (way, top)]


@theorem
def the_next_rise_is_never_below_the_floor():
    with given(r >= 0, r < 1):
        return repeats(bounce, start=dropped, keeps=[h >= 0])


@theorem
def the_way_and_what_is_left_add_up_to_the_sum():
    with given(r >= 0, r < 1):
        return repeats(bounce, start=dropped, keeps=[(1 - r) * way + 2 * h == top * (1 + r)])


@theorem
def the_way_never_goes_past_the_sum():
    with given(r >= 0, r < 1):
        return repeats(
            bounce,
            start=dropped,
            keeps=[(1 - r) * way <= top * (1 + r)],
            using=[
                the_next_rise_is_never_below_the_floor,
                the_way_and_what_is_left_add_up_to_the_sum,
            ],
        )
```

Without `using`, the last is refused: `way <= sum` alone does not say that `h` is not below zero, and a step from
`h = 5`, `way = 1/1000` would break it. [`bounces_add_up.chem.py`](../../examples/bounces_add_up.chem.py) is this
program. What an earlier induction keeps is given at the start, before each step, and after it.

- Each unknown that changes there has to change here, from the same start by the same step. What is fixed there
  has to be fixed here. Its `new` may be anything here. Each mismatch is refused with the unknown that does not fit.
- What it was given is shown here. At each step, so is all of its `each`, from what is true before the step, and not
  from what it keeps. Otherwise its `each` could rest on what it keeps after that very step.
- **Why that is enough.** The steps here pass through the states that its steps pass through. What it keeps holds in
  each of them, as its `each` held at every step before, and that was shown at each step from what held then.
- For now it has to be plain: its steps and its claims are polynomials, without roots and without dividing by an
  unknown. It is used as it is, without `where`. And `show` cannot use it, as it is not true of every number, only
  of the states that the steps reach. The [ADR](../adr/0028-let-one-induction-rest-on-another.md) says why.

## What it assumes

`chemlean --evidence` lists what each claim assumes: what is given, what has to be true at the start, what is
said to hold at every moment or step or just before an event, and what is taken as fixed.

```text
  theorem 'it_never_comes_back': rests on assumptions
    given: '- w^2 + c > 0'
    given: 'R > 0'
    at the start: 'v - w > 0'
    at the start: 'R - 1/2 start > 0'
    at the start: 'R - start >= 0'
    at the start: '(- 2 G M + R v^2 - R c) / (R) >= 0'
    taken as fixed, having no rate: G M, c, start, w
```

So that nothing goes missing, `given`, `lasts`, `happens`, `settles`, `joined`, `repeats`, `reaches`, and `encloses` have to be in the
theorem or `assert`
itself, and not in a helper outside it. An `event` assumes nothing until `lasts` takes it, so it can be made anywhere.
`given` cannot be in a generator either. What a number is `above` is part of what
the number is, and is not listed, but for a number that is new at each step.

## What you have to trust

- **The search is not trusted.** A proof is a list of products of known facts and squares that add up to the
  claim. Another piece of code multiplies it out and compares, so a search that errs loses proofs and makes no
  false ones.
- **A second program can check each proof.** `chemlean --proofs FILE` writes them down with every step, and
  [a small checker](certificates.md) that shares no code with the prover goes through them. Then you have to trust that
  one file, and the arithmetic that brings a formula to its simplest form. CI does this for the library and the
  examples. The checker knows events and `so` as well, and what lasts as it changes in proportion to itself.
- **Without that, this is trusted:** the arithmetic of formulas, the rules for roots and for change, and the rules of
  `lasts` with its events (which `gronwall` is built on), `happens`, `settles`, `joined`, and `repeats`. They are in `src/chemlean/prover.py` and `joins.py`,
  with the reason for each beside it.
- **We tried to fool it.** Of random claims with random things given, it showed 409. None failed on the cases
  tried. After [the search was made to reach further](../adr/0026-search-further-for-proofs.md), it showed 255 of
  900 more, and none failed on 240,349 exact cases. Of random motions, `lasts` showed 239, and none failed in 5,917 runs that followed them in small steps.
  Of random sums and steps, `repeats` showed over 1,000, and none failed in about 200,000 exact steps. Versions
  that we broke on purpose were caught in all three ways. Of random motions, `happens` showed over 1,000. None
  failed in about 9,000 runs, with forces picked to hold it up, and four broken versions were caught. Of 1,301 claims
  whose evidence names nothing as fixed, none failed when the unknowns without a rate changed at random. Of those
  whose evidence names one, 41% failed when that one did. Of random motions with random events, `lasts` showed 963.
  None failed in 19,221 runs that followed them through 52,320 events, and five broken versions were caught, two of
  them by one run each. Of random motions of two unknowns, with rates of degree 2 at most, `lasts` showed that 414
  stay above zero. None reached zero in 6,210 runs that followed their logarithms, so that rounding could not take
  them below it. A version that did not check the rest, 2a, was caught in 174 of 300 motions. Of random motions
  with a claim `x - y > 0`, `lasts` showed 163, all with a share that the search found, as without it none of 1,000
  were shown. None closed the gap in 2,445 runs, and a version that took any share was caught in 212 of 300.
  This finds mistakes, and cannot show that there are none. Reviews found nine ways to a
  false theorem, which are now refused. Four of
  them hung on what had been written before: after `abs(sqrt(x))`, the root of `x` was taken to exist for every `x`.
- **We tried to fool `joined` too.** Random theorems about motions that can be followed exactly were put together at
  random. It accepted 11,721 of these, 6,031 of them with a goal, and none failed in about 132,000 runs. Four versions
  that we broke on purpose were caught: one that does not ask for what is true at the start, one that keeps it after a
  goal, one that takes it for true at every moment, and one that does not compare the rates. Still, a review then found
  a false one: it forgot what an unknown is `above`, if that was only in what is given. The second checker refuses it.
- **And `settles`.** Of 161,180 random claims about motions whose limits are known exactly, it showed 19,025. None failed
  in 743,388 runs, with margins down to a millionth. Of 162,028 random joins with a limit in them, 1,907 were
  accepted, and none failed in 58,988 runs. The second checker accepted all of both. We also made 13 broken versions.
  Random claims found a false theorem from 11 of them. The other two needed one written by hand: a version that takes
  what is assumed of a limit as a reason that it is there, and one that lets the limit be in the rates. The second
  checker let none of these through. A review then found that one theorem could use a name for two limits, and that a
  limit could be assumed to be below its floor, from which anything follows. Both are refused now. An assumption about
  a limit that can never be true, but that no single state shows to be so, is still not seen.
- **What can never be true is refused.** From `x > 1` and `x < 0` anything follows. So one case has to meet all
  that is given. If none is found, name one: `given(..., example=[x == 2, y == 1])`.

## Limits

- It knows sums, products, quotients, whole powers, roots, and sizes. It has no waves, exponentials, or
  logarithms of an unknown, but for the growth `E' = K E` that [`gronwall`](growth.md) makes. Its only limits are those of `settles`, of what goes one way. It cannot show that a
  swing which dies down settles, nor which number something settles at, nor that a row of paths has a path as its
  limit. [ADR 25](../adr/0025-prove-that-something-settles.md) says what each of these would take.
  Sums of any length have a bound, but no value: [`geometric_sum` and `power_series_tail`](series.md) show
  a bound after any number of steps, not a limit, and no claim for a given n.
- That a solution of an ODE exists on an interval, and where it is, is shown only by [`encloses`](flows.md), for one
  exact start, and `reaches`, for a box and one moment. `lasts` takes for granted that the motion goes on, and that what moves does so without a jump, but for the
  events that it is given. It does not find what a collision does: that has to be given as an event.
- Nothing shows that an event happens, and `happens` knows no events. So that a ball does come down
  again is not shown. [`hits`](first-hits.md) shows that a level comes to zero, and by when, but not that an event
  fires there: that is still given. An event does the same each time: it has no number that is new each time, as
  `repeats` has.
- A motion needs something to show. `lasts` with no claim in `always` and none in `never_falls` is refused.
- Numbers have to be exact, so `pi` and measured numbers are refused.
- The mean value theorem and Taylor bounds are for polynomials, as an inequality, with no strict form. See [intervals](intervals.md).
- Many facts at once are slow. A claim about 14 unknowns took 45 seconds with every step named. `using` helps.
- The search stops at products of two given things, and at squares that completing the square finds.
- `joined` takes theorems about one motion, or about numbers. It does not take what `repeats` showed, so joining a
  sum within a sum is still up to the reader. Nor does it know that a program computes the formulas in a theorem.
- It has no sets. The least and greatest of numbers that are written out are [words](finite-sets.md), but a family with
  a symbolic length, and an induction on the number of its members, are not.
- It shows what follows from a law, and not that nature obeys it.
- **Whole numbers are in the checker, and not yet in the prover.** [ADR 39](../adr/0039-whole-numbers-floors-and-divisors.md)
  adds `whole` unknowns, floors, and `multiple` to the file. The prover does not write them, and the
  language has no `integer(...)` yet. A greatest common divisor of numbers is whatever Python computes, and is not in the file.
