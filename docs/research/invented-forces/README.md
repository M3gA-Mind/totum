# A search for rhythms under invented forces

- **Status:** Done once, on 2026-12-11, for two bodies. Five questions are open.
- **In the language:** the rule, the laws, and the forces are in
  [`invented_forces`](../../../src/lib/motion/invented_forces.totum.py). A small version of the search is
  [`inventing_forces`](../../../examples/inventing_forces.totum.py), with its [record](../../../examples/inventing_forces.jsonl).

This is idea 1 of [where Totum could discover something](../competitors/directions.md#1-invent-forces-and-rules):
make up forces, and collect motions unlike any known. It asks which forces make two bodies move to a rhythm.

## Conclusions

1. **A whole family of forces turns into a famous open problem.** For forces that work alike at every size, growing and turning follow
   a rule of two numbers, and every rule with squares in it comes from such a force. How many rhythms one force can give is then
   [Hilbert's 16th problem](https://doi.org/10.1142/S0218127413300024) for squares, open since 1900. Four is the most that anyone has found.
2. **A force that is the same in a mirror has no rhythm at all.** Some part of the push has to tell left from right.
3. **One such push is enough for three.** We had guessed that each allows one, and later that each allows two. Both are false.
4. **There is a force whose rhythm can be written down.** Under `three_beats`, growth and turning go around an exact circle, and the
   pair is back after three beats.

An AI agent, Claude, ran the search and wrote the proofs. **No mathematician has read them.** The steps that are formulas are checked
by Totum, for every force at once. Much of this is old mathematics in new clothes, as said [below](#what-was-known).
**These are not forces of nature.** Most of them give or take energy from nowhere.

## What is searched

Take the line between two bodies. `u` is how fast it grows, as a share of itself, and `w` is how fast it turns. The invented push
has a part along the line and a part sideways. Each is the distance times a sum of `1`, `u`, `w`, `uu`, `uw`, and `ww`, with any
amounts: twelve numbers for each force. Steady parts are springs, and the others are drags. Then

```text
change of u = along - u^2 + w^2
change of w = sideways - 2 u w
```

Neither holds the distance, the direction, or the masses. `growth_and_turning_follow_a_rule_of_their_own` proves it for all forces,
masses, and speeds, and all places that are apart, from Newton's second law.

- A **beat** is a motion after which `u` and `w` are back. The pair itself is then turned, and larger, smaller, or the same.
- A **rhythm** is a beat with no others beside it. Paths near it are drawn to it, or pushed away.
- A **twist** is a part of the force that a mirror would change: `w` and `uw` along the line, and `1`, `u`, `uu`, and `ww` sideways.

Such forces can also fade with distance. The same paths, at another pace, follow from a force that falls off
[like gravity](proofs.md#7-the-same-paths-under-a-force-that-fades).

## What holds

| Claim | Holds for | Shown by |
| --- | --- | --- |
| No twist, no rhythm | every force that is the same in a mirror | [proof](proofs.md#3-no-twist-no-rhythm), one step by the prover |
| The average of `u` over a beat is `b / (2 - c)`, for `b` of `w` and `c` of `uw` | a sideways push of those two parts, with `c` not 2 | [proof](proofs.md#2-how-a-beat-grows) |
| Every beat leaves the distance as it was | pushes along the line only | the same, and `a_push_along_the_line_keeps_spin` |
| A push along the line can have a rhythm | `turning_drag` | two [fences](#how-a-rhythm-is-shown) |
| One twist can have three rhythms | `three_rhythms` | four fences |
| `(u - 1)^2 + (w - 1)^2 = 4` is a beat | `three_beats` | the prover shows that paths stay on it, and a [proof](proofs.md#6-a-rhythm-that-is-a-circle) that they go all the way around |

The force with three rhythms, around `u = -2` and `w = 1`:

| | `1` | `u` | `w` | `uu` | `uw` | `ww` |
| --- | --- | --- | --- | --- | --- | --- |
| along | -2.999 | -3.9995 | | -1 | | 2 |
| sideways | | | -2.004 | 1 | 2.998 | |

Only `uu` sideways is a twist. Paths cross the fences that start 0.1, 0.4, 1.1, and 2 beyond the centre outwards, inwards, outwards,
and inwards. A rhythm lies in each of the three gaps. Followed with floats, there is
one in each: the middle one pushes paths away, and the other two draw them in.

### How a rhythm is shown

A path followed in steps never proves that it closes. A fence does. It is a closed curve which all paths cross the same way. If
they cross one fence outwards and a larger one inwards, they are caught between, and one of them must come back.
`crossing` checks this exactly, in whole numbers, for every point of the fence. How the fence was made does not matter.

## What is open

| Question | What we know |
| --- | --- |
| Can one twist give four rhythms? | In every known force with four, one of them goes around another centre. Nobody has proved that it must. |
| Which twists alone can give three? | Sideways, `uu` does, `1` and `u` reach two, and `ww` gives at most one. Along the line, `w` gives none, and `uw` at most one. |
| Are four the most, for any force? | Others have [guessed so](https://doi.org/10.1142/S0218127413300024). |
| Is the number of rhythms at most the number of parts? | Nothing here breaks it. |
| What do three bodies do under such forces? | We did not look. |

## How it was done

1. **Draw at random.** Of 6,000 forces, 118 had a rhythm and one had two. Of 6,000 that are the same in a mirror, none had. Of 6,000
   along the line only, 58 seemed to. That gave the first guesses.
2. **Draw again, near balance.** 16,096 forces with few twists, tuned so that paths near a centre hardly drift. None with one or two twists had
   more than one rhythm. This seemed to confirm that each twist allows one.
3. **Aim.** [Bautin's](#what-was-known) formulas say when a steady pair is so evenly balanced that two or three rhythms can be freed from it.
   Solving them gave `one_twist`, with two waiting. That broke the guess.
4. **Aim further.** Of 22,608 forces with one twist and two rhythms waiting, 23 had another one far out. All 23 had `uu` sideways.
5. **Climb and round.** Small changes freed the two, and were then rounded to short numbers that keep all three.
6. **Fence.** Totum showed the rhythms exactly.

Steps 1 to 5 used floats and only propose. Their programs are not in this repository, since they need numpy.

## How it fooled us

- **Chance hides what is rare.** 22,000 random forces agreed with a false guess. Solving for the odd case found what breaks it
  within minutes.
- **Rounding looks like a rhythm.** When every path around a centre repeats, errors make one of them look alone. One of the 58 was of that kind: it ran
  the same backwards in time.
- **A round number was chance.** The outer rhythm of `one_twist` crosses at 2.237 from the centre, as the root of 5 does. With more digits it is
  2.2370 against 2.2361.
- **Memory is no source.** The numbers of the force with four rhythms were wrong as the AI first recalled them. They now come from the paper.
- **Our own tool ran away.** Where no fence closes, the first version went on with ever longer numbers. It now refuses, and a test
  holds it to that.
- **So did our judge.** `crossing` once took edges with a fifth mark, which leave gaps in the fence. An agent that was asked to find faults
  built such a fence, and it showed a rhythm where there is none. No result here had used one, and such edges are now refused.
- **We loosened a bound.** When a theorem about `three_beats` failed, the AI raised the number of steps in time, which was the cause: with
  400 the error was 8%, and with 1,600 it is 0.09%. In the same change it also allowed ten times the error, and started further from the
  circle. Neither was needed. A review caught it, and both are back as they were.

## What was known

- The question is old, and its tools are too. [Bautin](https://doi.org/10.4249/scholarpedia.9648) found in 1952 that at most three rhythms
  can be freed from one steady pair. We took his formulas in the form of [Zoladek 1994](https://doi.org/10.1088/0951-7715/7/1/013).
- [Shi](https://doi.org/10.1360/ya1980-23-2-153) found four in 1980, and Chen and Wang did at about the same time. The force with four in the example has the numbers of [Leonov and
  Kuznetsov 2013](https://doi.org/10.1142/S0218127413300024). Another program of ours found the same four, with floats. Fences in the example show
  three of them exactly. The fourth fits so tightly against a line that paths cross only one way that we found no fence around it, so it rests on the paper.
- A rule with a straight path has [at most one rhythm](https://doi.org/10.4249/scholarpedia.9648). So sideways pushes of `w`, `uw`, and nothing else
  give at most one, and so does `uw` along the line, or `ww` sideways, as the only twist.
- Rhythms that are circles or ellipses were known in 1958, as [Coppel's survey](https://doi.org/10.1016/0022-0396(66)90070-2) tells, and weighing a
  rule to show that it has no rhythm is Dulac's idea.
- Forces that depend on speed and can be solved were collected by
  [Calogero](https://www.atlantis-press.com/article/844.pdf), and swarms of particles that [drive themselves](https://doi.org/10.1002/cplx.10090) are
  studied too.

We did not find these rules read as forces between two bodies, nor a count of rhythms for each push that tells left from right. That means
about ten searches with one web search engine on 2026-12-11. A library may well have both, in other words. What comes
nearest are studies of [small changes to rules with a mirror](https://doi.org/10.1134/s0012266111080015). They allow all changes at once, and some have
[four rhythms](https://doi.org/10.1016/j.jde.2012.02.005).

## What to do next

- Have someone who works on Hilbert's problem read the [proofs](proofs.md), and say whether the count for each twist is known.
- Try `1` and `u` sideways for a third rhythm, and `uu` for a fourth around a second centre.
- Go to three bodies, where nothing turns into a rule of two numbers.
