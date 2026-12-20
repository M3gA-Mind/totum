# 27. Take cases at an `if`

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

[ADR 18](0018-prove-every-case-in-python.md) made a comparison of unknowns ask for a proof, and made what is not
settled an error. So this failed at the `if`, as `x > 0` is true in some cases only:

```python
@theorem
def it():
    x = unknown("x")
    if x > 0:
        return show(abs(x) == x)
    return show(abs(x) == -x)
```

Each side is easy to show where it applies. Much of physics is written this way: a rope that pulls only when it is
stretched, a body that starts upwards or downwards, the larger of two numbers. The only way to say it was two
theorems, each with a `given`, and then nothing checked that the two were every case.

## Decision

- **A comparison that is not settled splits the claim,** in a theorem or an `assert`. The claim is run again from
  its start, once for each *path*. A run is told which side to take of each comparison that it asks, and takes
  the first side of those past the end of that list. The next run takes the other side of the last comparison
  that still has one. This is how tools such as [CrossHair](https://github.com/pschanely/CrossHair) follow
  Python, and what `split` does in Lean.
- **The side taken is given until the run ends.** So each thing that a path shows has the sides of the path in what
  it was given, and is true by itself. Nothing new has to be trusted for those.
- **An unknown made in the claim is the same one in every run,** by the order in which they are made. So runs ask
  about the same numbers.
- **The walk is not trusted to leave no path out.** A second function goes through the finished paths: all ask the
  same first, some take each side, and what is left of each side is such a tree again.
- **One claim that every path shows is kept without the sides.** This is a rule of its own, "cases", and
  `certificates/` has its part: one claim, two proofs, and the two sides of one comparison, which it works out
  itself. A side may be taken only once all in it has a value. It takes any two statements, so two `with given(...):`
  blocks join in the same way, and it does not rest on the walk.
- **The evidence lists the paths.** They are how the claim was shown, and nothing that it rests on. A path on which
  nothing was shown is marked, as an `if` with `return True` under it assumes as much as a `given` does.
- **What cannot be run again is refused:** more than 32 paths, printing, setting a name outside the claim, asking
  something else in a later run, and an `if` in a helper or in a generator that a rule goes through. A refusal
  stays, even if the claim catches the error.
- **A side that has a value only inside a block ends with the block.** `F / m > 1`, written where `m > 0` is given,
  is kept as `F > m`. Outside the block that is wrong for `m` below zero.
- **For a motion, a side is what `given` is.** It is not used for what moves, as it is true at the start only.

## Consequences

- No new word. The words of Python that ask whether something is true now work on unknowns.
- [The spec](../specs/cases.md) is a page of its own. `every-case.md` is near its 500 lines, and other work adds to it.
- A claim with five choices is run 32 times. One `if` took 6 ms, where the same claim without it took 0.6 ms. 32
  paths took 0.17 s, and 0.72 s when all of them showed one claim, which was then joined 31 times. A path costs what
  its search costs: Schur's inequality for three numbers above zero took 9 s to show directly, and 57 s by the six
  orders of the three.
- **More is trusted.** That `opposite` gives the other side exactly, and that a claim does the same each time it is
  run. Python cannot tell us that. A claim that changes a list outside it, and reads it later, can take another
  way on a later run. What each path showed is still true. That every case is on a path that holds is then not.
- The second checker sees each claim that was joined by cases. It does not see the paths of a theorem that shows
  another claim on each, as such a theorem is true or false, and no claim about numbers.
- **We tried to fool it** with 860 random theorems with one to three `if`s in them, on comparisons, `and`, `or`,
  divisions inside a `given`, and choices such as `x if x > y else 0 * x`. It took 408 of them, and joined a claim
  by cases in 256. Each was then run as plain Python on 121 pairs of fractions, and each statement that it kept was
  tried on the same pairs: 49,368 runs, and none was false. 34 were given up after 20 s, as the search is slow
  where a division is given. The same test found three mistakes that we put in on purpose. A walk that takes
  only the first path, with the second look turned off, took 14 false theorems of 123. Taking `x < 0` for the
  other side of `x > 0` took 1 of 97. Keeping a side after the block that gave it a value took 21 of 31.
  This does not try out motions, or theorems that change something outside them.

## Built both ways

We built splitting alone, and splitting with the rule "cases", and ran the same seven programs on both.

| | Splitting alone | With the rule "cases" |
| --- | --- | --- |
| a theorem with an `if`, each side with its own claim | shown | shown |
| one claim on every path, and nothing built on it | shown | shown |
| a later theorem that builds on such a claim | refused, 5 of 5 | shown, 5 of 5 |
| time for six of the programs | 0.2 s to 0.4 s each | the same, within 0.1 s |
| time for Schur's inequality by six orders | 57.0 s | 59.3 s |
| lines in `certificates/` | 0 | 33 of 920 |

Splitting alone refused with `theorem 'schur' does not fit here: cannot show 'p - q >= 0' here, and it was given`.
Every statement that it kept had a side in what it was given, so none could be used where the side is not known.

The rule did not help the search itself. In 32 random claims about sizes that are true, such as
`y**2 + y * abs(y) >= 0`, the search showed the same ones with four paths as without an `if`. So the rule is for
claims whose sides need different steps, and for building on them.

## What we decided against

- **Refusing a side about something that moves.** It would rule out "if it starts upwards, it stays upwards", which
  is the most common use. `given` already has a rule for this, and a side now follows it.
- **Refusing a side that has a value only inside a block, where it is asked.** Most theorems return from inside
  the block, and then the side never outlives it.
- **Counting an empty path as an assumption.** A path that returns the `True` of plain arithmetic shows nothing
  either, and assumes nothing. Nobody can tell the two apart, so the path is marked and the reader decides.
- **A copy of the process for each path,** with `os.fork`. It would undo every change. It is not there in a browser
  or on Windows.
- **Reading the code of the claim, and working out what each path needs** without running it. That is a second
  reading of Python, beside the one that runs. Running the claim again keeps one.
- **Finding the `while` loops.** The number of paths says the same, and also stops a `for` with too many choices.
- **Joining claims that differ on each path into one "either this or that".** The prover has no such claim.
