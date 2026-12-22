# 118. Either side of a question

- **Status:** Accepted
- **Date:** 2026-12-22

## Context

A statement says one thing, and a proof shows it. A problem that is posed as a question ("is this so for every x?
prove it, or give one for which it is not") has two answers, and when it is posed nobody knows which is true. A
question could be posed only as one of its sides: `stated` and `show` pin the claim, and `refutes` of that theorem
is the other side. The two print other words:

```text
given: x - 1 >= 0
so: -3 * x + x**3 + 1 >= 0

at the point x = 1
the point meets: x - 1 >= 0
-3 * x + x**3 + 1 >= 0 fails
```

A site that compares the text of a statement with the one it pinned, letter by letter ([ADR 71](0071-one-statement-prints-one-text.md)),
takes an answer of one side only, so the side had to be chosen before anyone knew it.

## Decision

**A word `whether(claim, yes=..., no=..., using=...)`, and a rule `whether`.** Inside `given`, it asks whether the
claim holds in every case that meets what is given, and every declared bound, and answers it: `yes=True` shows the
claim as `show` does; `no=[(x, 1)]` gives an exact point at which it fails, and `no=True` searches for one. Inside
`stated`, `whether(claim)` poses the question and takes no side.

**The words are those of the question, the same for either side and for the open question. The side is one more
line, the last.**

```text
given: x - 1 >= 0
the question, whether in every case: -3 * x + x**3 + 1 >= 0
answer: no, as it fails at the point x = 1, which meets all that is given
```

**The checker forms the other side, and checks no proof of its own.** A question names one earlier statement, its
side, which its own rule has checked: for yes, a `numbers` or `cases` statement with the same given and claim, whose
bounds are among those that the question prints; for no, a `there_is` whose claim is the other side of the question's
claim (`_other_side`, which turns `a >= 0` into `-a > 0` and `==` into `!=`), or a `refutes` of the claim itself. The
two statements share their atoms up to the question's last, so they speak of the same numbers. The side is read as a
premise, so the question rests on what it rests on. No reader of the second checker takes a question as a fact:
`use`, links, hand-overs, and laws name the rules they read, and a question answered no has its false claim in
`always`. In the prover, `show(using=...)` refuses a question, and so does `joined`, which now builds only on claims about
numbers and on the rules that the second checker takes as links (`lasts`, `happens`, `hits`, `settles`, `settles_at`,
`joined`, `reaches`, `eventually`, `encloses`, `comes_back`, `tells`), and refuses every other rule by name. That
closes older holes that only the prover had: `joined([point], ...)`, with `point` a `there_is` at x = 1, took its
claim as true at every moment and for every x, and a `root_between` gave its root's claim for a free r; `totum`
without `--proofs` said a false theorem was shown. The second checker already refused the written files.

**Why at most one side can be shown.** The question asks if every case that meets G and the bounds B meets C.
Both cannot be true. A side yes is a proof that every such case meets C, with a value, under bounds that are in B. A
side no is a rational point, checked exactly, that meets G and each declared bound and makes C false: at a rational
point a polynomial has a value, so the other side of C holds exactly where C fails. For a polynomial claim in plain
and whole unknowns exactly one side is true; with a root, one over a formula, or a log, C may have no value somewhere,
and then neither side may be shown.

**One text is one question.** Two questions must not print the same words, or a pinned text could take the answer of
another question. Every atom prints with a sign, a bracket, or a function that no plain name has, but two: a root of a
box, which prints by its name as a free unknown does, and an unknown named pi, which prints as the angle does. A
question about either is refused, by the prover and by the checker.

**A question is about numbers, with one claim, and no unknown with a bound below or a range.** The words print each
bound as one above (`unknown("b", below=5)` prints `b > 0`), so a question about such an unknown is refused, by the
prover and by the checker, until the words say it right.

## Against ADR 71

ADR 71 asks that one statement print one text, whatever its proof, so that a pinned text takes every proof of it. A
question keeps that: the lines up to `answer:` come from what is asked alone, and are the same for both sides and
for the question that is open (`tests/test_whether.py`). The last line differs, as a yes and a no are two statements,
one of them false. A site pins the question's lines, and takes an answer whose lines up to `answer:` are the pinned
ones. It reads the side from the prefix `answer: yes` or `answer: no` alone, and never pins the whole last line: a side
no names its point, so two refutations of one question print two last lines.

## What was decided against

- **Not printing the side.** A question with no answer says nothing: "C holds or it does not" is true of every C. The
  checker prints what it checked ([ADR 68](0068-the-checker-prints-only-what-it-checked.md)), and what it checked is a
  side. So the side is printed, and in the evidence too ("answer: no, ... fails at x = 1").
- **Printing the side apart from the words**, as a field of `Checked`. Every reader of the words (the evidence, what
  rests on what is open, laws) would then see a question with no answer, and could read it as the claim.
- **The prover writing both sides.** The checker would then trust that the two are complementary. It forms the other
  side itself, and only takes a point for the side no.
- **The proofs inside the question.** Naming an earlier statement reuses the rules of `numbers`, `there_is`, and
  `refutes` as they are, and so adds no way to check a proof.

## Consequences

- Nothing that printed before prints otherwise. The words of a stated piece now also come from `whether`; the
  message for what may be stated says so.
- Not done: questions about motions. "Does every motion of x' = -x^3 from x0^2 <= 1 keep x^2 <= 1?" has a side yes,
  a `lasts` with the same rates, start and claim, which could be matched in the same way. Its side no is a start that
  exists, with a moment of its motion at which the claim fails. `encloses` from an exact start shows that for a
  question with no free parameter; with a parameter it needs a start that exists for each value, which is what F1,
  numbers the same for all, would say. Also not done: several claims; a side no that is not one point; using a
  question as a fact.

## With the other features

On the integration branch: `same_for_all` is not said of a question, by the prover or the second checker, as a
question prints the same words whichever side is shown. A question takes no field. `joined` asks the rules that say
why they are no link (`goes`, `lasts_for`, a joined with `first`) before its list of links, so their own words are
kept. It refuses `same_for_all` before all of these, with its own words.
