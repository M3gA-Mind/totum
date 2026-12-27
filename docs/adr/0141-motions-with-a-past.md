# 141. Motions with a past

- **Status:** Accepted
- **Date:** 2026-12-27

## Context

`goes` ([ADR 111](0111-what-a-motion-does-for-the-rest-of-its-life.md)) speaks of each motion from a start, for the
rest of its life. Many texts speak of a motion by its past instead. In scattering, a body comes in from infinity with
given incoming data, and the question is what it does next. "Take a motion whose visitor came from far away on a
parabola, with the pair's energy tending to e as t goes to minus infinity." Today no word says that. `assuming` holds
only what comes after the start.

This change builds the part that lets such a claim be stated: the words, the reading, and every reader that compares
them. The rule that would carry a fact from the past to the start (`through`), and the side no of a question about
such motions, are left for later (What is not done). The text that asked for this piece, whether two passages of a far
body with the same incoming parabolic data leave a close pair with the same outgoing data, could use neither yet: the
only claims about the start that the past's parts could carry there are outer bounds of the set of states with that
past, and that set holds states that leave with other outgoing data.

## Decision

**`goes(rates, start, ways, before=[...], assuming=[...], ...)`.** `before` holds what `assuming` holds: a `says`, or
an `ending` with `some` numbers and no name. Each part speaks of the motion **run back**: the motion of the same
unknowns from the same start, with each rate times minus one, cut where a claim of `throughout` first fails. Its later
moments are the moments before the start.

- **A limit at minus infinity is not a new object.** "g tends to L as t goes to minus infinity" is a limit of the
  motion run back, as its time grows. totum says that already:

  ```python
  back_for_ever = says(once=[-c - N > 0], for_each=[N], sure=True)
  tends_to = says(once=[near], always=[near], for_each=[N])
  ```

  Here c is a clock of rate 1, and `near = (g - L)**2 * (1 + N**2) <= 1`. With N over every real number, the second
  part is "for each eps in (0, 1], from some moment back, |g - L| <= eps". The first part is "the motion goes on for
  ever back" (`sure`, [ADR 133](0133-a-moment-that-is-assumed-to-come.md)). Beside it, "unless the motion ends
  first" says nothing, so the two together are exactly the limit.
- **The system need not run the same both ways.** The rates are negated as written. That is exact for any rates,
  friction too, and needs no map that turns the motion round.
- **The words.** A motion with no past prints as before. With one, the line before the assumptions becomes:

  ```text
  for each motion through such a start which, before the start, was as follows, said of the motion from that start with each rate times minus one, so that a later moment of that motion is a moment before the start:
  before: ...
  and which, from the start on, goes as follows:
  assumed: ...
  each such motion goes one of these ways, which is then true of it:
  ```

  "and which, from the start on, goes as follows:" and its lines are printed only if there are assumptions. The start
  prints "at the start:" in place of "at first:", as the motion does not begin there. Every word of these lines is
  one that no name may be already (`lets._LINE_WORDS`), so no program that names a formula today is refused. A
  wording with words such as "back", "sign" or "future" would have had to reserve them.
- **The file.** `"before": [...]`, in the form of `"assuming"`, only in a `goes` (and in what a question asks). It is
  absent when it says nothing: `[]` is refused, so a statement has one form. An older checker refuses the field. It
  is read by `_read_assumed`, so each part has no `by`, no `first`, no moments one after another and no `so`. Its
  moments are counted for the cap of ADR 130 before they are read, as every other part's are.
- **Numbers.** For the rules about numbers, the past counts as more assumptions. A `some` number of the past is its
  own: it is no `some` of another part, no `for_each` of one, and no number of a way. A `for_each` may be named again
  in a part of the past and in one from the start on, as each part binds its own. A way's `some` formula is made of
  what is fixed and of the `some` numbers of the assumptions, and of no number of the past.
- **Not with a past, so far:** a premise at every point, derivatives in the start (asked of the statement, so a file
  that writes `tangent` is refused as one that writes `in_start` is), a field in the past, and a number that a motion
  defines in the past. The last is refused where ADR 126 asks it, as `follows._without_held` leaves the past in.
- **In the rates a field, or a number that a motion defines (ADR 137), is taken with a past.** A rate is a function
  of the state, so the rates times minus one have a value wherever the rates have one, and no proof reads the past.
- **Refusals name the part.** The checker reads a part of the past with `_read_assumed`, and its refusals there say
  "what was before the start has ...", as the prover's do. Those of an assumption are as before.

## What reads it

No proof reads it. A way is shown by `answers` of every motion from the start, whatever its past: `_Method._say` is
given `s.assumed` only, so an `assumed` link cannot reach a part of the past. A split's sides, and a question's side
yes, must say the same of the past. Each reader below was found by a grep for every reader of `assumed`, of
`assuming` and of `goes`, and each has a test of a written file, changed by hand, in `tests/test_goes_with_a_past.py`:

| Reader | What it does with the past |
| --- | --- |
| `rules_goes._side` (both splits) | the side's past equals this one, as a Counter of ending keys of its own |
| `rules_goes._sides` | a split's fresh number is no number of the past |
| `rules_goes._check_goes` | a way's `known` keeps out the past's numbers |
| `motion_questions._says_what_is_asked` | the side yes's past equals what is asked, as a Counter of its own; `_COMPARED` lists `past` |
| `motion_questions._check_whether_it_goes` | the side no of a question with a past is refused |
| `motion_questions._check_shown` | F, the motion from the point, has no past |
| `same_for_all._ask_moves` | a claim of the past that names a chosen number names what moves too |
| `same_for_all._choosing_a_moment` | no chosen number in a `sure` moment of the past |
| `same_for_all._ask_hypotheses_keep_a_value` (rule 2) | no atom of the past that may have no value is made of a chosen number |
| `words._said` | the past is in what the words name: whole numbers are fixed, the fixed are said to never change |
| `words._bound` | the numbers of the past are bound after the lines of the names (ADR 124) |
| `statement_reader._moments_written` | counts the past's moments |
| `endings._ask_how_it_goes` | the rules about numbers, above |

The prover reads it in the same places: `motions/goes.py`, the `Shown` of `prover/motion.py`, the writer
(`witness/paths.py`, `witness/book.py`) and the twins of `same_for_all` in `language/theorems.py`.

**Two lists, never one.** A part of the past and a part from the start on with the same text have the same key. So
every compare keeps the two apart. Else a side could move a part from one list to the other and pass: it would speak
of motions whose future does what the past did here. The tests move a part each way, in each split and in a side yes,
and add one more part to the past of a side.

**Word for word.** A side that says less of the past than this one, or nothing, would be sound: it speaks of more
motions. It is still refused, as each list of assumptions is matched exactly (ADR 111, ADR 133 for `sure`). Loosen
it only with every reader in the table.

## Why it cannot let a false claim be checked

Let G be a `goes` with past B and assumptions A. G says: for every value of what is fixed that meets what is given,
every state s that meets the start, every motion y of the rates times minus one from s, and every motion x of the
rates from s, each cut where a claim of `throughout` first fails: if y meets B and x meets A, then some way is true of
x.

- **That is "every motion through s".** A solution z on an interval round 0 gives the pair (z(-t), z(t)). A pair joins
  into a solution, as the derivative of each half at 0 is the rate at s. So no uniqueness is needed.
- **A way by `answers`** is shown of every motion x from s that meets A, by ADR 111's argument, with no fact from y.
  So it is true of each pair.
- **A split.** Each side has the same past, word for word, by a list of its own, and the same assumptions. Where the
  side's claim, or its other side, holds, the side says the ways of every such pair. The excluded middle of ADR 111
  is about the future alone, and the past is unchanged.
- **A side yes** says all that is asked, the past included, so G is that side.
- **What can go wrong is only that a claim says nothing.** A past that no motion has leaves no pair, and G is true
  and empty. The words print each part. Inside `same_for_all`, the three rules of the table refuse for the past what
  they refuse for `assuming`, and ADR 110's known limits stay, as for any formula. A writer can make a claim empty,
  with the forward clock's sign, a `throughout` that the past breaks at once, or data that no motion has (goes.md has
  the questions to ask).

`through`, below, would be unsound on a statement with no past, as such a statement also speaks of starts from which
no motion runs back, where the past says nothing. It is not built: a `by` of `through` is refused as any unknown `by`
is.

## What is not done

- **`through(past, future)`.** It would cite an earlier `goes` of the negated rates that assumes the past and
  carries claims V to the start, and a `goes` from the start with V. That is sound only for a statement with a past
  (above). But nothing can use it yet: V can hold only claims that the past's plain `always` parts give at the start,
  and no rule takes a limit at minus infinity to the start (ADR 111, "a rule that uses the whole life"). It is for the
  piece that brings such a rule.
- **The side no of a question about motions with a past.** It would need a motion of the negated rates from the
  point that meets the past, shown to go on long enough, beside F and H. It is refused: "a question about motions with
  a past has no answer no, so far". So such a question is posable, and its side yes is accepted when its way is
  shown without the past, as `tests/test_goes_with_a_past.py` shows; a yes that needs the past waits for a rule that
  reads it.
- A split by the whole past of a claim. A deadline for a `sure` part of the past. A past in `tells`.
- A premise, derivatives in the start, and a field or a number that a motion defines in the past.
- An event (ADR 143). The event is the first moment after the start at which its level is reached, and a past would
  need each of its steps undone. With the two on one branch, both checkers refuse `before=` with `events=`: "a motion
  with a past has no event, so far".
- A number shared by the past and the future, as in "the outgoing energy is the incoming one, L". With L a fixed
  number this is already sayable.
- Objects at infinity: the phase of a passage, the map from incoming data to outgoing data, McGehee's boundary.

## Decided against

- **A map that turns the motion round** (a reversible system, (q, p) -> (q, -p)). It needs a proof of the identity,
  works only for such systems, and puts the map in every claim of the past.
- **A limit at minus infinity as a new kind of claim.** It would add a reader for every form, and the parts above say
  it exactly.
- **One Counter of both lists.** See "Two lists, never one".
- **Header words that a name may be today**, such as "back", "sign", "here" or "future". Reserving them would refuse
  programs that name a formula so.
- **A lint for the forward clock's sign** (`once=[c - N > 0]` with c of rate 1, in the past). It would catch one
  spelling of a mistake that has many (`c > N`, a clock of rate 2, a clock named in a sum), and none of them is unsound:
  each leaves a claim that says nothing, which the words print. goes.md asks the writer instead.

## Consequences

- The file field `before`, the Statement field `past`, and `goes(..., before=...)` in the prover.
- `docs/specs/goes.md` has a section, with the program above and its words. Its limits, the vocabulary, the
  certificate rules and the limits of proofs say what is not done.
- One refusal message changed: the motion from the point of a question's side no now "assumes nothing, of its past or
  from the start on, takes no premise or derivatives in the start, and is not of fractions alone". Its words, and
  every statement's words, are as before.
- The question of two passages of a far body with the same incoming parabolic data is posable as an open question.
