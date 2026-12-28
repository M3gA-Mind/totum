# 152. Examples that name a field's value, and stated claims that no case can check

- **Status:** Accepted
- **Date:** 2026-12-27

## Context

The prover asks two things that the second checker does not read. A motion needs a start that meets all that is given
(`_ask_for_a_start`), so that a theorem is not about no motion. And an unproved theorem about unknowns needs a
checked instance: an exact example at which its goal is tried. Both are guards of the prover alone. The written file
has no example of a start, and no mark of an instance; the checker reads neither, and trusts neither.

Three of them refused goals that can be said:

1. A start that ties an unknown to a field's value, as `a - F(b) == 0`, has a case only if the example names F(b).
   `given` reads such an example (`fields=True`), but the start check of `goes` did not: "an example cannot name
   F(b), as it is worked out from other numbers".
2. A stated `show` could not speak of a field's jet in its claim ("a claim about partial derivatives must be proved
   with show(...)"), and a theorem's example could not name one ("use show(...) for comparisons of partial
   derivatives"). The second checker reads such an open statement: rule "numbers", the jet in `always`.
3. A stated `show` whose goal speaks of a number that a motion defines needs a theorem of `meets` to hold at an
   example (ADR 126). For a definition that holds a field, or another definition's numbers, `ends` is refused (ADR 145,
   146), so no such theorem can be shown, and the theorem had no checked instance. Nor can one be checked of a claim
   that also holds a field's derivative. A bound on partial derivatives of
   such a number was worse: the example was asked a number for the defined number inside the bound.

## Decision

1. **An example that names a field's value or jet is read so, wherever it names a case** (`_case_for`). Each jet that
   it names is a number of the case, which what is given, or the goal to be checked there, has to speak of. A field
   that a premise at every point, taken for true, gives an example has that example's value at the named point, and
   the example's jets there: otherwise the example is refused in words, "the example gives F(b) jet (1,) the value 1/2,
   but the example of F at every point gives 0 there: give it that value". So the example field and the example
   state together meet all that is taken for true, and the guard says what it said before: there is such a motion.
   `goes` and a theorem's example take derivatives of a field in the example too. The field values are held to the
   premises only once the case meets what is given, so an example of another way through a theorem is passed over.
   A field at another field's value, as F at G(b), is at the case's value of G(b). A theorem's example is held to the
   premises of its statement too, which a `show` inside an `everywhere` block has
   ([ADR 150](0150-premises-around-a-claim-about-numbers.md)): an example that gives F(x) another value than the
   example field of a premise at every point there is refused in the words above.
2. **A stated `show` may hold a field's jets in its claim**, also inside `same_for_all`. It is written as an open
   claim about numbers. What it takes for true may hold a field's value, and not a derivative of one: the second
   checker reads a derivative premise only with a residual, for a shown claim ("a field derivative premise needs a
   residual"), so the prover keeps its refusal there ("partial derivatives must be shown in a claim about numbers").
   A theorem that cites such a claim is refused by the prover, which does not put formulas into a partial derivative.
3. **A stated claim about numbers needs no checked instance where no theorem of `meets` can serve it**, as a stated
   `tells` or `goes` needs none. That is a claim that speaks of a number that a motion defines (also inside a bound on
   partial derivatives) and either
   - of a definition that holds a field or a number of another definition, whose `ends` the second checker refuses
     (ADR 145, 146), so that no `meets` theorem can be shown; or
   - beside a derivative of a field, as the prover puts no numbers into a formula built with a partial derivative
     ("cannot substitute into a partial derivative in this proof").

   A claim of a plain definition still needs its instance, with `meets`, as before. So does a stated claim under
   premises at every point, and every claim that is shown. With an example, it is checked there as ADR 126 says. A
   bound is taken apart into its partials first, so that the defined numbers inside one are seen.

An example that names no field reads as before. What is given that speaks of a field, at an example that names none,
is no case; it was a crash ("KeyError").

## What it costs

The checked instance catches a false goal at an example: a stated claim that the clock of a one-second flight reads 2
at its end is refused for having none. For the claims of Decision 3 that catch is gone: such a claim, if false, is
stated and printed, and stays open. What is given is still met, as `given` refuses a block in which no case is found,
field values too. A claim that is shown still needs `meets`, and the second checker trusts no instance at all. The
broader form, no instance for every stated claim of a defined number, was turned down: for a plain definition a
`meets` theorem can be shown, and the instance is the only catch of a false goal there. The catch hangs on the claim
as written: padding a claim with a field's derivative beside the number, or a definition with an unused field, also
removes it. Under premises at every point (ADR 150) the instance is asked all the same.


## Why it is sound

The second checker reads nothing of this, and nothing changes in `src/totum/certificates/`. An open statement is
reported as open, and everything that rests on it as resting on it. A file that the prover writes is checked as
written, so a form that the checker refuses is not written ("the proof of ...: ..."). The guards are kept as guards:
the start check of an example that names a field is stricter than that of `given`, as it holds the field to its
premise's example.

## What is not done

- `given` does not hold a named field value to the premise's example, as it did not before: a `given` inside an
  `everywhere` block with such an example says nothing of a field that meets both. Changing it would refuse programs
  that are accepted now.
- A field's derivative in the start of `goes` is refused by the prover. The second checker reads an open `goes` with
  one there, so it could be lifted for a stated `goes`; no proof of such a `goes` is written.
- A stated claim that takes a field's derivative for true: the second checker refuses it, as said above.
- The words of `lasts`, `joined`, `eventually` and the rest read an example that names a field's value, but not one
  that names a derivative of a field.
- A start of a definition with a root, as `sqrt(1 - k1**2 - k2**2)`, is built where `where` holds only when the start
  is a function of no arguments (ADR 126): `start=lambda: [...]`. A list is built before `follow` sees `where`.
