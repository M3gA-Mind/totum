# 146. Fields inside a definition

- **Status:** Accepted
- **Date:** 2026-12-27

## Context

A field ([ADR 112](0112-fields-in-motions.md)) says "for every function of this kind": the energy is kept in every
potential V. A motion that defines numbers ([ADR 119](0119-numbers-a-motion-defines.md)) could not hold one, so a goal
could not say "the push F gathered over one turn of an orbit, for every small F", "the time a ball takes to land on any
ground G", or "the mean of any rotation-invariant D over one Kepler period". ADR 119 left it as Decision 6, and ADRs
126 and 138 as not done. The design note and its review (`design-W4-D-fields-inside-a-definition.md`,
`W4-D-design-review.md`) are the source of this record.

## Decision

A field of the statement may be in a definition's rates, `until` and start:

```python
x, u, m, s, x1, u1, q = (unknown(n) for n in ("x", "u", "m", "s", "x1", "u1", "q"))
F = field("F", "1", of=[q], order=2)
turn = follow(
    "turn",
    [(x, u), (u, -x), (m, F(x)), (s, 1)],
    of=[x1, u1],
    start=[(x, x1), (u, u1), (m, 0), (s, 0)],
    clock=s,
    at_time=2 * pi_angle,
)
```

With the premise `F(q)^2 <= eps^2` at every point, a stated goal prints:

```text
field F of (q) through order 2, defined at every point
motion turn of (x1, u1): x changes at the rate u, u changes at the rate -x, m changes at the rate F(x), s changes at the rate 1 (its clock); at first: x - x1 == 0 and u - u1 == 0 and m == 0 and s == 0; it ends at the moment s is 2 * pi
turn.x, turn.u, turn.m, turn.s of (x1, u1) are x, u, m, s at that moment; each has a value only where 2 * pi is above 0, and the motion goes on until that moment
at every point q: eps**2 - F(q)**2 >= 0
...
from the start on: 4 * eps**2 * pi**2 - turn.m(a, b)**2 >= 0
```

No line is new. The field line prints before the definitions, and in a claim about numbers it now says "defined at
every point" whenever a definition holds the field: the definition's motion reads F at every point it passes, so F is
a function there, not free numbers at points. A claim about numbers with no such definition prints as before.

**What the second checker asks** (`follows._fields_held`, `statement_reader._read_chosen_fields`,
`motion_questions._ask_motion_question`):

1. **Where.** A derivative of a field (`jet`) may be in a definition's base rates, `until` and start, and so, by the
   chain rule, in the rates of its derivatives in an argument. Not in the time of `at_time` (the words of the time's
   kinds, as before).
2. **Order, by a direct rule.** Each such derivative of index i has |i| + 1 <= r, the field's declared order: "in a
   motion that defines numbers, a field needs one order more than its derivatives there: declare it so". It is asked of
   each atom, not by a walk: the walk of the rates and `until` refuses a derivative past r anyway, but nothing walks a
   start without derivatives in an argument, and a field of order 0 in a start was taken without this rule.
3. **Coordinates.** A field's coordinates are no unknown or argument of any definition of the statement, which its
   first line binds beside the field's line: "a field's coordinate is no unknown or argument of a motion that defines
   numbers: name it apart". Nor is a premise at every point at the unknowns of a definition that holds a field.
4. **The key** (`follow_keys._Nested`) names a derivative by its field's name, unit, order, index, the units of its
   coordinates and its arguments' shapes: the four things that `Placed` matches a jet by ([ADR 112](0112-fields-in-motions.md)),
   and the name. So a definition with F of order 2 and one with F of order 3 are two definitions.
5. **Not chosen.** A field that `same_for_all` chooses is in no definition: "a field that same_for_all chooses is in no
   motion that defines numbers, so far: a choice could leave its numbers with no value". With F chosen and `until =
   F(x) + s - 1 >= 0`, F = 1 makes the motion start on its level, so it has no value anywhere, and every motion of a
   `goes` whose rates hold it is none: the goal would say nothing. And the definition's block would print before the
   "there is a field" line that binds F.
6. **No question holds one:** "in a question, a number of a motion that holds a field has no side no yet: the answer no
   needs its ends, which a lasts_for cannot give".

The prover's `follow` takes a field in the rates, `until` and start, writes the next derivatives that the checker's
walk and the derivatives in `along` ask for, and works out the rates of those derivatives by the chain rule through the
field. Every refusal is the checker's, in its words: the prover asks each definition as the checker does when it is
built, and a chosen field inside a definition when `same_for_all` is said (`_ask_no_chosen_field_inside`). What
the checker asks of a whole statement (a coordinate that is another definition's unknown, a premise at a
definition's unknowns) the prover meets when it writes the file. `ends` of such a definition is refused in words of
its own: "a definition that holds a field has no `ends` yet: its `goes` would be a lasts_for with a field, which
takes none".

## Why it cannot let a false claim be checked

**For each field, an ordinary definition.** A statement with a field is about every function of the declaration that
meets its premises (ADR 112, 113). Fix one, F, of order r: continuous partials through order r at every point. A
derivative of index i, at arguments that are smooth formulas of the state and the arguments, is C^(r - |i|) wherever
those have a value; by rule 2 that is C^1. So the rates, `until` and start are C^1 where their other atoms have a
value, which is all ADR 119's argument asks: the motion from a start is the only one, the end moment is C^1 by the
implicit function theorem, the flow is C^1 in its start and arguments (Hartman, *Ordinary Differential Equations*,
V.3.1). So N_F has a value exactly on an open set D_F and is C^1 there, for that F. The derivatives in an argument hold
derivatives of F of order at most r, continuous, and are the derivatives of the flow. Nothing here used a premise or a
bound on F: the theorems are local. D_F depends on F, and nothing assumes otherwise: a value is always shown at one
argument, for the F at hand.

**No fact ties a value of F to a number of the definition.** This is the invariant that kept the rest sound as first
built. Then, in a claim about numbers, a derivative of a field could stand for any formula when the claim was used
elsewhere (`Placed`, `placed._ask_same_jet`), as its proof holds for every value of each. That is sound beside N_F only
if no fact of a proof ties a jet of F to N_F. None does. An open claim can, so a field that a definition holds now
stands only for itself where its statement is used (see "Found later"):

- `ends` cannot be given for a definition with a field: its `goes` is a `lasts_for`, which takes no field.
- `at_end`, `jet` and a cited `given` carry what they cite through `_carried`, which makes again only the kinds of
  `_OWN`. A claim at the end, a jet fact of an unknown whose rate holds F, and a cited `given` with a derivative of F
  are refused: "it speaks of an atom of a kind that the motion does not take". So the design's "a cited given is shown
  here" is refused, so far. A later stage that carries derivatives of fields may do so in `_ask_given` alone, which only
  adds what this proof must show, and never in what `at_end` puts in.
- Cited statements take no premise at every point (`follow_steps._cited` refuses `everywhere`), and a statement that
  took one through `use` carries it among its own (ADR 113).

So every fact about N_F holds for the F at hand, and every claim is for every F that meets the premises. The
statement's own premises are used only at points its proofs name (ADR 113), none of them inside a definition.

**The other readers.** A definition is closed, so no substitution enters it: an event that makes x of x + 1 makes
N_F(x) of N_F(x + 1) and leaves F inside as it is. ADR 126 rule 2 refuses a definition at a chosen number in a
hypothesis, and rule 5 above a chosen field inside one. The example of a premise is checked in proofs that read no
definition. A question (rule 6) could take one in a way, but its side no would need the `ends`, so it could be
answered yes and never no, which ADR 137 decided against. Methods refuse these numbers in what they work out.

**Work** ([ADR 129](0129-bounded-work-for-every-check.md)). Rule 2 and 3 are one pass over the derivatives a
definition holds, spent per atom; each next derivative is found by ADR 138's index. A statement with no field in a
definition spends exactly what it spent before.

## Found later: an open claim ties F to the definition

The argument above is about facts of proofs. An open claim (`stated`) is no proof, and it may tie a jet of F to N_F
and be true. Take `same` of (x1): m changes at the rate F(x1), s at the rate 1 (its clock), both start at 0, and it
ends at s = 1. Then `same.m(a)` is F(a) for every F, so the open claims `same.m(a) - F(a) >= 0` and
`F(a) - same.m(a) >= 0` are true. Used once with F(a) put in as F(a) + 1, and once as it is, they added up to
`-1 >= 0`, "if what is open holds". The second checker took it. So did the same with F in the start, and with a
definition that holds `same.m` (ADR 145).

**Decision.** Where a statement is used, a derivative of a field that a definition of it holds stands only for the
same derivative, at the arguments put in, as in a motion and as a field of a bound already does (ADR 147). The words
are those of a motion, "a field in a motion may stand only for the same field" and "a field in a motion is put in at
other arguments": the definition is printed as a motion, which reads F at every point it passes.

- **Per atom.** When a statement's definitions are checked, it keeps the names of the fields they hold (`held`, the
  union of each definition's `fields`). `Placed` reads that set, and asks each jet there by its name. A field reached
  through another field's argument, as G in F(G(x1)), is held too, as the walk of the rates goes into a jet's
  arguments.
- **Only in a rule about numbers.** In a rule about a motion every jet stands only for itself already, so a cited
  motion spends what it spent before.
- **Wherever the definitions are.** It reads the set of the statement and of each statement inside it
  (`statements._inside`): inside `same_for_all`, each claim under one choice (ADR 140), and what a question asks (ADR
  132). No proof may use such a statement at one moment today, but a rule that places one later cannot miss them.
- **Why it is enough.** The statement's claims hold for every F of the declaration. With each jet of a held F put in
  as the same jet at the arguments put in, and each number of the definition as the same number there, the claims
  read here are the claims there for the same F: true wherever those are.
- **Work** (ADR 129). The set is made as the definitions are read, from the derivatives that `_fields_held` has
  already paid for. Where a field is held, `Placed` pays a term for each statement inside and each name, before it
  gathers them. Where none is, it pays nothing: a statement with no field in a definition, with statements inside it
  (a question's `asked`) or not, spends exactly what it spent before.
- **The prover** never writes such a use: it finds no example for an open claim about numbers with a field at an
  unknown ("cannot substitute into field applications"), and no proof of a claim about N_F, which needs `ends`. When it
  learns to, its `_Writer.into` must give each argument of a held field's jet, as it does in a motion: the checker
  puts each argument in to compare the jets.
- **Conservative.** A statement whose definitions hold F, with a claim that names no number of them, could soundly
  have F(a) put in as 3. That is refused too. The prover writes only the definitions that a claim reaches, so it never
  writes such a statement.
- Tests: the forged files in `tests/test_fields_inside_a_definition.py`.

## What was decided against

- **A chosen field inside a definition** (rule 5). Nothing needs it: a row that chooses an object chooses it as a field
  of `goes`.
- **Reading the definition with the field's premises.** Its meaning is for every F of the declaration; a premise only
  narrows which F a claim is about.
- **A walk over every start**, in place of rule 2: it would add work to every definition, and the direct rule is enough
  for C^1.
- **Teaching `_carried` derivatives of fields**, so that a cited `given` with F could be shown here: it would also let
  `at_end` put in claims that tie a jet to N_F, which `Placed` may then read as any number.

## What is not done

- `ends`, and so every proof of a claim about the value of such a number: it waits for a `lasts_for` with fields and
  premises, and then for cited premises taken word for word (ADR 113's reader rule).
- A field in the time of `at_time`; a chosen field inside a definition; a question with such a definition.

## Consequences

- `Definition` has `fields`, the names of the fields it holds. Every file taken before reads, prints and spends as
  before (the same 28 programs as ADR 145, byte for byte).
- `tests/test_fields_inside_a_definition.py` holds the programs and every refusal.
