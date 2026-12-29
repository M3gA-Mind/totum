# 136. Names inside a definition

- **Status:** Accepted
- **Date:** 2026-12-26

## Context

A name (`let`, [ADR 124](0124-names-in-the-printed-words.md)) is printed in a line `A stands for ...` before all
other lines, and so it may reach no unknown that a part of the words binds after that line. The unknowns and
arguments of a motion that defines numbers ([ADR 119](0119-numbers-a-motion-defines.md)) are such unknowns: the
motion's first line binds them. So every name of a part of a definition was refused, and its block printed every
formula written out. A goal about three bodies, whose one definition has 16 unknowns, 16 tangents and 36 arguments,
prints a block of 12,858 B, of its 29,181 B, which a consumer that caps a statement at 24 KiB refuses.

## Decision

**A name whose formula is made of one definition's own unknowns and arguments is printed inside that definition's
block.** Its line comes right after the motion's first line, under one line that says where the names stand for their
formulas. The file does not change: the name is one more entry of the statement's one `let` list, and the checker
works out where it goes from its formula. A name is made as any other, in the code that builds the rates:

```python totum
y, v, s = unknown("y"), unknown("v"), unknown("s")
y1, v1 = unknown("y1"), unknown("v1")
top = follow(
    "top",
    [(y, v), (v, -1 + let("big", (y + v) ** 3 + (y - v) ** 3)), (s, 1)],
    of=[y1, v1],
    start=[(y, y1), (v, v1), (s, 0)],
    clock=s,
    until=-v >= 0,
)
p, w = unknown("p"), unknown("w")


@theorem
def a_name_inside_a_definition():
    with stated("the time to the top is not negative"):
        return goes(
            [(p, 0), (w, 0)],
            [w > 0],
            [ending("it is not negative", says(always=[top.end(s)(p, w) >= 0]))],
            example=[p == 1, w == 1],
        )
```

```text
motion top of (y1, v1): y changes at the rate v, v changes at the rate big - 1, s changes at the rate 1 (its clock); at first: y - y1 == 0 and v - v1 == 0 and s == 0; it ends at the first moment at which -v >= 0
each name stands for its formula at each moment of motion top, in each line of that motion
big stands for 6 * y * v**2 + 2 * y**3
top.y, top.v, top.s of (y1, v1) are y, v, s at that moment; each has a value only where -v is below 0 at the start, the motion goes on until that moment, and the rate of -v is above 0 then
p changes at the rate 0
w changes at the rate 0
at first: w > 0
for each motion from such a start, it goes one of these ways, which is then true of it:
the way 'it is not negative' says that all of this is so
from the start on: top.s(p, w) >= 0
```

**Which names (`words._scope`).** Let `free` be what a name's formula names freely (`frees._free`), `own(d)` the
unknowns and arguments of a definition `d`, and `moved(d)` the arguments of `d` with tangents, which are also the only
arguments that a first jet of `d` is in (`follows._check_definitions`). A jet of order 2 or more needs no tangents
([ADR 149](0149-derivatives-of-any-order-of-numbers-a-motion-defines.md)), so `moved(d)` holds each argument of a
count above 0 in such a jet of the statement too. A name is the statement's if `free` meets nothing that the words
bind, as before. It is a name of `d` if `free` meets `own(d)`, lies within it, meets nothing in
`moved(d)`, and meets nothing that another part binds: the parameter of an integral of the claims, for one, which the
reader lets be an argument of `d`, as the fresh rule of a definition looks into a plain integral's value alone. `d` is
a definition of the statement, of the one inside `same_for_all`, or of what a question asks, where the prover writes
the definitions of a question about a motion, with their blocks. Anything else is refused:

- a name of `d` and of what is outside it, as `y**3 + p`, or two definitions, or a name of the statement made from a
  name of `d`: "the name 'A' stands for a formula of y, of motion top, and of p, outside it; name each part where it
  is". No line could be both in `d`'s block and before what binds `p`;
- a name over `moved(d)`: "the name 'E' stands for a formula of lm, in which motion spring is differentiated after the
  name's line; write it out where it is". The line of the tangents and the jet lines move lm "with all else as it
  was", so a reader who took E for a number fixed at its line would read another derivative. It is
  [ADR 125](0125-higher-derivatives-in-the-start.md)'s refusal of a name of the numbers that derivatives in the start
  move, put inside a block;
- a name over what another part binds too, with ADR 124's words, as before.

**Where they print (`printing._Names`).** While a definition's block is printed, the names of `d` are offered, to the
fold and as the name of an atom, besides the statement's names; outside it, never. Under `same_for_all` a block is
printed with no name of the statement around, as before ([ADR 126](0126-numbers-a-motion-defines-in-claims.md)), and
so only with its own. The words that a print keeps of a formula and of an atom are keyed by the names offered there
(`_Names.offers`): one made in the block is never given to a line outside it. A block with no name of its own offers
what every other line does and shares what they keep. Every line of a name, at the top or in a block, is made by one
template (`_Names.lines`), each with the names before it alone, as at the top. A name of the statement that a block's
line uses, which can only be one of constants, prints at the top as any used name does.

**The prover** writes the names that a definition's rates, start and end were built of, as for any formula: a
definition is written while what the statement says is (`_Table.formula`). A name made at module level, in the code
that builds the rates, thus comes into every statement that writes the definition. That differs from ADR 124's rule
that a name of a sum made in another theorem never comes in: a definition is one object of the program, printed
whole in each statement that speaks of it, and its names are part of how it was built. A definition first met in a
proof, and not in what the statement says, prints without them. The prover prints each statement with names before it
writes it, with the checker's words (`Book._printed`), so it refuses what this refuses.

## Names of the rates of the tangents (`names=`)

The rates of the derivatives in `along` are worked out by `follow` (the change of each rate along them), so no
program builds them and no part of them can be named where it is built, and they are most of a large block.
`follow(..., names=[...])` takes formulas named with `let`, each made of the motion's own unknowns, its derivatives
in the arguments, and its arguments: `names=[let("tXa1", tY1 + mua * tQ1), let("e12", 3 * D12**2 * tD12), ...]`.
Each is a name of the motion, written into every statement that writes the motion while what it says is written,
as a name that the rates were built of; the words print it wherever it divides a formula of the block.

- **What `follow` asks, and what it leaves.** `follow` asks only the shape, as there is no statement yet: each item
  is named with `let`, and made of the kinds and the unknowns of which its rates are made, by the same walk. Where
  the words may print a name the checker works out from each statement, and the prover asks it before it writes
  one, in the checker's words (`Book._printed`): a name over the argument of `along` is taken by `follow` and
  refused there. So there is one copy of the rule, the checker's.
- **Not part of the motion.** The names are kept out of what is written of the definition, so out of what makes two
  definitions one (`follows._key`) and out of what `use` and `Placed` compare: across statements, two definitions
  alike but for `names` are one, and each prints its own text with its names. Within one statement two such motions
  are refused, as before, as two motions that define numbers have one name.
- **Of the motion alone.** An item of constants alone, such as `pi**2 + 1`, is refused too: it would be a name of
  each statement that writes the motion, at its top and in its claims, which `names=` is not for.
- **A definition first met in a proof** prints without them, as one whose rates were built with names does.

On the goal above, 20 more names of the rates of the tangents (of the far body, the pulls, the dot products, and
3 D^2 tD for each one over a distance) make the block 40% shorter, 7,769 B, and the goal 24,092 B: 484 B under 24 KiB,
which is a thin margin. Without the names of the second dot product the goal is 23,814 B, as the greedy fold writes
another rate through that name in a longer form; that is a choice of the writer's, not a rule.

## Why the words still say what was checked

By the convention of ADR 124, delete every header and every line of a name, and put each name's formula, in brackets,
wherever it is printed. Each form that a fold prints is its formula exactly, as a polynomial, also in a block: so the
result is the text without names, which is what was checked. A reader who reads a name by scope instead, as a number
fixed where its line is, reads the same claim where nothing binds what it reaches after its line. In a block, what a
name of `d` reaches is bound by the motion's first line, which comes before it, and nothing binds it again after its
line: no other part, and not the line of the tangents or a jet line, as `moved(d)` is left out; `d`'s formulas hold no
integral, sum or jet. So the two readings agree, which is the condition on which ADR 124 lets a name print. Two
readings are worth saying:

- **The first line uses the names of its block above their lines.** ADR 124's rule that the lines of the names come
  first does not hold inside a block: the line that binds what they reach must come first. Nothing binds between that
  line and the names' lines, so the scope reading is the same, and the header, which names the motion and says "in
  each line of that motion", covers that line too.
- **The line of the numbers binds the arguments again**, "top.y, top.v of (y1, v1) are ...". A name of the arguments
  there means the same arguments, bound by the same motion. "At each moment of motion top" is then also for each value
  of its arguments, as the first line's "of (y1, v1)" says. The header does not say so, as every byte of a block
  counts.

ADR 126's "each one over something there of what is not 0" reads through a name of one atom as through any name:
the name is its formula. No line but the line of a name opens with `<word> stands for `, and the two headers open with
`each name`, so ADR 124's argument about lines, and its test, hold unchanged. With two definitions, each block has its
own header, and a line of a name below a header is of that block: a block always goes on with its line of numbers.

## Cost

A statement with no name of a definition spends what it spent before, unit for unit: the scope is worked out only for
a name over what the words bind, which was refused before, and the keys of what a print keeps are the same for a
block with no name of its own. The evidence is of three kinds:

- `tests/test_names_inside_a_definition.py` holds golden words and work, recorded on main before this change, for a
  name of constants in a definition's rate, in a `goes` and under `same_for_all`, and for a question about a motion
  that defines numbers.
- 97 goals about three bodies, of which 36 have names and 11 have definitions, 10 of them both, print byte for byte
  the same statements in the site's check. For three of them, each with both names and a definition, the proof
  files and their work are the same too.
- The 12,828 statements of the library and the examples print the same words, with the same work. That check does
  not reach the new code: none of them has a name or a motion that defines numbers.

The scope of the names costs one look at each atom of the definitions, made once, and one at what each name names
freely: 190 units a name on the spot check above, the same for each name from 32 to 256. Printing is held to the caps
of ADR 124 and the statement's budget (ADR 129), and the lines of each block pass over that block's names alone: 256
names of one motion, each dividing a rate of 513 terms, are refused with the words of the cap on printing names in
0.5 s of CPU.

## Decided against

1. **The header `in motion top, each name below stands for its formula at each moment of the motion`.** Its words are
   reserved already, but its fixed part does not begin with `each name`: it would fail ADR 124's test that no
   template but a name's line and the headers has the word `stands`, which is how the argument about lines is held.
2. **`each name stands for its formula at each moment of motion top, in each line below`.** It keeps that test, but
   "below" leaves out the motion's first line, above the header, which uses the names too. The header chosen is 9 B
   longer for `top`.
3. **Names of a definition among the top lines**, as `in top, big stands for ...`: a line of a name before the line
   that binds what it reaches, which is the hazard that ADR 124 refuses.
4. **A clause `; where big = ...` at the end of the motion's line.** The names would be buried at the end of a line
   of up to 10 KB, and the later lines of the block use them too.
5. **The scope written in the file**, as names on each definition. A written scope needs a check of its own, and a
   computed one cannot be forged; a consumer that reads `statement.lets` would miss names kept elsewhere.
6. **A prefix on each line**, as `in motion top, big stands for ...`: 16 B a name, against one header.
7. **The statement's names offered in a block of `same_for_all`**: more uniform, but the words of a file with a name
   of constants there would change.
8. **Names of a definition from any `let` made in the code before the statement**, as for a name of one atom: a name
   made between two parts would print in one part's block and not in the other's.
9. **Names over the argument with tangents, with a longer header** ("... and as its arguments move"): it weakens the
   reading by scope of the tangents' line and the jet lines, for one name of 192 B on the goal above.
10. **A fresh rule that looks into a plain integral's parameter.** It would refuse statements that are read today; the
    scope rule refuses the name instead, which is the only thing that the double binding could mislead.
11. **Keys by the block's place.** Every block would make the words of the atoms that it shares with the statement
    again, and a file near its budget could then be refused. The keys are the names offered.

## What is not done

- Names reused by two definitions: one name is one formula in a text, so a helper that builds two definitions
  names their parts apart.
- Names of the arguments in which a definition is differentiated, and names of a definition and anything else.
- A better fold: it is greedy, and divides by one name at a time, so a name may spoil the form of another formula.
- Names in the rules that refuse names and in a law's words. (Names inside nested definitions: since
  [ADR 145](0145-definitions-whose-rates-hold-another-definitions-numbers.md), a name over an inner number and the
  outer's unknowns prints in the outer's block, as the scope rule reads what a name reaches.)

## Consequences

A definition's block can be read, and is shorter where its rates repeat a part. On the goal above, 17 names of what
its program builds (the far body from each of the pair, the pulls on the pair and on the far body, four dot products,
and one over s) make the block 27% shorter, 9,425 B against 12,858 B, and the goal 25,748 B: still over 24 KiB, as the
rates of the tangents are most of the block and no program builds them. A name costs its line and, once for each
block that uses one, the header of 90 B for a motion named `top`; a name pays only for a part that is long or that
repeats: the spot check above prints 845 B, against 731 B without its name.
Nothing that is printed now changes, and no file changes: a file with a name of a definition is refused by a checker
before this one.
