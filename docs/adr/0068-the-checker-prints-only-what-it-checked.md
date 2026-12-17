# 68. The second checker prints only what it checked

- **Status:** Accepted. A later change (2026-12-17): `joined` passes `sure` on only if each link that it waits for
  carries each unknown that moves in it, by following it or adding it up from what is followed. Before, an
  unknown that `reaches` did not follow could end the motion first and the words still left the condition out, as
  for `w' = w^2` beside a clock. See "`reaches` shows that the motion goes on" below.
- **Date:** 2026-12-15

## Context

[The second checker](../specs/certificates.md) prints what each theorem says, and a reader trusts those lines.
They are what the checker stands for. An audit found that they could say more than was checked, or something else:

- The name of a theorem was printed as it was in the file. A name with line breaks in it printed lines that look
  like a proved result. The names of unknowns were held to `_plain_name`; the names of theorems were not.
- A statement with no claim was taken as a theorem.
- "So, at some later moment" was printed for `happens`, `hits`, `settles`, and `joined`. What these rules mean is
  that the goal comes true, or the motion ends first. `x' = x^2` from 1 ends at `t = 1`, and a theorem that its
  clock gets to 100 was printed as if it did.
- `comes_back` printed "nothing ends it: one motion from that start goes on for ever" for that same motion, which
  never gets back. Its rule says: if there is such a moment, then the motion goes round.
- Two integrals by parts with other ends printed the same, so a true theorem read as `0 - 1 == 0`. And the names
  that an integral binds were said to never change.
- An unknown named `pi` printed as the angle does.
- A field that a rule does not read, such as `events` in a `joined`, was taken and not printed, and `reaches` read
  the time of a step as a float or a bool.

## Decision

**The words say what the rule means, and nothing more.** A goal reads "at the start or later, unless the motion ends
first". That is the weakest that the rules show, and so true of each. A `comes_back` built on such a goal reads "if
it gets there, then ..." and "and if it gets there, nothing ends it".

**`reaches` shows that the motion goes on, and the checker passes that on.** Its tubes hold every motion up to the
goal, so none ends before. A `Statement` has `sure` for that. `joined` has it where each statement that it waits
for has it and carries each unknown that moves in the join (see the Status), and `comes_back` where the statement
that it builds on has it, and each only if it has nothing in `throughout`. A claim at every moment may stop being
true first, and the motion ends there: a fall that `reaches` shows to get to `h == -5`, joined with
`throughout=[h >= 0]`, keeps the condition. What is given is about
nothing that moves, in all three, so it cannot end the motion. Then the words leave the condition out.
So [the spring that goes round](../specs/rounds.md) still reads "and then nothing ends it", as it waits for
`reaches`. This adds no step that a proof may use: `sure` changes only the words.

**What is printed is read first, and refused unless it prints as it is.** A theorem's name is one name, as Python
writes the name of a function: `str.isidentifier`, printable, and in the form that Python reads it in (NFKC).
Letters of any alphabet are taken, as a function may have them in its name. A rule or a step of no known kind is
printed with `repr`, which shows a line break as `\n`. An unknown is not named `pi` in a file with the angle.

**What is not read is refused.** Each rule lists its fields in `_FIELDS`, and the parts of a link, an event, or a
step have theirs. A statement needs a claim, but `encloses`, which says that the motion goes on.

**An integral by parts prints its path:** `integral(e dt from 0 to 1, as e goes from 0 to z at the rate edot)`.
Ordinary integrals print as before, as their value rests only on the ends of the parameter.

## What was decided against

- **Saying that `happens` and the others show the moment comes.** They do not, and the prover takes it for true:
  `--evidence` lists "the motion goes on until". Proving it would need what `reaches` does, for every motion.
- **Always printing the condition, also after `reaches`.** That is true, but less than was shown, and the spring
  would read as if it might not go round.
- **Telling `pi` the unknown from the angle by printing one in another way.** That changes the words of every
  theorem with the angle in it. No program in the library names an unknown `pi`.
- **A theorem name of ASCII alone,** as for unknowns. Python takes letters of any alphabet in the name of a function,
  and the prover writes that name. A letter that looks like a Latin one is still taken. It can make two names
  look alike, and cannot make a line that looks like a claim.

## Consequences

- The checker is stricter and its words are weaker where the rules are. No proof in `src/lib` or `examples` is
  refused.
- `in_words` changed for `happens`, `hits`, `settles`, `joined`, `reaches`, and `comes_back`, and for integrals by
  parts. The tests and pages that show those words were changed with it.
