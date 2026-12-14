# 14. Keep every guess, and believe none

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

We want Totum to help find things that nobody told it. [The study of competitors](../research/competitors/README.md)
found that proposing is cheap and judging is scarce. Well known claims of discovery by software went wrong
in three ways: the candidate fooled its judge, the result was known already, or nobody said how many
tries it took.

## Decision

- A search has a `@question`, which judges, and a `record`, which keeps every guess with its fate.
- **A guess is data, and never code.** It is text in a small grammar, which is read and never run. A Python
  function would be more expressive, but could change its judge, and two of them cannot be compared.
- **One way to write each claim.** Both sides are multiplied out, so that the number of tries is not
  raised, or lowered, by writing one claim in two ways.
- **A question must first show that it can judge.** It names a claim that is known to hold and one that is known
  to fail, and gets both right, or it cannot be used.
- **The record is not believed.** A fate in the file is only a hint of where to look. Each is worked out again
  when the file is read, and a difference is a problem of the program.
- **It has no word for "new".** It says where someone looked, and on which day.
- **Plain text, one entry on each line, and only ever added to.** A database would be faster, but cannot be
  read in a pull request, or joined by joining files.

- **A run writes by default, and says how much.** A search is there to add to its record, and one that needs a
  flag to keep its failures would lose them. But then a check in CI could mend a wrong record and pass. So
  `--frozen` never writes, and fails if it would have to. The tests run every example in this way.
- **No file, no writing.** A program that is only text has no folder of its own, and writing into the folder
  someone happens to be in would be a surprise. Its record is in memory.

## Consequences

- Opening a record costs one look at each rejected claim, and one at every case for each claim that holds. A
  record of millions would need to be split by question.
- Inequalities between sums of products cover much of what programs such as Graffiti conjecture, and not all.
  Roots and conditions would need a larger grammar, which can be added without changing old files.
- A question that gets a new case can make its own record wrong. That is meant: the claims it breaks are then
  tried again, and the file shows both fates.
- Notes are the word of a person. The checker only makes sure that they say who, where, and when.
- A search for motions or materials does not fit yet, as a guess there is a start and not a claim.
