# totum.search

Support for programs that look for something, such as a conserved quantity, and are not trusted.
A search may be written by a machine that is rewarded for passing, so a guess must not be able to
do anything but be true or false, and every guess is kept and judged again.

## Modules

| Module | Purpose |
| --- | --- |
| `claims.py` | `Claim`, `read_claim`: a small comparison of sums of products. Names, whole numbers, `+`, `-`, `*`, `/` by a number, powers, and one comparison. Anything else is refused, and nothing is ever run. |
| `questions.py` | `Question`, `question`, `Verdict`: cases to try claims on. It must first tell known truths from known falsehoods before it judges anything. |
| `records.py` | `Record`, `record`, `Entry`, `Note`: every claim tried and what became of it, in a line-per-entry file that many machines can write. |

## Reading order

`claims.py`, `questions.py`, `records.py`. Each imports the one before.

## How it relates to the rest

- A claim has one way to write it, so `a + a <= 2 * b` and `b >= a` are one claim and a record
  counts them once.
- A record is not believed. Each claim in it is judged again when it is read, and where the two
  differ the record is wrong. It never says that something is new, only who was asked, and when.
- `checking/checker.py` runs a program's `@question`s and opens its records. `cli.py` freezes
  records and reports what was written. `totum/__init__.py` exports `question` and `record`.
- Nothing here is proved by `certificates.py`: a claim that a search finds is only used once
  the prover shows it. See `totum.motions.discovery` for a search that does so.
- Specs: [`records.md`](../../../docs/specs/records.md) and
  [ADR 14](../../../docs/adr/0014-keep-every-guess-and-believe-none.md).
