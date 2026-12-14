---
description: Keep every guess of a search and what became of it in a file, and judge the guesses again against known answers.
---

# Records of a search

A program that looks for something makes many guesses. Most are wrong, some cannot be decided, and the
few that are left may be known for a century. This page specifies how Totum keeps all of them:
`@question` says what the guesses are about and judges them, and `record` writes down what became of
each. [ADR 14](../adr/0014-keep-every-guess-and-believe-none.md) says why it works this way.

```python totum
# The cases are four molecules. A claim known to hold and one known
# to fail test the judge.
@question(holds=["hydrogen <= 4 * carbon"], fails=["hydrogen >= 2 * carbon"])
def hydrocarbons():
    """How many hydrogen atoms can carbon atoms hold?"""
    known = {"methane": methane, "ethane": ethane, "ethylene": ethylene, "benzene": benzene}
    return {name: {"carbon": count(C, m), "hydrogen": count(H, m)} for name, m in known.items()}


# Every guess and its fate is kept in this file.
tried = record(hydrocarbons, "hydrocarbons.jsonl")


@main
def guess():
    """Try two guesses, and print what became of each and of the record."""
    print(tried.try_claim("hydrogen <= 2 * carbon"))
    print(tried.try_claim("hydrogen <= 2 * carbon + 2"))
    print(tried)
```

It prints:

```text
hydrogen <= 2 * carbon: rejected by methane, where carbon = 1, hydrogen = 4
hydrogen <= 2 + 2 * carbon: holds in all 4 cases
2 claims tried: 1 rejected, 0 undecided, 1 holds
```

[`searching_graphs`](../../examples/searching_graphs.totum.py) is a complete search. It makes 125 guesses
about flat carbon molecules, and 33 are left.

## Claims

A guess is text, such as `energy**2 <= 2 * atoms * links`. It holds names, whole numbers, `+`, `-`, `*`,
`/` by a number, powers from 0 to 12, and one of `<=`, `<`, `>=`, `>`, and `==`. Anything else is an
error, and nothing in it is ever run. So guesses may come from other programs or from language models.

- Each claim has one way to be written, and is counted once. `b >= a` becomes `a <= b`.
- Dividing by a name is refused, since it could be zero or negative. Multiply both sides by it.
- A claim has at most 500 characters, 200 products, and numbers of 512 bits, also once its brackets are
  multiplied out. So a short text cannot ask for endless work.

## Questions

`@question` marks a function that returns the cases. Each has a name and the same numbers as the others,
with the same units. The docstring is required, and asks the question.

`holds` and `fails` are claims whose answer is known, at least one each. If one does not come out as
known, the question is an error. A judge that has never said both yes and no shows nothing.

`question.judge(claim)` gives a verdict with a `.fate`, the `.case` that decided it, and `.why`:

| Fate | Means |
| --- | --- |
| `rejected` | it is false in this case, or its units do not fit |
| `undecided` | no case breaks it, but in this one the bounds of the two sides overlap |
| `holds` | it is true in every case listed, which is not a proof for others |

`question.shuffled(seed)` is the same question with each number dealt out again among the cases. What
holds there too says something about the numbers one by one, and nothing about how they go together. One
shuffle is one draw of luck, so try several seeds. In the example, 10 to 12 of the 33 hold for ten of them.

A name in a question is refused if Python would read it as another, as it does with `ﬁx` written with a ligature. Two names that only look alike, such as a Latin and a Cyrillic `a`, are still two names.

## Records

`record(question, "name.jsonl")` opens a file beside the program, and makes it once something is tried. If the
program is not in a file itself, as in the playground, the record is only in memory.

**Checking a program that searches writes to this file.** The command says so:

```text
  3 entries written to hydrocarbons.jsonl
```

`totum --frozen FILE...` never writes. It fails if a record would change, whether it lacks a claim or has a
wrong one. Use it in CI for a record that is kept in a repository, as a plain run would mend the file there, pass,
and tell nobody.

- `try_claim(claim)` judges a claim, and writes down its fate unless the file says it already.
- `record[claim]` is what is known about a claim, with its `.verdict` and `.notes`.
- `print(record)` says how many were tried, and what became of them. Quote this with any result.
- `missed` lists claims that the question knows to hold and the search never tried.
- `note(claim, kind, ...)` adds what someone found out. Only a claim that holds can have one:

| Kind | Must tell | Means |
| --- | --- | --- |
| `"known"` | `where` | it was known already |
| `"not found"` | `where`, `on` | we looked in these places on this day, and did not find it |
| `"survived"` | `attempt` | someone tried to break it, and how hard |
| `"confirmed"` | `by`, `how` | someone else found the same |

There is no word for "new". A program cannot know that.

**The file is never believed.** Each claim in it is judged again when it is opened, beginning with the
case that broke it. If the file says something else, the program has a problem at the line that opened
it, and its `@main` does not start. What stands above `@main` has run by then:

```text
search.totum.py:8: error: the record sums.jsonl is wrong: total <= 2 * count is recorded as 'holds', but now it is rejected by up to 4, where count = 4, total = 10; take out that line, or try the claim again
```

This also happens when a new case breaks a claim that used to hold. Trying it again above `@main` adds a
line that corrects the record, and keeps the old one.

**Two things are not checked.** Notes are only as good as whoever wrote them. And the case named for a rejected
claim is only where to look first: if another case breaks the claim instead, no problem is reported, and the
verdict names the right one.

A line that cannot be read stops the program, with its number. If it is the last and has no end, the program that
wrote it was probably stopped half way. Take it out and run the search again, which finds what it said.

**The file** has one JSON object on each line. Two records are joined by joining their files, so many
machines can search at once. The last line about the fate of a claim counts.

```json
{"question": "sums", "claim": "total <= 2 * count", "fate": "rejected", "case": "up to 4"}
{"question": "sums", "claim": "2 * total == count + count**2", "fate": "holds"}
{"question": "sums", "claim": "2 * total == count + count**2", "note": "known", "where": "school"}
```

`totum --records FILE...` prints the claims that were not rejected, and those that were missed.

A theorem that asks a question or looks at a record rests on whatever the numbers in its cases rest on,
such as measurements.

## Limits

- It does not guess. A program writes its own guesses, in any way it likes.
- A claim cannot have conditions, roots, or words such as "if". Put what is needed into the cases, as a
  number, or ask about fewer cases.
- Two equal claims can still be written in two ways if they need a step of thought, such as `a <= b` and
  `a**3 <= b**3`. They are then counted twice.
- An equation between numbers that are not exact can be rejected, and is otherwise undecided. It never holds.
- If a name appears twice in a claim and is not exact, the bounds may come out wider than they need to be. A
  claim can then be undecided for no good reason, but never wrongly decided.
- Every case is worked out when the program is checked, and nothing stops one that takes too long.
- Whether the cases are the right ones is for a person to say. A claim that holds for 48 small graphs broke on
  the 49th, which was chosen because it is famous for that.
