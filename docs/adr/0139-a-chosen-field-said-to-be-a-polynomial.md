# 139. A chosen field that is said to be a polynomial

- **Status:** Accepted
- **Date:** 2026-12-27

## Context

A field that `same_for_all` chooses ([ADR 121](0121-fields-known-to-exist.md)) prints "there is a field U of (q)
through order 2, made of k alone besides (q), defined at every point". The checker takes only a witness that is a
polynomial in the coordinates and the list. So the words say less than every proof shows: read alone, they admit any
smooth function.

That is right for a function that "only exists", as a threshold or a delta for continuity. It misleads where a text
asks for a polynomial: "a polynomial with rational coefficients whose zero set is carried into itself", or "a set
{W >= 0} for one polynomial W". There a solver who reads only the words does not know what must be given.

## Decision

**An opt-in mark, `polynomial=[...]`, on `same_for_all`.** It lists chosen fields that are said to be polynomials:

```python
x, v, E, k, q, y = (unknown(n) for n in ("x", "v", "E", "k", "q", "y"))
U = field("U", "1", of=[q], order=2)
spring = [(x, v), (v, -k * x - 4 * x**3)]


@theorem
def an_energy_is_kept_on_the_band():
    with given(k > 0):
        return same_for_all(
            [(U, k * q**2 / 2 + q**4)],
            of=[k],
            polynomial=[U],
            show=lambda: claimed_everywhere(
                [partial(U(y), y) - k * y - 4 * y**3 == 0],
                at=[y],
                where=[1 - y**2 > 0],
                show=lambda: lasts(
                    spring, [], throughout=[1 - x**2 > 0], never_falls=[E - v**2 / 2 - U(x) >= 0]
                ),
            ),
        )
```

The "there is" line becomes, and nothing else changes:

```text
there is a polynomial U of (q) and (k), with fractions for its coefficients, with which at every point y with -y**2 + 1 > 0: -k * y - 4 * y**3 + U(y) [jet q=1] == 0, and all that follows is so
```

- **The words.** "a polynomial U of (q), with fractions for its coefficients" with no list, and "of (q) and (k, m)"
  with one. The list is in brackets, as the coordinates are, so the ", and " that joins the items of "there are" is
  never inside one item, and each item starts "a number", "a polynomial" or "a field". The order and "defined at
  every point" are not printed: a polynomial has a value and every derivative at every point. The declared order
  still bounds what the statement reads, as before.
- **The witness.** A marked field's witness is made of its coordinates and its list alone, as plain unknowns and
  whole numbers, with exact coefficients: no whole power of a number, as `2 ** -N`, which [ADR
  123](0123-whole-numbers-in-premises.md) takes in an unmarked witness, and no division, root or other function. A
  polynomial in a whole number N of the list is taken.
- **Stated goals.** Inside `stated`, `same_for_all([U], of=[], polynomial=[U], show=...)`. The open goal and every
  proof of it print one text ([ADR 71](0071-one-statement-prints-one-text.md)).
- **The file.** An entry of `chosen_fields` is `[name, list]`, or `[name, list, "polynomial"]` for a marked field.
- **Without the mark nothing changes,** but for one thing: the file, the check and the words of every program written
  before are the same, byte for byte, unless it names something `polynomial`, `coefficients`, `claim` or `claims`
  with `let` ([ADR 124](0124-names-in-the-printed-words.md)). The first two are words of the new line now, and the
  other two of the lines of several claims under one choice ([ADR 140](0140-several-claims-under-one-choice.md)),
  which came with it. A name may be no word of a line, in every statement (`lets._LINE_WORDS`): such a program, and a
  file written of it, are refused until the name is changed.

## What the second checker asks

1. **The entry** has two elements, or three with the third the string `"polynomial"`. Anything else is refused: 'a
   field is named with the list of what it is made of, and with "polynomial" if it is said to be one'. The name
   goes into `Statement.polynomials`.
2. **The witness** of a marked field has atoms of the kinds `unknown` and `whole` alone (an allow list), on top of
   ADR 121's asks that each is a coordinate or in the list. Refused: "a witness of a field that is said to be a
   polynomial is one in its coordinates and its list, with fractions for its coefficients: not a whole power of a
   number, as 2 ** -N, a division, a root, or another function".
3. **The words** of a marked field are printed as above (`_field_in_words`). Nothing else in the reader, the printer
   or the checker reads the set but `motion_questions._NOT_ASKED`, which lists every field of `Statement`.

## Why it cannot let a false claim be checked

Take a shown statement with a marked field P and its witness W. By 2 every atom of W is a coordinate or an unknown or
whole number of the list, and its coefficients are exact fractions, as every polynomial of a file is. So W is a
polynomial with fraction coefficients in the coordinates and the list. ADR 121's argument gives that with P := W what
is claimed holds and so does the statement inside. That is what the marked words say. An unmarked field keeps ADR
121's words and argument.

A proof that drops the mark checks as before, and prints "a field ...", so it does not match a goal stated with the
mark: goals are matched by their words. A marked proof of an unmarked goal does not match either.

## The prover and the checker

The language asks the same rule of its own names before it writes a file, with the same words, which it imports from
`certificates/fields_chosen.py` (`_NOT_A_POLYNOMIAL`). The two cannot be one function: the checker reads the kinds of
written atoms, and the language reads names that are not written yet. Both are allow lists, so that if ADR 121's
witness rule is widened one day (to roots or divisions on a region), a marked field still takes only polynomials, on
both sides. **Any new kind of witness must keep refusing a marked field that is not a polynomial.** The tests of a
whole power refused by both are the guard of that sentence.

## Sites

No site code is needed for the words: a site that pins the checker's lines pins the new line. An older checker refuses
the three-element entry, so an older reader neither states nor answers a marked goal.

## Decided against

- **Changing "a field" to "a polynomial" for every chosen field.** The checker shows a polynomial today, so it would
  be true of every proof. But a goal that asks only that a function exists would then claim a polynomial, which may
  not exist where the function does; and every such goal would keep that claim when witnesses on a region are taken.
- **The mark on `field(...)`.** A field is read by every word of motions and premises, and each would have to refuse
  the mark or give it a meaning ("for every polynomial field"). The mark is about what is chosen, so it is on the word
  that chooses.
- **Printing the order** ("a polynomial U of (q) through order 2"): it reads as a bound on the degree.
- **Taking `2 ** -N` in a marked witness**, with words "whose coefficients are fractions for each N": longer words,
  and nothing needs it yet.

## What is not done

- A bound on the degree, several polynomials, or a semialgebraic set as one word.
- A mark on a number, or on a field of `everywhere`.

## Consequences

- `same_for_all` takes `polynomial=`, in `language/choices.py`.
- `statement_reader.py` reads the third element, `fields_chosen.py` asks the witness, and `words.py` prints the line.
- `tests/test_polynomial_fields.py` shows the words, the files changed by hand, and the refusals on both sides.
