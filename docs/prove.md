---
description: Part two of the tour, on searching for claims with a program, leaving a proof step open, and proving a claim for every number.
---

# Prove things

[Learn Totum](learn.md) checks claims about the things you name: this molecule, that speed. This
page is about claims that nobody has checked yet. A program can guess them, you can write the plan of
a proof before every step is done, and a claim about a number that nobody has chosen gets a proof
that holds for every value.

## Use a root in a proof

A [certified root](specs/roots.md#use-the-root-in-a-later-theorem) is an exact symbolic number.
Get it from `root_in` and use it in `show`.

```python totum
x = unknown("x")
(r,) = root_in([x**3 - 2], [x], [(1, 2)]).coordinates


@theorem
def cube_root_of_two():
    return show(r**3 == 2)
```

## Search, and keep every guess

To look for something nobody told you, let a program guess. Guesses are cheap, so what counts is a
strict judge and a list of everything that was tried:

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
    """Try 12 guesses, hydrogen <= a * carbon + b, and print their fates."""
    for a in range(1, 5):
        for b in range(3):
            tried.try_claim(f"hydrogen <= {a} * carbon + {b}")
    print(tried)
    print(tried["hydrogen <= 2 * carbon + 1"])
    print(tried["hydrogen <= 2 * carbon + 2"])
```

A question lists cases. One case that breaks a guess is enough to reject it, and is kept as the
reason. What is left was true four times, which is no proof. Add `propane` to the cases, and see
whether the last guess survives.

The guesses and their fates are in `hydrocarbons.jsonl`, which the program writes beside itself. They are
judged again each time the file is read, so a false fate in it is found.
[Records of a search](specs/records.md) has the details, and
[an example](../examples/searching_graphs.totum.py) searches for laws about flat molecules.
[A longer search](research/flat-molecules/README.md) of that kind ended with six laws.
An AI wrote proofs of them, which no mathematician has checked. Five related claims are still open.
[Another](research/invented-forces/README.md) made up forces, and asked which ones give two bodies a rhythm.

## Leave a step open

Some claims are too hard for one sitting. Write the plan first, and let `sorry` stand in for what is missing.
Calling a theorem inside another one uses it as a step:

```python totum
known = [methane, ethane, propane, butane, isobutane, ethylene, acetylene, benzene]


@theorem
def carbon_holds_few_hydrogens():
    """A molecule of n carbons holds at most 2 n + 2 hydrogens."""
    seen = all(count(H, m) <= 2 * count(C, m) + 2 for m in known)
    return seen and sorry("one more carbon makes room for at most two more hydrogens")


@theorem
def ten_carbons_hold_at_most_22():
    """A step that waits for the one above: 10 carbons hold at most 22 H."""
    return carbon_holds_few_hydrogens() and 2 * 10 + 2 == 22
```

`totum --sorries carbon.totum.py` does not call it `ok`, and lists each missing step and what waits for it:

```text
carbon.totum.py: not finished (2 theorems; resting 2 on sorry)
  carbon.totum.py:7: theorem 'carbon_holds_few_hydrogens'
    to show: one more carbon makes room for at most two more hydrogens
    waiting for it: theorem 'ten_carbons_hold_at_most_22'
```

[Unfinished proofs](specs/sorry.md) has the rest.

## Prove it for every case

A number from `unknown` is one that nobody has chosen. A claim about it needs a proof, and not an example:

```python totum
# Two masses above zero, and a number, that nobody has chosen.
m, n = unknown("m", "kg", above=0), unknown("n", "kg", above=0)
x = unknown("x")


@theorem
def two_masses_move_like_less_than_either():
    """The reduced mass, which stands in for both when two bodies circle each other."""
    return m * n / (m + n) < m


@theorem
def a_size_is_the_number_or_its_opposite():
    """An `if` takes cases: this is run where `x > 0`, and again where it is not."""
    if x > 0:
        return show(abs(x) == x)
    return show(abs(x) == -x)
```

The second theorem has to hold on both runs, and then it holds in every case.
[Proofs for every case](specs/every-case.md) shows how to say that something lasts for ever.
If you do not want to trust the prover, `totum --proofs FILE` writes each proof down, and
[a small program](specs/certificates.md) checks it step by step.

## Check a differential equation

A formula can use more than one coordinate. To check that it solves a differential equation,
differentiate in each coordinate that the equation names.

```python totum
@theorem
def a_polynomial_solves_the_heat_equation():
    x, t = unknown("x"), unknown("t")
    u = x**2 + 2 * t
    return show(partial(u, t) == partial(partial(u, x), x))
```

In this example the diffusivity is 1 and both sides are 2. The proof covers every real position
and time. The [heat kernel](../src/lib/bulk/diffusion.totum.py) uses the same equation, with a
positive diffusivity and positive time. See [partial derivatives](specs/language.md#partial-derivatives).

For two reacting species on unbounded space, the Turing condition says when diffusion can
make a Fourier mode grow around a stable uniform equilibrium. The library finds an exact
squared wave number for one growing mode, when there is one.

```python totum
modes = use("reaction_diffusion")
jacobian = ((1, 2), (-2, -3))
assert modes.turing_mode(jacobian, (1, 10)) == exact("7/20")
assert modes.turing_mode(jacobian, (1, 9)) is None
```

## Where next

- [Records of a search](specs/records.md), [Unfinished proofs](specs/sorry.md), and
  [Proofs for every case](specs/every-case.md) have the details of each part of this page.
- [Proofs that another program can check](specs/certificates.md) says what a written proof is made of.
