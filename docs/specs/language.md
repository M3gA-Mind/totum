---
description: Every word a program can use, what each one checks, and where the language stops.
---

# The language

## Programs

A program is a Python file named `*.totum.py`. It is given every word of Totum, every element, and every
common molecule without importing them, as if it began with `from totum import *`. A name the program
defines itself, such as its own `water`, takes the place of Totum's from then on. A program may still start
with that line, so that an editor knows the names; nothing else changes. `totum FILE...` runs
each one and reports problems as `file:line: error: message`. It exits with 1 if there were any. Given a folder,
it checks every program inside.

Every false theorem or assertion is reported. Any other error stops that program, because later
lines may depend on the one that failed. Float literals are rejected before the
program runs: `18.015` is not exactly 18.015, so write `exact("18.015")`.

Two operators differ from Python, which would round them to floats. Dividing whole numbers gives an exact
fraction, so `1 / 10 + 2 / 10 == 3 / 10` is true, and so does a negative power, such as `10**-1`. Comparing a
float made any other way, such as by `math.sqrt(2)`, is an error. Printing one is fine.

[The command](command.md) has its options, what it prints, and every way that Python differs in a program.

## Where a program starts

Mark the function that a program starts from with `@main`:

```python totum
# `balance` finds the smallest whole numbers that make the reaction balance.
burn = balance(methane + oxygen >> carbon_dioxide + water)


@theorem
def nothing_is_lost():
    """Mass is kept: what reacts weighs as much as what it makes."""
    return mass(burn.reactants) == mass(burn.products)


@main
def burn_methane():
    """Print the balanced reaction."""
    print(burn)
```

`totum FILE` first runs the file from top to bottom, checking each claim. Then, if there were
no problems, it calls the `@main` function, wherever in the file that is. So what a program shows
never rests on a claim that turned out false.

Write what the program prints in a comment just above `@main`, so a reader sees the result without running it:

```python
# Prints:
#
#     C3H8 + 5 O2 -> 3 CO2 + 4 H2O
#
@main
def burn_propane():
    print(balance(propane + oxygen >> carbon_dioxide + water))
```

Every program in `examples/` does this, and a test fails if the comment differs from what it really prints.

- `use` checks a program but does not start it, so a program can be run by itself and also be
  built on by others.
- A program has at most one `@main`. It takes no arguments and is not inside anything else.
- An `assert` inside it is an error, because `use` would skip it. Write claims outside.
- It is optional. A program that only defines laws, or only tests claims, does not need one.

## Chemistry

Chemistry is built from variables. Every element is one, named by its symbol, so a typo is an undefined name.

```python
methane = molecule(C + H * 4)
oxygen = molecule(O * 2)
carbon_dioxide = molecule(C + O * 2)
water = molecule(H * 2 + O)

burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)
```

| Write | Meaning |
| --- | --- |
| `H * 2 + O` | a formula: these atoms, joined in some way |
| `Ca + (O + H) * 2` | a repeated group |
| `molecule(H * 2 + O)` | a neutral substance made of those atoms |
| `ion(S + O * 4, -2)` | a charged one |
| `H - O - H` | a drawing: these atoms, joined by these bonds |
| `electron` | the electron |
| `2 * hydrogen + oxygen` | a mixture |
| `2 * hydrogen + oxygen >> 2 * water` | a reaction |

Adding atoms builds one molecule, and adding molecules makes a mixture. `molecule` and `ion` mark where one
becomes the other: `H * 2 + O * 2` is hydrogen peroxide, while `molecule(H * 2) + molecule(O * 2)` is hydrogen
and oxygen. Loose atoms cannot react, so write `molecule(Na)` for sodium metal.

A formula is enough to balance and weigh. It does not tell isomers apart: two formulas are equal
when they have the same atoms and charge, in any order. To say more, draw the bonds.

## Bonds

`-` joins two atoms. Calling an atom hangs others from it, so a chain can have branches:

```python
ethanol = molecule(C(H * 3) - C(H * 2) - O - H)
ether = molecule(C(H * 3) - O - C(H * 3))

assert ethanol != ether
assert formula(ethanol) == formula(ether)
```

| Write | Meaning |
| --- | --- |
| `C(H * 3)` | a carbon with three hydrogens hanging from it |
| `C(H * 3) - O - H` | a chain; each `-` is a single bond |
| `C(H * 2) - double - O` | a double bond; `triple` works the same way, and so does `single`, which `-` already means |
| `C(H * 3, double - O)` | a double bond to what hangs from an atom |
| `N(H * 4, charge=1)` | an atom that carries a charge; `ion(...)` adds them up |
| `C(H * 3, unpaired=1)` | an atom with an unpaired electron |
| `H(isotope=2)` | one isotope, which is not equal to the usual mix of them |
| `ring(C(H * 2) - C(H * 2) - O)` | a chain whose ends are joined; other atoms join its first one |
| `a = bond()` | a bond to hang from two atoms, for rings that share atoms |
| `C(H, F, Cl, Br, turn=clockwise)` | a hand: seen from the first neighbour, the others turn this way; `anticlockwise` is the other hand |
| `F - C(H) - double.cis - C(H) - F` | the atoms before and after are on the same side; `double.trans` is the opposite |

Draw every hydrogen. An atom that cannot form its bonds is an error, so a forgotten one is
found. Metals such as iron are not checked, because no simple rule covers them.

Two drawings are equal when they show the same molecule, however each was written. Their atoms must be joined
alike, with the same net charge, unpaired electrons, and hands. Where the double bonds and charges are drawn
makes no difference, so both drawings of benzene are equal. Moving a hydrogen does.

Two comparisons are errors, because the answer is not known:

- A formula with a drawing that has the same atoms. Compare `formula(...)` of both instead.
- Two drawings that differ only in that one states a hand or side. `same_bonds(x, y)` compares
  them without it.

`read_smiles("CCO")` and `read_inchi("InChI=1S/...")` read molecules from databases, and
`write_smiles(x)` writes one. They refuse what they cannot read exactly, such as several
substances in one line. One molecule has many SMILES, so compare molecules and not their text.

## Kinds of reactions

A [`mechanism`](mechanisms.md) says which atoms react and where their electrons go, and finds the products.

## Ready-made molecules

Common molecules are ready to use, such as `water`, `methane`, and `glucose`:

| Kind | Names |
| --- | --- |
| Elements | `hydrogen`, `nitrogen`, `oxygen`, `ozone`, `fluorine`, `chlorine`, `bromine`, `iodine` |
| Small molecules | `water`, `hydrogen_peroxide`, `carbon_monoxide`, `carbon_dioxide`, `ammonia`, `nitric_oxide`, `nitrogen_dioxide`, `nitrous_oxide`, `sulfur_dioxide`, `sulfur_trioxide`, `hydrogen_sulfide` |
| Acids | `hydrogen_fluoride`, `hydrogen_chloride`, `nitric_acid`, `sulfuric_acid`, `phosphoric_acid`, `carbonic_acid`, `acetic_acid` |
| Fuels and solvents | `methane`, `ethane`, `propane`, `butane`, `isobutane`, `ethylene`, `acetylene`, `benzene`, `methanol`, `ethanol`, `acetone`, `formaldehyde` |
| Life and medicine | `glucose`, `sucrose`, `urea`, `caffeine`, `aspirin` |

`oxygen` is the molecule O2, and `O` is one atom. Each is drawn with its bonds, so
`water == H - O - H` is true and `water == H * 2 + O` is an error. `glucose` is the most common
form in water, beta-D-glucopyranose. A program can give any of these names its own meaning.

Results print as ordinary formulas, such as `CH4 + 2 O2 -> CO2 + 2 H2O`. Programs cannot be written that way:
apart from `read_smiles` and `read_inchi`, text is not accepted where chemistry is expected.

## Sequences and genomes

`dna("ATG")`, `rna("AUG")`, and `protein("MAL")` hold a strand or a protein as its letters, and refuse any
letter that is not exactly one base or one amino acid. `read_fasta(path, dna)` reads a FASTA file, and
`read_genotypes(path)` the raw genotypes that 23andMe and AncestryDNA give their customers, without ever
showing one in a message. What the letters mean is in the library. [Sequences and genomes](sequences.md) has
the rest.

## Vocabulary

Functions that take a substance or mixture also take a formula or drawing, as in `mass(H * 2 + O)`.
[Values](values.md) says what kind each result is, and what can be read from it.

| Name | Result |
| --- | --- |
| `molecule(atoms)`, `ion(atoms, charge)` | a substance; a drawing gives its own charge |
| `formula(x)` | what a substance is made of, without its bonds |
| `same_bonds(x, y)` | whether two drawings have the same bonds, ignoring hands and sides |
| `read_smiles(text)`, `read_inchi(text)` | a substance from a database |
| `dna(text)`, `rna(text)`, `protein(text)`, `read_fasta(path, kind)` | a strand or a protein as its letters, and a [FASTA file](sequences.md) of them |
| `read_genotypes(path)`, `read_genotypes(path, build=...)` | a person's [genotypes](sequences.md#genomes), looked up by rsid: `genome["rs671"].alleles` |
| `write_smiles(x)` | a SMILES for a drawn substance |
| `reaction(x)` | the reaction; an error unless it is balanced |
| `balanced(x)` | whether a reaction conserves every element and the charge |
| `balance(x)` | the reaction with its smallest whole coefficients |
| `mass(x)` | exact molar mass in g/mol; an error for elements with no standard weight |
| `charge(x)` | net charge |
| `count(element, x)` | number of atoms of an element, whatever their isotopes |
| `amount(species, x)` | how much of a species a mixture holds |
| `conserved(x, y)` | whether two mixtures have the same atoms and charge |
| `site(C, joined=4)`, `site(Cl, Br, I)` | an atom that takes part in a kind of reaction; `charge`, `unpaired`, `joined`, and `hydrogens` narrow it |
| `arrow(a, a - b)`, `arrow(a - b, b, electrons=1)` | a pair of electrons, or one, that moves |
| `mechanism(sites, *arrows)` | a kind of reaction; call it with molecules for all it can do to them |
| `simulate(reactions, start, steps)` | the mixture after up to `steps` firings |
| `describe(x)` | a printable summary |
| `exact(text)` | an exact number; a whole number or fraction stays as it is |
| `@theorem` | checks that a function returns `True`; call it inside another claim to use it there |
| `sorry(why)` | stands in for a step of a proof that is [still missing](sorry.md) |
| `unknown(name, unit)`, `given(x > y)`, `show(x > y)`, `change(x, rates)`, `lasts(rates, always)`, `event(steps, when)`, `happens(goal, rates, counts_down, by)`, `hits(level, rates, rising_by, clock, deadline)`, `settles(formula, rates, at, within, never_below)`, `gronwall(g, rates, grows_by, adds, starts_below, growth, total)`, `lift_angle(x, z, rates, theta, throughout)`, `joined(theorems, rates, always, once)`, `repeats(steps, start, keeps, using=[earlier])`, `for_each_n(count, claim, each, large)`, `geometric_sum(ratio, first)`, `power_series_tail(point, size, shrink, majorant, coefficient, power, power_size)` | proofs [for every case](every-case.md), and after any number of steps; `hits` shows a [first hit](first-hits.md), and by when; an `if` on unknowns [takes cases](cases.md) |
| `increases(F, by=u, start=a, end=b)`, `mean_value(f, by=u, start=a, end=b, lower=m, upper=M)`, `taylor_bound(f, by=u, at=a, end=b, order=n, bound=M)` | claims that a formula does not fall on an interval, the [mean value theorem](intervals.md) as an inequality, and the Taylor remainder bound; the formula is a polynomial, or has waves, roots, division, `exp`, and `log` in it where each has a value between the ends; the bound on the derivative is shown for a `u` between the ends, not taken |
| `along_segment(f, [x, y], [a, b], [c, d], by=t)` | `f` at the point `(a, b) + t * ((c, d) - (a, b))`, as a formula of `t`, so that `increases`, `mean_value`, and `taylor_bound` from 0 to 1 are about `f` between two points |
| `vector(x, y, z)`, `matrix([a, b], [c, d])`, `dot(u, v)`, `cross(u, v)`, `norm_squared(u)`, `det(m)`, `transpose(m)`, `m @ v` | [fixed-size vectors and matrices](vectors.md), written out as the scalar formulas they stand for |
| `integral(F, rates, by=x, start=a, end=b)` | the definite integral of how fast the exhibited `F` changes along `rates`, from `a` to `b`, by [FTC part 2](integrals.md); `F` is a polynomial in `x` and fixed names, with e to a power of these, or in the narrow fragment `x`, `sin(x)`, `cos(x)` and fixed ordinary coefficients; with a log, a division, or a root it needs the order of its ends and a value at each point between them |
| `by_parts(u, v, rates, by=x, start=a, end=b, at_start=[(e, e_a)], at_end=[(e, e_b)])` | integration by parts: the open integral of `u v'` and the integral of `u' v`, whose value is `[u v]` at the ends less the first; see [integrals](integrals.md#integration-by-parts) |
| `abs_wave_integral(F, rates, by=t, wave=sin(t), start=a, end=b, factor=P)` | the integral of `P * \|sin t\|` or `P * \|cos t\|`, split where the wave changes sign, with `F` changing at `P * wave`; `F=None` gives a window with no value, bounded by another by [the window rule](integrals.md#the-size-of-a-wave-abs_wave_integral) |
| `least(a, b, c)`, `greatest(a, b, c)` | the least, or the greatest, of finitely many written-out polynomials in unknowns: a number that is one of them and not above (or below) any of them, as in [finite sets](finite-sets.md); only for claims about numbers |
| `kept(rates)`, `rising(rates, during)`, `reasons(rates, always, start)` | [searches](discovery.md) for what a motion never changes, and for why something lasts |
| `reaches(rates, start, goal, within)`, `arrival(rates, start, goal, within)` | [follows](orbits.md) every motion from a box to a goal, with a bound on each error; `reaches` shows it, while `arrival` only gives the bounds, which show nothing until they are passed to `reaches` |
| `encloses(rates, start, time, goal, always)`, `enclosure(rates, start, time, of)` | [holds](flows.md) the one motion from an exact start in boxes for a stretch of time, with that it exists and is the only one; `enclosure` only gives the bounds |
| `assert x == y` | checks one line, without a name |
| `quantity(text)` | an exact number with a unit, such as `quantity("8.314 J/mol/K")` |
| `measured(text, source)` | a measured number, such as `measured("9.1093837139(28)e-31 kg", "CODATA 2022")` |
| `agrees(x, y)` | whether two quantities could be equal, given their errors |
| `agrees(x, y, within=z)` | the same, if their errors together are at most `z` |
| `with digits(n):` | keeps `n` digits of inexact numbers, from 48 to 3000, instead of 48 |
| `sqrt(x)` | square root; also of a quantity whose unit is a square |
| `exp(x)`, `log(x)` | e to a power, and the natural logarithm. Of an unknown, `exp(x)` has any `x` without a unit, and `log(x)` is made only where `x > 0` is shown: [exp and log of an unknown](exp-log.md) |
| `x ** y` | a power. A whole number as the power is the product. Of an unknown, a half is `sqrt`, and any other power is `exp(y * log(x))`, for a base that is shown above zero: [a power that is not a whole number](exp-log.md#a-power-that-is-not-a-whole-number) |
| `exact_log(n)` | the natural logarithm of an exact number above zero, with no digits, for proofs: `exact_log(2) / k` is a half-life. `log(2)` has digits and a bound: [the log of a number](exp-log.md#the-log-of-a-number) |
| `sin(x)`, `cos(x)`, `pi`, `pi_angle`, `angle(name)`, `integer(name)`, `whole_turn(k)` | waves, with angles in radians; `pi` is inexact, the rest can be exact |
| `@main` | marks the function that the program starts from |
| `@law` | states a rule of nature; call it with a concrete case to test it |
| `@law(when=range)` | the same, for a law whose range can be computed |
| `@reduction(of=raw, tried=cases, within=share)` | states a formula that replaces a simulation, after comparing the two |
| `thing(name, ...)` | something that exists, with its properties, which nobody can change later: `thing("photon", charge=0, spin=1)` |
| `amplitude(re, im)` | a complex quantum amplitude, with `.probability` and `.conjugate` |
| `phase(angle)` | the amplitude of size one at an angle in radians |
| `turn(share)` | the exact amplitude of size one at a share of a whole turn: `turn(1 / 4)` is i |
| `sample(chances, n, seed)` | `n` random outcomes, the same every time for one seed |
| `world(tick)` | an empty world with a clock, which ticks in 1 ms unless told otherwise |
| `@rule`, `@rule(reverses=True)` | says how fast things in a world change |
| `@question(holds=claims, fails=claims)` | lists cases that judge the guesses of a search, once it gives the known answers |
| `record(question, file)` | keeps every guess of a search, and what became of it |
| `use(name)` | checks another program and returns what it defines |

A reaction also has `.reactants`, `.products`, and `.reverse()`.

## Unit tests

Write a plain `assert` for each thing that should be true. There is nothing to import or set up:

```python totum
phases = use("phases")

# Water is two hydrogens bonded to one oxygen, and weighs 18.015 u.
assert water == H - O - H
assert mass(water) == exact("18.015")

# What each is in a room. The second is false, and says why after the comma.
assert phases.state(water) == phases.liquid
assert phases.state(oxygen) == phases.liquid, "oxygen is a gas in a room"
```

Run the file with `totum`. Every false line is reported, not only the first, with the reason
after the comma if you gave one:

```text
water.totum.py:9: error: this is false: phases.state(oxygen) == phases.liquid (oxygen is a gas in a room)
```

Use `@theorem` instead when a claim needs a name or takes several steps.

An `assert` outside a function must be `True` or `False`, like a theorem. Python alone would
also accept `assert mass(water)`, because a number counts as true, but Totum does not.
[`examples/common_molecules.totum.py`](https://github.com/tinyhumansai/totum/blob/main/examples/common_molecules.totum.py)
is a longer example.

## Quantities

Quantities keep their units through arithmetic. Adding or comparing different kinds, such as metres and seconds,
is an error. `energy.to("kJ/mol")` gives the plain number, and `energy.show("kJ/mol")` prints it.

Units are SI, plus `g`, `L`, `bar`, `atm`, `cal`, `eV`, `min`, `h`, `day`, `yr` (365.25 days),
`au`, and `ly`, with the usual prefixes from `a` to `T`. The ohm is written `ohm`. Write one unit after each `/`: `J/mol/K`, or `J mol^-1 K^-1`.

## Error bounds

Most quantities are exact. Measured numbers, roots, and waves are not, so each carries a
bound on its error: the true value is never further away than that. Arithmetic widens the
bound as needed, and printing shows it, as in `1.414213562 ± 3.8e-10`.

- `<`, `>`, and `==` answer only when the bounds settle the question. If they overlap, the
  comparison is an error, never a guess.
- `agrees(x, y)` asks whether the bounds overlap. This is weaker than equality, so
  `agrees(sqrt(2) ** 2, 2)` is true, and `sqrt(2) ** 2 == 2` is an error.
- A large error would make `agrees` easy to pass. So if the bounds overlap, but the two errors
  add up to over a tenth of the larger value, it is an error. If that is close enough, say how
  much you accept: `agrees(x, y, within=quantity("3 m"))`. There is no such limit when comparing
  with an exact zero, where nothing says how small is small, so `within` matters most there.
- To check that two numbers are close, compare the gap:
  `abs(x - y) < quantity("0.1 pm")`.
- In `measured`, the digits in brackets are the standard uncertainty in the last digits. The
  bound is three times that. This is an assumption, not a guarantee: results hold if the true
  value is no further off, and measurements of the same thing have disagreed by more.
- If only rounding leaves a question open, work with more digits, inside
  `with digits(100):`.
- Bounds assume the worst and never cancel, so `x - x` is not exactly zero if `x` is inexact.
- A quantity prints ten digits, and an error prints two, rounded up, with the digits left out
  added to it. This is done on the exact fraction, not on a float, so `exp(-1000)` prints
  `5.075958898e-435 ± 4.6e-445` and not `0 ± 0`, and `10**400` as a quantity prints `1e+400`.
- A bound is not a spread. The mean of ten readings of `1.000(1) m` is still bounded by 3 mm, as all
  ten may be off alike. If their errors are independent, the mean is usually off by only 0.3 mm.
  The library program `errors` works with spreads, offsets that readings share, and errors that
  cancel, and its `bound(value, spread)` turns a spread into a quantity.

## Exact amplitudes

Quantum states are full of roots, which have a bound on their error, so `probability == 1 / 2` would
never be settled. Make such numbers from turns instead, and nothing is rounded:

```python
root_2 = turn(1 / 8) + turn(-1 / 8)
left = turn(0) / root_2  # passes through a half-silvered mirror
right = turn(1 / 4) / root_2  # is reflected, a quarter turn behind

assert root_2 * root_2 == 2
assert left.probability == 1 / 2
assert left * left + right * right == 0
```

- `turn(share)` is the point of a circle of size one at that share of the way around, so
  `turn(1 / 2)` is -1. The share is an exact number, and not an angle.
- Adding, multiplying, and dividing them, also with whole numbers and fractions, stays exact; equality and the order of real ones are facts.
- With a unit, a measured number, or anything that has an error, the result is a quantity or an
  amplitude with a bound, as everywhere else.
- `matrices.root(x)` is the exact square root of a fraction. `sqrt(x)` still has a bound.
- `phase(angle)` takes radians, and has a bound because pi does.
- `.re`, `.im`, `.conjugate`, and `.probability` work for these, for an `amplitude`, and for a quantity.
- `sin(angle("u"))` and `cos(angle("u"))` are exact, and change by the chain rule; for an
  `integer("k")`, `2 * pi_angle * k` is a whole turn, with sine 0 and cosine 1. `pi_angle` is
  the exact pi, and the `pi` above is still inexact. See [exact waves](../adr/0034-exact-waves-at-a-symbolic-angle.md).
- A wave of a sum, of the opposite angle, or of a whole multiple is written with the waves of the
  angle itself: `sin(-u)` is `-sin(u)`, and `sin(2 * u)` is `2 * sin(u) * cos(u)`. A multiple
  past ten stays one wave, and a half angle is not related to the angle. See
  [waves of a multiple](../adr/0057-a-wave-of-a-multiple-is-made-of-the-waves-of-the-angle.md).
- A printed one ends in `...`, to show that digits were left out: `1.414213562...`.

## What a result rests on

Not every claim that passes is equally strong, so `totum` counts those that rest on more than the numbers in the program:

```text
decay.totum.py: ok (2 laws, 12 theorems; resting 12 on measurements, 1 on agreement)
```

- **On measurements:** the claim looked at a number that came from `measured`, however far
  back. It holds only if that number is within its bound.
- **On agreement:** `agrees` found two inexact numbers consistent, which does not show that they
  are equal.
- **On reductions:** a formula stood in for raw physics that it was compared with in a few cases.
- **On steps in time:** it looked at a [world](#worlds) that had moved, whose error has no bound.
- **On the trig circle:** it used a sine or cosine of a symbolic angle, which rests on [the exact wave rule](../adr/0034-exact-waves-at-a-symbolic-angle.md).
- **On sorry:** a step of it, or of a theorem that it uses, is [still missing](sorry.md).
- **On assumptions:** a proof [for every case](every-case.md) took something as given.

A claim can rest on several. `totum --evidence FILE...` says which rest on what, and lists the paths of a claim that
[took cases](cases.md). It cannot know where a number came from if the program writes it with `exact` or `quantity`, or
takes the `.value` of a measured quantity outside a theorem, so use `measured` for what was measured.

## Laws and the library

A law is a function that says whether a concrete case obeys it. Its docstring is
required, and says what the law claims and when it applies:

```python
gases = use("gases")


@theorem
def squeezing_a_gas():
    return gases.boyle(quantity("1 atm"), quantity("2 L"), quantity("2 atm"), quantity("1 L"))
```

If the range of a law can be computed, state it too. It takes the same case as the law, and
its docstring names the range. Using the law outside it is an error, not `False`:

```python
def slow(energy, mass, speed):
    """The speed is below a tenth of the speed of light."""
    return speed * 10 < quantity("299792458 m/s")


@law(when=slow)
def newton_kinetic(energy, mass, speed):
    """The energy of motion is half the mass times the speed squared."""
    return energy == mass * speed**2 / 2
```

`use("gases")` looks for `gases.totum.py` beside your program first, then in every folder of
the library. Names that start with `_` stay private. The
[map of the world](https://github.com/tinyhumansai/totum/blob/main/docs/specs/world.md)
lists every program in the library, what it claims, and where it holds.

## Reductions

Much of science is compression. Nobody follows the light inside a body to learn what it weighs, because E = m
c^2 gives the same answer in one line. A reduction is such a formula, tied to the raw physics that it replaces:

```python
def let_it_fall(height):
    """Drop a stone and follow it in 1000 small steps until it lands."""
    speed, fallen, time = quantity("0 m/s"), quantity("0 m"), quantity("0 s")
    step = sqrt(height / quantity("9.8 m s^-2")) / 1000
    while fallen < height:
        speed += quantity("9.8 m s^-2") * step
        fallen += speed * step
        time += step
    return time


@reduction(of=let_it_fall, tried=[quantity("1 m"), quantity("80 m")], within=exact("0.001"))
def fall_time(height):
    """Without air, the time to fall grows as the square root of the height."""
    return sqrt(2 * height / quantity("9.8 m s^-2"))
```

- `of` is the raw physics. It takes the same case as the formula and works out the same number.
- `tried` lists cases. Each is worked out both ways when the program is checked, once.
- `within` is the most the two may differ, as a share of the raw answer, and at most `1 / 10`.
- `when` gives the range, as for a law.

If a case is further off than `within`, the program stops with an error. Afterwards `fall_time(height)` uses the
formula alone, and is an error outside its range. `fall_time.gap(height)` compares the two for another case,
even outside the range, and `fall_time.raw(height)` runs the raw physics.

`totum --reductions FILE...` says how far off each formula was, and how much time it saves:

```text
  reduction 'two_body_period': 5 cases tried, off by at most 3.2e-05, about 5,000 times faster
```

`within` is not added to the error of an answer. It was seen in the cases tried and is not a
guarantee for others, so a claim that uses a reduction says that it rests on one.

## Searching

A program can look for laws that nobody told it. `@question` lists the cases that decide, and
`record` keeps each guess with its fate:

```python
tried = record(hydrocarbons, "hydrocarbons.jsonl")
tried.try_claim("hydrogen <= 2 * carbon + 2")
```

A guess is text that compares two sums of products, and can never run code. It is `rejected` with the
case that breaks it, `undecided` if bounds overlap, or `holds` in the cases listed.
Checking such a program writes to its record, unless you use `totum --frozen`.
[Records of a search](records.md) specifies all of this.

## Worlds

Some questions are about what happens, and not only about what holds. A world has things in it, a
clock, and rules for how fast the things change.

`world()` makes one, `w.add` and `w.let` give it things and rules, and `@rule` writes a rule. The words, the
rules, and how good a world is are in [worlds](worlds.md).

## Limits

- `kept`, `rising`, and `reasons` give data, not proofs. An empty list does not show that nothing is kept
  or rises, and `rising` looks at only some sums; see [discovery](discovery.md).
- Totum takes laws as given. Testing a case against a law does not show that nature
  obeys it, and several laws are approximations, as their docstrings say.
- The raw physics behind a reduction is itself a model, such as molecules as hard balls. It may cut
  time or space into steps, and its bounds then do not cover the size of the steps.
- `simulate` fires the first reaction in the list whose reactants are all present.
  It has no rates, temperatures, or equilibria.
- A world knows no events, such as a collision, other than what its rules do at each tick.
- `turn` refuses numbers that would need over 256 fractions to write, such as a 1009th of a turn,
  or a 101st plus a 103rd. They would be too slow.
- `increases`, `mean_value`, and `taylor_bound` are for polynomials, waves, roots, quotients, `exp`, and `log`, where the proof shows that each denominator, each root, and each log has a value between the ends. They give an inequality and no point `c`, and no strict form. A root is refused at a point where it is zero. `show` does not look for the formula whose rate gives a claim: you write it.
- An `integral` is for polynomials and e to a power of them, with a separate path only for polynomials in `t`, `sin(t)`, and `cos(t)` on the exact rate map `t' = 1`. That path has only zero, fixed ordinary-angle, and whole-turn ends. With a log, a division, or a root, an integral has its value only between ends in a known order, where each of them has a value, and it does not move in a motion. Waves do not mix with any of these, no end is at infinity, there is no generic substitution, and an integral cannot be put in for another name. `abs_wave_integral` splits only at the half multiples of pi, takes no `t` in its factor, and gives a symbolic end a value only for an antiderivative that is zero where the wave is. `by_parts` is the only rule that lets an unknown change along an integral, and it leaves one of its two integrals open.
- `exact_log(2)` has no digits, so it is not compared with a decimal, and bounds on it are shown by hand. A
  time cannot be given as equal to it: see [the log of a number](exp-log.md#the-log-of-a-number).
- A power of an unknown that is not a whole number or a half is `exp` of a `log`, so its base has to be shown above
  zero, and `(-1) ** n` is refused for a whole `n`. Six of its laws need a hint: see [a power that is not a whole number](exp-log.md#a-power-that-is-not-a-whole-number).
- `least` and `greatest` are of finitely many written-out polynomials in unknowns. There is no set type, no
  index range with a symbolic length, and no change of a least; it cannot be put in for another name.
- A drawing has no distances or angles. It cannot show a bond shared by three atoms, as in
  diborane, or handedness other than at an atom with four neighbours or three and a lone pair.
- Two molecules that differ only in where their double bonds are count as one.
- InChI gives an amino acid and its form with a charge at each end the same text, so
  `read_inchi` gives the one with the fewest charges.
- Masses use the abridged IUPAC standard atomic weights and neglect the mass of
  electrons that ions gain or lose.
- `balance` fails if the coefficients are not unique up to scale.
- A program is checked by `totum`, which gives it Totum's names. `python file.totum.py` does not, unless
  the program starts with `from totum import *`. Ruff and editors cannot see the given names either, so
  a misspelt one is found when the checker runs the program.
- A sequence is letters, not atoms. `read_genotypes` reads only the raw files of 23andMe and AncestryDNA,
  and does not move positions from one reference genome to another.
