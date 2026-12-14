---
description: Every word a program is given, in one table, with what each returns.
---

# Vocabulary

## Vocabulary

Every word a program is given, with what it returns. A function that takes a substance or mixture also
takes a formula or drawing, as in `mass(H * 2 + O)`. [Values](../values.md) says what kind each result is,
and what can be read from it.

| Name | Result |
| --- | --- |
| `molecule(atoms)`, `ion(atoms, charge)` | a substance; a drawing gives its own charge |
| `formula(x)` | what a substance is made of, without its bonds |
| `same_bonds(x, y)` | whether two drawings have the same bonds, ignoring hands and sides |
| `read_smiles(text)`, `read_inchi(text)` | a substance from a database |
| `dna(text)`, `rna(text)`, `protein(text)`, `read_fasta(path, kind)` | a strand or a protein as its letters, and a [FASTA file](../sequences.md) of them |
| `read_genotypes(path)`, `read_genotypes(path, build=...)` | a person's [genotypes](../sequences.md#genomes), looked up by rsid: `genome["rs671"].alleles` |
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
| `sorry(why)` | stands in for a step of a proof that is [still missing](../sorry.md) |
| `unknown(name, unit)`, `given(x > y)`, `show(x > y)`, `change(x, rates)`, `lasts(rates, always)`, `event(steps, when)`, `happens(goal, rates, counts_down, by)`, `hits(level, rates, rising_by, clock, deadline)`, `settles(formula, rates, at, within, never_below)`, `gronwall(g, rates, grows_by, adds, starts_below, growth, total)`, `lift_angle(x, z, rates, theta, throughout)`, `joined(theorems, rates, always, once)`, `repeats(steps, start, keeps, using=[earlier])`, `for_each_n(count, claim, each, large)`, `geometric_sum(ratio, first)`, `power_series_tail(point, size, shrink, majorant, coefficient, power, power_size)` | proofs [for every case](../every-case.md), and after any number of steps; `hits` shows a [first hit](../first-hits.md), and by when; an `if` on unknowns [takes cases](../cases.md) |
| `increases(F, by=u, start=a, end=b)`, `mean_value(f, by=u, start=a, end=b, lower=m, upper=M)`, `taylor_bound(f, by=u, at=a, end=b, order=n, bound=M)` | claims that a formula does not fall on an interval, the [mean value theorem](../intervals.md) as an inequality, and the Taylor remainder bound; the formula is a polynomial, or has waves, roots, division, `exp`, and `log` in it where each has a value between the ends; the bound on the derivative is shown for a `u` between the ends, not taken |
| `along_segment(f, [x, y], [a, b], [c, d], by=t)` | `f` at the point `(a, b) + t * ((c, d) - (a, b))`, as a formula of `t`, so that `increases`, `mean_value`, and `taylor_bound` from 0 to 1 are about `f` between two points |
| `vector(x, y, z)`, `matrix([a, b], [c, d])`, `dot(u, v)`, `cross(u, v)`, `norm_squared(u)`, `det(m)`, `transpose(m)`, `m @ v` | [fixed-size vectors and matrices](../vectors.md), written out as the scalar formulas they stand for |
| `integral(F, rates, by=x, start=a, end=b)` | the definite integral of how fast the exhibited `F` changes along `rates`, from `a` to `b`, by [FTC part 2](../integrals.md); `F` is a polynomial in `x` and fixed names, with e to a power of these, or in the narrow fragment `x`, `sin(x)`, `cos(x)` and fixed ordinary coefficients; with a log, a division, or a root it needs the order of its ends and a value at each point between them |
| `by_parts(u, v, rates, by=x, start=a, end=b, at_start=[(e, e_a)], at_end=[(e, e_b)])` | integration by parts: the open integral of `u v'` and the integral of `u' v`, whose value is `[u v]` at the ends less the first; see [integrals](../integrals/by-parts.md) |
| `abs_wave_integral(F, rates, by=t, wave=sin(t), start=a, end=b, factor=P)` | the integral of `P * \|sin t\|` or `P * \|cos t\|`, split where the wave changes sign, with `F` changing at `P * wave`; `F=None` gives a window with no value, bounded by another by [the window rule](../integrals/waves.md) |
| `least(a, b, c)`, `greatest(a, b, c)` | the least, or the greatest, of finitely many written-out polynomials in unknowns: a number that is one of them and not above (or below) any of them, as in [finite sets](../finite-sets.md); only for claims about numbers |
| `kept(rates)`, `rising(rates, during)`, `reasons(rates, always, start)` | [searches](../discovery.md) for what a motion never changes, and for why something lasts |
| `reaches(rates, start, goal, within)`, `arrival(rates, start, goal, within)` | [follows](../orbits.md) every motion from a box to a goal, with a bound on each error; `reaches` shows it, while `arrival` only gives the bounds, which show nothing until they are passed to `reaches` |
| `encloses(rates, start, time, goal, always)`, `enclosure(rates, start, time, of)` | [holds](../flows.md) the one motion from an exact start in boxes for a stretch of time, with that it exists and is the only one; `enclosure` only gives the bounds |
| `comes_back(theorem, rates, clock)` | [shows](../rounds.md) that a motion goes round for ever, from a theorem that it is back exactly where it began at a later moment |
| `assert x == y` | checks one line, without a name |
| `quantity(text)` | an exact number with a unit, such as `quantity("8.314 J/mol/K")` |
| `measured(text, source)` | a measured number, such as `measured("9.1093837139(28)e-31 kg", "CODATA 2022")` |
| `agrees(x, y)` | whether two quantities could be equal, given their errors |
| `agrees(x, y, within=z)` | the same, if their errors together are at most `z` |
| `with digits(n):` | keeps `n` digits of inexact numbers, from 48 to 3000, instead of 48 |
| `sqrt(x)` | square root; also of a quantity whose unit is a square |
| `exp(x)`, `log(x)` | e to a power, and the natural logarithm. Of an unknown, `exp(x)` has any `x` without a unit, and `log(x)` is made only where `x > 0` is shown: [exp and log of an unknown](../exp-log.md) |
| `x ** y` | a power. A whole number as the power is the product. Of an unknown, a half is `sqrt`, and any other power is `exp(y * log(x))`, for a base that is shown above zero: [a power that is not a whole number](../exp-log/powers.md) |
| `exact_log(n)` | the natural logarithm of an exact number above zero, with no digits, for proofs: `exact_log(2) / k` is a half-life. `log(2)` has digits and a bound: [the log of a number](../exp-log/exact-log.md) |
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
