---
description: What the language does not do, and where each word stops.
---

# Limits

## Limits

- `kept`, `rising`, and `reasons` give data, not proofs. An empty list does not show that nothing is kept
  or rises, and `rising` looks at only some sums; see [discovery](../discovery.md).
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
  time cannot be given as equal to it: see [the log of a number](../exp-log.md#the-log-of-a-number).
- A power of an unknown that is not a whole number or a half is `exp` of a `log`, so its base has to be shown above
  zero, and `(-1) ** n` is refused for a whole `n`. Six of its laws need a hint: see [a power that is not a whole number](../exp-log.md#a-power-that-is-not-a-whole-number).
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
