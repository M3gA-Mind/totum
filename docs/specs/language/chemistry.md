---
description: Draw a molecule, write a reaction, and use the common molecules that come ready.
---

# Chemistry

This page shows how to write a molecule, a reaction, and the bonds between atoms, and which common molecules
come ready to use. Read it first if you want to check a reaction or a structure. It is part of
[the language reference](../language.md).

Chemistry is built from variables. Every element is one, named by its symbol, so a typo is an undefined name.
Here is the shortest useful program, which balances and weighs without any bonds:

```python totum
@theorem
def methane_burns_without_loss():
    """Mass is kept when methane burns."""
    burn = reaction(
        molecule(C + H * 4) + 2 * molecule(O * 2) >> molecule(C + O * 2) + 2 * molecule(H * 2 + O)
    )
    return mass(burn.reactants) == mass(burn.products)
```

## Formulas and substances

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

A count, a charge, an isotope, and a power are whole numbers.
takes them for 1 and 0: `H * True`, `ion(S + O * 4, True)`, and `quantity("2 m") ** True` raise `ChemError`.

A formula is enough to balance and weigh. It does not tell isomers apart: two formulas are equal when they
have the same atoms and charge, in any order. To say more, draw the bonds.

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

Draw every hydrogen. An atom that cannot form its bonds is an error, so a forgotten hydrogen is found.
Metals such as iron are not checked, because no simple rule covers them.

Two drawings are equal when they show the same molecule, however each was written. Their atoms must be joined
alike, with the same net charge, unpaired electrons, and hands. Where the double bonds and charges are drawn
does not matter, so both drawings of benzene are equal. Moving a hydrogen does matter.

Two comparisons are errors, because the answer is not known:

- A formula with a drawing that has the same atoms. Compare `formula(...)` of both instead.
- Two drawings that differ only in that one states a hand or side. `same_bonds(x, y)` compares
  them without it.

`read_smiles("CCO")` and `read_inchi("InChI=1S/...")` read molecules from databases, and `write_smiles(x)`
writes one. They refuse what they cannot read exactly, such as several substances in one line. One molecule
has many SMILES, so compare molecules, not their text.

## Kinds of reactions

A [`mechanism`](../mechanisms.md) says which atoms react and where their electrons go. It finds the products.
The words are `site`, `arrow`, and `mechanism`, in [the vocabulary](vocabulary.md#chemistry).

## Ready-made molecules

Common molecules are ready to use, such as `water`, `methane`, and `glucose`:

| Kind | Names |
| --- | --- |
| Elements | `hydrogen`, `nitrogen`, `oxygen`, `ozone`, `fluorine`, `chlorine`, `bromine`, `iodine` |
| Small molecules | `water`, `hydrogen_peroxide`, `carbon_monoxide`, `carbon_dioxide`, `ammonia`, `nitric_oxide`, `nitrogen_dioxide`, `nitrous_oxide`, `sulfur_dioxide`, `sulfur_trioxide`, `hydrogen_sulfide` |
| Acids | `hydrogen_fluoride`, `hydrogen_chloride`, `nitric_acid`, `sulfuric_acid`, `phosphoric_acid`, `carbonic_acid`, `acetic_acid` |
| Fuels and solvents | `methane`, `ethane`, `propane`, `butane`, `isobutane`, `ethylene`, `acetylene`, `benzene`, `methanol`, `ethanol`, `acetone`, `formaldehyde` |
| Life and medicine | `glucose`, `sucrose`, `urea`, `caffeine`, `aspirin` |

`oxygen` is the molecule O2, and `O` is one atom. Each is drawn with its bonds, so `water == H - O - H` is
true and `water == H * 2 + O` is an error. `glucose` is the most common form in water,
beta-D-glucopyranose. A program can give any of these names its own meaning.

Results print as ordinary formulas, such as `CH4 + 2 O2 -> CO2 + 2 H2O`. A program cannot be written that
way: apart from `read_smiles` and `read_inchi`, text is not accepted where chemistry is expected.

## Sequences and genomes

`dna("ATG")`, `rna("AUG")`, and `protein("MAL")` hold a strand or a protein as its letters. They refuse any
letter that is not exactly one base or one amino acid. `read_fasta(path, dna)` reads a FASTA file.
`read_gene_set(path, dna)` reads an annotated gene table with a stated reference build.
`read_genotypes(path)` reads the raw genotypes that 23andMe and AncestryDNA give their customers, and never
shows one in a message. What the letters mean is in the library. [Sequences and genomes](../sequences.md)
has the rest.
