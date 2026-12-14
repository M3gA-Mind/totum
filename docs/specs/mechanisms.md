---
description: Describe a kind of reaction by its atoms and electron moves, and get every reaction of that kind that some molecules can have.
---

# Kinds of reactions

A `mechanism` says which atoms take part in a kind of reaction, and where their electrons go. Give it
molecules, and it answers with every reaction of that kind that they can have. You never write the
products. They follow from counting the electrons that moved, so no atom, electron, or charge is lost.
[ADR 15](../adr/0015-describe-kinds-of-reactions.md) says why it works this way.

```python totum
# Hydroxide, a carbon with four bonds, and a halogen that leaves.
hydroxide, carbon, leaving = site(O, charge=-1), site(C, joined=4), site(Cl, Br, I)
substitution = mechanism(
    (hydroxide, carbon - leaving),
    arrow(hydroxide, hydroxide - carbon),  # a pair of O makes a bond
    arrow(carbon - leaving, leaving),  # the old bond leaves with its pair
    flips=carbon,
)


@theorem
def hydroxide_takes_the_place_of_bromide():
    """Hydroxide and bromomethane give methanol and a bromide ion."""
    (found,) = substitution(ion(O(H, charge=-1)), molecule(C(H * 3) - Br))
    return found.products == methanol + ion(Br, -1)
```

## Sites

`site(Cl, Br, I)` is one atom that takes part, of any of these elements. An element stands for all its
isotopes. Without more, the atom has no charge and no unpaired electron.

| Word | What it asks of the atom |
| --- | --- |
| `charge=-1` | this charge |
| `unpaired=1` | this many unpaired electrons |
| `joined=4` | this many atoms joined to it |
| `hydrogens=1` | this many of them are hydrogen |

Join sites as the atoms are joined in the molecule, as in `carbon - double - oxygen`. Sites that are not
joined in the description must not be joined in the molecule either.

## Arrows

An arrow moves a pair of electrons, or a single one with `electrons=1`. It runs between an atom and one
of its bonds, or between two bonds of one atom:

| Arrow | What it does |
| --- | --- |
| `arrow(a, a - b)` | a pair of `a` makes a bond to `b` |
| `arrow(a - b, b)` | the bond breaks, and `b` keeps the pair |
| `arrow(a - b, b - c)` | the bond moves along |

Each atom counts as having half of what it shares, which decides its charge.

## One molecule, many drawings

A benzene ring can be drawn with its double bonds in two places, and the charge of an allyl cation at
either end. Such drawings are equal, so they must react alike. A mechanism goes through every standard
drawing: those with the fewest charges, and among them the fewest bonds beyond the eight electrons around
an atom. So a bromide joins `C[CH+]C=C` at both ends, whichever end you drew the charge at:

| Drawing | What else it finds |
| --- | --- |
| `Cc1ccccc1C` | both sets of double bonds |
| `CC(=O)[O-]` | a minus on either O |
| `[O-]c1ccccc1` | a minus on O, or on three of the carbons |
| `CC=[OH+]` | a plus on the C, which then has only six electrons |
| `C=CC=C` | nothing: the double bond in the middle would need two charges |

The fourth row is on purpose, though most books prefer the drawing in which every atom has eight. When
chloride leaves `COCCl`, the cation that is left is drawn `CO[CH2+]`, and the next step must take it. So
`site(C, charge=1)` also matches the carbon of guanidinium, `NC(N)=[NH2+]`. That a bromide can join there
is possible on paper, and says nothing about whether it does.

The side of a double bond is kept where the bond stays. In `C/C=C/[CH-]CC`, a proton at the marked end
leaves hex-2-ene with its side. One at the other end gives hex-3-ene, whose double bond is a new one, so
no side is stated. In `C/C=C/[CH-]C` both ends give pent-2-ene, once with its side and once without.
Nothing says whether they are the same, so this is refused, and the error shows the ion to draw instead:
`CC=C[CH-]C`, without the side. Marks that are not in the way stay. An atom with a hand keeps it
whichever drawing is used, as the same atoms stay around it.

## Hands

An atom with a [hand](language/chemistry.md#bonds) that has one neighbour replaced loses it, since the
new one may come from either side. Name the atom in `flips` if the new neighbour comes from the side
opposite to the old one, or in `keeps` if it takes the same place.

## What comes back

A tuple of reactions, all different and balanced. Every product is counted again: the electrons on each
atom and in each bond must be those of the start, moved as the arrows say. Where the sites were placed is
checked again too, apart from the search that placed them. The tuple is empty if the molecules do not
have the sites. Each molecule that you give takes part in each of the reactions. Several steps are
several mechanisms, each fed with what the last one made.

## What is refused

When the mechanism is written:

- arrows that cancel, so that nothing changes;
- joined sites that no arrow reaches, as their molecule would take no part;
- a bond left with part of a pair, or with more than three pairs.

When it is given molecules:

- a formula without drawn bonds, unless it is a single atom;
- a lone atom with an odd electron that is not stated, such as `Cl` for `Cl(unpaired=1)`;
- a drawing with more charges than the molecule needs, such as `[CH2+][CH2-]` for ethylene. The error
  shows one to use instead: `CS(C)=O` for `C[S+](C)[O-]`;
- two products that may be the same, when only one of them says a hand or a side;
- an atom that gives electrons that it does not have. One such place in a molecule stops the whole call,
  even if other places are fine. The error names the site, so that you can say more of it;
- a product whose atoms cannot form their bonds.

## Limits

- It says what is possible, and not what happens. Which product wins is for laws with measurements, such
  as those of `reaction_kinds` and `competing_products` in the library.
- Rings that are joined can have very many drawings. Over 4,000 are too many to try, as for C60 or 13
  benzene rings in a row. A neutral molecule with such a part is refused only if a site could be on that
  part: leave out rings that take no part, or say more of the site, such as `joined=4`. One with a charge
  or an unpaired electron is always refused, as that could be anywhere. Rings kept apart by a CH2 are
  counted apart.
- A metal, its charge, and its bonds are taken as drawn, as no rule says how else they could be.
- It does not say from which side something adds to a double bond, or on which side the groups of a new
  double bond are.
- Which electrons of a metal bond is not known, so all outside its noble gas core count as its own. It may
  be let give a pair that it would hold on to.
