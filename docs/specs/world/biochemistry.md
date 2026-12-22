---
description: The biochemistry layer of the world map: what each program claims, where it holds, and what lies deeper.
---
# The world: biochemistry

This page is part of [the world](../world.md), which says [how to read it](../world.md#how-to-read-it). The programs are in [`src/lib/biochemistry/`](../../../src/lib/biochemistry).

## Biochemistry

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `metabolites` | glucose, the sugar phosphates and acids of glycolysis, pyruvate, lactate, ATP, ADP, phosphate, NAD+, and NADH, each drawn as the ion that textbooks write near pH 7 | each is PubChem's molecule less the protons of its charge; NADH is NAD+ with a hydride | one charged form for each, not the mixture of forms in a cell | - | defined |
| `pathways` | reactions in a row, and the one reaction they add up to; glycolysis, and lactate from pyruvate | each step keeps its atoms and charge; the net reaction is the sum of the steps, as textbooks write it; glycolysis makes 2 ATP and 2 NADH; glucose burns with 6 O2 | the steps are the ones listed; nothing about rates, enzymes, or other routes in a cell | `conservation` | defined |
| `enzymes` | measured glucokinase turnover and glucose Michaelis constant for Escherichia coli K-12 | the whole kcat/Km interval lies below the equal-sphere diffusion limit | the assay is at 25 °C and pH 7.6. The diffusion law uses a neutral substrate and positive specificity, viscosity, and absolute temperature. Unlisted turnovers are refused | `catalysts`, `metabolites` | defined |
| `bioenergetics` | ATP, and the Gibbs energy of reactions and pathways | a reaction goes forwards only if its Gibbs energy falls; splitting ATP falls, more at 1 mM; mass action; glycolysis runs after making 2 ATP, and frees under a tenth of what burning glucose does | eQuilibrator's estimates at pH 7.5, pMg 3, ionic strength 0.25 M, and 298.15 K, at the concentrations given | `thermodynamics`, `sources` | defined |
