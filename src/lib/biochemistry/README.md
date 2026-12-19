# biochemistry

The chemistry of life that can be checked: the small molecules a cell burns sugar with, the pathways
they go through, and the energy of each, counted in ATP. It builds on `chemistry` (`conservation`)
and `bulk` (`thermodynamics`). Cells, organisms, and what a genome does are outside it
([ADR 51](../../../docs/adr/0051-describe-the-chemistry-of-life.md)).

| Program | What it claims |
| --- | --- |
| [`metabolites`](metabolites.totum.py) | Glucose, the molecules of glycolysis, ATP, ADP, NAD+, and NADH, each drawn as the ion it mostly is in a cell, and each held against PubChem's formula. |
| [`pathways`](pathways.totum.py) | A pathway adds up to one reaction. The ten steps of glycolysis each balance, and make the net reaction of the textbooks: 2 ATP and 2 NADH for each glucose. |
| [`enzymes`](enzymes.totum.py) | Measured glucokinase turnover and Michaelis constant at 25 °C and pH 7.6 in *E. coli* K-12. A certificate compares their ratio to the diffusion limit in the equal-sphere model of water. Unlisted rates raise an error. |
| [`bioenergetics`](bioenergetics.totum.py) | Splitting ATP gives up energy, more so at the concentrations of a cell; glycolysis still runs after making 2 ATP, and frees under a tenth of what burning glucose does. Energies from eQuilibrator. |
