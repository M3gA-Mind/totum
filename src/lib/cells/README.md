# Cells

Gene-to-reaction rules with cited enzyme assignments, mathematical models of metabolic reactions, and hypothetical tumour cell populations.
The model assumptions determine the claims in this folder. See the [limits of cell models](../../../docs/specs/cell-model-limits.md)
for how to read those claims.

The tumour equations use a shared capacity and equal per-cell growth as assumptions. Mathematical
oncology studies related competition models with distinct growth rates and competition
coefficients. [McGehee and Mori 2024](https://doi.org/10.1038/s41540-024-00461-2).

| Program | What it claims |
| --- | --- |
| [`cells_gene_reactions`](cells_gene_reactions.totum.py) | The public baker’s yeast ADH1 coding sequence spells the cited protein. Given the cited enzyme activity, the gene enables ethanol oxidation in the model. |
| [`tumour_populations`](tumour_populations.totum.py) | Positive populations that start below capacity stay positive and bounded; the less affected population’s share cannot fall under unequal losses; growth without losses approaches capacity from below; a later onset reduces the integral of a constant signal up to the same observation time. |
| [`cells_metabolism`](cells_metabolism.totum.py) | Every flux of the glycolysis network conserves the adenylate pool, the NAD pool, and total phosphorus when only glucose and pyruvate cross the boundary. Glucose uptake and pyruvate secretion account for the carbon flux. An ATP exchange lets the adenylate pool shrink during a transient and is blocked at steady state. The lactate fermentation network can supply at most two ATP per glucose. |
| [`core_metabolites`](core_metabolites.totum.py) | Draws the species in the archived E. coli core and checks their formulas and charges. |
| [`ecoli_core`](ecoli_core.totum.py) | Reuses the glycolysis reactions in a cited E. coli K-12 core. It proves conserved pools and a D-lactate yield ceiling. Removing ammonium uptake blocks net L-glutamate production. |

Load `use("ecoli_core")` to inspect the network as `core_network`, its column labels as
`reaction_ids`, and the source of each column in `reaction_sources`. A label ending in
`_reverse` is the reverse direction of the cited reaction. The hypothetical media cap
exchange fluxes in mmol/s. [Exact ranges](../../../docs/specs/ranges.md).
