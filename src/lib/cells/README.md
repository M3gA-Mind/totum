# Cells

Mathematical models of metabolic reactions and hypothetical tumour cell populations.
The model assumptions determine the claims in this folder. See the [limits of cell models](../../../docs/specs/cell-model-limits.md)
for how to read those claims.

The tumour equations use a shared capacity and equal per-cell growth as assumptions. Mathematical
oncology studies related competition models with distinct growth rates and competition
coefficients. [McGehee and Mori 2024](https://doi.org/10.1038/s41540-024-00461-2).

| Program | What it claims |
| --- | --- |
| [`tumour_populations`](tumour_populations.totum.py) | Positive populations that start below capacity stay positive and bounded; the less affected population’s share cannot fall under unequal losses; growth without losses approaches capacity from below; a later onset reduces the integral of a constant signal up to the same observation time. |
| [`cells_metabolism`](cells_metabolism.totum.py) | Every flux of the glycolysis network conserves the adenylate pool, the NAD pool, and total phosphorus when only glucose and pyruvate cross the boundary. Glucose uptake and pyruvate secretion account for the carbon flux. An ATP exchange lets the adenylate pool shrink. |
