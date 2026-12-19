# Cells

Gene-to-reaction rules with cited enzyme assignments, mathematical models of metabolic reactions, and hypothetical tumour cell populations.
The model assumptions determine the claims in this folder. See the [limits of cell models](../../../docs/specs/cell-model-limits.md)
for how to read those claims and for the [walkthrough from ADH1 to a network certificate](../../../docs/specs/cell-model-limits.md#gene-rules-and-their-evidence).

| Program | What it claims |
| --- | --- |
| [`cells_gene_reactions`](cells_gene_reactions.totum.py) | The public baker’s yeast ADH1 coding sequence spells the cited protein. Given the cited enzyme activity, the gene enables ethanol oxidation in the model. |
| [`tumour_populations`](tumour_populations.totum.py) | Under unequal losses the resistant share cannot fall. A seeded, balanced substrate vessel preserves the conditions for recovery after treatment stops. A later onset reduces the integral of a constant signal up to the same observation time. |
| [`cells_metabolism`](cells_metabolism.totum.py) | Every flux of the glycolysis network conserves the adenylate pool, the NAD pool, and total phosphorus when only glucose and pyruvate cross the boundary. Glucose uptake and pyruvate secretion account for the carbon flux. An ATP exchange lets the adenylate pool shrink during a transient and is blocked at steady state. The lactate fermentation network can supply at most two ATP per glucose. |
| [`core_metabolites`](core_metabolites.totum.py) | Draws the species in the archived E. coli core and checks their formulas and charges. |
| [`ecoli_core`](ecoli_core.totum.py) | Reuses the glycolysis reactions in a cited E. coli K-12 core. It proves conserved pools and a D-lactate yield ceiling. Removing ammonium uptake blocks net L-glutamate production. On an aerobic glucose model medium, five model genes are essential for the biomass objective. |
| [`cells_growth`](cells_growth.totum.py) | At positive steady biomass, net growth equals dilution. Glucose uptake caps biomass production by carbon balance. Monod and Pirt are empirical fits. |
| [`cells_populations`](cells_populations.totum.py) | Biomass stays nonnegative and within the shared medium's supply. It approaches a positive equilibrium or washes out. Gompertz and logistic fits describe LM2-4 breast carcinoma xenograft growth. |

## E. coli core metabolism

Load `use("ecoli_core")` to inspect the network as `core_network`, its column labels as
`reaction_ids`, and the source of each column in `reaction_sources`. A label ending in
`_reverse` is the reverse direction of the cited reaction. The hypothetical media cap
exchange fluxes in mmol/s. [Exact ranges](../../../docs/specs/ranges/chemistry-and-life.md#e-coli-core-network).

## Growth after a single gene deletion

Read `use("ecoli_core").essential_genes` for the five genes required to produce any biomass
in the aerobic glucose model medium. The `growth_network` uses the published biomass column
alongside the same metabolic reactions used by the chemical network. Each file row in
`ecoli_core_growth_witnesses.csv` supplies a sparse optimum witness for the intact model or
one distinct set of deleted columns. Omitted coordinates are zero. The checker reconstructs
both LPs from the program and validates the exact witnesses before accepting the result.

The [Keio comparison](../../../examples/experiments/keio_glucose.totum.py) runs separately
and prints agreement counts and all discrepancies. The screen was performed with BW25113.
The modeled reaction rules describe MG1655.


## Growth in a chemostat

A chemostat is a vessel fed and drained continuously. This model keeps its volume fixed, mixes
it uniformly, and assumes cell-free feed and no cell retention. The balance is
`biomass_change = biomass * (net_growth - dilution)`. At positive steady biomass, Totum certifies
that net growth equals dilution for every admissible case. It also checks washout, where all biomass
is gone and the balance vanishes even with unequal rates.

With glucose as the sole carbon input and no net accumulation of carbon, each mole of glucose makes
at most six moles of carbon available for biomass. Other carbon outflow can only lower the biomass
yield. For aerobic, glucose-limited laboratory E. coli K-12 MG1655 at 37 °C, pH 7, and dilution
0.2 per hour, Folsom and Carlson report a biomass carbon mass fraction of 47.26% with a standard
error of 2.19 percentage points. With this input the carbon ceiling is about 0.85 g dry biomass per
g glucose, with a Totum interval inside 0.70–0.99. Sauer et al. independently report 0.40 g/g from
biomass and glucose readings at the same strain, temperature, pH, and dilution. Their table gives
no measurement uncertainty. The comparison allows for its printed precision. It checks a ceiling
and leaves the actual partition of carbon between biomass and waste to the experiment.
[Folsom and Carlson 2015, Table 2](https://doi.org/10.1099/mic.0.000118),
[Sauer et al. 1999, Table 2](https://doi.org/10.1128/JB.181.21.6679-6688.1999).

The modified Monod curve uses `s = glucose - 12 µg/L` and evaluates `µ = µmax * s / (Ks + s)`.
For aerobic glucose-limited MG1655 at 37 °C and pH 7, Franchini et al. report µmax of
0.63 ± 0.01 per hour and Ks of 0.54 ± 0.12 mg/L. The fit accepts residual glucose at or above the
adopted minimum. Monod's original 1949 figure gives a different calibration, expressed in divisions
per hour for an unspecified E. coli strain. [Franchini et al. 2015, Table 1](https://doi.org/10.1371/journal.pone.0133793),
[Monod 1949, Fig. 4](https://doi.org/10.1146/annurev.mi.03.100149.002103).

Pirt's specific uptake is `q = µ / Y + m`. Esquerré et al. report a maintenance intercept
of 0.35 mmol glucose per gram dry biomass per hour and a fitted yield parameter of 76.2 g dry
biomass per mole of glucose for the same laboratory strain and nominal temperature and pH.
The program restricts the fit to the 0.10–0.40 per hour chemostat span. Pirt's original coefficients
were specific to their culture conditions. The Pirt CSV records the printed growth rates and the glucose-uptake markers digitized to
one decimal place from Figure 1. The Monod CSV records the batch maximum and the chemostat
dilution used in calibration. The paper does not tabulate the residual glucose replicates.
Totum refuses comparisons against the recorded inputs and responses in a theorem. Parameter precision and fit
provenance give no bound on prediction error. [Pirt 1965](https://doi.org/10.1098/rspb.1965.0069),
[Esquerré et al. 2014, Fig. 1](https://doi.org/10.1093/nar/gkt1150).

Scott and Hwa's proteome-allocation relations are empirical. A resource-allocation model explains
the form of the relationships under its assumptions. Its slopes and offsets still require
measurements. This program leaves those relations for separate fits.
[Scott and Hwa 2011](https://doi.org/10.1016/j.copbio.2011.04.014).

## Populations on a shared medium

```python
cells = use("cells_populations")
assert cells.medium_rates(1, 2, 3, 2, 1, 1) == (2, -2)
```

The arguments are biomass, substrate, substrate concentration in the feed, uptake coefficient,
death rate, and dilution rate. The result gives the biomass rate first and the substrate rate
second. Biomass and substrate use a common normalized resource unit. In this example division
adds four units of biomass, death recycles one, and dilution removes one. The net substrate
rate accounts for uptake, recycling, and a feed concentration one unit above the vessel's.

The vessel tracks substrate concentration over time. The [glycolysis medium](cells_metabolism.totum.py)
specifies permitted exchange fluxes. Converting a vessel concentration to a flux bound would
require a flow and a conversion from the normalized resource unit.

The model assumes a fixed-volume, well-mixed vessel with cell-free feed, linear uptake, unit
conversion yield, and immediate recycling of dead biomass. If the total starts at the feed
concentration, the total stays there. Biomass and substrate stay nonnegative, so neither
can exceed the feed concentration. On that conserved total the two rates reduce exactly to
one polynomial equation for biomass. The break-even substrate is (death + dilution) / uptake. A seeded vessel settles
to biomass equal to feed minus break-even when that difference is positive. At or below
break-even, the biomass tends to zero and the substrate tends to feed. With no initial
biomass, the vessel stays cell-free at any feed concentration.

Use `cells.gompertz_tumour_volume(time)` or `cells.logistic_tumour_volume(time)` for the
empirical curves fitted to LM2-4 breast carcinoma xenograft volumes in female SCID mice.
Pass a time such as `quantity("20 day")` measured from implantation. Both functions accept
days 18 through 38 inclusive, the observed span in five breast tumour experiments with
34 animals. The study fixed starting volume at
1 mm³ for both models. The CSV records that starting volume and the reported median fit
coefficients. The Gompertz coefficients have inter-animal coefficients of variation of
18.4% and 26.4%. The logistic capacity and growth coefficient have coefficients of variation
of 31.4% and 10.2%. The logistic model fit these data poorly and the authors excluded it
from forecasting. Neither curve has a prediction error bound. [Benzekry et al. 2014, equations 2 and 4 and Table 4](https://doi.org/10.1371/journal.pcbi.1003800).

## Mixed populations under treatment

```python totum
mixed = use("tumour_populations")
assert mixed.mixed_medium_rates(1, 1, 3, 5, 1, 1, 1, 3, 2) == (-2, -1, 3)
assert mixed.mixed_medium_rates(1, 1, 3, 5, 1, 1, 1, 0, 0) == (1, 1, -2)
```

Pass sensitive biomass, resistant biomass, substrate, feed, uptake, basal death, dilution,
and the extra death rates for sensitive and resistant cells in that order. The result
lists the rates of change for the two biomasses and the substrate. Both lines use the
same vessel state. The first uses extra deaths of 3 and 2 per unit time, and the second
sets both extra deaths to zero as at a treatment stop.

Each population grows at the same per-cell rate from the shared substrate. The model
starts with both types present and uses equal baseline growth and death, so resistance
carries no baseline fitness cost. There is no mutation or switching between types. This
is a deterministic model of selection among pre-existing cells. Strobl and colleagues
also use two competing cell types and study how an optional resistance cost changes the
dynamics. McGehee and Mori model treatment as an added loss to sensitive cells.
[Strobl et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8455086/),
[McGehee and Mori](https://doi.org/10.1038/s41540-024-00461-2).

Deaths recycle biomass into the substrate. The total of the three pools stays equal to
the feed if it starts there. While extra losses are on, the common growth term cancels
from the change in resistant share. The resistant share cannot fall if the sensitive
extra loss is at least as large, even while both biomasses are falling.

Every finite stop preserves positive populations and the balanced resource total from
the start of treatment. The three pools carry through the switch unchanged in value.
With both extra losses removed, total biomass approaches the untreated equilibrium,
feed minus (basal death + dilution) / uptake, if feed is above break-even. The proof
follows the total biomass and reconstructs all three pools using the balanced feed
total and the resistant share at the switch, which stays fixed during recovery. If biomass started
below the untreated equilibrium, treatment preserves that deficit and the return is
regrowth from below. The existing fixed-capacity model uses a normalized logistic
equation with no substrate state.

The timing theorem integrates a positive constant signal from each onset through the
same observation time. The earlier onset adds exactly the signal level times the delay.
These statements concern a hypothetical vessel and signal. See the
[limits of cell models](../../../docs/specs/cell-model-limits.md).
