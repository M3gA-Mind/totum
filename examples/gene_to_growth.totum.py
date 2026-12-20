"""Follow baker's yeast ADH1 from reference DNA to growth in a two-reaction model.

The medium and biomass drain are illustrative. Here growth means the rate of a formal
drain that takes acetaldehyde as its only input.
"""

cells = use("cells_gene_reactions")
code = use("genetic_code")
metabolites = use("metabolites")

gene = "ADH1"
rule = cells.adh1_rule
oxidation = cells.ethanol_oxidation
annotation = cells.adh1_annotation
evidence = cells.gene_reaction_data(
    oxidation, rule, {gene: cells.adh1_gene}, {gene: annotation}, code.standard
)

# Copy coefficients from the same balanced reaction named in the annotation.
names = {
    ethanol: "ethanol",
    metabolites.nad: "NAD+",
    read_smiles("CC=O"): "acetaldehyde",
    metabolites.nadh: "NADH",
    metabolites.proton: "proton",
}
oxidation_column = tuple(
    {names[species]: count for species, count in side.amounts.items()}
    for side in (oxidation.reactants, oxidation.products)
)

rate = quantity("1 mmol/s")
bath = medium(
    "ethanol and NAD+ feed",
    [
        exchange("ethanol", taken_up=rate),
        exchange("NAD+", taken_up=rate),
        exchange("NADH", given_off=rate),
        exchange("proton", given_off=rate),
        exchange("biomass", given_off=rate),
    ],
)
model = network(
    [oxidation_column, ({"acetaldehyde": 1}, {"biomass": 1})],
    gene_rules={0: rule},
    objective={1: 1},
)


@theorem
def adh1_enables_ethanol_oxidation():
    """Replay the translation and the gene rule with the enzyme activity as a cited premise."""
    return show_gene_reaction(evidence, enabled=True)


@theorem
def adh1_is_needed_for_model_growth():
    """Compare the attained positive intact maximum with the zero knockout maximum."""
    return essential(model, bath, gene)


@theorem
def growth_demand_is_infeasible_without_adh1():
    """Require flux through the retained biomass drain to get a Farkas certificate."""
    return essential(model, bath, gene, flux_bounds={1: (rate, None)})


# Prints:
#
#     Exact: ADH1 reference DNA spells Adh1 (348 amino acids).
#     Cited: Adh1 catalyses ethanol oxidation.
#       Green et al. (1993), https://pubmed.ncbi.nlm.nih.gov/8463307/
#     Exact: the ADH1 rule enables ethanol oxidation, which supplies the biomass drain.
#     Proved: maximum biomass flux is 1 mmol/s with ADH1 and zero without it.
#     A demand of 1 mmol/s without ADH1 has no steady state (Farkas ray).
@main
def follow_adh1_to_growth():
    """Print each link in the chain and what supports it."""
    chain = code.translate(cells.adh1_gene, code.standard)
    print(
        f"Exact: ADH1 reference DNA spells Adh1 ({len(str(chain).removesuffix('*'))} amino acids)."
    )
    print("Cited: Adh1 catalyses ethanol oxidation.")
    print(f"  {annotation.citation}")
    print("Exact: the ADH1 rule enables ethanol oxidation, which supplies the biomass drain.")
    print("Proved: maximum biomass flux is 1 mmol/s with ADH1 and zero without it.")
    print("A demand of 1 mmol/s without ADH1 has no steady state (Farkas ray).")
