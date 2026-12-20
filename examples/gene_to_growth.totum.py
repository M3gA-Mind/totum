"""Follow baker's yeast ADH1 from reference DNA to growth in a two-reaction model.

The medium and biomass drain are illustrative. Here growth means the rate of a formal
drain that takes acetaldehyde as its only input. The separate glycolysis and population
proofs use the corresponding Cells library models.
"""

cells = use("cells_gene_reactions")
code = use("genetic_code")
metabolites = use("metabolites")
metabolism = use("cells_metabolism")
populations = use("cells_populations")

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

ethanol_feed = medium(
    "ethanol feed without NAD+",
    [
        exchange("ethanol", taken_up=rate),
        exchange("NAD+", taken_up=0 * rate),
        exchange("acetaldehyde", given_off=rate),
        exchange("NADH", given_off=rate),
        exchange("proton", given_off=rate),
    ],
)
oxidation_only = network(
    [oxidation_column],
    composition={name: species for species, name in names.items()},
    medium=ethanol_feed,
)
cofactor_pool_change = metabolism.cofactor_pool_change
atp_rate, adp_rate, amp_rate = metabolism.atp_rate, metabolism.adp_rate, metabolism.amp_rate
nad_rate, nadh_rate = metabolism.nad_rate, metabolism.nadh_rate
bounded_population_rates = populations.bounded_population_rates
bounded_population_invariants = populations.bounded_population_invariants
nonnegative_death = populations.nonnegative_death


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


@theorem
def cofactors_are_conserved_for_every_flux():
    """Every flux conserves ATP + ADP + AMP + NAD+ + NADH in the glucose and pyruvate medium."""
    with given(atp_rate, adp_rate, amp_rate, nad_rate, nadh_rate):
        return show(cofactor_pool_change == 0)


@theorem
def ethanol_feed_without_nad_cannot_supply_acetaldehyde():
    """A Farkas ray rules out 1 mmol/s or more of acetaldehyde on the NAD+-free feed."""
    # Oxidation is the only reaction. One turnover makes one acetaldehyde.
    return cannot_make(oxidation_only, ethanol_feed, "acetaldehyde", flux_bounds={0: (rate, None)})


@theorem
def a_population_on_a_bounded_medium_stays_bounded():
    """Both pools stay nonnegative and biomass stays at or below the initial feed total."""
    with given(nonnegative_death):
        return lasts(bounded_population_rates, **bounded_population_invariants)


# Prints:
#
#     Exact: ADH1 reference DNA spells Adh1 (348 amino acids).
#     Cited: Adh1 catalyses ethanol oxidation.
#       Green et al. (1993), https://pubmed.ncbi.nlm.nih.gov/8463307/
#     Exact: the ADH1 rule enables ethanol oxidation, which supplies the biomass drain.
#     Proved: maximum biomass flux is 1 mmol/s with ADH1 and zero without it.
#     A demand of 1 mmol/s without ADH1 has no steady state (Farkas ray).
#     Ethanol feed without NAD+ cannot sustain 1 mmol/s of acetaldehyde output (Farkas ray).
#     Every glycolysis flux preserves the total of ATP, ADP, AMP, NAD+ and NADH.
#     Biomass stays between zero and the feed total in the balanced vessel model.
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
    print("Ethanol feed without NAD+ cannot sustain 1 mmol/s of acetaldehyde output (Farkas ray).")
    print("Every glycolysis flux preserves the total of ATP, ADP, AMP, NAD+ and NADH.")
    print("Biomass stays between zero and the feed total in the balanced vessel model.")
