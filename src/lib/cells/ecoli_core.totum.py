"""Central metabolism and computed growth capacity for Escherichia coli K-12 MG1655.

The textbook reconstruction of Orth, Fleming and Palsson has 72 species in cytosolic
and extracellular compartments, with 49 metabolic reactions, 25 transport reactions, 20
exchanges, and one constructed biomass drain. The balance proofs use the chemical
network. A second network adds the published drain for growth calculations. Orth et al.
constructed it
from dry-weight composition of E. coli B/r grown aerobically on glucose minimal medium at
37 °C and an estimate of growth-associated ATP demand. This model retains all chemical
and exchange reactions and adds two same-strain reactions from iML1515: GalP glucose/proton
symport (with periplasm folded into the extracellular compartment) and Glk phosphorylation.
Both glucose entry routes are available, including the original PEP-dependent GLCpts.
See https://doi.org/10.1128/ecosalplus.10.2.1 and the pinned reference at
https://github.com/opencobra/cobrapy/blob/0.29.1/src/cobra/data/textbook.xml.gz.

The 73 species use explicit molecular drawings and the two parent compartments. Each
reversible reaction has two directed columns in reaction_ids with the same source. PGK
and PGM use the glycolytic orientation of pathways for the unsuffixed column. CYTBD is
doubled to count whole oxygen molecules. Stoichiometry and directions come from the
archive. The check imposes no internal flux caps or ATP maintenance minimum. Medium limits
are exact hypothetical bounds, in mmol/s. Glucose, ammonium and phosphate can enter at up
to 1 each, and water and protons at up to 20 each. Oxygen is
closed; the other extracellular species can be secreted at up to 20 each. The nitrogen-free
variant closes ammonium uptake as well. The growth calculation uses the same uptake limits
and opens oxygen uptake to 2 mmol/s, a model choice for an oxygenated glucose minimal medium.
The biomass maximum concerns the stated flux model and its published drain.
"""

_pathways = use("pathways")
_composition = use("core_metabolites").composition
_core_source = "https://biggdata.ucsd.edu/models/e_coli_core/reactions/"
_iml_source = "https://biggdata.ucsd.edu/models/iML1515/reactions/"

glycolysis_reactions = dict(
    zip(
        ("HEX1", "PGI", "PFK", "FBA", "TPI", "GAPD", "PGK", "PGM", "ENO", "PYK"),
        (step for step, _ in _pathways.glycolysis),
        strict=True,
    )
)

# Published coefficients, with negative counts on the left. Reused glycolysis
# reactions are supplied below by pathways, in its forward orientation.
_core_stoichiometry = {
    "ACALD": {"acald_c": -1, "coa_c": -1, "nad_c": -1, "accoa_c": 1, "h_c": 1, "nadh_c": 1},
    "ACALDt": {"acald_e": -1, "acald_c": 1},
    "ACKr": {"ac_c": -1, "atp_c": -1, "actp_c": 1, "adp_c": 1},
    "ACONTa": {"cit_c": -1, "acon_C_c": 1, "h2o_c": 1},
    "ACONTb": {"acon_C_c": -1, "h2o_c": -1, "icit_c": 1},
    "ACt2r": {"ac_e": -1, "h_e": -1, "ac_c": 1, "h_c": 1},
    "ADK1": {"amp_c": -1, "atp_c": -1, "adp_c": 2},
    "AKGDH": {"akg_c": -1, "coa_c": -1, "nad_c": -1, "co2_c": 1, "nadh_c": 1, "succoa_c": 1},
    "AKGt2r": {"akg_e": -1, "h_e": -1, "akg_c": 1, "h_c": 1},
    "ALCD2x": {"etoh_c": -1, "nad_c": -1, "acald_c": 1, "h_c": 1, "nadh_c": 1},
    "ATPM": {"atp_c": -1, "h2o_c": -1, "adp_c": 1, "h_c": 1, "pi_c": 1},
    "ATPS4r": {"adp_c": -1, "h_e": -4, "pi_c": -1, "atp_c": 1, "h2o_c": 1, "h_c": 3},
    "CO2t": {"co2_e": -1, "co2_c": 1},
    "CS": {"accoa_c": -1, "h2o_c": -1, "oaa_c": -1, "cit_c": 1, "coa_c": 1, "h_c": 1},
    "CYTBD": {"h_c": -4, "o2_c": -1, "q8h2_c": -2, "h2o_c": 2, "h_e": 4, "q8_c": 2},
    "D_LACt2": {"h_e": -1, "lac__D_e": -1, "h_c": 1, "lac__D_c": 1},
    "ETOHt2r": {"etoh_e": -1, "h_e": -1, "etoh_c": 1, "h_c": 1},
    "FBP": {"fdp_c": -1, "h2o_c": -1, "f6p_c": 1, "pi_c": 1},
    "FORt2": {"for_e": -1, "h_e": -1, "for_c": 1, "h_c": 1},
    "FORti": {"for_c": -1, "for_e": 1},
    "FRD7": {"fum_c": -1, "q8h2_c": -1, "q8_c": 1, "succ_c": 1},
    "FRUpts2": {"fru_e": -1, "pep_c": -1, "f6p_c": 1, "pyr_c": 1},
    "FUM": {"fum_c": -1, "h2o_c": -1, "mal__L_c": 1},
    "FUMt2_2": {"fum_e": -1, "h_e": -2, "fum_c": 1, "h_c": 2},
    "G6PDH2r": {"g6p_c": -1, "nadp_c": -1, "6pgl_c": 1, "h_c": 1, "nadph_c": 1},
    "GLCpts": {"glc__D_e": -1, "pep_c": -1, "g6p_c": 1, "pyr_c": 1},
    "GLNS": {
        "atp_c": -1,
        "glu__L_c": -1,
        "nh4_c": -1,
        "adp_c": 1,
        "gln__L_c": 1,
        "h_c": 1,
        "pi_c": 1,
    },
    "GLNabc": {
        "atp_c": -1,
        "gln__L_e": -1,
        "h2o_c": -1,
        "adp_c": 1,
        "gln__L_c": 1,
        "h_c": 1,
        "pi_c": 1,
    },
    "GLUDy": {
        "glu__L_c": -1,
        "h2o_c": -1,
        "nadp_c": -1,
        "akg_c": 1,
        "h_c": 1,
        "nadph_c": 1,
        "nh4_c": 1,
    },
    "GLUN": {"gln__L_c": -1, "h2o_c": -1, "glu__L_c": 1, "nh4_c": 1},
    "GLUSy": {"akg_c": -1, "gln__L_c": -1, "h_c": -1, "nadph_c": -1, "glu__L_c": 2, "nadp_c": 1},
    "GLUt2r": {"glu__L_e": -1, "h_e": -1, "glu__L_c": 1, "h_c": 1},
    "GND": {"6pgc_c": -1, "nadp_c": -1, "co2_c": 1, "nadph_c": 1, "ru5p__D_c": 1},
    "H2Ot": {"h2o_e": -1, "h2o_c": 1},
    "ICDHyr": {"icit_c": -1, "nadp_c": -1, "akg_c": 1, "co2_c": 1, "nadph_c": 1},
    "ICL": {"icit_c": -1, "glx_c": 1, "succ_c": 1},
    "LDH_D": {"lac__D_c": -1, "nad_c": -1, "h_c": 1, "nadh_c": 1, "pyr_c": 1},
    "MALS": {"accoa_c": -1, "glx_c": -1, "h2o_c": -1, "coa_c": 1, "h_c": 1, "mal__L_c": 1},
    "MALt2_2": {"h_e": -2, "mal__L_e": -1, "h_c": 2, "mal__L_c": 1},
    "MDH": {"mal__L_c": -1, "nad_c": -1, "h_c": 1, "nadh_c": 1, "oaa_c": 1},
    "ME1": {"mal__L_c": -1, "nad_c": -1, "co2_c": 1, "nadh_c": 1, "pyr_c": 1},
    "ME2": {"mal__L_c": -1, "nadp_c": -1, "co2_c": 1, "nadph_c": 1, "pyr_c": 1},
    "NADH16": {"h_c": -4, "nadh_c": -1, "q8_c": -1, "h_e": 3, "nad_c": 1, "q8h2_c": 1},
    "NADTRHD": {"nad_c": -1, "nadph_c": -1, "nadh_c": 1, "nadp_c": 1},
    "NH4t": {"nh4_e": -1, "nh4_c": 1},
    "O2t": {"o2_e": -1, "o2_c": 1},
    "PDH": {"coa_c": -1, "nad_c": -1, "pyr_c": -1, "accoa_c": 1, "co2_c": 1, "nadh_c": 1},
    "PFL": {"coa_c": -1, "pyr_c": -1, "accoa_c": 1, "for_c": 1},
    "PGL": {"6pgl_c": -1, "h2o_c": -1, "6pgc_c": 1, "h_c": 1},
    "PIt2r": {"h_e": -1, "pi_e": -1, "h_c": 1, "pi_c": 1},
    "PPC": {"co2_c": -1, "h2o_c": -1, "pep_c": -1, "h_c": 1, "oaa_c": 1, "pi_c": 1},
    "PPCK": {"atp_c": -1, "oaa_c": -1, "adp_c": 1, "co2_c": 1, "pep_c": 1},
    "PPS": {"atp_c": -1, "h2o_c": -1, "pyr_c": -1, "amp_c": 1, "h_c": 2, "pep_c": 1, "pi_c": 1},
    "PTAr": {"accoa_c": -1, "pi_c": -1, "actp_c": 1, "coa_c": 1},
    "PYRt2": {"h_e": -1, "pyr_e": -1, "h_c": 1, "pyr_c": 1},
    "RPE": {"ru5p__D_c": -1, "xu5p__D_c": 1},
    "RPI": {"r5p_c": -1, "ru5p__D_c": 1},
    "SUCCt2_2": {"h_e": -2, "succ_e": -1, "h_c": 2, "succ_c": 1},
    "SUCCt3": {"h_e": -1, "succ_c": -1, "h_c": 1, "succ_e": 1},
    "SUCDi": {"q8_c": -1, "succ_c": -1, "fum_c": 1, "q8h2_c": 1},
    "SUCOAS": {"atp_c": -1, "coa_c": -1, "succ_c": -1, "adp_c": 1, "pi_c": 1, "succoa_c": 1},
    "TALA": {"g3p_c": -1, "s7p_c": -1, "e4p_c": 1, "f6p_c": 1},
    "THD2": {"h_e": -2, "nadh_c": -1, "nadp_c": -1, "h_c": 2, "nad_c": 1, "nadph_c": 1},
    "TKT1": {"r5p_c": -1, "xu5p__D_c": -1, "g3p_c": 1, "s7p_c": 1},
    "TKT2": {"e4p_c": -1, "xu5p__D_c": -1, "f6p_c": 1, "g3p_c": 1},
}

_reversible = frozenset(
    [
        "ACALD",
        "ACALDt",
        "ACKr",
        "ACONTa",
        "ACONTb",
        "ACt2r",
        "ADK1",
        "AKGt2r",
        "ALCD2x",
        "ATPS4r",
        "CO2t",
        "D_LACt2",
        "ENO",
        "ETOHt2r",
        "FBA",
        "FUM",
        "G6PDH2r",
        "GAPD",
        "GLUDy",
        "GLUt2r",
        "H2Ot",
        "ICDHyr",
        "LDH_D",
        "MDH",
        "NH4t",
        "O2t",
        "PGI",
        "PGK",
        "PGM",
        "PIt2r",
        "PTAr",
        "PYRt2",
        "RPE",
        "RPI",
        "SUCOAS",
        "TALA",
        "TKT1",
        "TKT2",
        "TPI",
    ]
)

# GalP links the extracellular glucose of the core to cytosolic glucose for Hex1.
_symport = {"glc__D_e": -1, "h_e": -1, "glc__D_c": 1, "h_c": 1}
_cytosolic_names = {species: name for name, species in _composition.items() if name.endswith("_c")}


def _counts(sides):
    """Separate negative reactant coefficients from positive product coefficients."""
    return (
        {name: -n for name, n in sides.items() if n < 0},
        {name: n for name, n in sides.items() if n > 0},
    )


def _shared_counts(step):
    """Use the complexes of a checked glycolysis reaction in the cytosolic compartment."""
    return tuple(
        {_cytosolic_names[species]: n for species, n in side.amounts.items()}
        for side in (step.reactants, step.products)
    )


_forward = {
    **{name: _shared_counts(step) for name, step in glycolysis_reactions.items()},
    **{name: _counts(sides) for name, sides in _core_stoichiometry.items()},
    "GLCt2pp": _counts(_symport),
}
_internal = {}
for _name, (_left, _right) in _forward.items():
    _internal[_name] = (_left, _right)
    if _name in _reversible:
        _internal[_name + "_reverse"] = (_right, _left)

# The extracellular species with exchange columns in the textbook model.
_exchange_species = (
    "ac_e",
    "acald_e",
    "akg_e",
    "co2_e",
    "etoh_e",
    "for_e",
    "fru_e",
    "fum_e",
    "glc__D_e",
    "gln__L_e",
    "glu__L_e",
    "h_e",
    "h2o_e",
    "lac__D_e",
    "mal__L_e",
    "nh4_e",
    "o2_e",
    "pi_e",
    "pyr_e",
    "succ_e",
)
_unit = quantity("1 mmol/s")
_uptake = {"glc__D_e": 1, "nh4_e": 1, "pi_e": 1, "h2o_e": 20, "h_e": 20}


def _medium(name, uptake):
    """Use the same outlets with the specified uptake limits."""
    return medium(
        name,
        [
            exchange(
                species,
                taken_up=uptake.get(species, 0) * _unit,
                given_off=(0 if species == "o2_e" else 20) * _unit,
            )
            for species in _exchange_species
        ],
    )


glucose_medium = _medium("Anaerobic glucose medium", _uptake)
nitrogen_free_medium = _medium("Anaerobic glucose medium without nitrogen", {**_uptake, "nh4_e": 0})
core_network = network(_internal.values(), composition=_composition, medium=glucose_medium)

reaction_ids = (*_internal, *("EX_" + species for species in _exchange_species))
# The pinned archive calls the formate diffusion reaction FORti. BiGG serves it as FORt.
_source_ids = {"FORti": "FORt"}
reaction_sources = {
    identifier: (
        (_iml_source if name in ("HEX1", "GLCt2pp") else _core_source)
        + _source_ids.get(name, name),
    )
    for identifier in reaction_ids
    for name in (identifier.removesuffix("_reverse"),)
}


# Orth, Fleming and Palsson (2010), BIOMASS_Ecoli_core_w_GAM in the pinned textbook
# model. The whole column is multiplied by 10000 and the objective rescales its flux.
biomass_source = "https://doi.org/10.1128/ecosalplus.10.2.1"
biomass_coefficients = {
    "3pg_c": exact("-1.496"),
    "accoa_c": exact("-3.7478"),
    "adp_c": exact("59.81"),
    "akg_c": exact("4.1182"),
    "atp_c": exact("-59.81"),
    "coa_c": exact("3.7478"),
    "e4p_c": exact("-0.361"),
    "f6p_c": exact("-0.0709"),
    "g3p_c": exact("-0.129"),
    "g6p_c": exact("-0.205"),
    "gln__L_c": exact("-0.2557"),
    "glu__L_c": exact("-4.9414"),
    "h2o_c": exact("-59.81"),
    "h_c": exact("59.81"),
    "nad_c": exact("-3.547"),
    "nadh_c": exact("3.547"),
    "nadp_c": exact("13.0279"),
    "nadph_c": exact("-13.0279"),
    "oaa_c": exact("-1.7867"),
    "pep_c": exact("-0.5191"),
    "pi_c": exact("59.81"),
    "pyr_c": exact("-2.8328"),
    "r5p_c": exact("-0.8977"),
}

# Boolean rules from the same archived reactions, with the two iML1515 rules cited
# by reaction_sources. Split reverse reactions use the same rule as their forward column.
reaction_gene_rules = {
    "HEX1": (("b2388",),),
    "PGI": (("b4025",),),
    "PFK": (("b1723",), ("b3916",)),
    "FBA": (("b1773",), ("b2097",), ("b2925",)),
    "TPI": (("b3919",),),
    "GAPD": (("b1779",),),
    "PGK": (("b2926",),),
    "PGM": (("b0755",), ("b3612",), ("b4395",)),
    "ENO": (("b2779",),),
    "PYK": (("b1676",), ("b1854",)),
    "ACALD": (("b0351",), ("b1241",)),
    "ACALDt": (("s0001",),),
    "ACKr": (("b1849",), ("b2296",), ("b3115",)),
    "ACONTa": (("b0118",), ("b1276",)),
    "ACONTb": (("b0118",), ("b1276",)),
    "ADK1": (("b0474",),),
    "AKGDH": (("b0116", "b0726", "b0727"),),
    "AKGt2r": (("b2587",),),
    "ALCD2x": (("b0356",), ("b1241",), ("b1478",)),
    "ATPS4r": (("b3731", "b3732", "b3733", "b3734", "b3735", "b3736", "b3737", "b3738"),),
    "CO2t": (("s0001",),),
    "CS": (("b0720",),),
    "CYTBD": (("b0733", "b0734"), ("b0978", "b0979")),
    "D_LACt2": (("b2975",), ("b3603",)),
    "FBP": (("b3925",), ("b4232",)),
    "FORt2": (("b0904",), ("b2492",)),
    "FORti": (("b0904",), ("b2492",)),
    "FRD7": (("b4151", "b4152", "b4153", "b4154"),),
    "FRUpts2": (("b1817", "b1818", "b1819", "b2415", "b2416"),),
    "FUM": (("b1611",), ("b1612",), ("b4122",)),
    "FUMt2_2": (("b3528",),),
    "G6PDH2r": (("b1852",),),
    "GLCpts": (
        ("b1101", "b2415", "b2416", "b2417"),
        ("b1621", "b2415", "b2416", "b2417"),
        ("b1817", "b1818", "b1819", "b2415", "b2416"),
    ),
    "GLNS": (("b1297",), ("b3870",)),
    "GLNabc": (("b0809", "b0810", "b0811"),),
    "GLUDy": (("b1761",),),
    "GLUN": (("b0485",), ("b1524",), ("b1812",)),
    "GLUSy": (("b3212", "b3213"),),
    "GLUt2r": (("b4077",),),
    "GND": (("b2029",),),
    "H2Ot": (("b0875",), ("s0001",)),
    "ICDHyr": (("b1136",),),
    "ICL": (("b4015",),),
    "LDH_D": (("b1380",), ("b2133",)),
    "MALS": (("b2976",), ("b4014",)),
    "MALt2_2": (("b3528",),),
    "MDH": (("b3236",),),
    "ME1": (("b1479",),),
    "ME2": (("b2463",),),
    "NADH16": (
        (
            "b2276",
            "b2277",
            "b2278",
            "b2279",
            "b2280",
            "b2281",
            "b2282",
            "b2283",
            "b2284",
            "b2285",
            "b2286",
            "b2287",
            "b2288",
        ),
    ),
    "NADTRHD": (("b1602", "b1603"), ("b3962",)),
    "NH4t": (("b0451",), ("s0001",)),
    "O2t": (("s0001",),),
    "PDH": (("b0114", "b0115", "b0116"),),
    "PFL": (("b0902", "b0903"), ("b0902", "b3114"), ("b3951", "b3952")),
    "PGL": (("b0767",),),
    "PIt2r": (("b2987",), ("b3493",)),
    "PPC": (("b3956",),),
    "PPCK": (("b3403",),),
    "PPS": (("b1702",),),
    "PTAr": (("b2297",), ("b2458",)),
    "RPE": (("b3386",), ("b4301",)),
    "RPI": (("b2914",), ("b4090",)),
    "SUCCt2_2": (("b3528",),),
    "SUCDi": (("b0721", "b0722", "b0723", "b0724"),),
    "SUCOAS": (("b0728", "b0729"),),
    "TALA": (("b0008",), ("b2464",)),
    "THD2": (("b1602", "b1603"),),
    "TKT1": (("b2465",), ("b2935",)),
    "TKT2": (("b2465",), ("b2935",)),
    "GLCt2pp": (("b2943",),),
}

_aerobic_uptake = {**_uptake, "o2_e": 2}
aerobic_glucose_medium = _medium("Aerobic glucose minimal model medium", _aerobic_uptake)
_biomass = _counts(
    {name: int(coefficient * 10000) for name, coefficient in biomass_coefficients.items()}
)
growth_network = network(
    (*_internal.values(), _biomass),
    gene_rules={
        i: reaction_gene_rules[name.removesuffix("_reverse")]
        for i, name in enumerate(_internal)
        if name.removesuffix("_reverse") in reaction_gene_rules
    },
    objective={len(_internal): 10000},
)
essential_genes = ("b0720", "b1136", "b1779", "b2779", "b2926")

# Each row holds sparse primal and dual witnesses for one distinct reaction deletion.
# The exact checker validates the supplied witnesses against the reconstructed constraints.
# Coordinates are the zero-based indices in the linear-program certificate.
_growth_witnesses = read_csv_table("ecoli_core_growth_witnesses.csv", {})
_growth_witnesses_by_gene = {
    row["gene"]: (row["primal"] or "", row["dual"] or "") for row in _growth_witnesses.rows
}


def _growth_witness(model, row):
    """Expand a sparse point and dual vector in the certificate's coordinate order."""
    exchanges = len(aerobic_glucose_medium.exchanges)
    lengths = (len(model.reactions) + 2 * exchanges, 2 * (len(model.species) + exchanges))
    vectors = []
    for length, field in zip(lengths, row, strict=True):
        vector = [0] * length
        for entry in field.split():
            index, value = entry.split("=")
            vector[int(index)] = exact(value)
        vectors.append(tuple(vector))
    return OptimumCertificate(*vectors)


def _equivalent_knockouts():
    """Group genes whose deletion leaves the same reaction columns."""
    by_columns = {}
    for gene in sorted(growth_network.genes):
        deleted = without(growth_network, gene)
        key = deleted.reactions, deleted.objective
        by_columns.setdefault(key, []).append(gene)
    return by_columns.values()


@theorem
def aerobic_glucose_biomass_requires_five_model_genes():
    """On the aerobic glucose minimal model medium, biomass requires b0720, b1136,
    b1779, b2779, and b2926. Exact LP witnesses establish positive intact growth and
    the knockout maxima under the published biomass objective. This is a computed
    result for the MG1655 core model at steady state and the stated exchange limits.
    """
    intact = _growth_witness(growth_network, _growth_witnesses_by_gene["intact"])
    found = []
    for genes in _equivalent_knockouts():
        gene = genes[0]
        deleted = without(growth_network, gene)
        witness = _growth_witness(deleted, _growth_witnesses_by_gene[gene])
        if essential(
            growth_network,
            aerobic_glucose_medium,
            gene,
            intact_witness=intact,
            knockout_witness=witness,
        ):
            found.extend(genes)
    return tuple(sorted(found)) == essential_genes


_fluxes = [unknown(f"flux_{name}") for name in reaction_ids]
_boundary_fluxes = {entry.species: _fluxes[i] for i, entry in core_network.exchange_columns}
_carbon = {name: count(C, species) for name, species in _composition.items()}


def _pool_changes(weights):
    """Calculate pool change and the part of that change due to exchange."""
    change = sum(
        weights[name] * coefficient * flux
        for name, row in zip(core_network.species, core_network.stoichiometry, strict=True)
        if weights.get(name, 0)
        for coefficient, flux in zip(row, _fluxes, strict=True)
        if coefficient
    )
    exchange_change = -sum(weights.get(name, 0) * flux for name, flux in _boundary_fluxes.items())
    return change, exchange_change


@theorem
def adenylates_are_conserved():
    """ATP, ADP, and AMP together stay constant for every flux, even away from steady state."""
    change, _ = _pool_changes({"atp_c": 1, "adp_c": 1, "amp_c": 1})
    return show(change == 0)


@theorem
def nicotinamide_cofactors_are_conserved():
    """NAD+/NADH and NADP+/NADPH each have a fixed total for every flux."""
    nad, _ = _pool_changes({"nad_c": 1, "nadh_c": 1})
    nadp, _ = _pool_changes({"nadp_c": 1, "nadph_c": 1})
    return show(nad == 0) and show(nadp == 0)


@theorem
def carbon_moves_only_through_exchanges():
    """For every flux, carbon changes by the carbon atoms taken up minus those secreted."""
    change, exchange_change = _pool_changes(_carbon)
    return show(change == exchange_change)


@theorem
def phosphorus_moves_only_through_exchanges():
    """For every flux, phosphorus changes by minus the signed extracellular phosphate flux."""
    change, exchange_change = _pool_changes(
        {name: count(P, species) for name, species in _composition.items()}
    )
    return show(change == exchange_change)


@theorem
def lactate_yield_is_at_most_two_per_glucose():
    """Every steady-state flux in the anaerobic glucose medium yields at most two D-lactate
    per glucose taken up, including zero lactate when glucose uptake is zero.
    """
    carbon_change, _ = _pool_changes(_carbon)
    other_carbon_exchanges = [
        entry
        for _, entry in core_network.exchange_columns
        if _carbon[entry.species] and entry.species != "glc__D_e"
    ]
    if any(entry.taken_up != 0 * _unit for entry in other_carbon_exchanges):
        raise ChemError("the D-lactate yield requires glucose to be the only carbon input")
    no_other_carbon_uptake = [
        _boundary_fluxes[entry.species] >= 0 for entry in other_carbon_exchanges
    ]
    zero_flux = [flux == 0 for name, flux in _boundary_fluxes.items() if _carbon[name]]
    with given(carbon_change == 0, *no_other_carbon_uptake, example=zero_flux):
        return show(_boundary_fluxes["lac__D_e"] <= -2 * _boundary_fluxes["glc__D_e"])


@theorem
def the_lactate_ceiling_is_attainable_in_the_model():
    """A steady flux with glucose uptake at 1 mmol/s secretes D-lactate at 2 mmol/s.

    Glucose enters via GLCpts, two pyruvates are reduced to D-lactate, and ATPM
    consumes the ATP made. The medium also receives the protons from fermentation.
    """
    steps = {
        "GLCpts": 1,
        "PGI": 1,
        "PFK": 1,
        "FBA": 1,
        "TPI": 1,
        "GAPD": 2,
        "PGK": 2,
        "PGM": 2,
        "ENO": 2,
        "PYK": 1,
        "LDH_D_reverse": 2,
        "D_LACt2_reverse": 2,
        "ATPM": 2,
        "EX_glc__D_e": -1,
        "EX_lac__D_e": 2,
        "EX_h_e": 2,
    }
    fluxes = [steps.get(name, 0) for name in reaction_ids]
    return (
        fluxes[reaction_ids.index("EX_glc__D_e")] == -1
        and fluxes[reaction_ids.index("EX_lac__D_e")] == 2
        and all(rate == 0 for rate in matrix(*core_network.stoichiometry) @ vector(fluxes))
        and all(entry.allows(fluxes[i] * _unit) for i, entry in core_network.exchange_columns)
        and all(fluxes[i] >= 0 for i in range(len(_internal)))
    )


@theorem
def the_nitrogen_free_medium_cannot_supply_glutamate():
    """The nitrogen-free glucose medium cannot sustain positive net L-glutamate output.

    Glutamate is one of the precursors in the published biomass drain. Conserved nitrogen
    cannot be replenished by this medium. The zero-flux steady state is feasible, while
    growth requiring net synthesis of this precursor is ruled out in the model.
    """
    return cannot_make(core_network, nitrogen_free_medium, "glu__L_c")
