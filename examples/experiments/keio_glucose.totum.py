"""Compare predicted biomass loss with reported growth of single-gene deletions."""

_core = use("ecoli_core")
_baba = use("sources").keio_glucose_2006
_readings = read_csv_table("keio_glucose_od600.csv", _baba)


def keio_glucose_agreement():
    """Compare the MG1655 growth model with the BW25113 Keio glucose-minimal screen.

    Both strains are E. coli K-12. Baba et al., Supplementary Table 3, reports OD600
    in glucose MOPS after 48 hours at 37 °C without shaking. Use the lower dashed
    line in Figure 6, OD600 0.084, as the low-growth cutoff. The sheet's published
    readings determine the calls. There is no reported false-positive rate for this
    comparison, or exact measured pH or oxygen uptake to set the model's bounds.
    Missing readings are excluded from the agreement counts, including cases where
    a clone could not be recovered. A model call refers to zero biomass flux.
    """
    compared = set()
    disagreements = {}
    essential_genes = set(_core.essential_genes)
    for row in _readings.rows:
        locus = row["locus"]
        reading = row["reported OD600"]
        if reading is None or reading == "N.A.":
            continue
        low_growth = exact(reading) < exact("0.084")
        predicted = locus in essential_genes
        compared.add(locus)
        if low_growth != predicted:
            disagreements[locus] = (row["gene"], predicted, reading)
    return (
        len(compared) - len(disagreements),
        disagreements,
        sorted(_core.growth_network.genes - compared),
    )


# Prints:
#
#     Keio glucose minimal medium (BW25113), compared with the MG1655 core model
#     Agreement: 126; disagreement: 4; no comparable reading: 7
#     b3731 (atpC): model allows growth; measured OD600 0.044
#     b3738 (atpB): model allows growth; measured OD600 0.054
#     b3870 (glnA): model allows growth; measured OD600 0.015
#     b3956 (ppc): model allows growth; measured OD600 0.001
#     Source: Baba et al. 2006, Supplementary Table 3 and Figure 6 (doi:10.1038/msb4100050)
#
@main
def compare_keio_glucose_growth():
    """Print agreement counts and discrepant knockout calls."""
    agree, disagreements, missing = keio_glucose_agreement()
    print("Keio glucose minimal medium (BW25113), compared with the MG1655 core model")
    print(
        f"Agreement: {agree}; disagreement: {len(disagreements)}; "
        f"no comparable reading: {len(missing)}"
    )
    for locus, (gene, predicted, reading) in sorted(disagreements.items()):
        prediction = "model blocks growth" if predicted else "model allows growth"
        print(f"{locus} ({gene}): {prediction}; measured OD600 {reading}")
    print("Source: Baba et al. 2006, Supplementary Table 3 and Figure 6 (doi:10.1038/msb4100050)")
