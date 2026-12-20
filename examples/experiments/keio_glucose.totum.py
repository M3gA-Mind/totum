"""Compare predicted biomass loss with reported growth of single-gene deletions."""

_core = use("ecoli_core")
_baba = use("sources").keio_glucose_2006
# Transcribed from Supplementary Table 3 by MG1655 b number. Fields are the
# gene name, b number, spreadsheet row, and MOPS_48hr as published.
_readings = (
    ("talB", "b0008", 12, "0.169"),
    ("aceE", "b0114", 115, "0.27"),
    ("aceF", "b0115", 116, "0.296"),
    ("lpd", "b0116", 117, "0.138"),
    ("acnB", "b0118", 119, "0.387"),
    ("mhpF", "b0351", 351, "0.967"),
    ("frmA", "b0356", 357, "0.938"),
    ("adk", "b0474", 473, "N.A."),
    ("ybaS", "b0485", 485, "0.205"),
    ("gltA", "b0720", 719, "0.03"),
    ("sdhC", "b0721", 720, "0.304"),
    ("sdhD", "b0722", 721, "0.3"),
    ("sdhA", "b0723", 722, "0.256"),
    ("sdhB", "b0724", 723, "0.37"),
    ("sucA", "b0726", 724, "0.319"),
    ("sucB", "b0727", 725, "0.11"),
    ("sucC", "b0728", 726, "0.319"),
    ("sucD", "b0729", 727, "0.278"),
    ("cydA", "b0733", 731, "N.A."),
    ("cydB", "b0734", 732, "0.419"),
    ("gpmA", "b0755", 748, "0.24"),
    ("ybhE", "b0767", 760, "0.686"),
    ("glnQ", "b0809", 802, "0.324"),
    ("glnP", "b0810", 803, "0.175"),
    ("glnH", "b0811", 804, "0.378"),
    ("pflA", "b0902", 894, "0.431"),
    ("pflB", "b0903", 895, "0.378"),
    ("focA", "b0904", 896, "0.501"),
    ("appC", "b0978", 969, "0.209"),
    ("appB", "b0979", 970, "0.382"),
    ("ptsG", "b1101", 1096, "0.622"),
    ("icd", "b1136", 1132, "0.066"),
    ("adhE", "b1241", 1243, "0.563"),
    ("acnA", "b1276", 1284, "0.336"),
    ("puuA", "b1297", 1305, "0.383"),
    ("ldhA", "b1380", 1390, "0.393"),
    ("adhP", "b1478", 1491, "0.305"),
    ("sfcA", "b1479", 1492, "0.25"),
    ("yneH", "b1524", 1536, "0.333"),
    ("pntB", "b1602", 1615, "0.513"),
    ("pntA", "b1603", 1616, "0.288"),
    ("fumC", "b1611", 1624, "0.262"),
    ("fumA", "b1612", 1625, "0.325"),
    ("malX", "b1621", 1634, "0.427"),
    ("pykF", "b1676", 1689, "0.32"),
    ("pps", "b1702", 1715, "0.336"),
    ("pfkB", "b1723", 1737, "0.258"),
    ("gdhA", "b1761", 1775, "0.366"),
    ("ydjI", "b1773", 1787, "0.392"),
    ("gapA", "b1779", 1793, "N.A."),
    ("pabB", "b1812", 1825, "0.089"),
    ("manX", "b1817", 1830, "0.473"),
    ("manY", "b1818", 1831, "0.338"),
    ("manZ", "b1819", 1832, "0.791"),
    ("purT", "b1849", 1863, "0.299"),
    ("zwf", "b1852", 1866, "0.223"),
    ("pykA", "b1854", 1868, "0.299"),
    ("gnd", "b2029", 2037, "0.282"),
    ("fbaB", "b2097", 2107, "0.447"),
    ("dld", "b2133", 2145, "0.366"),
    ("nuoN", "b2276", 2295, "0.319"),
    ("nuoM", "b2277", 2296, "0.167"),
    ("nuoL", "b2278", 2297, "0.358"),
    ("nuoK", "b2279", 2298, "0.327"),
    ("nuoJ", "b2280", 2299, "0.331"),
    ("nuoI", "b2281", 2300, "0.481"),
    ("nuoH", "b2282", 2301, "0.256"),
    ("nuoG", "b2283", 2302, "0.417"),
    ("nuoF", "b2284", 2303, "0.339"),
    ("nuoE", "b2285", 2304, "0.26"),
    ("nuoC", "b2286", 2305, "0.634"),
    ("nuoB", "b2287", 2306, "0.163"),
    ("nuoA", "b2288", 2307, "0.297"),
    ("ackA", "b2296", 2317, "0.672"),
    ("pta", "b2297", 2318, "0.672"),
    ("glk", "b2388", 2411, "0.551"),
    ("ptsH", "b2415", 2433, "0.464"),
    ("ptsI", "b2416", 2434, "0.107"),
    ("crr", "b2417", 2435, "0.597"),
    ("eutI", "b2458", 2467, "0.316"),
    ("maeB", "b2463", 2472, "0.293"),
    ("talA", "b2464", 2473, "0.345"),
    ("tktB", "b2465", 2474, "0.315"),
    ("focB", "b2492", 2502, "0.429"),
    ("kgtP", "b2587", 2598, "0.353"),
    ("eno", "b2779", 2777, "N.A."),
    ("rpiA", "b2914", 2910, "0.372"),
    ("fbaA", "b2925", 2921, "N.A."),
    ("pgk", "b2926", 2922, "N.A."),
    ("tktA", "b2935", 2930, "0.327"),
    ("galP", "b2943", 2938, "0.332"),
    ("yghK", "b2975", 2969, "0.472"),
    ("glcB", "b2976", 2970, "0.211"),
    ("pitB", "b2987", 2982, "0.653"),
    ("tdcE", "b3114", 3103, "0.527"),
    ("tdcD", "b3115", 3105, "0.37"),
    ("gltB", "b3212", 3198, "0.364"),
    ("gltD", "b3213", 3199, "0.285"),
    ("mdh", "b3236", 3223, "0.477"),
    ("sthA", "b3962", 3293, "0.515"),
    ("ppc", "b3956", 3301, "0.001"),
    ("pflC", "b3952", 3305, "0.285"),
    ("pflD", "b3951", 3306, "0.319"),
    ("glpX", "b3925", 3331, "0.569"),
    ("tpiA", "b3919", 3337, "0.321"),
    ("pfkA", "b3916", 3340, "0.554"),
    ("glnA", "b3870", 3386, "0.015"),
    ("atpB", "b3738", 3501, "0.054"),
    ("atpE", "b3737", 3502, "0.192"),
    ("atpF", "b3736", 3503, "0.206"),
    ("atpH", "b3735", 3504, "0.28"),
    ("atpA", "b3734", 3505, "0.26"),
    ("atpG", "b3733", 3506, "0.15"),
    ("atpD", "b3732", 3507, "0.148"),
    ("atpC", "b3731", 3508, "0.044"),
    ("gpmI", "b3612", 3636, "0.292"),
    ("lldP", "b3603", 3645, "0.561"),
    ("dctA", "b3528", 3726, "0.256"),
    ("pitA", "b3493", 3761, "0.799"),
    ("pck", "b3403", 3852, "0.379"),
    ("rpe", "b3386", 3869, "0.335"),
    ("aceB", "b4014", 3980, "0.275"),
    ("aceA", "b4015", 3981, "0.339"),
    ("pgi", "b4025", 3991, "0.542"),
    ("gltP", "b4077", 4047, "0.285"),
    ("rpiB", "b4090", 4062, "0.394"),
    ("fumB", "b4122", 4096, "0.336"),
    ("frdD", "b4151", 4127, "0.356"),
    ("frdC", "b4152", 4128, "0.379"),
    ("frdB", "b4153", 4129, "0.509"),
    ("frdA", "b4154", 4130, "0.53"),
    ("fbp", "b4232", 4205, "0.314"),
    ("sgcE", "b4301", 4278, "0.578"),
    ("ytjC", "b4395", 4374, "0.378"),
)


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
    for gene, locus, _, reading in _readings:
        if reading == "N.A.":
            continue
        low_growth = exact(reading) < exact("0.084")
        predicted = locus in essential_genes
        compared.add(locus)
        if low_growth != predicted:
            disagreements[locus] = (gene, predicted, reading)
    return (
        len(compared) - len(disagreements),
        disagreements,
        sorted(_core.growth_network.genes - compared),
    )


# Prints:
#
#     Keio glucose minimal medium (BW25113), compared with the MG1655 core model
#     Agreement: 124; disagreement: 4; no comparable reading: 6
#     b3731 (atpC): model allows growth; measured OD600 0.044
#     b3738 (atpB): model allows growth; measured OD600 0.054
#     b3870 (glnA): model allows growth; measured OD600 0.015
#     b3956 (ppc): model allows growth; measured OD600 0.001
#     Source: Baba et al. 2006, Supplementary Table 3 and Figure 6 (https://doi.org/10.1038/msb4100050)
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
    print(f"Source: Baba et al. 2006, Supplementary Table 3 and Figure 6 ({_baba.url})")
