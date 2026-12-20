"""Conserved pools and boundary accounting in a glycolysis subnetwork.

The ten glycolytic reactions come from the textbook pathway in `pathways`. Each reaction has
its own flux. The BiGG E. coli core model supplies adenylate kinase (ADK1) and the ATP hydrolysis
reaction of ATPM. This is a subnetwork built around textbook glycolysis. Its scope is the
listed internal reactions and exchanges. ADK1 and GAPD have columns for both directions.
The model uses no biomass reaction or growth objective.

In the published core model, the ATP + ADP + AMP and NAD+ + NADH rows annihilate even the biomass
column, because that column pairs ATP with ADP and NAD+ with NADH at equal coefficients. It drains
carbon and phosphorus from the tracked species into untracked biomass. We use only balanced
chemical reactions here. See Orth, Fleming and Palsson (https://doi.org/10.1128/ecosalplus.10.2.1)
and the archived model at https://github.com/opencobra/cobrapy/blob/0.29.1/src/cobra/data/textbook.xml.gz.

Fluxes are signed numbers in mmol/s. The hypothetical medium allows glucose uptake and pyruvate
secretion, each up to 1 mmol/s, with the opposite directions closed. The ATP-open medium also
allows ATP secretion up to 1 mmol/s. The algebraic identities hold for arbitrary signed fluxes,
so in particular for every choice within these bounds. The individual rates of ATP, ADP, AMP,
NAD+ and NADH give the premises for the combined pool proof in `gene_to_growth`.
The yield and blockage theorems additionally
require steady state, meaning no species accumulates. The yield model adds lactate dehydrogenase
to recycle NAD+ and allows lactate and proton secretion. Its ATP hydrolysis flux measures ATP
available for use.
"""

_m = use("metabolites")
_pathways = use("pathways")

# https://pubchem.ncbi.nlm.nih.gov/compound/6083
# Both acidic phosphate protons are removed, as for the phosphate groups of ATP and ADP.
_amp = _m.drawn("NC1=C2N=CN([C@@H]3O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]3O)C2=NC=N1", -2, "AMP")

# https://bigg.ucsd.edu/models/e_coli_core/reactions/ADK1
_adenylate_kinase = reaction(_amp + _m.atp >> 2 * _m.adp)
# https://bigg.ucsd.edu/models/e_coli_core/reactions/ATPM
_atp_hydrolysis = reaction(_m.atp + _m.water >> _m.adp + _m.proton + _m.phosphate)
_internal_reactions = (
    *(step for step, _ in _pathways.glycolysis),
    _adenylate_kinase,
    _atp_hydrolysis,
    # Both directions make explicit that AMP and NAD+ can be regenerated.
    _adenylate_kinase.reverse(),
    # https://bigg.ucsd.edu/models/e_coli_core/reactions/GAPD
    _pathways.glyceraldehyde_phosphate_dehydrogenase.reverse(),
)
_composition = {
    "adp": _m.adp,
    "amp": _amp,
    "atp": _m.atp,
    "bisphosphoglycerate": _m.bisphosphoglycerate,
    "dihydroxyacetone_phosphate": _m.dihydroxyacetone_phosphate,
    "fructose_6_phosphate": _m.fructose_6_phosphate,
    "fructose_bisphosphate": _m.fructose_bisphosphate,
    "glucose": _m.glucose,
    "glucose_6_phosphate": _m.glucose_6_phosphate,
    "glyceraldehyde_3_phosphate": _m.glyceraldehyde_3_phosphate,
    "nad": _m.nad,
    "nadh": _m.nadh,
    "phosphate": _m.phosphate,
    "phosphoenolpyruvate": _m.phosphoenolpyruvate,
    "phosphoglycerate_2": _m.phosphoglycerate_2,
    "phosphoglycerate_3": _m.phosphoglycerate_3,
    "proton": _m.proton,
    "pyruvate": _m.pyruvate,
    "water": _m.water,
}
_names = {species: name for name, species in _composition.items()}


def _reaction_maps(step, names):
    return (
        {names[species]: count for species, count in step.reactants.amounts.items()},
        {names[species]: count for species, count in step.products.amounts.items()},
    )


_reactions = [_reaction_maps(step, _names) for step in _internal_reactions]
_flux_unit = quantity("1 mmol/s")
_carbon_exchanges = (
    exchange("glucose", taken_up=_flux_unit),
    exchange("pyruvate", given_off=_flux_unit),
)
core_network = network(
    _reactions,
    composition=_composition,
    medium=medium("Glucose and pyruvate", _carbon_exchanges),
)
atp_open_network = network(
    _reactions,
    composition=_composition,
    medium=medium(
        "Glucose, pyruvate and ATP",
        (*_carbon_exchanges, exchange("atp", given_off=_flux_unit)),
    ),
)

atp_hydrolysis_index = _internal_reactions.index(_atp_hydrolysis)
_fermentation_medium = medium(
    "Lactate fermentation",
    (
        _carbon_exchanges[0],
        exchange("lactate", given_off=2 * _flux_unit),
        exchange("proton", given_off=2 * _flux_unit),
    ),
)
fermentation_network = network(
    (
        *_reactions,
        _reaction_maps(_pathways.lactate_dehydrogenase, {**_names, _m.lactate: "lactate"}),
    ),
    composition={**_composition, "lactate": _m.lactate},
    medium=_fermentation_medium,
)

_adenosine = {"atp": 1, "adp": 1, "amp": 1}
_nicotinamide = {"nad": 1, "nadh": 1}
_phosphate = {name: count(P, species) for name, species in _composition.items()}
_carbon = {name: count(C, species) for name, species in _composition.items()}


def _fluxes(model):
    """Give each internal or exchange column its own arbitrary flux."""
    return vector(
        [
            unknown(f"flux_{i + 1}", description="Signed flux in mmol/s.")
            for i in range(len(model.reactions))
        ]
    )


def _pool_change(model, weights, fluxes):
    """Calculate the weighted sum of every species' change as w^T S v."""
    row = vector([weights.get(name, 0) for name in model.species])
    return dot(row, matrix(*model.stoichiometry) @ fluxes)


_core_fluxes = _fluxes(core_network)
_atp_change = unknown("ATP change")
_adp_change = unknown("ADP change")
_amp_change = unknown("AMP change")
_nad_change = unknown("oxidized NAD change")
_nadh_change = unknown("NADH change")
adenosine_pool_change = _atp_change + _adp_change + _amp_change
cofactor_pool_change = adenosine_pool_change + _nad_change + _nadh_change
# Keep the individual rows in the certificate before their sum cancels.
atp_rate, adp_rate, amp_rate, nad_rate, nadh_rate = (
    amount_change == _pool_change(core_network, {name: 1}, _core_fluxes)
    for amount_change, name in (
        (_atp_change, "atp"),
        (_adp_change, "adp"),
        (_amp_change, "amp"),
        (_nad_change, "nad"),
        (_nadh_change, "nadh"),
    )
)


@theorem
def test_adenosine_is_conserved_for_every_flux():
    """ATP, ADP and AMP together stay constant for every flux in the glucose and pyruvate medium."""
    with given(atp_rate, adp_rate, amp_rate):
        return show(adenosine_pool_change == 0)


@theorem
def nicotinamide_is_conserved_for_every_flux():
    """NAD+ and NADH together stay constant for every flux in the glucose and pyruvate medium."""
    return show(_pool_change(core_network, _nicotinamide, _fluxes(core_network)) == 0)


@theorem
def phosphate_is_conserved_for_every_flux():
    """Total phosphorus stays constant for every flux in the glucose and pyruvate medium.

    Count free phosphate and each phosphorus atom bound up in another species.
    """
    return show(_pool_change(core_network, _phosphate, _fluxes(core_network)) == 0)


@theorem
def carbon_is_conserved_by_internal_fluxes():
    """Total carbon stays constant for every internal flux when both exchanges carry zero flux."""
    fluxes = vector(
        [unknown(f"flux_{i + 1}") for i in range(len(_reactions))]
        + [0] * len(core_network.exchange_columns)
    )
    return show(_pool_change(core_network, _carbon, fluxes) == 0)


@theorem
def carbon_changes_only_by_exchange():
    """Carbon changes by minus six times glucose flux and minus three times pyruvate flux.

    This holds for every flux in the glucose and pyruvate medium. Exchange flux is negative for
    uptake and positive for secretion, so glucose adds carbon and pyruvate removes it.
    """
    fluxes = _fluxes(core_network)
    boundary = {entry.species: fluxes[i] for i, entry in core_network.exchange_columns}
    return show(
        _pool_change(core_network, _carbon, fluxes)
        == -6 * boundary["glucose"] - 3 * boundary["pyruvate"]
    )


@theorem
def adenosine_changes_by_atp_exchange():
    """In the ATP-open medium, the adenosine pool changes by minus the signed ATP exchange flux."""
    fluxes = _fluxes(atp_open_network)
    boundary = {entry.species: fluxes[i] for i, entry in atp_open_network.exchange_columns}
    return show(_pool_change(atp_open_network, _adenosine, fluxes) == -boundary["atp"])


@theorem
def open_atp_exchange_breaks_adenosine_conservation():
    """Secreting ATP at 1 mmol/s with every other flux zero depletes the adenosine pool.

    The ATP-open medium permits these fluxes. The adenosine pool falls by 1 mmol/s. At steady
    state the pool's rate of change would have to vanish, forcing ATP secretion to zero.
    """
    fluxes = [0] * len(atp_open_network.reactions)
    for index, entry in atp_open_network.exchange_columns:
        fluxes[index] = int(entry.species == "atp")
    return (
        all(entry.allows(fluxes[i] * _flux_unit) for i, entry in atp_open_network.exchange_columns)
        and _pool_change(atp_open_network, _adenosine, vector(fluxes)) == -1
    )


@theorem
def atp_per_glucose_has_a_certified_ceiling():
    """Steady-state lactate fermentation supplies at most two ATP per glucose taken up.

    Lactate dehydrogenase regenerates NAD+. ATP hydrolysis measures the ATP supplied for use.
    The bound also holds at zero glucose uptake. Uptake is capped at 1 mmol/s, and lactate
    and proton secretion each at 2 mmol/s. Every other exchange is closed. The attainable
    ATP hydrolysis rate is 2 mmol/s at full uptake. This is the textbook yield of glycolysis
    (Alberts et al., https://www.ncbi.nlm.nih.gov/books/NBK26882/).
    Mookerjee et al. tabulate the same glucose-to-lactate stoichiometry in Fig. 1A
    (https://www.jbc.org/article/S0021925820429084/fulltext).
    The model ends at lactate. An aerobic whole-cell yield needs respiratory reactions.
    """
    return (
        at_most(fermentation_network, _fermentation_medium, {atp_hydrolysis_index: 1, "glucose": 2})
        == 0 * _flux_unit
        and at_most(fermentation_network, _fermentation_medium, {atp_hydrolysis_index: 1})
        == 2 * _flux_unit
    )


@theorem
def atp_export_is_blocked_at_steady_state():
    """ATP export is zero at steady state because it is the only loss from the adenylate pool.

    The internal reactions preserve ATP + ADP + AMP. The medium allows glucose uptake,
    pyruvate secretion and ATP secretion up to 1 mmol/s each, with all other exchanges closed.
    Neither glucose nor pyruvate replenishes the adenylate pool.
    """
    return blocked(atp_open_network, "atp")
