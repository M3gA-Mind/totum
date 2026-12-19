"""Biomass balance in a chemostat, empirical uptake and growth fits, and a carbon ceiling.

The chemostat is well mixed and has fixed volume, no biomass in the feed, and no cell
retention. Growth is net of any internal losses. At positive biomass the steady-state
balance fixes net growth to dilution. At washout the balance is zero for any growth rate.

Monod fitted a saturation curve to E. coli on glucose at 37 °C
(1949, Fig. 4, https://doi.org/10.1146/annurev.mi.03.100149.002103), with
1.35 divisions per hour and a half-saturation concentration of 22 µmol/L. The figure
does not identify a strain or pH. This program uses the later Franchini et al. calibration
for E. coli K-12 MG1655, including their minimum substrate offset. Divisions per hour in
the historical figure and the specific growth rate in the later fit use different scales.

Pirt (1965, https://doi.org/10.1098/rspb.1965.0069) separated the uptake used in growth
from a constant maintenance demand.
His coefficients depend on the material and conditions. This program uses Esquerré
et al.'s later fit for the same laboratory strain, with glucose as the limiting substrate.
Both evaluations carry provenance from fit inputs. Their parameter uncertainties are
not bounds on the fit's error on new observations.

Scott and Hwa's proteome-allocation relations are empirical even when a resource
allocation model explains a slope. They belong with fits and are outside this program.
See https://doi.org/10.1016/j.copbio.2011.04.014.
"""

use("sources")

_organism = "Escherichia coli K-12 MG1655"
_temperature = quantity("310.15 K")
_ph = 7


def biomass_change(biomass, growth, dilution):
    """Return change in a fixed-volume, well-mixed vessel with cell-free feed and no retention."""
    return biomass * (growth - dilution)


@theorem
def a_chemostat_at_steady_state_grows_at_the_dilution_rate():
    """Positive biomass and zero biomass change force net growth to equal nonnegative dilution."""
    biomass = unknown("biomass", above=0)
    growth = unknown("net_growth")
    dilution = unknown("dilution")
    change = biomass_change(biomass, growth, dilution)
    with given(dilution >= 0, change == 0, example=[biomass == 2, growth == 1, dilution == 1]):
        return show(growth == dilution)


@theorem
def washout_does_not_fix_the_growth_rate():
    """At zero biomass the same balance vanishes even with unequal growth and dilution rates."""
    return biomass_change(0, 1, 2) == 0 and biomass_change(2, 1, 2) == -2


_monod_data = read_csv_table("growth_monod.csv", "franchini-2015-growth")
_monod_maximum = measured(
    "0.63(1) h^-1", "franchini-2015-growth", temperature=_temperature, ph=_ph, organism=_organism
)
_monod_half_saturation = measured(
    "0.54(12) mg/L", "franchini-2015-growth", temperature=_temperature, ph=_ph, organism=_organism
)
_monod_minimum = quantity("12 ug/L")


@fit(using=_monod_data)
def monod_growth(glucose):
    """Modified Monod fit for aerobic, glucose-limited MG1655 at 37 °C and pH 7.

    Glucose is residual concentration. The range starts at the adopted minimum
    of 12 µg/L. This is the curve's mathematical domain, with no validated error
    bound over that domain.
    """
    if not glucose >= _monod_minimum:
        raise ChemError("Monod fit needs at least 12 ug/L residual glucose")
    available = glucose - _monod_minimum
    return _monod_maximum * available / (_monod_half_saturation + available)


_pirt_data = read_csv_table("growth_pirt.csv", "esquerre-2014-growth")
_pirt_maintenance = measured(
    "0.35(0) mmol/g/h", "esquerre-2014-growth", temperature=_temperature, ph=_ph, organism=_organism
)
_pirt_yield = measured(
    "76.2(0) g/mol", "esquerre-2014-growth", temperature=_temperature, ph=_ph, organism=_organism
)


@fit(using=_pirt_data)
def pirt_uptake(growth):
    """Pirt fit for aerobic, glucose-limited MG1655 at 37 °C and pH 7.

    The range is 0.10 to 0.40 per hour, the reported chemostat span. Uptake is
    in mmol glucose per gram dry biomass per hour. The paper gives point estimates
    for the coefficients, so the evaluation carries no empirical error bound.
    """
    if not quantity("0.10 h^-1") <= growth <= quantity("0.40 h^-1"):
        raise ChemError("Pirt fit needs growth from 0.10 to 0.40 h^-1")
    return growth / _pirt_yield + _pirt_maintenance


_glucose_carbons = count(C, glucose)


@theorem
def growth_is_bounded_by_medium_uptake():
    """At steady carbon balance, growth times existing biomass carbon is at most six times the
    medium's glucose uptake cap. Glucose is the sole carbon input, uptake is nonnegative,
    and carbon leaving other than as biomass is nonnegative. Rates use a common time unit.
    """
    biomass_carbon = unknown("biomass_carbon", above=0)
    growth = unknown("net_growth")
    uptake = unknown("glucose_uptake")
    cap = unknown("medium_glucose_cap")
    waste = unknown("other_carbon_out")
    biomass_out = growth * biomass_carbon
    with given(
        growth >= 0,
        uptake >= 0,
        uptake <= cap,
        waste >= 0,
        biomass_out + waste == _glucose_carbons * uptake,
        example=[biomass_carbon == 3, growth == 1, uptake == 1, cap == 1, waste == 3],
    ):
        return show(biomass_out <= _glucose_carbons * uptake) and show(
            biomass_out <= _glucose_carbons * cap
        )


@theorem
def another_carbon_source_can_exceed_the_glucose_ceiling():
    """With zero glucose uptake, another carbon source can balance positive biomass production."""
    glucose_uptake = 0
    other_carbon_in = 1
    biomass_out = 1
    glucose_carbon = _glucose_carbons * glucose_uptake
    return glucose_carbon + other_carbon_in == biomass_out and biomass_out > glucose_carbon


_biomass_carbon_fraction = measured(
    "0.4726(219)",
    "folsom-carlson-2015-carbon",
    temperature=_temperature,
    ph=_ph,
    organism=_organism,
)
# Sauer et al., Table 2 reports 0.40 to two decimal places, without uncertainty.
# The bound on the printed value is its rounding interval only.
_observed_yield = measured(
    "0.4000(17)", "sauer-1999-growth", temperature=_temperature, ph=_ph, organism=_organism
)
_carbon_fraction_of_glucose = _glucose_carbons * mass(molecule(C)) / mass(glucose)
carbon_yield_ceiling = _carbon_fraction_of_glucose / _biomass_carbon_fraction


@theorem
def the_carbon_yield_bounds_an_independent_measurement():
    """At 0.2 per hour, the measured dry biomass/glucose yield lies below the carbon ceiling.

    Folsom and Carlson assayed biomass carbon separately from Sauer et al.'s measured
    yield for aerobic glucose-limited MG1655 at 37 °C and pH 7. The ceiling would require
    all glucose carbon to enter biomass. The difference is consistent with carbon leaving as waste.
    """
    return _observed_yield < carbon_yield_ceiling
