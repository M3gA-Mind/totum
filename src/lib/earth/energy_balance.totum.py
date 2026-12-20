"""A global energy balance, and a deliberately simple model of greenhouse layers.

This treats a planet as one place, averages over day and night and every latitude, and gives
the surface and atmosphere no heat storage or transport. Its greenhouse layers are grey: they
absorb and emit the same fraction at every thermal wavelength. Real clouds, atmospheric windows,
convection, seasons, and oceans are outside this model.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")

# The unadjusted CERES budget for 2000-09 reports 340, 102, and 238 W/m^2 incoming,
# reflected, and outgoing flux (L'Ecuyer et al., 2015, https://doi.org/10.1175/JCLI-D-14-00556.1).
# Incoming solar is independently measured as 340.2(1) W/m^2 by Kopp and Lean (2011),
# https://doi.org/10.1029/2010GL045777. The standard uncertainties used below are 0.1 W/m^2
# incoming, 4.1 W/m^2 reflected (0.012 times the 340.2 W/m^2 insolation), and 2 W/m^2
# outgoing (the reported 0.5 K emitting-temperature uncertainty converted with the
# Stefan-Boltzmann slope). These
# uncertainty estimates do not adjust the separately reported central fluxes. The larger 6.5
# W/m^2 absolute CERES calibration uncertainty is discussed by Trenberth et al. (2011),
# https://doi.org/10.1007/s10712-011-9150-2.
_solar_mean = measured("340.2(1) W/m^2", "kopp-lean-2011")
_reflected_mean = measured("102.0(41) W/m^2", "lecuyer-2015")
observed_outgoing_flux = measured("238.0(20) W/m^2", "lecuyer-2015")


def mean_solar_flux(solar_constant):
    """Average a planet's perpendicular solar flux over its whole spherical surface."""
    if solar_constant < 0 * solar_constant:
        raise ChemError("solar flux must not be negative")
    return solar_constant / 4


def absorbed_solar_flux(solar_constant, albedo):
    """Global mean solar flux absorbed when the fraction `albedo` is reflected."""
    if not 0 <= albedo <= 1:
        raise ChemError("albedo must be from 0 to 1")
    return mean_solar_flux(solar_constant) * (1 - albedo)


def blackbody_temperature_fourth_power(outgoing_flux):
    """The fourth power of a black body's temperature for this outgoing flux."""
    if outgoing_flux < 0 * outgoing_flux:
        raise ChemError("outgoing flux must not be negative")
    return outgoing_flux / _constants.stefan_boltzmann


def _global_balance_allowed(solar_constant, albedo, outgoing_flux):
    """Global radiative balance has nonnegative fluxes and an albedo from 0 to 1."""
    return (
        solar_constant >= 0 * solar_constant
        and 0 <= albedo <= 1
        and outgoing_flux >= 0 * outgoing_flux
    )


_ENERGY_BALANCE_SOURCE = (
    "Penn State METEO 300, §7.2, Atmospheric Radiation and Earth's Climate, "
    "https://courses.ems.psu.edu/meteo300/node/647"
)


@law(when=_global_balance_allowed, source=_ENERGY_BALANCE_SOURCE)
def global_mean_energy_balance(solar_constant, albedo, outgoing_flux):
    """At radiative equilibrium, outgoing heat equals absorbed sunlight.

    The spherical average contributes a factor of four. This says nothing about regional
    temperatures or energy stored in the oceans.
    """
    return outgoing_flux == absorbed_solar_flux(solar_constant, albedo)


def _refuses_impossible_albedo(solar, albedo, outgoing):
    """Whether energy balance refuses an albedo outside the physical range."""
    try:
        global_mean_energy_balance(solar, albedo, outgoing)
    except ChemError:
        return True
    return False


@theorem
def reported_earth_budget_closes_to_within_rounding():
    """The reported central 2000-09 fluxes close within their 1 W/m^2 rounding interval.

    The inputs are the independent 2000-09 CERES global-mean observations in L'Ecuyer et al.
    (2015), Table 1; the balance is compared with their separately reported outgoing thermal flux.
    Incoming, reflected, and outgoing central values are separately reported; none is calculated
    as a residual from the other two. `middle` retains their measurement marks, but this check
    compares central estimates only. It does not claim the measurement intervals close: the
    6.5 W/m^2 absolute CERES calibration uncertainty from Trenberth et al. (2011) is larger than
    this rounding interval and shared across channels, so it cannot be treated as independent
    error here.
    """
    absorbed = middle(_solar_mean) - middle(_reflected_mean)
    emitted = middle(observed_outgoing_flux)
    return abs(absorbed - emitted) <= quantity("1 W/m^2")


@theorem
def global_mean_balance_holds_with_earth_fluxes_and_refuses_impossible_albedo():
    """The rounded Earth fluxes balance, while an albedo above one is refused by the law."""
    solar = quantity("1360 W/m^2")
    return global_mean_energy_balance(
        solar, exact("0.3"), quantity("238 W/m^2")
    ) and _refuses_impossible_albedo(solar, exact("1.1"), quantity("238 W/m^2"))
