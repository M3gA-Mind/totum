"""Which gas escapes faster through a hole much smaller than a mean free path?

In an isotropic dilute gas the particle flux to a wall is one quarter of the number
density times the mean speed. For Maxwell velocities the square of that speed times
the molecular mass is 8 k T / pi. Call this common energy scale e. Equal temperature
and number density then leave only molecular mass to distinguish two fluxes.

Ierardi et al. measured the flow of helium and argon into vacuum through one nano-hole
smaller than either mean free path. Their ratio is 3.7% below the mass-law prediction.
"""

use("sources")

_statistical = use("statistical_mechanics")
_constants = use("constants")
_m, _other_m = unknown("m", "kg"), unknown("other_m", "kg")
_speed, _other_speed = unknown("v", "m/s"), unknown("other_v", "m/s")
_flux, _other_flux = unknown("flux", "m^-2 s^-1"), unknown("other_flux", "m^-2 s^-1")
_n, _e = unknown("density", "m^-3"), unknown("energy", "J")
_gas = (_m, _speed, _flux, _n, _e)
_other = (_other_m, _other_speed, _other_flux, _n, _e)
_example = [
    _m == quantity("1 kg"),
    _speed == quantity("2 m/s"),
    _flux == quantity("2 m^-2 s^-1"),
    _n == quantity("4 m^-3"),
    _e == quantity("4 J"),
]
# R. Fitzpatrick, Thermodynamics and Statistical Mechanics, molecular flux and effusion.
# https://farside.ph.utexas.edu/teaching/355/Surveyhtml/node213.html
# https://farside.ph.utexas.edu/teaching/sm1/Thermalhtml/node88.html
_source = "R. Fitzpatrick, Molecular Flux, Eq. 5.170, and Effusion, University of Texas at Austin"


def _positive_gas(mass_, speed, flux, density, energy):
    """Molecular mass, mean speed, outward flux, number density, and thermal scale are positive."""
    return mass_ > 0, speed > 0, flux > 0, density > 0, energy > 0


@law(when=_positive_gas, over=_gas, source=_source)
def maxwell_mean_speed(mass_, speed, flux, density, energy):
    """For a Maxwell gas, mass times the squared mean speed is the energy scale 8 k T / pi."""
    return mass_ * speed**2 == energy


@law(when=_positive_gas, over=_gas, source=_source)
def flux_to_a_hole(mass_, speed, flux, density, energy):
    """An isotropic gas sends a quarter of number density times mean speed through unit area."""
    return 4 * flux == density * speed


@law(when=_positive_gas, over=_gas, from_=[maxwell_mean_speed, flux_to_a_hole], example=_example)
def effusive_flux(mass_, speed, flux, density, energy):
    """Mass times squared flux depends only on temperature and number density."""
    return 16 * mass_ * flux**2 == density**2 * energy


def _same_conditions(mass_, speed, flux, other_mass, other_speed, other_flux, density, energy):
    """Both gases have positive masses, mean speeds and fluxes at one positive density and
    thermal scale.
    """
    return (
        *_positive_gas(mass_, speed, flux, density, energy),
        other_mass > 0,
        other_speed > 0,
        other_flux > 0,
    )


@law(
    when=_same_conditions,
    over=(_m, _speed, _flux, _other_m, _other_speed, _other_flux, _n, _e),
    from_=[(effusive_flux, _gas), (effusive_flux, _other)],
    example=[
        *_example,
        _other_m == quantity("4 kg"),
        _other_speed == quantity("1 m/s"),
        _other_flux == quantity("1 m^-2 s^-1"),
    ],
)
def graham(mass_, speed, flux, other_mass, other_speed, other_flux, density, energy):
    """Positive effusion rates are inversely proportional to the square roots of molecular
    masses.
    """
    return mass_ * flux**2 == other_mass * other_flux**2


def rate_ratio(first_mass, second_mass):
    """Effusion rate of the first gas divided by that of the second under equal conditions."""
    if not first_mass > 0 * first_mass or not second_mass > 0 * second_mass:
        raise ChemError("both masses for effusion must be positive")
    return sqrt(second_mass / first_mass)


@theorem
def four_times_the_mass_halves_the_flux():
    """The shared Maxwell scale cancels, as it does using the existing mean-speed formula."""
    first = (quantity("1 kg"), quantity("2 m/s"), quantity("2 m^-2 s^-1"))
    second = (quantity("4 kg"), quantity("1 m/s"), quantity("1 m^-2 s^-1"))
    common = (quantity("4 m^-3"), quantity("4 J"))
    cold = (common[0], quantity("0 J"))
    mass_, t = quantity("1e-26 kg"), quantity("300 K")
    return (
        all(
            law_(*first, *common) and not law_.applies(*first, *cold)
            for law_ in (maxwell_mean_speed, flux_to_a_hole, effusive_flux)
        )
        and graham(*first, *second, *common)
        and not graham.applies(*first, *second, *cold)
        and agrees(
            _statistical.mean_speed(mass_, t) / _statistical.mean_speed(4 * mass_, t),
            rate_ratio(mass_, 4 * mass_),
        )
        and agrees(
            mass_ * _statistical.mean_speed(mass_, t) ** 2, 8 * _constants.boltzmann * t / pi
        )
    )


@theorem
def grahams_hydrogen_escaped_more_slowly_than_the_mass_ratio_predicts():
    """The observed H2/O2 rate ratio was 3.76 against 4.00 predicted, about 6% low.

    Graham timed equal volumes of 227 cubic inches at 68 degrees Fahrenheit through
    a brass plate. The tabulated relative densities provide the mass ratio under
    ideal-gas conditions. The times were observed independently. The table gives
    no uncertainties, so assume one unit in each last digit. It does not establish
    a hole smaller than the mean free path. The comparison reports the discrepancy.
    """
    observed = measured("909(1) s", "graham-1846") / measured("242(1) s", "graham-1846")
    expected = rate_ratio(
        measured("0.06926(1)", "graham-1846"), measured("1.10563(1)", "graham-1846")
    )
    shortfall = 1 - observed / expected
    return exact("0.04") < shortfall < exact("0.08")


@theorem
def helium_passes_through_a_nano_hole_about_three_times_as_fast_as_argon():
    """Ierardi et al. (2014) measured a He/Ar conductance ratio of 3.05 against 3.16, 3.7% low.

    Tables 1 and 2 give the runs nearest 1 kPa with the same reported temperature, 296.30 K.
    The pressures into vacuum were 999.02 and 1000.0 Pa. The conductances were 5.24 and
    1.72 billionths of a litre per second, respectively. The primary flowmeter and mass
    spectrometer measured the flows without Graham's law. The conductance divides out the
    pressure difference, so its ratio compares particle rates at equal density and temperature.
    The nominal masses are 4 and 40 u, as in the paper. The miss lies within the measurement
    bounds. This tests the mass scaling for the same hole, assuming the same fraction of
    molecules gets past the walls of the short pore for either gas.

    The measured equivalent diameter was 184 nm (section 2), in a nominally 200 nm thick
    membrane. The mean free paths are about 19 and 7 um at the measured pressures and
    temperature, over 30 times either nominal dimension. The path estimates scale the pressure-path
    products in Pfeiffer's Vacuum Technology Book, part 2, Table 1.5, by T / 273.15 K under
    the hard-sphere approximation.
    """
    temperature = quantity("296.30 K")
    # Tables 1 and 2 give expanded (k=2) relative uncertainties of 3.2% and 2.3%.
    helium = measured("5.240000(83840)e-9 L/s", "ierardi-2014", temperature=temperature)
    argon = measured("1.720000(19780)e-9 L/s", "ierardi-2014", temperature=temperature)
    observed = helium / argon
    predicted = rate_ratio(4, 40)
    shortfall = 1 - observed / predicted

    scale = temperature / quantity("273.15 K")
    helium_path = quantity("0.0175 Pa m") / quantity("999.02 Pa") * scale
    argon_path = quantity("0.0064 Pa m") / quantity("1000.0 Pa") * scale
    # 2.5% standard uncertainty on diameter and about 10% on foil thickness (sections 2 and 5).
    diameter = measured("184.0(46) nm", "ierardi-2014")
    thickness = measured("200(20) nm", "ierardi-2014")
    return (
        all(
            path > 25 * dimension
            for path in (helium_path, argon_path)
            for dimension in (diameter, thickness)
        )
        and exact("0.036") < shortfall.value < exact("0.038")
        and agrees(observed, predicted)
    )
