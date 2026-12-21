"""Radiative greenhouse layers, as a grey, global-average model.

Every layer is isothermal and absorbs and emits the same fraction at every thermal wavelength.
The model has no convection, spectral bands, clouds, or horizontal heat transport. Its bounds are
identities of this idealization, not a fit to Earth's measured surface temperature. The ideal
opaque-layer balance follows Pierrehumbert, *Principles of Planetary Climate* (2010), Chapter 3,
and the equal upward and downward longwave emission is the blackbody-layer energy balance.
"""

from totum.numbers.units import middle

_counting = use("counting")
_energy = use("energy_balance")

# Pierrehumbert, Principles of Planetary Climate, Cambridge University Press, 2010, §§3.3 and
# 3.5: https://geosci.uchicago.edu/~rtp1/PrinciplesPlanetaryClimate/. For the opaque-layer
# interface balances, see also Penn State METEO 300 §7.2:
# https://courses.ems.psu.edu/meteo300/node/647.


def _opaque_layers_flux_formula(emission_flux, layers):
    """The ground emits n + 1 equal fluxes when n opaque layers lie above it."""
    return (layers + 1) * emission_flux


def one_layer_ground_temperature_fourth_power(emission_temperature_fourth_power, absorptivity):
    """Ground temperature to the fourth power with one grey, isothermal layer.

    The layer's energy balance gives a ground-to-emission fourth-power ratio of
    1 / (1 - absorptivity / 2), from 1 to 2. The emission temperature is the blackbody
    temperature that emits the same flux to space.
    """
    _counting.no_truth_values(
        emission_temperature_fourth_power=emission_temperature_fourth_power,
        absorptivity=absorptivity,
    )
    if emission_temperature_fourth_power < 0 * emission_temperature_fourth_power:
        raise ChemError("emission temperature to the fourth power must not be negative")
    if not 0 <= absorptivity <= 1:
        raise ChemError("absorptivity must be from 0 to 1")
    return emission_temperature_fourth_power / (1 - absorptivity / 2)


def opaque_layers_ground_emission_flux(emission_flux, layers):
    """Ground emission flux with `layers` opaque, emitting layers above it.

    Each layer is in radiative balance, and the top layer emits the flux to space. With `n`
    opaque layers, ground emission is `n + 1` times the top emission. The fluxes have units
    W/m^2; this idealization excludes convection and is not an estimate of Earth's actual layers.
    """
    if isinstance(layers, bool) or not isinstance(layers, int) or layers < 0:
        raise ChemError("layers must be a whole number from 0 up")
    if emission_flux < 0 * emission_flux:
        raise ChemError("emission flux must not be negative")
    return _opaque_layers_flux_formula(emission_flux, layers)


def opaque_layers_ground_temperature_fourth_power(emission_temperature_fourth_power, layers):
    """Ground T^4 for `layers` opaque layers, relative to the blackbody emission temperature.

    Since blackbody flux is sigma times T^4, the exact flux multiplier also multiplies T^4.
    The multiplier applies under the ideal opaque-layer assumptions.
    """
    if isinstance(layers, bool) or not isinstance(layers, int) or layers < 0:
        raise ChemError("layers must be a whole number from 0 up")
    if emission_temperature_fourth_power < 0 * emission_temperature_fourth_power:
        raise ChemError("emission temperature to the fourth power must not be negative")
    return _opaque_layers_flux_formula(emission_temperature_fourth_power, layers)


def _opaque_stack_allowed(ground_flux, emission_flux, layers):
    """Outgoing and ground fluxes are nonnegative, and layer count is a whole number from 0 up."""
    return (
        type(layers) is int
        and layers >= 0
        and ground_flux >= 0 * ground_flux
        and emission_flux >= 0 * emission_flux
    )


_OPAQUE_LAYERS_SOURCE = (
    "Penn State METEO 300, §7.2, Atmospheric Radiation and Earth's Climate, "
    "https://courses.ems.psu.edu/meteo300/node/647"
)


@law(when=_opaque_stack_allowed, source=_OPAQUE_LAYERS_SOURCE)
def opaque_layers_greenhouse_law(ground_flux, emission_flux, layers):
    """With n identical, isothermal, fully absorbing longwave layers, ground flux is (n + 1) OLR.

    The atmosphere is transparent to sunlight; all absorbed sunlight reaches the surface. Each
    layer is in steady radiative balance, emits equally up and down, and has no convection or
    heat storage. At planetary equilibrium the outgoing longwave radiation (OLR) equals absorbed
    sunlight, as in `energy_balance`. The result is a ground-flux multiplier for the ideal column.
    Since blackbody flux is sigma T^4, the same ratio gives ground T^4 relative to the effective
    emission T^4.
    """
    return ground_flux == opaque_layers_ground_emission_flux(emission_flux, layers)


def _one_layer_allowed(emission_temperature_fourth_power, absorptivity):
    """Emission T^4 is nonnegative and grey absorptivity is a number from 0 to 1."""
    _counting.no_truth_values(
        emission_temperature_fourth_power=emission_temperature_fourth_power,
        absorptivity=absorptivity,
    )
    return emission_temperature_fourth_power >= 0 * emission_temperature_fourth_power and (
        0 <= absorptivity <= 1
    )


_GREY_LAYER_SOURCE = (
    "Wikipedia, Idealized greenhouse model, one atmospheric layer of emissivity epsilon, "
    "https://en.wikipedia.org/wiki/Idealized_greenhouse_model, read on 2026-12-20"
)


@law(when=_one_layer_allowed, source=_GREY_LAYER_SOURCE)
def one_layer_greenhouse_bound(emission_temperature_fourth_power, absorptivity):
    """One grey absorbing layer raises ground T^4 by no more than a factor of two.

    For an emission temperature fourth power `E` and layer absorptivity `a` in [0, 1],
    ground T^4 is E / (1 - a/2), so E <= ground T^4 <= 2E. The blackbody surface absorbs
    all the sunlight that enters the model. The layer and surface are in radiative balance,
    and the layer emits equally upward and downward.
    """
    ground = one_layer_ground_temperature_fourth_power(
        emission_temperature_fourth_power, absorptivity
    )
    return emission_temperature_fourth_power <= ground <= 2 * emission_temperature_fourth_power


def _refuses_impossible_absorptivity(emission_temperature_fourth_power, absorptivity):
    """Whether the one-layer law refuses an absorptivity outside its physical range."""
    try:
        one_layer_greenhouse_bound(emission_temperature_fourth_power, absorptivity)
    except ChemError:
        return True
    return False


@theorem
def one_layer_greenhouse_at_most_doubles_t4():
    """Ground T^4 lies between E and 2E for every emission T^4 E >= 0 and absorptivity in [0, 1].

    The denominator 1 - absorptivity / 2 lies between one half and one,
    so it is positive throughout the range.
    """
    emission = unknown("emission", "K^4")
    absorptivity = unknown("absorptivity")
    with given(emission >= 0, absorptivity >= 0, absorptivity <= 1):
        return show(one_layer_greenhouse_bound(emission, absorptivity))


@theorem
def one_layer_greenhouse_checks_exact_values_and_range():
    """Check the one-layer law from transparent to opaque and refuse absorptivity above one."""
    return (
        one_layer_greenhouse_bound(quantity("0 K^4"), 0)
        and one_layer_greenhouse_bound(quantity("254 K^4"), 0)
        and one_layer_greenhouse_bound(quantity("254 K^4"), exact("1/2"))
        and one_layer_greenhouse_bound(quantity("254 K^4"), 1)
        and one_layer_ground_temperature_fourth_power(quantity("254 K^4"), 1) == quantity("508 K^4")
        and _refuses_impossible_absorptivity(quantity("254 K^4"), exact("3/2"))
    )


@theorem
def opaque_layer_fluxes_satisfy_the_exact_balance_recurrence():
    """For any nonnegative layer offset, adjacent opaque-layer fluxes balance exactly.

    If `k` layers lie above one layer, its two inputs are k and k + 2 copies of the top flux,
    while its equal upward and downward emissions are each k + 1 copies. The recurrence gives
    ground flux (n + 1) times OLR after n layers; its base case is the no-layer surface.
    """
    top_flux = unknown("top_flux", "W/m^2")
    layers_above = unknown("layers_above")
    with given(top_flux >= 0, layers_above >= 0):
        from_above = layers_above * top_flux
        emitted = (layers_above + 1) * top_flux
        from_below = (layers_above + 2) * top_flux
        recurrence = show(from_above + from_below == 2 * emitted)
        n_layers = layers_above + 1
        stack = _opaque_layers_flux_formula(top_flux, n_layers)
        next_stack = _opaque_layers_flux_formula(top_flux, n_layers + 1)
        adds_one = show(next_stack == stack + top_flux)
        return recurrence and adds_one


@theorem
def opaque_layers_balance_against_absorbed_planetary_sunlight():
    """With two opaque layers, ground emission balances absorbed sunlight and downward emission."""
    solar_constant, albedo = quantity("1360 W/m^2"), exact("0.3")
    outgoing = _energy.absorbed_solar_flux(solar_constant, albedo)
    ground = opaque_layers_ground_emission_flux(outgoing, 2)
    return (
        _energy.global_mean_energy_balance(solar_constant, albedo, outgoing)
        and opaque_layers_greenhouse_law(ground, outgoing, 2)
        and ground == outgoing + 2 * outgoing
    )


@theorem
def opaque_layer_law_checks_integer_counts_and_flux_range():
    """The opaque-stack law accepts nonnegative integral counts and refuses other counts."""
    outgoing = quantity("238 W/m^2")
    return (
        opaque_layers_ground_emission_flux(outgoing, 4) == quantity("1190 W/m^2")
        and all(
            opaque_layers_greenhouse_law.applies(
                opaque_layers_ground_emission_flux(outgoing, count), outgoing, count
            )
            for count in (0, 1, 2, 4)
        )
        and all(
            opaque_layers_ground_temperature_fourth_power(quantity("254 K^4"), count)
            == (count + 1) * quantity("254 K^4")
            for count in (0, 1, 2, 4)
        )
        and not opaque_layers_greenhouse_law.applies(outgoing, outgoing, -1)
        and not opaque_layers_greenhouse_law.applies(outgoing, outgoing, True)
        and not opaque_layers_greenhouse_law.applies(outgoing, -outgoing, 1)
    )


@theorem
def earth_emission_temperature_is_about_255_kelvin():
    """The central CERES outgoing flux corresponds to a blackbody emission temperature near 255 K.

    This computes an effective emission temperature from the flux central value; it is not an
    independent temperature measurement or a test of greenhouse warming. The flux remains marked
    as measured, including its source and uncertainty, but its uncertainty is not propagated here.
    """
    measured_outgoing = middle(_energy.observed_outgoing_flux)
    temperature_fourth_power = _energy.blackbody_temperature_fourth_power(measured_outgoing)
    return abs(sqrt(sqrt(temperature_fourth_power)) - quantity("255 K")) < quantity("2 K")
