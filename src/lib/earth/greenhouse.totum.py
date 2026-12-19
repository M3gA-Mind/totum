"""Radiative greenhouse layers, as a grey, global-average model.

Every layer is isothermal and absorbs and emits the same fraction at every thermal wavelength.
The model has no convection, spectral bands, clouds, or horizontal heat transport. Its bounds are
identities of this idealization, not a fit to Earth's measured surface temperature.
"""

from totum.units import middle

_energy = use("energy_balance")


def one_layer_ground_temperature_fourth_power(emission_temperature_fourth_power, absorptivity):
    """Ground temperature to the fourth power with one grey, isothermal layer.

    The layer's energy balance gives a ground-to-emission fourth-power ratio of
    1 / (1 - absorptivity / 2), from 1 to 2. The emission temperature is the blackbody
    temperature that emits the same flux to space.
    """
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
    return (layers + 1) * emission_flux


def _one_layer_allowed(emission_temperature_fourth_power, absorptivity):
    """Emission is nonnegative and grey absorptivity is from 0 to 1."""
    return emission_temperature_fourth_power >= 0 * emission_temperature_fourth_power and (
        0 <= absorptivity <= 1
    )


@law(when=_one_layer_allowed)
def one_layer_greenhouse_bound(emission_temperature_fourth_power, absorptivity):
    """One grey absorbing layer raises ground T^4 by no more than a factor of two.

    For an emission temperature fourth power `E` and layer absorptivity `a` in [0, 1],
    ground T^4 is E / (1 - a/2), so E <= ground T^4 <= 2E. This is exact for the grey model
    and does not assert that Earth's atmosphere is a single grey layer.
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
    """The one-layer bound holds at the transparent, half-absorbing, and opaque limits.

    The algebra proves the bound for every nonnegative emission temperature fourth power and
    every absorptivity from 0 to 1: its denominator is between one half and one. These exact
    checks exercise the endpoints and the midpoint.
    """
    return (
        one_layer_greenhouse_bound(quantity("0 K^4"), 0)
        and one_layer_greenhouse_bound(quantity("254 K^4"), 0)
        and one_layer_greenhouse_bound(quantity("254 K^4"), exact("1/2"))
        and one_layer_greenhouse_bound(quantity("254 K^4"), 1)
        and one_layer_ground_temperature_fourth_power(quantity("254 K^4"), 1) == quantity("508 K^4")
        and _refuses_impossible_absorptivity(quantity("254 K^4"), exact("3/2"))
        and opaque_layers_ground_emission_flux(quantity("238 W/m^2"), 4) == quantity("1190 W/m^2")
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
