"""Planet air: how a planet's atmosphere thins with height, and what it does to a transit.

Air at rest carries its own weight, so its pressure falls with height. If the air has one
temperature T throughout, its density is its pressure times m / (k T) for molecules of mass m, and
the pressure falls by a factor e over each scale height H = k T / (m g), where g is the planet's
pull at its surface. A hot, light, weakly pulled atmosphere is tall.

When a planet passes in front of its star, the starlight that grazes its limb goes through this
air. A ring one scale height deep around the planet hides 2 R_p H / R_*^2 of the star (Brown 2001,
eq. 3). Where the air is more opaque, at one wavelength than at another, the planet looks bigger by
H times the log of the ratio of the opacities, and hides more of the star by that ring times that
log.
"""

# Other programs of the library, which this one builds on.
_constants = use("constants")
_fluids = use("fluids")
_orbits = use("orbits")

# Where the measured numbers below come from.
use("sources")

_k = _constants.boltzmann


def scale_height(temperature, molecule, gravity):
    """The height over which the pressure of air at one temperature falls by e: k T / (m g), for
    molecules of mean mass `molecule` under the pull `gravity`."""
    return _k * temperature / (molecule * gravity)


def pressure_at(height, base_pressure, scale):
    """The pressure `height` above where it is `base_pressure`, in air of scale height `scale`."""
    return base_pressure * exp(-height / scale)


def limb_ring(planet_radius, star_radius, scale):
    """The share of the star that a ring one scale height deep around the planet's limb hides:
    2 R_p H / R_*^2 (Brown 2001, eq. 3)."""
    return 2 * planet_radius * scale / star_radius**2


def feature_depth(planet_radius, star_radius, scale, opacity_ratio):
    """How much more of the star the planet hides where its air is `opacity_ratio` times as
    opaque: the limb ring times the log of the ratio, as the air turns opaque H ln(ratio)
    higher up (Brown 2001)."""
    return limb_ring(planet_radius, star_radius, scale) * log(opacity_ratio)


def _air_at_rest(pressure, base_pressure, height, temperature, molecule, gravity):
    """The pressures, the temperature, the molecule's mass, and the pull are above zero."""
    return (
        pressure > quantity("0 Pa")
        and base_pressure > quantity("0 Pa")
        and temperature > quantity("0 K")
        and molecule > quantity("0 kg")
        and gravity > quantity("0 m/s^2")
    )


@law(
    when=_air_at_rest,
    source=(
        "Brown, Transmission spectra as diagnostics of extrasolar giant planet atmospheres, "
        "Astrophys. J. 553, 1006 (2001), eq. 3, doi:10.1086/320950"
    ),
)
def isothermal_air_thins_by_e_each_scale_height(
    pressure, base_pressure, height, temperature, molecule, gravity
):
    """In air at rest at one temperature, the pressure `height` above the base agrees with the
    base pressure times exp(-height / H), with H the `scale_height`.

    Approximate: it holds for an ideal gas of one temperature and one mean molecular mass, over
    heights small next to the planet's radius, so that its pull does not change. Real air is not
    of one temperature, and the law then holds layer by layer.
    """
    scale = scale_height(temperature, molecule, gravity)
    return agrees(pressure, pressure_at(height, base_pressure, scale))


# The mean molar mass of dry air (ISO TR 29922:2017).
_air = measured("28.96546(17) g/mol", "iso-tr-29922-2017") / _constants.avogadro
_g = _constants.standard_gravity
_sea = quantity("101325 Pa")
_cool = quantity("288.15 K")


@theorem
def a_thin_layer_of_air_weighs_what_hydrostatics_says():
    """Over the bottom 10 cm of air at 15 C and one atmosphere, the pressure drop of the
    scale-height law agrees with the weight of the layer, density times g times its depth, the
    `hydrostatics` of a fluid, with the density of an ideal gas, p m / (k T)."""
    depth = quantity("10 cm")
    scale = scale_height(_cool, _air, _g)
    top = pressure_at(depth, _sea, scale)
    density = _sea * _air / (_k * _cool)
    return isothermal_air_thins_by_e_each_scale_height(
        top, _sea, depth, _cool, _air, _g
    ) and _fluids.hydrostatics(_sea, top, density, depth)


@theorem
def the_earths_air_is_about_eight_kilometres_tall():
    """Air at 15 C under the Earth's standard pull has a scale height of 8.43 km, and its
    pressure is a third of a sea-level atmosphere 9.3 km up."""
    scale = scale_height(_cool, _air, _g)
    third = pressure_at(quantity("9.3 km"), _sea, scale) / _sea
    return quantity("8.43 km") < scale < quantity("8.44 km") and exact("0.33") < third < exact(
        "0.34"
    )


@theorem
def a_hot_jupiters_air_is_hundreds_of_kilometres_tall():
    """Molecular hydrogen at 1400 K under a pull of 10 m/s^2, the example of Brown (2001), has a
    scale height of 577 km. Brown printed 770 km, which would need a mean molecular mass of 1.5
    daltons. For a planet of 1.55 Jupiter radii, a ring of 577 km hides 1.6e-4 of a star of 1.3
    solar radii; Brown's 2e-4 is that of his 770 km around the same star, not around a star the
    size of the Sun, around which it would be 3.5e-4."""
    hydrogen, pull = quantity("2.016 Da"), quantity("10 m/s^2")
    scale = scale_height(quantity("1400 K"), hydrogen, pull)
    planet = exact("1.55") * _orbits.jupiter.radius
    star = exact("1.3") * _orbits.sun.radius
    printed = quantity("770 km")
    return (
        quantity("575 km") < scale < quantity("580 km")
        and exact("1.5e-4") < limb_ring(planet, star, scale) < exact("1.7e-4")
        and exact("2.0e-4") < limb_ring(planet, star, printed) < exact("2.2e-4")
        and exact("3.4e-4") < limb_ring(planet, _orbits.sun.radius, printed) < exact("3.6e-4")
    )


@theorem
def a_feature_is_deeper_by_the_log_of_the_opacity():
    """Where the air is e^3 times as opaque, the planet hides three limb rings more of the star;
    where it is no more opaque, nothing more."""
    planet, star = _orbits.jupiter.radius, _orbits.sun.radius
    scale = quantity("500 km")
    ring = limb_ring(planet, star, scale)
    return agrees(feature_depth(planet, star, scale, exp(3)), 3 * ring) and agrees(
        feature_depth(planet, star, scale, 1), 0 * ring
    )


@theorem
def air_without_a_pull_is_refused():
    """Air with no pull on it does not settle, and is outside the law; a pressure that does not
    fall with height breaks it."""
    law = isothermal_air_thins_by_e_each_scale_height
    case = (_sea, quantity("1 km"), _cool, _air)
    return (
        not law.applies(_sea, *case, quantity("0 m/s^2"))
        and law.applies(_sea, *case, _g)
        and not law(_sea, *case, _g)
    )
