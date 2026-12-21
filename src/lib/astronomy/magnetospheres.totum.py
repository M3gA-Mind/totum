"""Magnetospheres: where a planet's magnetic field holds off the solar wind.

The wind from the Sun pushes on a planet's field, and the field pushes back. The nose of the
cavity that the field carves out, the magnetopause, sits where the two pushes are equal
(Chapman and Ferraro). The Earth's sits about ten Earth radii out on the side facing the Sun.
"""

# Other programs of the library, which this one builds on.
_constants = use("constants")
_plasma = use("plasma")
_proton = use("particles").proton

# Where the measured numbers below come from.
use("sources")

# The Earth's field is nearly that of a dipole, a small magnet. IGRF, the international
# reference field, gives its three coefficients for 2020. Of the dipole they give the field at its
# equator, B0 = sqrt(g10^2 + g11^2 + h11^2), about 29.8 uT. The bounds are those that
# `currents` gives them: the file states no error, and 15 nT is the spread between the candidate
# models for 2020 (Alken et al. 2021, https://doi.org/10.1186/s40623-020-01281-4, Table 4).
_g10 = measured("29404.8(50) nT", "igrf-13")
_g11 = measured("1450.9(50) nT", "igrf-13")
_h11 = measured("4652.5(50) nT", "igrf-13")
earth_field = sqrt(_g10**2 + _g11**2 + _h11**2)

# The radius that IGRF works its field out at, which is also the Earth radius of the fit below.
earth_radius = _constants.earth_igrf_reference_radius

# Shue et al. (1997), equation 12, fitted to 553 crossings of the magnetopause: the nose sits at
# (a1 + a2 Bz) (Dp / 1 nPa)^(-1/a4) Earth radii for a northward field Bz in nT, and with a3 in
# place of a2 for a southward one. Dp is the wind's push, with 1.16 times the protons' to count
# its helium. The uncertainties are those of Table 1, from 200 fits to random thirds of the
# crossings.
_shue_nose = measured("11.4(2)", "shue-1997")
_shue_north = measured("0.013(1)", "shue-1997")
_shue_south = measured("0.14(1)", "shue-1997")
_shue_power = measured("6.6(8)", "shue-1997")

# The field just inside a flat boundary is twice the dipole's: the currents in the boundary
# that keep the field in add as much again (Chapman and Ferraro).
_COMPRESSION = 2

# The range of the wind's push over which Shue et al. had crossings.
_WEAKEST_WIND, _STRONGEST_WIND = quantity("0.5 nPa"), quantity("8.5 nPa")


def wind_pressure(mass_density, speed):
    """The push of the solar wind on what stops it: its mass density times its speed squared."""
    return mass_density * speed**2


def nose(field, radius, pressure):
    """Where the field pushes as hard as the wind: the planet's radius times the sixth root of
    the magnetic pressure of twice its field at its equator, `field`, over the wind's `pressure`.

    A dipole's field falls as the cube of the distance, so its pressure falls as the sixth power.
    """
    ratio = _plasma.magnetic_pressure(_COMPRESSION * field) / pressure
    return radius * exp(log(ratio) / 6)


def shue_nose(pressure, northward_field):
    """Where Shue et al. (1997) put the nose for the wind's push and the northward part of its
    field, from their fit to crossings, with the fit's uncertainties."""
    ratio = pressure / quantity("1 nPa")
    slope = _shue_north if northward_field >= quantity("0 nT") else _shue_south
    size = _shue_nose + slope * (northward_field / quantity("1 nT"))
    return size * exp(-log(ratio) / _shue_power) * earth_radius


def _a_field_and_a_wind_that_crossings_cover(distance, field, radius, pressure):
    """The field, the radius, and the distance are above zero, and the wind pushes with 0.5 to
    8.5 nPa, the range over which Shue et al. had crossings."""
    return (
        field > quantity("0 T")
        and radius > quantity("0 m")
        and distance > quantity("0 m")
        and _WEAKEST_WIND <= pressure <= _STRONGEST_WIND
    )


@law(
    when=_a_field_and_a_wind_that_crossings_cover,
    source=(
        "Chapman and Ferraro, A new theory of magnetic storms, Terr. Magn. Atmos. Electr. 36, 77 "
        "(1931), doi:10.1029/te036i002p00077; in the form of Schrijver et al., Principles of "
        "Heliophysics, eq. 5.22, arXiv:1910.14022"
    ),
)
def nose_balances_the_wind(distance, field, radius, pressure):
    """The nose of a magnetosphere sits on average where its field pushes as hard as the wind:
    within 15% of `nose`, for a planet of `radius` whose dipole has `field` at its equator.

    Approximate: it leaves out the plasma inside and the field and heat of the wind, and takes
    the boundary as flat, so it puts the Earth's nose about 7% closer than Shue et al. find at
    1 nPa. A single crossing of the magnetopause can lie further off than the average, by
    1.2 Earth radii as a standard deviation. A southward field in the wind wears the field away,
    by 1.4 Earth radii at 10 nT, and 15% holds from 10 nT south to 10 nT north.
    """
    expected = nose(field, radius, pressure)
    return abs(distance - expected) < expected * exact("0.15")


@theorem
def the_earths_nose_is_about_ten_earth_radii_out():
    """At a push of 1 nPa, the balance puts the nose 10.6 Earth radii out, and the crossings
    11.4 +- 0.6 for no field and 10.0 for 10 nT south.

    At 1 nPa the fitted power of the pressure does not matter, so the whole uncertainty of the
    fit is counted.
    """
    push = quantity("1 nPa")
    balance = nose(earth_field, earth_radius, push) / earth_radius
    held = all(
        nose_balances_the_wind(
            shue_nose(push, quantity(f"{bz} nT")), earth_field, earth_radius, push
        )
        for bz in (-10, 0, 10)
    )
    return exact("10.5") < balance < exact("10.7") and held


@theorem
def the_fitted_power_of_the_push_allows_a_sixth():
    """Shue et al. find the nose moves as the push to the power -1/(6.6 +- 0.8). The balance
    gives -1/6, which lies inside."""
    return agrees(_shue_power, 6, within=exact(3))


@theorem
def the_centre_of_the_fit_agrees_over_the_crossings():
    """At the centre of the fit, from 0.5 to 8.5 nPa and from 10 nT south to 10 nT north, the
    balance puts the nose from 11% closer to 7% further out.

    The fitted power has 0.8 of uncertainty, which away from 1 nPa is too much for any check:
    so this uses its centre, 6.6, and the centres of the other coefficients.
    """
    found = []
    for push in ("0.5 nPa", "2 nPa", "8.5 nPa"):
        for bz in (-10, 0, 10):
            slope = exact("0.013") if bz >= 0 else exact("0.14")
            ratio = quantity(push) / quantity("1 nPa")
            fitted = (exact("11.4") + slope * bz) * exp(-log(ratio) / exact("6.6"))
            balance = nose(earth_field, earth_radius, quantity(push)) / earth_radius
            found.append(exact("0.88") < balance / fitted < exact("1.08"))
    return all(found)


@theorem
def the_balance_refuses_a_wind_outside_the_crossings():
    """A push of 0.3 or 10 nPa is outside the crossings and refused; 2 nPa is inside. A nose
    twice as far out as the balance puts it is not what the law says."""
    inside = nose_balances_the_wind.applies(
        10 * earth_radius, earth_field, earth_radius, quantity("2 nPa")
    )
    weak, strong = (
        nose_balances_the_wind.applies(10 * earth_radius, earth_field, earth_radius, quantity(push))
        for push in ("0.3 nPa", "10 nPa")
    )
    far = 2 * nose(earth_field, earth_radius, quantity("2 nPa"))
    return (
        inside
        and not (weak or strong)
        and not nose_balances_the_wind(far, earth_field, earth_radius, quantity("2 nPa"))
    )


@theorem
def a_typical_wind_pushes_with_about_one_nanopascal():
    """Protons at 5 per cubic centimetre and 400 km/s push with 1.34 nPa."""
    density = 5 * quantity("1 cm^-3") * _proton.mass
    push = wind_pressure(density, quantity("400 km/s"))
    return abs(push - quantity("1.338 nPa")) < quantity("0.001 nPa")
