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
    field, from their fit to crossings, with the fit's uncertainties.

    Only over the pushes they had crossings for, 0.5 to 8.5 nPa; outside that the fit is refused
    rather than carried on.
    """
    if not _WEAKEST_WIND <= pressure <= _STRONGEST_WIND:
        raise ChemError(
            f"the fit covers a push of 0.5 to 8.5 nPa, the crossings it was made from, "
            f"and not {pressure}"
        )
    ratio = pressure / quantity("1 nPa")
    slope = _shue_north if northward_field >= quantity("0 nT") else _shue_south
    size = _shue_nose + slope * (northward_field / quantity("1 nT"))
    return size * exp(-log(ratio) / _shue_power) * earth_radius


def _a_field_and_a_wind(distance, field, radius, pressure):
    """The field, the radius, the distance, and the wind's push are above zero."""
    return (
        field > quantity("0 T")
        and radius > quantity("0 m")
        and distance > quantity("0 m")
        and pressure > quantity("0 Pa")
    )


@law(
    when=_a_field_and_a_wind,
    source=(
        "Chapman and Ferraro, A new theory of magnetic storms, Terr. Magn. Atmos. Electr. 36, 77 "
        "(1931), doi:10.1029/te036i002p00077; in the form of Schrijver et al., Principles of "
        "Heliophysics, eq. 5.22, arXiv:1910.14022"
    ),
)
def nose_balances_the_wind(distance, field, radius, pressure):
    """The nose of a magnetosphere sits where its field pushes exactly as hard as the wind.

    The field just inside a flat boundary is twice the dipole's, and a dipole's pressure falls as
    the sixth power of the distance, so the magnetic pressure at the planet's surface times the
    sixth power of its `radius` is the wind's `pressure` times the sixth power of `distance`.
    Stated that way it needs no root. `nose` solves it for the distance.

    This is the balance itself and claims no band around it: it leaves out the plasma inside the
    cavity and the field and heat of the wind, and takes the boundary as flat. How far the real
    nose sits from it is reported, and not claimed, by
    `the_balance_sits_from_eleven_percent_inside_to_seven_outside_the_fit`: over the pushes that
    Shue et al. fitted it runs from 11% inside their nose to 7% outside it, and a single crossing
    can lie 1.2 Earth radii from their fit.
    """
    pushing = _plasma.magnetic_pressure(_COMPRESSION * field)
    return agrees(pushing * radius**6, pressure * distance**6)


@theorem
def the_earths_nose_is_about_ten_earth_radii_out():
    """At a push of 1 nPa, the balance puts the nose 10.6 Earth radii out, and the crossings
    11.4 for no field in the wind and 10.0 for 10 nT south.

    At 1 nPa the fitted power of the pressure does not matter, so the whole uncertainty of the
    fit is counted. The distance the balance gives satisfies the law, which holds the closed form
    and the law against each other; what the crossings say is only reported beside it.
    """
    push = quantity("1 nPa")
    balance = nose(earth_field, earth_radius, push)
    fitted = shue_nose(push, quantity("0 nT")) / earth_radius
    south = shue_nose(push, quantity("-10 nT")) / earth_radius
    return (
        exact("10.5") < balance / earth_radius < exact("10.7")
        and nose_balances_the_wind(balance, earth_field, earth_radius, push)
        and agrees(fitted, exact("11.4"))
        and agrees(south, exact(10))
    )


@theorem
def the_fitted_power_of_the_push_allows_a_sixth():
    """Shue et al. find the nose moves as the push to the power -1/(6.6 +- 0.8). The balance
    gives -1/6, which lies inside."""
    return agrees(_shue_power, 6, within=exact(3))


@theorem
def the_balance_sits_from_eleven_percent_inside_to_seven_outside_the_fit():
    """At the centre of the fit, from 0.5 to 8.5 nPa and from 10 nT south to 10 nT north, the
    balance puts the nose from 11% closer to 7% further out.

    This reports what the comparison comes to; no law here claims a band, and the numbers below
    are read off the fit rather than chosen to cover it. The fitted power has 0.8 of uncertainty,
    which away from 1 nPa is too much for any check, so this uses its centre, 6.6, and the centres
    of the other coefficients.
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
def the_balance_needs_a_planet_a_field_and_a_wind_that_pushes():
    """A wind that pushes with nothing, and a planet of no size, are outside the law's range; a
    nose twice as far out as the balance puts it does not satisfy it."""
    push = quantity("2 nPa")
    inside = nose_balances_the_wind.applies(10 * earth_radius, earth_field, earth_radius, push)
    nothing = nose_balances_the_wind.applies(10 * earth_radius, earth_field, earth_radius, 0 * push)
    flat = nose_balances_the_wind.applies(10 * earth_radius, earth_field, 0 * earth_radius, push)
    far = 2 * nose(earth_field, earth_radius, push)
    return (
        inside
        and not (nothing or flat)
        and not nose_balances_the_wind(far, earth_field, earth_radius, push)
    )


@theorem
def a_typical_wind_pushes_with_about_one_nanopascal():
    """Protons at 5 per cubic centimetre and 400 km/s push with 1.34 nPa."""
    density = 5 * quantity("1 cm^-3") * _proton.mass
    push = wind_pressure(density, quantity("400 km/s"))
    return abs(push - quantity("1.338 nPa")) < quantity("0.001 nPa")


# A storm: hot ions drifting round the Earth make a ring of current that weakens the field at the
# ground (Dst). And the merging of the wind's field with the Earth's, which feeds it.

_DPS = (
    "Dessler and Parker, J. Geophys. Res. 64, 2239 (1959); Sckopke, J. Geophys. Res. 71, 3125"
    " (1966); in modern form as given by Vasyliunas, Ann. Geophys. 24, 1085 (2006), eq. 1"
)
_SWEET_PARKER = (
    "Sweet (1958) and Parker, J. Geophys. Res. 62, 509 (1957), as given by Loureiro and Uzdensky,"
    " Magnetic reconnection: from the Sweet-Parker model to stochastic plasmoid chains,"
    " arXiv:1507.07756 (2015), section 1.2"
)
_mu0 = _constants.vacuum_permeability


def ring_current_depression(energy, field=None, radius=None):
    """How much the field at the ground drops for trapped particles of total energy U:
    mu0 U / (2 pi B0 R^3), with B0 the dipole's field at the equator and R the planet's radius.
    The Earth's, unless given."""
    field = earth_field if field is None else field
    radius = earth_radius if radius is None else radius
    if not energy >= 0 * energy:
        raise ChemError(f"the energy of the trapped particles cannot be below zero: {energy}")
    return _mu0 * energy / (2 * pi * field * radius**3)


def _particles_in_a_dipole(depression, energy, field, radius):
    """The particles' energy is not below zero, and the field and the radius are above zero."""
    return energy >= 0 * energy and field > 0 * field and radius > 0 * radius


@law(when=_particles_in_a_dipole, source=_DPS)
def dessler_parker_sckopke(depression, energy, field, radius):
    """Particles trapped in a dipole, of total kinetic energy U, weaken the field at its centre by
    mu0 U / (2 pi B0 R^3): mu . b = 2 U, with mu the dipole moment.

    It sums the drift currents of the particles in the unperturbed dipole, so it holds while the
    ring's own field is small beside the dipole's, and the pressure falls to zero inside the
    region counted; the currents of the magnetopause and the ionosphere add their own parts to
    the measured Dst. A negative energy is refused: a kinetic energy cannot be below zero.
    """
    return agrees(depression, _mu0 * energy / (2 * pi * field * radius**3))


def lundquist_number(length, alfven_speed, diffusivity):
    """S = L v_A / eta: how much slower the field leaks through a sheet of length L than it is
    carried along it."""
    for name, value in (("length", length), ("speed", alfven_speed), ("diffusivity", diffusivity)):
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")
    return length * alfven_speed / diffusivity


def _a_thin_sheet(inflow, alfven_speed, lundquist):
    """The Alfven speed is above zero and S is above 1, so the sheet is thinner than it is long."""
    return alfven_speed > 0 * alfven_speed and lundquist > 1


@law(when=_a_thin_sheet, source=_SWEET_PARKER)
def sweet_parker(inflow, alfven_speed, lundquist):
    """In Sweet and Parker's steady sheet the field flows in at v_A / sqrt(S): (u_in / v_A)^2 S = 1.

    It is the steady, resistive model, with the plasma leaving at v_A. Below S = 1 the sheet would
    be thicker than its length, and the field simply diffuses; the law refuses it. Measured
    rates in space are near a tenth of v_A, far faster than this at the S of the magnetotail.
    """
    return agrees(inflow**2 * lundquist, alfven_speed**2)


@theorem
def a_storm_of_minus_one_hundred_nanotesla_holds_four_petajoules():
    """For every B0, R > 0, mu . b = 2 U with mu = 4 pi B0 R^3 / mu0 is the depression above.
    At the Earth 10^15 J of ring current lowers the field by about 25.6 nT, so a storm of
    -100 nT holds about 4 10^15 J."""
    field, radius, energy = unknown("field", "T"), unknown("radius", "m"), unknown("energy", "J")
    mu0, circle = unknown("mu0", "N A^-2"), unknown("circle constant")
    with given(field > 0, radius > 0, mu0 > 0, circle > 0):
        moment = 4 * circle * field * radius**3 / mu0
        depression = mu0 * energy / (2 * circle * field * radius**3)
        dps = show(moment * depression == 2 * energy)
    peta = quantity("1e15 J")
    drop = ring_current_depression(peta)
    storm = quantity("100 nT") / drop * peta
    return (
        dps
        and quantity("25 nT") < drop < quantity("26.5 nT")
        and quantity("3.7e15 J") < storm < quantity("4.1e15 J")
        and dessler_parker_sckopke(drop, peta, earth_field, earth_radius)
        and not dessler_parker_sckopke(2 * drop, peta, earth_field, earth_radius)
        and dessler_parker_sckopke.applies(drop, peta, earth_field, earth_radius)
        and not dessler_parker_sckopke.applies(drop, -peta, earth_field, earth_radius)
    )


@theorem
def sweet_parker_reconnection_is_too_slow_for_the_magnetotail():
    """Mass in, u_in L = v_A delta, and the field leaking through the sheet, u_in delta = eta,
    give (u_in / v_A)^2 S = 1 for every such sheet. At S = 10^15, as in the Earth's tail, that is
    a rate of about 3 10^-8 v_A, against the tenth seen."""
    u, va, length = unknown("inflow", "m/s"), unknown("alfven speed", "m/s"), unknown("length", "m")
    eta = unknown("diffusivity", "m^2/s")
    with given(u > 0, va > 0, length > 0, eta > 0):
        delta = u * length / va
        sweet = show(u**2 * (length * va / (u * delta)) == va**2)
    speed = quantity("1000 km/s")
    tail = exact(10) ** 15
    inflow = speed / sqrt(tail)
    return (
        sweet
        and inflow < speed * exact("1e-7")
        and sweet_parker(inflow, speed, tail)
        and not sweet_parker(speed / 10, speed, tail)
        and sweet_parker.applies(inflow, speed, tail)
        # A sheet thicker than its length is no sheet: the field just diffuses.
        and not sweet_parker.applies(speed, speed, exact("1/2"))
    )
