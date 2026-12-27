"""Wind-driven gyres: how the wind turns a whole ocean, and why its fastest current is on the west.

Over most of an ocean basin the water moves slowly and in balance. The wind twists the surface
through the curl of its stress, and the only thing that can take up that twist, far from the
coasts, is water moving north or south to where the planet turns faster or slower. That is
Sverdrup's balance: beta V = curl tau, with V the northward mass transport through the whole
depth, per metre of east-west width, and beta = df/dy how much the turning grows northward.

The water that the interior carries south has to come back north somewhere. Friction has to
undo what the wind put in, and the vorticity of the planet only lets that happen in a narrow
current on the western side of the basin. With a drag r on the depth-mean flow the current is
r / beta wide (Stommel); with a lateral viscosity nu it is (nu / beta)^(1/3) wide (Munk). That
is why the Gulf Stream and the Kuroshio are on the west, and why they are fast.

What these laws do not do: they say nothing about the flow in the boundary current beyond its
width, nothing about how the current leaves the coast, nothing about eddies, and nothing about
the vertical structure of the gyre. Sverdrup's balance also holds only away from the coasts and
for steady flow. Sverdrup (1947, PNAS 33, 318, doi:10.1073/pnas.33.11.318) and Stommel (1948,
Trans. AGU 29, 202, doi:10.1029/TR029i002p00202) are the original papers. The equations here are
taken from the two papers cited by the laws, which state them in full.
"""

_SVERDRUP = (
    "Bhagtani, Hogg, Holmes and Constantinou, Surface heating steers planetary-scale ocean"
    " circulation, J. Phys. Oceanogr. 53, 2375 (2023), doi:10.1175/JPO-D-23-0016.1,"
    " arXiv:2301.11474, eq. 1, after Sverdrup, PNAS 33, 318 (1947)"
)
_STOMMEL_MUNK = (
    "Maddison, Online learning in idealized ocean gyres, J. Adv. Model. Earth Syst. (2025),"
    " doi:10.1029/2024MS004883, arXiv:2412.06393, Sec. 2.1 and Table 1, after Stommel, Trans."
    " AGU 29, 202 (1948), and Munk, J. Meteorol. 7, 80 (1950)"
)

use("sources")

_constants = use("constants")
_flow = use("rotating_flow")

# Units: the wind stress curl, a rate of growth of f northward, a mass transport, a length.
_curl, _per_ms = quantity("1 N m^-3"), quantity("1 m^-1 s^-1")
_transport, _m = quantity("1 kg m^-1 s^-1"), quantity("1 m")
_per_s, _m2_s = quantity("1 s^-1"), quantity("1 m^2/s")
_QUANTITY = type(_m)


def _in(unit, *values):
    """Whether every value is a quantity in `unit`, for ranges, which never raise."""
    return all(isinstance(v, _QUANTITY) and v.dimension == unit.dimension for v in values)


def _need_above_zero(unit, **named):
    """Refuse a quantity that is zero or negative, or that is in the wrong unit."""
    for name, value in named.items():
        if not value > 0 * unit:
            raise ChemError(f"the {name.replace('_', ' ')} must be above zero: it is {value}")


def beta_parameter(spin, latitude, radius=_constants.earth_mean_radius):
    """How fast the turning f grows northward: beta = 2 Omega cos(phi) / a.

    f = 2 Omega sin(phi), and a step north of dy turns the latitude by dy / a. It is largest at
    the equator and zero at the poles.
    """
    _need_above_zero(_per_s, spin=spin)
    _need_above_zero(_m, radius=radius)
    return 2 * spin * cos(latitude) / radius


def sverdrup_transport(curl, beta):
    """V = curl tau / beta: the northward mass transport through the whole depth, per metre."""
    if not _in(_curl, curl):
        raise ChemError(f"the curl must be a wind stress curl in N/m^3: it is {curl}")
    _need_above_zero(_per_ms, beta=beta)
    return curl / beta


def _a_turning_interior(transport, curl, beta):
    """The transport is in kg/(m s), the curl in N/m^3 and beta in 1/(m s), and beta is above zero.

    So f grows northward, and a curl or a transport in some other unit is outside.
    """
    return (
        _in(_transport, transport) and _in(_curl, curl) and _in(_per_ms, beta) and beta > 0 * beta
    )


@law(when=_a_turning_interior, source=_SVERDRUP)
def sverdrup_balance(transport, curl, beta):
    """Away from the coasts, beta times the northward mass transport equals the wind stress curl.

    The transport V is the density times the northward velocity, integrated through the whole
    depth: kilograms per second through each metre of an east-west line. The balance is for the
    time-mean flow in the interior of a basin. At the western coast it fails, and a boundary
    current closes the gyre.
    """
    return agrees(beta * transport, curl)


def stommel_width(drag, beta):
    """r / beta: the width of the western current when bottom drag r undoes the wind."""
    _need_above_zero(_per_s, drag=drag)
    _need_above_zero(_per_ms, beta=beta)
    return drag / beta


def munk_width(viscosity, beta):
    """(nu / beta)^(1/3): the width of the western current when lateral viscosity nu undoes it.

    The cube root is not exact, so it is computed with a bound; `munk_layer` compares cubes.
    """
    _need_above_zero(_m2_s, viscosity=viscosity)
    _need_above_zero(_per_ms, beta=beta)
    return exp(log(viscosity / beta / _m**3) / 3) * _m


def _thin_layer(width, damping, beta, basin, unit):
    """Whether the widths are lengths, and damping (in `unit`), beta and the basin are above 0."""
    return (
        _in(_m, width, basin)
        and _in(unit, damping)
        and _in(_per_ms, beta)
        and damping > 0 * damping
        and beta > 0 * beta
        and basin > 0 * basin
    )


def _a_dragged_layer(width, damping, beta, basin):
    """The widths are lengths, the drag is per second, and the drag, beta and basin are above 0."""
    return _thin_layer(width, damping, beta, basin, _per_s)


def _a_viscous_layer(width, damping, beta, basin):
    """The widths are lengths, the viscosity is in m^2/s, and it, beta and the basin are above 0."""
    return _thin_layer(width, damping, beta, basin, _m2_s)


@law(when=_a_dragged_layer, source=_STOMMEL_MUNK)
def stommel_layer(width, damping, beta, basin):
    """With a linear drag r on the flow, the western boundary current is r / beta wide.

    `damping` is the drag r, per second. The current is a boundary layer only where r / beta is
    much less than the basin is wide; `western_intensification` gives that ratio.
    """
    return agrees(width, damping / beta)


@law(when=_a_viscous_layer, source=_STOMMEL_MUNK)
def munk_layer(width, damping, beta, basin):
    """With a lateral viscosity nu, the western boundary current is (nu / beta)^(1/3) wide.

    `damping` is the viscosity nu, in m^2/s. The law compares the cube of the width with
    nu / beta, so that a width computed with a bound can be checked exactly.
    """
    return agrees(width**3, damping / beta)


def western_intensification(basin, width):
    """How much faster the western current is than the interior flow it returns: basin / width.

    The interior carries the Sverdrup transport across the whole basin; the boundary current
    carries the same water back through its own width, at the same depth. This is the ratio of
    the two mean speeds that conservation of mass alone gives, not the speed in the current.
    """
    _need_above_zero(_m, basin=basin, width=width)
    return basin / width


_beta = quantity("2e-11 m^-1 s^-1")
_drag, _viscosity = quantity("1e-7 s^-1"), quantity("10 m^2/s")
_basin = quantity("4000 km")
_stress, _half = quantity("0.1 N m^-2"), quantity("2000 km")


@theorem
def the_turning_grows_northward_by_2e_11_at_30_degrees():
    """At 30 degrees on the Earth beta is 1.98e-11 per metre per second, the 2e-11 of Maddison's
    gyre, and at the equator it is twice the spin over the radius, its largest. On a plane where
    the turning does not grow northward, with beta zero, Sverdrup's balance is refused."""
    quarter = pi / 2
    spin = _flow.earth_spin
    thirty = beta_parameter(spin, quarter / 3)
    return (
        quantity("1.97e-11 m^-1 s^-1") < thirty < quantity("1.99e-11 m^-1 s^-1")
        and agrees(beta_parameter(spin, 0 * quarter), 2 * spin / _constants.earth_mean_radius)
        and not sverdrup_balance.applies(0 * _transport, 0 * _curl, 0 * _per_ms)
    )


@theorem
def a_negative_curl_drives_the_subtropical_interior_south():
    """For every negative curl and positive beta the interior moves south.

    Maddison's wind blows east as tau_0 cos(pi y / L), with tau_0 = 0.1 N/m^2 and L = 2000 km.
    Its curl, -d tau / dy, is -tau_0 pi / L = -1.57e-7 N/m^3 at y = -L / 2, in the middle of the
    southern gyre. With beta = 2e-11 that carries 7850 kg/s south through each metre, a mean
    speed of 1.6 cm/s through the 500 m of water at 1000 kg/m^3. Twice the curl carries twice
    the water, and the balance refuses a curl with no transport to match."""
    curl, beta = unknown("curl", "N m^-3"), unknown("beta", "m^-1 s^-1")
    with given(curl < 0, beta > 0):
        south = show(curl / beta < 0)
    twist = -_stress * pi / _half
    carried = sverdrup_transport(twist, _beta)
    mean_speed = carried / (quantity("1000 kg m^-3") * quantity("500 m"))
    return (
        south
        and quantity("-7860 kg m^-1 s^-1") < carried < quantity("-7840 kg m^-1 s^-1")
        and quantity("-0.016 m/s") < mean_speed < quantity("-0.015 m/s")
        and sverdrup_balance(carried, twist, _beta)
        and sverdrup_balance(2 * carried, 2 * twist, _beta)
        and not sverdrup_balance(0 * carried, twist, _beta)
    )


@theorem
def maddisons_gyre_has_western_currents_5_and_8_kilometres_wide():
    """With r = 1e-7 per second, nu = 10 m^2/s and beta = 2e-11, as in Maddison's Table 1, the
    Stommel width is exactly 5 km and the Munk width 7.94 km, the two lengths the paper gives.
    Across the 4000 km basin the western current is 800 times narrower than the interior, so
    it returns the interior's water 800 times faster. A basin of no width is refused by both."""
    stommel = stommel_width(_drag, _beta)
    munk = munk_width(_viscosity, _beta)
    return (
        stommel == quantity("5 km")
        and quantity("7.93 km") < munk < quantity("7.95 km")
        and stommel_layer(stommel, _drag, _beta, _basin)
        and not stommel_layer(munk, _drag, _beta, _basin)
        and munk_layer(munk, _viscosity, _beta, _basin)
        and not munk_layer(stommel, _viscosity, _beta, _basin)
        and western_intensification(_basin, stommel) == 800
        and not stommel_layer.applies(stommel, _drag, _beta, 0 * _basin)
        and not munk_layer.applies(munk, _viscosity, _beta, 0 * _basin)
    )
