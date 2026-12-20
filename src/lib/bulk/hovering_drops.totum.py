"""Hovering drops: a puddle of water floating on its own steam over a plate far above boiling.

A plate much hotter than the boiling point turns the bottom of a drop to steam at once. The steam
cannot leave fast, so its pressure holds the drop up, and the thin layer between plate and drop
slows the heat that reaches the liquid. The drop lasts for minutes, and longer than on a plate at
150 C (Leidenfrost, 1756). A puddle wider than the capillary length is held up by the balance of its
weight, the flow of steam in the gap (lubrication), and the heat conducted through it. That gives
the gap and the time that the puddle lasts (Biance, Clanet, and Quere, Phys. Fluids 15, 1632, 2003).
Their gap is flat. The real one is a bubble with a thin neck, so the numbers are of the right size.
"""

from totum import *

use("sources")

_heat_flow = use("heat_flow")
_phases = use("phases")
_surfaces = use("surfaces")
_viscous = use("viscous_flow")
_g = use("constants").standard_gravity

# Water at its boiling point and one atmosphere: the saturation line of the NIST Chemistry WebBook,
# fluid properties of water (https://webbook.nist.gov/chemistry/fluid/, ID C7732185), read to
# 101.325 kPa: 958.4 kg/m^3, 58.92 mN/m, 2256.47 kJ/kg. The Leidenfrost point is that of water on
# polished aluminium (170 C, or 178 C for degassed water), with a 15 C band in
# Bernardin and Mudawar, J. Heat Transfer 121, 894 (1999), Table 5 and text. The band is taken as
# the bound, so the standard uncertainty is 5 K. Copper and rough plates have higher points.
_POINT = measured("443.15(500) K", "bernardin-mudawar-1999")
boiling_water = thing(
    "water at its boiling point on a polished aluminium plate",
    boils=quantity("373.15 K"),
    density=quantity("958.4 kg/m^3"),
    tension=quantity("58.92 mN/m"),
    heat=quantity("2256.47 kJ/kg"),
    point=_POINT,
)


def _is(value, unit):
    """Whether this is a quantity of that unit's kind."""
    return isinstance(value, Quantity) and value.dimension == quantity(f"1 {unit}").dimension


def _positive(value, unit):
    """Whether the value is a quantity of the right kind entirely above zero."""
    return _is(value, unit) and value.least > 0


def _has(thing_, **units):
    """Whether the thing has each required positive quantity."""
    try:
        return all(_positive(getattr(thing_, name, None), unit) for name, unit in units.items())
    except ChemError:
        return False


_LIQUID = {"boils": "K", "density": "kg/m^3", "tension": "N/m", "heat": "J/kg", "point": "K"}
_STEAM_KINDS = {
    "mean": "K",
    "density": "kg/m^3",
    "heat_capacity": "J/kg/K",
    "viscosity": "Pa s",
    "conductivity": "W/m/K",
}


def _steam(*row):
    names = ("mean", "density", "heat_capacity", "viscosity", "conductivity")
    known = {name: quantity(value) for name, value in zip(names, row, strict=True)}
    return thing("steam at one atmosphere", **known)


# Steam at one atmosphere, the isobar of the same NIST source: temperature, density, specific heat,
# viscosity, and thermal conductivity.
_STEAM = (
    _steam("423.15 K", "0.52326 kg/m^3", "1.9856 kJ/kg/K", "14.192 uPa s", "0.028848 W/m/K"),
    _steam("473.15 K", "0.46645 kg/m^3", "1.9759 kJ/kg/K", "16.204 uPa s", "0.033439 W/m/K"),
    _steam("523.15 K", "0.42113 kg/m^3", "1.9896 kJ/kg/K", "18.249 uPa s", "0.038343 W/m/K"),
)


def steam_in_the_gap(plate, liquid):
    """The steam in the gap, at the mean of the plate and the boiling point of the liquid.

    For water the plate must be at 473.15, 573.15, or 673.15 K, as the table has no other rows.
    """
    if not _positive(plate, "K") or not _has(liquid, boils="K"):
        raise ChemError(f"give a plate temperature in K and a liquid with boils, not {plate!r}")
    mean = (plate + liquid.boils) / 2
    for steam in _STEAM:
        if abs(mean - steam.mean).most < quantity("0.01 K").value:
            return steam
    raise ChemError(
        f"steam is listed for a mean of 423.15, 473.15, and 523.15 K, not {mean}: "
        "put the plate at 473.15, 573.15, or 673.15 K"
    )


def puddle_thickness(liquid):
    """The thickness of a puddle that does not wet the plate: 2 capillary lengths."""
    if not _has(liquid, tension="N/m", density="kg/m^3"):
        raise ChemError(f"give a liquid with tension and density, not {liquid!r}")
    return 2 * _surfaces.capillary_length(liquid.tension, liquid.density)


def _heat_per_mass(plate, liquid, steam):
    """The heat to turn liquid at the boiling point to steam at the mean of the film: the latent
    heat, and half the warming of the steam above the boiling point."""
    return liquid.heat + steam.heat_capacity * (plate - liquid.boils) / 2


def _drive(plate, liquid, steam):
    """Conductive heat flux times gap height."""
    return steam.conductivity * (plate - liquid.boils)


def _supply(plate, liquid, steam):
    """The wall's volume of vapor per area per time, times gap height."""
    return _drive(plate, liquid, steam) / (_heat_per_mass(plate, liquid, steam) * steam.density)


def _weight_pressure(liquid):
    """Weight per area of the flat liquid disk."""
    return liquid.density * _g * puddle_thickness(liquid)


def _ring_load():
    """Sum the normalized load from six rings of a unit disk, using Simpson's rule.

    At fractional radius r the volume supplied inside the circle is proportional to pi*r^2.
    Divide by the circumference to get r/2, then weight its pressure gradient by r^2, the
    fraction of the disk inside the circle. The integrand is cubic, so Simpson's rule is exact.
    These geometric factors are common to every radius and every trial gap height.
    """

    def load_at(r):
        return (r**2 / (2 * r)) * r**2 if r else 0

    width = exact("1/6")
    return sum(
        width
        / 6
        * (load_at(i * width) + 4 * load_at((i + exact("1/2")) * width) + load_at((i + 1) * width))
        for i in range(6)
    )


_RING_LOAD = _ring_load()


def _solve_the_gap(radius, plate, liquid, steam):
    """Sum the six rings' pressure load and solve its inverse-fourth-power height dependence."""
    # The two stationary walls give the Poiseuille resistance 12*viscosity/height^3.
    # Conduction supplies vapor proportional to 1/height, giving one more inverse power.
    pressure_times_height_fourth = (
        12 * steam.viscosity * _supply(plate, liquid, steam) * radius**2 * _RING_LOAD
    )
    return sqrt(sqrt(pressure_times_height_fourth / _weight_pressure(liquid)))


def _gap_fourth_power(radius, plate, liquid, steam):
    """The height equation from the mean load of a uniformly fed round gap."""
    return _viscous.injected_gap_fourth_power(
        radius, steam.viscosity, _supply(plate, liquid, steam), _weight_pressure(liquid)
    )


def _hovering_puddle(radius, plate, liquid, steam):
    """Give a positive radius in m, a positive plate temperature in K, and positive liquid and
    steam properties. The plate is above the highest Leidenfrost point allowed by the given
    bound and above boiling. The radius is from 1 to 3.95 capillary lengths, and the gap is
    under a tenth of the puddle thickness.

    Snoeijer, Brunet and Eggers (2009) give the upper radius for typical gas fluxes, where
    vapor breaks through the puddle. Burton et al. measured it to within 4%.
    """
    if not (
        _positive(radius, "m")
        and _positive(plate, "K")
        and _has(liquid, **_LIQUID)
        and _has(steam, **_STEAM_KINDS)
        and (plate - liquid.boils).least > 0
        and (plate - liquid.point).least > 0
    ):
        return False
    reach_squared = liquid.tension / (liquid.density * _g)
    return (
        (radius**2 - reach_squared).least >= 0
        and (exact("3.95") ** 2 * reach_squared - radius**2).least >= 0
        and ((reach_squared / 25) ** 2 - _gap_fourth_power(radius, plate, liquid, steam)).least > 0
    )


@reduction(
    of=_solve_the_gap,
    when=_hovering_puddle,
    tried=[
        (quantity("3 mm"), quantity("473.15 K"), boiling_water, _STEAM[0]),
        (quantity("5 mm"), quantity("573.15 K"), boiling_water, _STEAM[1]),
        (quantity("9.8 mm"), quantity("673.15 K"), boiling_water, _STEAM[2]),
    ],
    within=exact("1/1000000"),
)
def film_gap(radius, plate, liquid, steam):
    """The flat gap under a puddle, balancing the mean steam pressure with its weight per area.

    The six-ring pressure sum integrates a cubic exactly. The real gap is a bubble with a
    thin neck, so this model gives a scale for the film. The radius is from 1 to 3.95 capillary
    lengths, the plate is above the highest given Leidenfrost point and above boiling, and the
    gap is under a tenth of the puddle thickness.
    """
    return sqrt(sqrt(_gap_fourth_power(radius, plate, liquid, steam)))


def _let_the_puddle_shrink(first, last, plate, liquid, steam):
    """Boil a puddle from radius `first` to `last` in 40 steps of radius.

    Each step divides the mass lost from the disk by the rate of boiling at its midpoint.
    """
    thickness = puddle_thickness(liquid)
    step = (first - last) / 40
    time = 0 * quantity("1 s")
    heat = _heat_per_mass(plate, liquid, steam)
    drive = _drive(plate, liquid, steam)
    for count in range(40):
        outer = first - count * step
        inner = outer - step
        middle = (outer + inner) / 2
        gap = _solve_the_gap(middle, plate, liquid, steam)
        # The same disk area factor pi multiplies the mass lost and the power.
        lost_over_pi = liquid.density * thickness * step * (outer + inner)
        rate_over_pi = middle**2 * drive / (gap * heat)
        time += lost_over_pi / rate_over_pi
    return time


def _shrinking_puddle(first, last, plate, liquid, steam):
    """Give a positive radius in m at both ends, in the range of film_gap, with the last smaller."""
    return (
        _hovering_puddle(first, plate, liquid, steam)
        and _hovering_puddle(last, plate, liquid, steam)
        and (first - last).least > 0
    )


@reduction(
    of=_let_the_puddle_shrink,
    when=_shrinking_puddle,
    tried=[
        (quantity("5 mm"), quantity("3 mm"), quantity("573.15 K"), boiling_water, _STEAM[1]),
        (quantity("9.8 mm"), quantity("3 mm"), quantity("473.15 K"), boiling_water, _STEAM[0]),
        (quantity("4 mm"), quantity("3 mm"), quantity("673.15 K"), boiling_water, _STEAM[2]),
    ],
    within=exact("1/5000"),
)
def shrinking_time(first, last, plate, liquid, steam):
    """The time for a hovering puddle to shrink from one radius to a smaller one.

    It is 4 density heat per mass thickness gap (1 - sqrt(last / first)) / (conductivity (T -
    boiling)), with the gap of the first radius: the square root of the radius falls in a straight
    line. The range is that of `film_gap` at both radii, with the last smaller. The raw sum takes
    40 radius steps and agrees to within 1/5000 in the trials.
    """
    gap = sqrt(sqrt(_gap_fourth_power(first, plate, liquid, steam)))
    heat = _heat_per_mass(plate, liquid, steam)
    scale = 4 * liquid.density * heat * puddle_thickness(liquid)
    # Rationalize 1 - sqrt(last / first) to avoid subtracting nearly equal roots.
    span = (first - last) / (first * (1 + sqrt(last / first)))
    return scale * gap * span / _drive(plate, liquid, steam)


def _film_steam(plate, liquid, steam):
    """Whether this is the steam at the mean of the plate and the boiling point."""
    return abs(steam.mean - (plate + liquid.boils) / 2).most < quantity("0.01 K").value


def _a_hovering_gap(gap, radius, plate, liquid, steam):
    """Give a positive gap in m and a puddle in the range of film_gap. The steam temperature
    is within 0.01 K of the mean of the plate temperature and the boiling point.
    """
    return (
        _positive(gap, "m")
        and _hovering_puddle(radius, plate, liquid, steam)
        and _film_steam(plate, liquid, steam)
    )


def _a_hovering_time(time, first, last, plate, liquid, steam):
    """Give a positive time in s and two radii in the range of film_gap, with the last smaller.
    The steam temperature is within 0.01 K of the mean of the plate temperature and boiling point.
    """
    return (
        _positive(time, "s")
        and _shrinking_puddle(first, last, plate, liquid, steam)
        and _film_steam(plate, liquid, steam)
    )


@law(
    when=_a_hovering_gap,
    source="Biance, Clanet and Quere, Phys. Fluids 15, 1632 (2003), doi:10.1063/1.1572161",
)
def leidenfrost_gap(gap, radius, plate, liquid, steam):
    """Weight, flow of steam in the gap, and conduction through it fix the gap of a puddle, as
    `film_gap` says. Give a positive gap and use its radius, plate and thickness range, with
    steam properties at the mean of the boiling and plate temperatures (within 0.01 K).
    The flat gap only gives the scale of a real vapor pocket with a thin neck."""
    return agrees(gap**4, _gap_fourth_power(radius, plate, liquid, steam))


@law(
    when=_a_hovering_time,
    source="Biance, Clanet and Quere, Phys. Fluids 15, 1632 (2003), doi:10.1063/1.1572161",
)
def leidenfrost_lifetime(time, first, last, plate, liquid, steam):
    """A puddle on its own steam shrinks from one radius to another in the time of `shrinking_time`.

    Give a positive time. Both radii must be in the range of `film_gap`, with the last smaller,
    and the steam properties must be at the mean of the boiling and plate temperatures (within
    0.01 K). This flat-gap model stops at one capillary length.
    """
    return agrees(time, shrinking_time(first, last, plate, liquid, steam))


def _known_side(floats, plate, liquid):
    """Give a Boolean, a positive plate temperature in K, and a positive Leidenfrost point.
    The plate temperature lies entirely outside the uncertainty band of that point.
    """
    if not isinstance(floats, bool) or not _positive(plate, "K") or not _has(liquid, point="K"):
        return False
    offset = plate - liquid.point
    return offset.most < 0 or offset.least > 0


@law(
    when=_known_side,
    source=(
        "Bernardin and Mudawar, The Leidenfrost Point (1999), "
        "https://engineering.purdue.edu/mudawar/files/articles-all/1999/1999_10.pdf"
    ),
)
def leidenfrost_effect(floats: bool, plate, liquid):
    """A drop floats on its own steam if the plate is above the Leidenfrost point of the liquid,
    given a temperature entirely outside the uncertainty band of that point.

    For nondegassed water on polished aluminium the supplied band is 155 C to 185 C.
    The point depends on the surface. Li et al. floated drops from about 160 C on theirs.
    """
    return floats == ((plate - liquid.point).least > 0)


# Li et al., arXiv:2209.07784, section 3.1 (10.3 uL on flat aluminium): "a droplet lifetime of
# approximately 80 s (compared to less than 0.5 s at 150 C)", at 165 C. No uncertainty is given.
# This program's own reading: "approximately 80" is 80 rounded to the nearest 10 s, so within 5 s;
# 80(2) s has the bound 6 s, the nearest that `measured` writes. The claim below needs only 25 s.
# 0.5 s is an upper bound, so it is a quantity.
# Pacheco-Vazquez et al., arXiv:2107.00438: "for water tau(T_L) ~ 450 s" for 0.5 mL on
# aluminium at its Leidenfrost temperature, about 210 C, at 2200 m where water boils at 93 C, so not
# at one atmosphere. No uncertainty is given, and "~" says only the size. This program's own
# reading: 450 rounded to the nearest 50 s, so within 25 s; 450(8) s has the bound 24 s. The theorem
# below compares sizes only, to a factor of 1.5.
_hovering_at_165_c = measured("80(2) s", "li-weisensee-2022")
_most_at_150_c = quantity("0.5 s")
_half_a_millilitre = measured("450(8) s", "pacheco-vazquez-2021")
_water, _steam_table = boiling_water, _STEAM


@theorem
def a_plate_at_150_c_does_not_float_a_drop_and_one_at_250_c_does():
    """Water floats on smooth aluminium above 185 C at most (Bernardin and Mudawar, Table 5): not at
    150 C, but at 250 C. A drop that floats at 150 C, or sinks at 250 C, is false."""
    cold, hot = quantity("423.15 K"), quantity("523.15 K")
    return (
        leidenfrost_effect(False, cold, _water)
        and leidenfrost_effect(True, hot, _water)
        and not leidenfrost_effect(True, cold, _water)
        and not leidenfrost_effect(False, hot, _water)
    )


@theorem
def a_drop_at_165_c_lasts_fifty_times_longer_than_one_at_150_c():
    """Li et al. timed a 10 microlitre drop on flat aluminium: under 0.5 s at 150 C, about 80 s at
    165 C. A hotter plate keeps the drop far longer. Their plate floats drops from about 160 C, not
    170 C, so the point depends on the plate as well as the liquid. 165 C is inside the 15 C band
    of `leidenfrost_effect`, which claims nothing there and raises, so the 80 s does not
    contradict it."""
    silent = False
    try:
        leidenfrost_effect(True, quantity("438.15 K"), _water)
    except ChemError:
        silent = True
    return _hovering_at_165_c > 50 * _most_at_150_c and silent


@theorem
def a_five_millimetre_puddle_has_a_gap_on_the_scale_of_measured_neck_heights():
    """At 473.15 K the flat-gap model gives about 72 micrometres for a puddle of radius 5 mm.

    Burton et al. (arXiv:1202.2157, Fig. 3a) measured neck heights of roughly 5 to 100 micrometres
    with their drop radii. Their puddles had a deeper central vapor pocket (Fig. 3e), whose
    depth for large drops was inferred from a shape model. The neck-height span gives context
    for the scale of the predicted gap. It measures a different observable.
    """
    radius, plate = quantity("5 mm"), quantity("473.15 K")
    steam = steam_in_the_gap(plate, _water)
    gap = film_gap(radius, plate, _water, steam)
    return (
        leidenfrost_gap(gap, radius, plate, _water, steam)
        and quantity("71 um") < gap < quantity("73 um")
        and not leidenfrost_gap(2 * gap, radius, plate, _water, steam)
        and not leidenfrost_gap(gap / 10, radius, plate, _water, steam)
    )


@theorem
def the_flat_gap_exceeds_the_diffracted_gap_of_a_fed_puddle():
    """Biance et al. (2003, Fig. 7) measured about 95 micrometres at radius 6.7 mm on a
    300 C duralumin plate. Read from their data replotted in Chakraborty et al. (2022, Fig. 3a,
    doi:10.1017/jfm.2022.66). The bounds cover reading the plotted point. The flat model gives
    108 micrometres, about 14% higher. The diffraction experiment reads an effective thickness
    along the optical path. A real puddle has a pocket and a neck.
    """
    radius = measured("6.7(1) mm", "biance-clanet-quere-2003")
    observed = measured("95(1) um", "biance-clanet-quere-2003")
    plate = quantity("573.15 K")
    steam = steam_in_the_gap(plate, boiling_water)
    # The certified gap increases with radius, so use the reading's endpoints to bound it.
    low = film_gap(radius.least * quantity("1 m"), plate, boiling_water, steam)
    high = film_gap(radius.most * quantity("1 m"), plate, boiling_water, steam)
    return low - observed > quantity("5 um") and high - observed < quantity("20 um")


@theorem
def half_a_millilitre_boils_down_to_a_drop_in_about_the_measured_lifetime():
    """0.5 mL makes a puddle of 5.6 mm radius, which shrinks to one capillary length at 200 C in
    398 s. Pacheco-Vazquez et al. (arXiv:2107.00438, Fig. 2a) measured about 450 s to
    complete evaporation near 210 C on aluminium machined with a 2-degree slope, at 2200 m
    where water boils at 93 C. The flat plate at 200 C and one atmosphere gives about 12% less
    time and stops with about 0.1 mL left. This compares sizes. Twice or half
    the time fails. Down to half a capillary length the drop is no flat puddle, and the law does not
    say how long that takes."""
    plate = quantity("473.15 K")
    steam = steam_in_the_gap(plate, _water)
    radius = sqrt(quantity("0.5 mL") / (pi * puddle_thickness(_water)))
    last = exact("1.001") * _surfaces.capillary_length(_water.tension, _water.density)
    time = shrinking_time(radius, last, plate, _water, steam)
    return (
        leidenfrost_lifetime(time, radius, last, plate, _water, steam)
        and 2 * _half_a_millilitre < 3 * time
        and 2 * time < 3 * _half_a_millilitre
        and not leidenfrost_lifetime(2 * time, radius, last, plate, _water, steam)
        and not leidenfrost_lifetime(time / 2, radius, last, plate, _water, steam)
        and not leidenfrost_lifetime.applies(time, radius, last / 2, plate, _water, steam)
    )


# Enthalpy of steam on the same NIST isobar (0.101325 MPa), kJ/kg: at 373.15 K and at the means of
# the film for plates at 473.15, 573.15, and 673.15 K. These are computed from the IAPWS-95
# equation of state, not measured, so they are plain quantities.
_ENTHALPY_AT_BOILING = quantity("2675.6 kJ/kg")
_ENTHALPY = (quantity("2776.5 kJ/kg"), quantity("2875.4 kJ/kg"), quantity("2974.5 kJ/kg"))


@theorem
def the_sensible_heat_of_the_steam_adds_to_the_latent_heat_as_the_tables_enthalpy_does():
    """Turning boiling water to steam at the mean of the film takes the latent heat and the warming
    of the steam from 373.15 K to that mean. NIST's enthalpy of steam rises by 100.9, 199.8, and
    298.9 kJ/kg for plates at 473.15, 573.15, and 673.15 K, and `cp (T - boiling) / 2` gives 99.3,
    197.6, and 298.4 kJ/kg: within 2%, as the specific heat varies a little over the range. With
    the sign reversed the heat would fall by that much instead, which fails."""
    ok = True
    for plate, steam, enthalpy in zip(
        (quantity("473.15 K"), quantity("573.15 K"), quantity("673.15 K")),
        _steam_table,
        _ENTHALPY,
        strict=True,
    ):
        sensible = _heat_per_mass(plate, _water, steam) - _water.heat
        table = enthalpy - _ENTHALPY_AT_BOILING
        ok = ok and abs(sensible - table) < table / 50
        ok = ok and not abs(-sensible - table) < table / 50
    return ok


@theorem
def the_gap_is_thick_enough_for_fourier_and_the_heat_of_boiling_is_the_tables():
    """Fourier's law holds in the gap of 72 micrometres and not in half a micrometre, where heat
    flies across. The table of `phases` gives water the boiling point used here and a heat of
    boiling of 2256.8 kJ/kg, 0.02% from the 2256.47 kJ/kg of NIST; a tenth more is refused."""
    radius, plate = quantity("5 mm"), quantity("473.15 K")
    steam = steam_in_the_gap(plate, _water)
    gap = film_gap(radius, plate, _water, steam)
    flux = steam.conductivity * (plate - _water.boils) / gap
    heat = _phases.points(water).boiling_heat / (mass(water) * quantity("1 g/mol"))
    fourier = _heat_flow.fourier
    return (
        fourier.applies(flux, steam.conductivity, gap, plate, _water.boils)
        and fourier(flux, steam.conductivity, gap, plate, _water.boils)
        and not fourier.applies(flux, steam.conductivity, quantity("0.5 um"), plate, _water.boils)
        and _phases.points(water).boils == _water.boils
        and abs(_water.heat - heat) < quantity("1 kJ/kg")
        and not abs(_water.heat - exact("1.1") * heat) < quantity("1 kJ/kg")
    )


@theorem
def ranges_are_tried_on_each_side_and_formulas_hold_just_inside_them():
    """The gap is held to the raw sum in 18 puddles just inside the edges (plates 1 K to 61 K above
    458.15 K, radii 1.001 to 1.051 and 3.899 to 3.949 capillary lengths), and the time at the widest
    range, to a five-thousandth. Steam of another mean than the film's is outside the law's range.
    A plate at 450 K, a puddle of 2 mm or 10 mm, a reversed pair, and a
    last radius under one capillary length are outside."""
    steam, hot, wide = _steam_table[1], quantity("573.15 K"), quantity("5 mm")
    reach = _surfaces.capillary_length(_water.tension, _water.density)
    inside = [
        (wide, quantity("459.15 K") + 12 * k * quantity("1 K"), _water, steam) for k in range(6)
    ]
    for k in range(6):
        near = exact(k) / 100 + exact("1/1000")
        inside += [
            (reach * (1 + near), hot, _water, steam),
            (reach * (exact("3.95") - near), hot, _water, steam),
        ]
    widest = (
        reach * exact("3.89"),
        reach * exact("1.001"),
        quantity("473.15 K"),
        _water,
        _steam_table[0],
    )
    return (
        all(film_gap.applies(*c) and film_gap.gap(*c) < exact("1/1000000") for c in inside)
        and shrinking_time.applies(*widest)
        and shrinking_time.gap(*widest) < exact("1/5000")
        and leidenfrost_gap.applies(quantity("1 um"), wide, hot, _water, steam)
        and not leidenfrost_gap.applies(quantity("1 um"), wide, quantity("473.15 K"), _water, steam)
        and not film_gap.applies(wide, quantity("450 K"), _water, steam)
        and not film_gap.applies(quantity("2 mm"), hot, _water, steam)
        and not film_gap.applies(quantity("10 mm"), hot, _water, steam)
        and not leidenfrost_lifetime.applies(quantity("1 s"), widest[1], widest[0], *widest[2:])
        and not shrinking_time.applies(widest[1], widest[0], *widest[2:])
        and not shrinking_time.applies(widest[0], quantity("2 mm"), *widest[2:])
    )


@theorem
def nonsense_is_refused_with_a_message_and_not_a_bare_error():
    """A plate off the steam table, a puddle of no or negative radius, and a plate below the boiling
    point are refused with a message, or out of range without an error."""
    plate, steam = quantity("573.15 K"), _steam_table[1]
    refused = 0
    for call in (
        lambda: steam_in_the_gap(quantity("500 K"), _water),
        lambda: film_gap(quantity("0 mm"), plate, _water, steam),
        lambda: film_gap(quantity("5 mm"), quantity("300 K"), _water, steam),
        lambda: film_gap(quantity("-5 mm"), plate, _water, steam),
    ):
        try:
            call()
        except ChemError:
            refused += 1
    return refused == 4 and not leidenfrost_gap.applies(
        quantity("1 um"), 0 * plate, plate, _water, steam
    )


@theorem
def the_positive_gap_is_unique_and_scales_as_the_square_root_of_radius():
    """Certify the gap equation at every positive radius for a fixed, positive film coefficient.

    In consistent units the mean load times height^4 equals a positive coefficient times
    radius^2. The fourth root solves this equation. Its positive solution is unique because
    fourth powers are strictly increasing there. Writing radius as q^2 gives height linear in q.
    """
    radius = unknown("puddle radius", above=0)
    coefficient = unknown("film coefficient divided by load", above=0)
    low, high = unknown("smaller positive gap", above=0), unknown("larger positive gap", above=0)
    height = sqrt(sqrt(coefficient * radius**2))
    q, scale = unknown("square root of radius", above=0), sqrt(sqrt(coefficient))
    show(height**4 == coefficient * radius**2)
    show((scale * q) ** 4 == coefficient * (q**2) ** 2)
    with given(high > low):
        show(high**4 - low**4 == (high - low) * (high + low) * (high**2 + low**2))
        return show(high**4 > low**4)


@theorem
def the_mass_balance_integrates_to_the_lifetime_at_any_two_radii():
    """Certify the lifetime from conservation of liquid mass, using q = sqrt(radius).

    With pi divided out, mass is density*thickness*q^4 and the evaporation rate is
    drive*q^3/(heat*gap_scale), since gap = gap_scale*q. The mass derivative divided by
    that rate is constant in q. Integrate from the final q to the initial q.
    """
    q, end, start = (unknown(name, above=0) for name in ("q", "final q", "initial q"))
    mass_scale = unknown("density times thickness", above=0)
    gap_scale = unknown("gap divided by square root of radius", above=0)
    heat, drive = unknown("heat per mass", above=0), unknown("heat flux times gap", above=0)
    # Scale the antiderivative by drive to keep it polynomial.
    scaled_time_per_q = 4 * mass_scale * heat * gap_scale
    primitive = scaled_time_per_q * q
    with given(start > end):
        return (
            show(partial(mass_scale * q**4, q) * heat * gap_scale == partial(primitive, q) * q**3)
            and show(
                integral(primitive, [(q, 1)], by=q, start=end, end=start)
                == scaled_time_per_q * (start - end)
            )
            and show(
                scaled_time_per_q * (start - end) * (start + end)
                == scaled_time_per_q * (start**2 - end**2)
            )
            and show(drive * (start - end) > 0)
        )
