"""The inner and outer crust of a cold, spherical neutron star.

In the outer crust, nuclei sit in a sea of electrons. At neutron drip, neutrons begin to escape
from nuclei and fill the spaces between them. Deeper down, the nuclei dissolve into the liquid
core. The Tolman-Oppenheimer-Volkoff equations give the radius and mass at each boundary.

The pressure and energy density come from the SLy4 table maintained by Haensel and Potekhin
(https://www.ioffe.ru/astro/NSG/NSEOS/sly4.dat). It uses Douchin and Haensel (2001,
https://doi.org/10.1051/0004-6361:20011402) in the inner crust and the core, and BPS with
Haensel and Pichon (1994) in the outer crust. This is one cold equilibrium model. It omits
rotation, magnetic forces, and changes to the crust from accumulated matter.
"""

from bisect import bisect_right
from itertools import pairwise

from totum.numbers.units import Quantity, middle

_constants = use("constants")
_follow = use("simulation").follow
_solar_mass = use("orbits").sun.pull / middle(_constants.gravitational)

# TOV units: length in tens of kilometres, mass as Gm/c² in the same units, and
# energy density and pressure in units of c⁴/(4πG L²).
_LENGTH = quantity("10 km")
_DENSITY = quantity("1 kg m^-3")
_c, _gravity = _constants.speed_of_light, middle(_constants.gravitational)
_mass_unit = _LENGTH * _c**2 / _gravity
_energy_scale = middle(4 * pi * _gravity * _LENGTH**2 * _DENSITY / _c**2).value
_pressure_scale = middle(_energy_scale * quantity("1 Pa") / (_DENSITY * _c**2)).value
_MIN, _MAX = exact("6e17"), exact("1.2e18")

# Mass-equivalent energy density in g/cm³ and pressure in dyn/cm², from the cited table.
# Keep all rows from the surface through the first point above the allowed central densities.
_TABLE = """
    4.510E+01 1.700E+14
    2.120E+02 5.820E+15
    1.150E+03 1.900E+17
    1.044E+04 9.744E+18
    2.622E+04 4.968E+19
    6.587E+04 2.431E+20
    1.654E+05 1.151E+21
    4.156E+05 5.266E+21
    1.044E+06 2.318E+22
    2.622E+06 9.755E+22
    6.588E+06 3.911E+23
    8.293E+06 5.259E+23
    1.655E+07 1.435E+24
    3.302E+07 3.833E+24
    6.592E+07 1.006E+25
    1.315E+08 2.604E+25
    2.625E+08 6.676E+25
    3.305E+08 8.738E+25
    5.239E+08 1.629E+26
    8.303E+08 3.029E+26
    1.046E+09 4.129E+26
    1.606E+09 6.860E+26
    2.545E+09 1.272E+27
    4.166E+09 2.356E+27
    6.606E+09 4.362E+27
    8.031E+09 5.662E+27
    1.011E+10 7.702E+27
    1.319E+10 1.048E+28
    1.661E+10 1.425E+28
    2.091E+10 1.938E+28
    2.533E+10 2.503E+28
    3.315E+10 3.404E+28
    4.174E+10 4.628E+28
    4.652E+10 5.367E+28
    6.347E+10 7.913E+28
    8.444E+10 1.127E+29
    1.100E+11 1.561E+29
    1.408E+11 2.109E+29
    1.774E+11 2.790E+29
    2.207E+11 3.625E+29
    2.714E+11 4.635E+29
    2.825E+11 4.859E+29
    2.940E+11 5.093E+29
    3.058E+11 5.334E+29
    3.180E+11 5.584E+29
    3.305E+11 5.843E+29
    3.434E+11 6.109E+29
    3.476E+11 6.197E+29
    3.481E+11 6.208E+29
    3.495E+11 6.215E+29
    3.612E+11 6.357E+29
    3.730E+11 6.468E+29
    3.865E+11 6.581E+29
    4.016E+11 6.700E+29
    4.180E+11 6.823E+29
    4.420E+11 6.995E+29
    5.108E+11 7.468E+29
    5.912E+11 8.015E+29
    6.822E+11 8.644E+29
    7.834E+11 9.367E+29
    8.943E+11 1.019E+30
    1.015E+12 1.113E+30
    1.283E+12 1.337E+30
    2.114E+12 2.155E+30
    3.177E+12 3.427E+30
    4.483E+12 5.268E+30
    6.051E+12 7.798E+30
    7.906E+12 1.115E+31
    1.259E+13 2.089E+31
    1.882E+13 3.584E+31
    2.692E+13 5.761E+31
    3.717E+13 8.812E+31
    4.968E+13 1.295E+32
    7.202E+13 2.162E+32
    1.051E+14 3.847E+32
    1.237E+14 5.046E+32
    1.284E+14 5.371E+32
    1.694E+14 9.915E+32
    2.550E+14 2.983E+33
    3.417E+14 6.959E+33
    4.298E+14 1.367E+34
    5.198E+14 2.376E+34
    6.120E+14 3.783E+34
    7.068E+14 5.645E+34
    8.046E+14 8.016E+34
    9.056E+14 1.095E+35
    1.010E+15 1.449E+35
    1.119E+15 1.869E+35
    1.231E+15 2.360E+35
"""


def _eos():
    """Put the table in TOV units and integrate dh = dP / (energy density + P)."""
    rows = [
        (exact(density) * 1000 * _energy_scale, exact(pressure) / 10 * _pressure_scale)
        for density, pressure in (row.split() for row in _TABLE.strip().splitlines())
    ]
    enthalpy, segments = [exact(0)], []
    for (energy, pressure), (higher_energy, higher_pressure) in pairwise(rows):
        # Interpolate energy density linearly in pressure. Its sum with pressure
        # is also linear, so the integral is a logarithm and has an explicit inverse.
        slope = (higher_energy - energy) / (higher_pressure - pressure)
        total = energy + pressure
        height = log((higher_energy + higher_pressure) / total) / (1 + slope)
        segments.append((energy, pressure, slope))
        enthalpy.append(middle(enthalpy[-1] + height).value)
    return tuple(e for e, _ in rows), tuple(enthalpy), tuple(segments)


_ENERGIES, _ENTHALPIES, _SEGMENTS = _eos()


def _height_at(energy):
    """The enthalpy at a mass-energy density inside the table."""
    index = bisect_right(_ENERGIES, energy) - 1
    below, pressure, slope = _SEGMENTS[index]
    increase = energy - below
    height = log(1 + increase * (1 + 1 / slope) / (below + pressure)) / (1 + slope)
    return middle(_ENTHALPIES[index] + height).value


def _layer(height):
    """The energy density and pressure at a given enthalpy."""
    height = max(height, exact(0))  # The last rounded step can land just below zero.
    index = bisect_right(_ENTHALPIES, height) - 1
    energy, pressure, slope = _SEGMENTS[index]
    change = middle(exp((height - _ENTHALPIES[index]) * (1 + slope)) - 1).value
    rise = (energy + pressure) * change / (1 + slope)
    return energy + slope * rise, pressure + rise


# The bottom of the crust (Table 3, using the table's rounded density) and where neutrons
# start to leave nuclei (section 3.1), from Douchin and Haensel (2001).
_CORE = _height_at(exact("1.284e17") * _energy_scale)
_DRIP = _height_at(exact("4.3e14") * _energy_scale)


def _density_in_range(central_density):
    """The exact central mass density is from 6e17 to 1.2e18 kg per cubic metre."""
    return (
        isinstance(central_density, Quantity)
        and central_density.dimension == _DENSITY.dimension
        and central_density.error == 0
        and not central_density.measured
        and _MIN <= central_density.value <= _MAX
    )


def build(central_density, steps=128):
    """Build a cold SLy4 star from its exact central mass density, in kg per cubic metre.

    Give a density from 6e17 to 1.2e18 kg per cubic metre and 32 to 512 steps per region.
    The result gives its total mass and radius, its core radius, the radius where neutrons
    drip, and the gravitational mass between the core and the surface. The inner crust
    lies between the core and drip radii. The outer crust lies between drip and the surface.

    These are numerical estimates. The surface is the lowest tabulated density, 45.1 g/cm³.
    At 6e17, 9.79e17 and 1.2e18 kg per cubic metre, doubling the default 128 steps moves
    each radius by under 0.1 m and each mass by under one part in 10,000. This comparison
    checks the steps within the interpolated table. The choice of equation of state and
    interpolation also affect the result.
    """
    if not _density_in_range(central_density):
        raise ChemError("give an exact central mass density from 6e17 to 1.2e18 kg per cubic metre")
    if type(steps) is not int or not 32 <= steps <= 512:
        raise ChemError("give an integer from 32 to 512 steps per region")

    def outwards(state):
        """TOV in decreasing enthalpy, expressed in r² and m/r³."""
        height, square, inside = state
        energy, pressure = _layer(height)
        further = 2 * (1 - 2 * square * inside) / (inside + pressure)
        return -1, further, (energy - 3 * inside) * further / (2 * square)

    energy = central_density.value * _energy_scale
    top = _height_at(energy)
    pressure = _layer(top)[1]
    # As r tends to zero, m/r³ tends to energy/3 and d(r²)/d(-h) to 2/(energy/3 + P).
    first = (top - _CORE) / steps
    start = (top - first, 2 * first / (energy / 3 + pressure), energy / 3)
    _, core_square, core_inside = _follow(outwards, start, first, steps - 1)[-1]
    _, drip_square, drip_inside = _follow(
        outwards, (_CORE, core_square, core_inside), (_CORE - _DRIP) / steps, steps
    )[-1]
    _, square, inside = _follow(outwards, (_DRIP, drip_square, drip_inside), _DRIP / steps, steps)[
        -1
    ]

    core, drip, surface = (middle(sqrt(r)).value for r in (core_square, drip_square, square))
    mass = inside * surface**3
    return thing(
        "SLy4 neutron star",
        mass=mass * _mass_unit,
        radius=surface * _LENGTH,
        core_radius=core * _LENGTH,
        drip_radius=drip * _LENGTH,
        crust_mass=(mass - core_inside * core**3) * _mass_unit,
    )


@law(
    when=_density_in_range,
    source=(
        "Douchin and Haensel (2001), doi:10.1051/0004-6361:20011402, the SLy4 neutron drip density"
    ),
)
def cold_star_has_two_crust_layers(central_density):
    """Neutron drip lies between the core and the surface in this cold SLy4 star."""
    star = build(central_density)
    return star.core_radius < star.drip_radius < star.radius


@theorem
def the_crust_has_two_layers_in_the_supported_range():
    """The crust has both layers at the lower limit. A lower density is outside the model."""
    return cold_star_has_two_crust_layers(quantity("6e17 kg m^-3")) and not (
        cold_star_has_two_crust_layers.applies(quantity("5e17 kg m^-3"))
    )


@theorem
def the_published_star_has_both_crust_boundaries():
    """Compare with the 1.4-solar-mass SLy4 calculation of Lander and Gourgouliatos (2019).

    Section 2.4 of https://doi.org/10.1093/mnras/stz1042 gives radii of 10.8, 11.3 and 11.7 km.
    The check allows one unit in the last place (0.1 km) for the rounded comparison and their
    slightly different density contours. The density here picks a star near the published mass.
    This compares two calculations using the same underlying equation of state.
    """
    star = build(quantity("9.79e17 kg m^-3"))
    return abs(star.mass / _solar_mass - exact("1.4")) < exact("0.005") and all(
        abs(radius - quantity(reference)) < quantity("0.1 km")
        for radius, reference in (
            (star.core_radius, "10.8 km"),
            (star.drip_radius, "11.3 km"),
            (star.radius, "11.7 km"),
        )
    )


@theorem
def smaller_steps_keep_the_crust_boundaries_and_mass():
    """Halving the steps keeps all radii within 0.1 m and both masses within 0.01%."""
    for density in ("6e17", "9.79e17", "1.2e18"):
        coarse, fine = (build(quantity(density + " kg m^-3"), steps) for steps in (128, 256))
        for field in ("core_radius", "drip_radius", "radius"):
            if abs(getattr(coarse, field) - getattr(fine, field)) >= quantity("0.1 m"):
                return False
        for field in ("mass", "crust_mass"):
            if abs(getattr(coarse, field) / getattr(fine, field) - 1) >= exact("0.0001"):
                return False
    return True
