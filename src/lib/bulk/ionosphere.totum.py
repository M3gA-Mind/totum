"""The ionosphere and the field lines above it: how the aurora is fed.

Above an aurora the magnetic field holds a drop in potential along itself, a few kilovolts over
some thousands of kilometres. Hot electrons from far out in the magnetosphere slide down the
field toward the Earth; the field grows stronger as they go, and most of them are mirrored back
up. The drop pushes them on, turning more of their speed along the field, so that more of them
get through, and they arrive with the energy of the drop to light the sky.

Knight (1973) counted the current that gets through. With source electrons of density n and
temperature T (in energy) in a Maxwell distribution, a field R_B times stronger below than at the
source, and a drop phi, the current is
j = e n sqrt(T / (2 pi m_e)) R_B [1 - (1 - 1/R_B) exp(-(e phi / T) / (R_B - 1))]. With no drop it
is the electrons that would fall through anyway; with a drop far above R_B T / e every electron
that comes down gets through, and the current stops growing at R_B times as much. In between,
for T / e much below phi much below R_B T / e, the current is nearly in proportion to the drop,
j = K phi with K = e^2 n / sqrt(2 pi m_e T): the field line is a resistor.
"""

_constants = use("constants")
_e = _constants.elementary_charge
_m_e = use("particles").electron.mass

_KNIGHT = (
    "Knight, Planet. Space Sci. 21, 741 (1973), doi:10.1016/0032-0633(73)90093-7; as written in "
    "Hatch et al., J. Geophys. Res. Space Phys. 124, 1548 (2019), doi:10.1029/2018JA026158, "
    "eq. 1"
)


def thermal_current(density, temperature):
    """e n sqrt(T / (2 pi m_e)): the current that the electrons of a Maxwell distribution carry
    across a surface going one way, with no drop and no mirror."""
    return _e * density * sqrt(temperature / (2 * pi * _m_e))


def knight_current(density, temperature, drop, mirror_ratio):
    """The current density that the source electrons carry down through a drop in potential
    `drop` along a field that grows by `mirror_ratio`:
    e n sqrt(T / (2 pi m_e)) R_B [1 - (1 - 1/R_B) exp(-(e phi / T) / (R_B - 1))]."""
    scaled = _e * drop / temperature
    passed = 1 - (1 - 1 / mirror_ratio) * exp(-scaled / (mirror_ratio - 1))
    return thermal_current(density, temperature) * mirror_ratio * passed


def knight_conductance(density, temperature):
    """K = e^2 n / sqrt(2 pi m_e T): the current per volt along a field line, where the drop is
    well above T / e and well below R_B T / e."""
    return _e**2 * density / sqrt(2 * pi * _m_e * temperature)


def _hot_electrons_and_a_mirror(current, density, temperature, drop, mirror_ratio):
    """The density and the temperature of the source electrons are above zero, the drop is not
    below zero, and the field below is stronger than at the source: R_B above 1."""
    return (
        density > 0 * density
        and temperature > 0 * temperature
        and drop >= quantity("0 V")
        and mirror_ratio > 1
    )


@law(when=_hot_electrons_and_a_mirror, source=_KNIGHT)
def knight_relation(current, density, temperature, drop, mirror_ratio):
    """The current density carried down along an auroral field line agrees with
    `knight_current`.

    Approximate: the source electrons are in a Maxwell distribution, the same in every direction;
    the drop rises steadily toward the Earth; and nothing comes up from below. Real sources have
    tails of fast electrons, which change the current at large drops."""
    return agrees(current, knight_current(density, temperature, drop, mirror_ratio))


# The source that Hatch et al. fit to a pass of FAST over an aurora: 0.07 to 0.09 electrons per
# cm^3 at about 95 eV. Their middle is used.
_N, _T = quantity("0.08 cm^-3"), quantity("95 eV")


@theorem
def with_no_drop_only_the_falling_electrons_get_through_and_with_a_great_one_all_do():
    """With no drop the current is the thermal current, e n sqrt(T / (2 pi m_e)). Through a drop
    of 100 kV, a thousand times T / e, along a field that grows ten times, it is ten times as
    much, the most it can be: every electron that comes down passes. A drop of 1 kV still falls
    short of that."""
    r = 10
    none = knight_current(_N, _T, quantity("0 V"), r)
    great = knight_current(_N, _T, quantity("100 kV"), r)
    most = r * thermal_current(_N, _T)
    return (
        agrees(none, thermal_current(_N, _T))
        and knight_relation(none, _N, _T, quantity("0 V"), r)
        and agrees(great, most)
        and knight_current(_N, _T, quantity("1 kV"), r) < exact("0.75") * most
    )


@theorem
def between_the_two_the_field_line_is_a_resistor():
    """With the field a thousand times stronger below and a drop of five times T / e, the
    current is within 0.3% of the thermal current times (1 + e phi / T), and the part that the
    drop adds is K phi."""
    r, drop = 1000, 5 * _T / _e
    current = knight_current(_N, _T, drop, r)
    j0 = thermal_current(_N, _T)
    return (
        exact("0.997") * 6 * j0 < current < 6 * j0
        and agrees(knight_conductance(_N, _T) * drop, 5 * j0)
        and knight_relation(current, _N, _T, drop, r)
    )


@theorem
def five_kilovolts_feed_an_aurora_about_a_microampere_per_square_metre():
    """From Hatch et al.'s source, 0.08 electrons per cm^3 at 95 eV, the thermal current is
    0.021 microamperes per m^2. Through 5 kV along a field that grows a hundred times (a value
    chosen here, not one they give), Knight's current is 0.87 microamperes per m^2, about 42
    times as much: the size of the currents measured over auroral arcs."""
    j0 = thermal_current(_N, _T)
    current = knight_current(_N, _T, quantity("5 kV"), 100)
    return (
        quantity("0.020 uA/m^2") < j0 < quantity("0.022 uA/m^2")
        and quantity("0.86 uA/m^2") < current < quantity("0.88 uA/m^2")
        and 41 * j0 < current < 43 * j0
    )


@theorem
def a_field_that_does_not_grow_is_refused():
    """With R_B = 1 there is no mirror and Knight's formula divides by zero; a drop that pushes
    the electrons back up is not his case either. The law refuses both."""
    law = knight_relation
    j = thermal_current(_N, _T)
    return (
        law.applies(j, _N, _T, quantity("1 kV"), 10)
        and not law.applies(j, _N, _T, quantity("1 kV"), 1)
        and not law.applies(j, _N, _T, quantity("-1 kV"), 10)
    )
