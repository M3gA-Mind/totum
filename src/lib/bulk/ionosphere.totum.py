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

Lower down, in the layer near 100 to 150 km where the air is ionized but still dense, an
electric field across the magnetic field drives two currents: one along the electric field
(Pedersen) and one at right angles to both fields (Hall). How large each is depends on how often
a charge is knocked off its circle by the neutral air, nu, against how fast it turns,
omega = |q| B / m. A charge that turns many times between hits only drifts sideways, which every
charge does alike, so the currents of electrons and ions cancel; a charge that is hit before it
turns at all moves with the electric field and is slowed by the air.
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


_CLEMENT = (
    "Clement, Nakamura, Blanc, Wang and Al Saati, Ionospheric conductances at the giant planets "
    "of the Solar System: a comparative study of ionization sources and the impact of meteoric "
    "ions, J. Geophys. Res. Space Physics (2024), doi:10.1029/2024JA033061, arXiv:2412.04219, "
    "section 2, eqs. sigma_P and sigma_H"
)


def _in(unit, **values):
    """Refuse a value that is not a quantity in `unit`, or in a unit of its kind."""
    want = quantity(f"1 {unit}").dimension
    for name, x in values.items():
        if not (isinstance(x, Quantity) and x.dimension == want):
            raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind: {x!r}")


def _need(unit, **values):
    """Refuse a value of the wrong kind, or one that is not above zero."""
    _in(unit, **values)
    for name, x in values.items():
        if not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _fits(unit, *values):
    """Whether every value is a quantity in `unit` above zero. It never raises, for ranges."""
    want = quantity(f"1 {unit}").dimension
    try:
        return all(isinstance(x, Quantity) and x.dimension == want and x > 0 * x for x in values)
    except ChemError:  # bounds that reach zero or below cannot be told above it
        return False


def _shaped(electrons, ions):
    """Whether the electrons are a (density, collision rate) pair and the ions a list of
    (density, mass, collision rate) triples."""
    pairs = isinstance(electrons, tuple | list) and len(electrons) == 2
    return pairs and all(isinstance(ion, tuple | list) and len(ion) == 3 for ion in ions)


def cyclotron_frequency(mass_, field):
    """How fast a charge of one e turns in a magnetic field, in radians a second: e B / m."""
    _need("kg", mass_=mass_)
    _need("T", field=field)
    return _e * field / mass_ / quantity("1 rad")


def _shares(turning, collisions):
    """The share of a charge's motion along the electric field, omega nu / (nu^2 + omega^2), and
    across both fields, omega^2 / (nu^2 + omega^2)."""
    whole = collisions**2 + turning**2
    return turning * collisions / whole, turning**2 / whole


def pedersen_conductivity(field, electrons, ions):
    """The current along the electric field per unit field: the sum over the electrons and each
    kind of ion of n e / B times omega nu / (nu^2 + omega^2) (Clement et al. 2024, eq. sigma_P).

    `electrons` is (density, collision rate), and `ions` a list of (density, mass, collision
    rate), each ion with one charge."""
    return _conductivities(field, electrons, ions)[0]


def hall_conductivity(field, electrons, ions):
    """The current at right angles to both fields per unit electric field: n e / B times omega^2 /
    (nu^2 + omega^2) for the electrons, less the same for each kind of ion (Clement et al. 2024,
    eq. sigma_H)."""
    return _conductivities(field, electrons, ions)[1]


def _conductivities(field, electrons, ions):
    """Pedersen and Hall together, after refusing what cannot be a plasma in a field."""
    _need("T", field=field)
    if not ions:
        raise ChemError("an ionosphere needs at least one kind of ion")
    if not _shaped(electrons, ions):
        raise ChemError(
            "give the electrons as (density, collision rate) and each ion as "
            "(density, mass, collision rate)"
        )
    species = [(electrons[0], _m_e, electrons[1], 1)]
    species += [(density, mass_, rate, -1) for density, mass_, rate in ions]
    pedersen, hall = 0 * _e / field / quantity("1 m^3"), 0 * _e / field / quantity("1 m^3")
    for density, mass_, rate, sign in species:
        _need("m^-3", density=density)
        _need("s^-1", collision_rate=rate)
        turning = cyclotron_frequency(mass_, field) * quantity("1 rad")
        along, across = _shares(turning, rate)
        pedersen = pedersen + density * _e / field * along
        hall = hall + sign * density * _e / field * across
    return pedersen, hall


def _a_plasma_in_a_field(pedersen, hall, field, electrons, ions):
    """A magnetic field above zero, at least one kind of ion, and every density and collision
    rate above zero; each ion carries one charge."""
    return (
        _fits("T", field)
        and isinstance(ions, tuple | list)
        and len(ions) > 0
        and _shaped(electrons, ions)
        and _fits("m^-3", electrons[0], *(ion[0] for ion in ions))
        and _fits("s^-1", electrons[1], *(ion[2] for ion in ions))
        and _fits("kg", *(ion[1] for ion in ions))
    )


@law(when=_a_plasma_in_a_field, source=_CLEMENT)
def currents_cross_the_field(pedersen, hall, field, electrons, ions):
    """An electric field across a magnetic one drives a Pedersen current along itself and a Hall
    current at right angles to both, of the sizes that `pedersen_conductivity` and
    `hall_conductivity` give.

    Each charge counts by how its turning compares with its collisions with the neutral air. The
    air is taken to stand still, the electric field to be steady, and each ion to carry one
    charge. Along the magnetic field the current is far larger, and is not given here.
    """
    return agrees(pedersen, pedersen_conductivity(field, electrons, ions)) and agrees(
        hall, hall_conductivity(field, electrons, ions)
    )


# A field of 50 microtesla, as near the Earth's surface, and the oxygen ion, mass number 16.
_FIELD = quantity("50 uT")
_OXYGEN = quantity("16 Da")
_DENSITY = quantity("1e11 m^-3")


@theorem
def an_ion_carries_the_most_pedersen_current_when_it_is_hit_as_often_as_it_turns():
    """omega nu / (nu^2 + omega^2) is 1/2 at nu = omega, and 2/5 at twice or half of it."""
    turning = cyclotron_frequency(_OXYGEN, _FIELD) * quantity("1 rad")
    shares = [_shares(turning, turning * k)[0] for k in (1, 2, exact("1/2"))]
    return (
        agrees(shares[0], exact("1/2"))
        and agrees(shares[1], exact("2/5"))
        and agrees(shares[2], exact("2/5"))
    )


@theorem
def where_ions_are_hit_and_m_es_turn_the_hall_current_is_largest():
    """With n = 10^11 per cubic metre in 50 uT, ions hit as often as they turn and electrons a
    hundredth as often: the layer that carries the current. The Hall conductivity is near n e /
    (2 B), and the Pedersen near the same. Higher up, where ions too are hit only a hundredth as
    often as they turn, the Hall currents of electrons and ions cancel, and the Pedersen falls
    25-fold, to the 1/100 that each charge still carries along the field."""
    unit = _DENSITY * _e / _FIELD
    electron_turns = cyclotron_frequency(_m_e, _FIELD) * quantity("1 rad")
    ion_turns = cyclotron_frequency(_OXYGEN, _FIELD) * quantity("1 rad")
    electrons = (_DENSITY, electron_turns / 100)
    layer = [(_DENSITY, _OXYGEN, ion_turns)]
    above = [(_DENSITY, _OXYGEN, ion_turns / 100)]
    hall, pedersen = (
        hall_conductivity(_FIELD, electrons, layer),
        pedersen_conductivity(_FIELD, electrons, layer),
    )
    high = pedersen_conductivity(_FIELD, electrons, above)
    return (
        abs(hall / unit - exact("1/2")) < exact("1e-3")
        and abs(pedersen / unit - exact("1/2")) < exact("0.02")
        and abs(hall_conductivity(_FIELD, electrons, above) / unit) < exact("1e-3")
        and high < pedersen / 25
        and currents_cross_the_field(pedersen, hall, _FIELD, electrons, layer)
    )


@theorem
def in_a_weak_field_the_pedersen_conductivity_is_ohms():
    """When a charge turns only a thousandth of the way between hits, the field hardly matters,
    and the Pedersen conductivity is the plain one of Drude, n e^2 / (m nu), to within two parts
    in a million (it falls short by omega^2 / nu^2, a millionth): here for electrons, with the
    ions held so still that they add nothing."""
    field = quantity("1 nT")
    rate = 1000 * cyclotron_frequency(_m_e, field) * quantity("1 rad")
    heavy = quantity("1 kg")
    pedersen = pedersen_conductivity(field, (_DENSITY, rate), [(_DENSITY, heavy, rate)])
    drude = _DENSITY * _e**2 / (_m_e * rate)
    return abs(pedersen / drude - 1) < exact("2e-6")


@theorem
def a_plasma_needs_a_field_ions_and_collisions():
    """The law applies to a field, an ion and collisions above zero. With no field, with no ions,
    or with no collisions it does not, and the helpers refuse a field of zero."""
    rate = quantity("1000 s^-1")
    electrons, ions = (_DENSITY, rate), [(_DENSITY, _OXYGEN, rate)]
    law = currents_cross_the_field
    sigma = pedersen_conductivity(_FIELD, electrons, ions)
    try:
        cyclotron_frequency(_OXYGEN, 0 * _FIELD)
        refused = False
    except ChemError:
        refused = True
    return (
        law.applies(sigma, sigma, _FIELD, electrons, ions)
        and not law.applies(sigma, sigma, 0 * _FIELD, electrons, ions)
        and not law.applies(sigma, sigma, _FIELD, electrons, [])
        and not law.applies(sigma, sigma, _FIELD, (_DENSITY, 0 * rate), ions)
        and refused
    )
