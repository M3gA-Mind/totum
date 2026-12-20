"""Gases. These laws are approximations, best at low pressure and high temperature."""

# The gas constant R, about 8.314 J/(mol K): the energy a mole of gas holds per
# kelvin.
_constants = use("constants")
_counting = use("counting")
_R = _constants.gas_constant
_isotopes = use("isotopes")
_molecules = use("colliding_molecules")
_statistical = use("statistical_mechanics")


_p1, _p2 = unknown("p1", "Pa"), unknown("p2", "Pa")
_v1, _v2 = unknown("v1", "m^3"), unknown("v2", "m^3")
_t1, _t2 = unknown("T1", "K"), unknown("T2", "K")
_n = unknown("n", "mol")
_log_volume = unknown("log_volume")
_state = (_p1, _v1, _n, _t1)
_ideal_source = "University of Rochester PHY 418, unit 1-3, Helmholtz energy of an ideal gas"
# https://www.pas.rochester.edu/~stte/phy418S21/units/unit_1-3.pdf


def _positive_state(pressure, volume, n, temperature):
    """Pressure, volume, amount, and temperature are positive."""
    return pressure > 0, volume > 0, n > 0, temperature > 0


@law(when=_positive_state, over=_state, source=_ideal_source)
def helmholtz_ideal_pressure(pressure, volume, n, temperature):
    """Pressure times volume is the negative Helmholtz slope in log volume."""
    volume_energy = -n * _R * temperature * _log_volume
    return pressure * volume == -change(volume_energy, [(_log_volume, 1)])


_ideal_case = [
    _v1 == quantity("1 m^3"),
    _n == quantity("1 mol"),
    _t1 == quantity("1 K"),
    _p1 == _R * quantity("1 mol K/m^3"),
]


@law(
    when=_positive_state,
    over=_state,
    from_=[helmholtz_ideal_pressure],
    example=_ideal_case,
    agreement=True,
)
def ideal_gas(pressure, volume, n, temperature):
    """Pressure times volume equals moles times the gas constant times temperature.

    The model ignores interactions and the size of molecules. Concrete comparisons
    can use quantities with error bounds, as with agrees.
    """
    return pressure * volume, n * _R * temperature


def _positive_pressures_and_volumes(p1, v1, p2, v2):
    """The pressures and volumes of both states are positive."""
    return p1 > 0, v1 > 0, p2 > 0, v2 > 0


def _fixed_amount_and_temperature(p1, v1, p2, v2, n, temperature):
    """The same positive amount and absolute temperature apply to both states."""
    return n > 0, temperature > 0


@law(
    when=_positive_pressures_and_volumes,
    over=(_p1, _v1, _p2, _v2),
    context=(_n, _t1),
    assuming=_fixed_amount_and_temperature,
    from_=[(ideal_gas, _state), (ideal_gas, (_p2, _v2, _n, _t1))],
    example=[*_ideal_case, _v2 == quantity("1 m^3"), _p2 == _R * quantity("1 mol K/m^3")],
)
def boyle(p1, v1, p2, v2):
    """At a fixed temperature and amount, pressure times volume stays the same."""
    return p1 * v1 == p2 * v2


def _positive_volumes_and_temperatures(v1, t1, v2, t2):
    """The volumes and absolute temperatures of both states are positive."""
    return v1 > 0, t1 > 0, v2 > 0, t2 > 0


def _fixed_amount_and_pressure(v1, t1, v2, t2, n, pressure):
    """The same positive amount and pressure apply to both states."""
    return n > 0, pressure > 0


@law(
    when=_positive_volumes_and_temperatures,
    over=(_v1, _t1, _v2, _t2),
    context=(_n, _p1),
    assuming=_fixed_amount_and_pressure,
    from_=[(ideal_gas, _state), (ideal_gas, (_p1, _v2, _n, _t2))],
    example=[*_ideal_case, _v2 == quantity("2 m^3"), _t2 == quantity("2 K")],
)
def charles(v1, t1, v2, t2):
    """At a fixed pressure and amount, volume is proportional to absolute temperature."""
    return v1 * t2 == v2 * t1


@theorem
def the_ideal_gas_ranges_exclude_zero_volume():
    """All three gas relations require positive volume for the states they compare."""
    pressure, volume, temperature = quantity("1 Pa"), quantity("0 m^3"), quantity("1 K")
    return (
        not helmholtz_ideal_pressure.applies(pressure, volume, quantity("1 mol"), temperature)
        and not ideal_gas.applies(pressure, volume, quantity("1 mol"), temperature)
        and not boyle.applies(pressure, volume, pressure, volume)
        and not charles.applies(volume, temperature, volume, temperature)
    )


@theorem
def the_helmholtz_pressure_matches_the_ideal_case():
    """For the same temperature and amount, the ideal gas case obeys the Helmholtz premise."""
    temperature, amount = quantity("300 K"), quantity("1 mol")
    pressure, volume = quantity("1 bar"), _R * temperature * amount / quantity("1 bar")
    return helmholtz_ideal_pressure(pressure, volume, amount, temperature)


def _a_mixture(total, partial_pressures):
    """There is at least one gas, and no partial pressure is below zero."""
    return len(partial_pressures) >= 1 and all(p >= 0 * p for p in partial_pressures)


@law(when=_a_mixture, source="OpenStax Chemistry 2e, §9.3, Dalton's law")
def dalton(total, partial_pressures):
    """The pressure of a mixture is the sum of the pressures each gas has on its own."""
    return total == sum(partial_pressures)


def ideal_gas_volume(pressure, n, temperature):
    """The volume an ideal gas takes up."""
    _counting.no_truth_values(n=n)
    return n * _R * temperature / pressure


def combining_volumes(r, pressure, temperature):
    """The volumes of gas that a reaction uses up and makes, for the moles it is written with.

    It gives them for the two sides, by species. All are at the same pressure and temperature, and
    every species must be a gas there: a species does not record its phase.
    """
    return tuple(
        {species: ideal_gas_volume(pressure, n, temperature) for species, n in side.amounts.items()}
        for side in (r.reactants, r.products)
    )


# The mass of one nitrogen molecule, N2: two atoms of nitrogen-14.
_nitrogen = 2 * _isotopes.isotope(N, 14).mass


def _let_molecules_hit_the_walls(number, side, size, temperature):
    """Let molecules fly, collide, and bounce off the walls, and add up what the walls are given.

    They start in random directions at random speeds. Only their average squared speed is set, by
    the temperature. Seven hundred bounces are followed one by one.
    """
    # Temperature fixes the average squared speed: each direction of motion
    # holds kT/2.
    fast = _statistical.mean_square_speed(_nitrogen, temperature)
    return _molecules.Gas(number, side, size, _nitrogen, fast).run(700).pressure


def _far_apart(number, side, size, temperature):
    """The molecules fill less than 1/500 of the box."""
    _counting.no_truth_values(number=number)
    # A ball of diameter `size` fills pi/6 of the cube around it.
    return number * pi / 6 * size**3 * 500 < side**3


@reduction(
    of=_let_molecules_hit_the_walls,
    when=_far_apart,
    # Each case: how many molecules, the side of the box, their diameter, and
    # the temperature.
    tried=[
        (27, quantity("8 nm"), quantity("0.4 nm"), quantity("300 K")),
        (12, quantity("20 nm"), quantity("1 nm"), quantity("77 K")),
    ],
    within=exact("0.02"),
)
def pressure_of_molecules(number, side, size, temperature):
    """Molecules in a cube push on its walls as the ideal gas law says: N k T / V.

    Approximate: molecules with a size have less room, and push up to about 1% harder.
    """
    return number * _constants.boltzmann * temperature / side**3


def _van_der_waals(name, attraction, size):
    """A gas with its van der Waals constants: how its molecules attract, and
    their room.
    """
    return thing(
        name,
        attraction=exact(attraction) * quantity("1 L^2 bar mol^-2"),
        size=exact(size) * quantity("1 L/mol"),
    )


# From Wikipedia, "Van der Waals constants (data page)".
nitrogen = _van_der_waals("nitrogen", "1.370", "0.0387")
carbon_dioxide = _van_der_waals("carbon dioxide", "3.6", "0.04267")
helium = _van_der_waals("helium", "0.0346", "0.0238")


def real_pressure(volume, n, temperature, gas):
    """The pressure of a gas whose molecules have a size and attract each other."""
    # The molecules themselves take up some of the volume, leaving less room to
    # move in.
    room = volume - n * gas.size
    if not room > 0 * room:
        raise ChemError("the molecules do not fit in this volume")

    # Attraction pulls molecules back from the walls, and grows with the square
    # of how crowded.
    return n * _R * temperature / room - gas.attraction * (n / volume) ** 2


def _molecules_that_fit(pressure, volume, n, temperature, gas):
    """The amount and the temperature are above zero, and the molecules take up less than the
    volume.
    """
    return n > 0 * n and temperature > 0 * temperature and volume - n * gas.size > 0 * volume


@law(
    when=_molecules_that_fit,
    source="Arovas, Thermodynamics and Statistical Mechanics, §7.1, The van der Waals system",
)
def van_der_waals(pressure, volume, n, temperature, gas):
    """A correction to the ideal gas law for the size and attraction of molecules.

    Approximate too: it shows why gases turn liquid, but is not precise near that point.
    """
    return agrees(pressure, real_pressure(volume, n, temperature, gas))


def critical_temperature(gas):
    """Above this temperature, no pressure turns the gas into a liquid."""
    return 8 * gas.attraction / (27 * _R * gas.size)


# The volume of a mole of ideal gas at 1 bar and 0 degrees Celsius.
_molar_volume = ideal_gas_volume(quantity("1 bar"), quantity("1 mol"), quantity("273.15 K"))


@theorem
def a_mole_of_gas_fills_about_22_7_litres():
    """A mole of gas, 6.022e23 molecules, fills 22.711 litres at 1 bar and
    0 degrees Celsius.
    """
    return abs(_molar_volume - quantity("22.711 L")) < quantity("0.001 L")


@theorem
def the_volume_obeys_the_law():
    """The volume worked out for a mole of gas obeys the ideal gas law."""
    return ideal_gas(quantity("1 bar"), _molar_volume, quantity("1 mol"), quantity("273.15 K"))


@theorem
def halving_the_volume_doubles_the_pressure():
    """Squeeze a gas into half the room, at the same temperature, and it pushes
    twice as hard.
    """
    return boyle(quantity("1 atm"), quantity("2 L"), quantity("2 atm"), quantity("1 L"))


@theorem
def heating_expands_a_gas():
    """At a fixed pressure, doubling the absolute temperature doubles the volume
    of a gas.
    """
    return charles(quantity("1 L"), quantity("300 K"), quantity("2 L"), quantity("600 K"))


@theorem
def air_pressure_is_shared():
    """In air, 79 kPa from nitrogen and 21 kPa from oxygen add up to its
    100 kPa.
    """
    return dalton(quantity("100 kPa"), [quantity("79 kPa"), quantity("21 kPa")])


@theorem
def pressure_is_molecules_hitting_the_walls():
    """Count the push of moving molecules, with their speeds from `statistical_mechanics`."""
    warm, volume = quantity("300 K"), quantity("1 m^3")

    # A mole of nitrogen molecules, N2, each two atoms of nitrogen-14.
    each = 2 * _isotopes.isotope(N, 14).mass
    number = _constants.avogadro * quantity("1 mol")

    # Kinetic theory: the pressure is two thirds of the energy of motion in each
    # unit of volume.
    pressure = number * each * _statistical.mean_square_speed(each, warm) / (3 * volume)
    return ideal_gas(pressure, volume, quantity("1 mol"), warm)


@theorem
def thin_gases_are_nearly_ideal_and_dense_ones_are_not():
    """A mole of carbon dioxide is within 0.1% of ideal in a cubic metre, but
    over 10% off in half a litre, where the size and attraction of its
    molecules matter.
    """
    one, warm = quantity("1 mol"), quantity("300 K")

    def excess(volume):
        """How far, as a share, van der Waals strays from the ideal gas in this
        volume.
        """
        ideal = one * _R * warm / volume
        return abs(real_pressure(volume, one, warm, carbon_dioxide) / ideal - 1)

    return excess(quantity("1 m^3")) < exact("0.001") and excess(quantity("0.5 L")) > exact("0.1")


@theorem
def crowded_molecules_push_harder():
    """Balls that fill 5% of the box push over 10% harder than the simple rule says.

    Van der Waals took four times their own volume from the room. That is a little too much here,
    as balls by the walls have fewer neighbours.
    """
    # 27 molecules of diameter 1.2 nm, in a box 8 nm on a side, at 300 K.
    case = 27, quantity("8 nm"), quantity("1.2 nm"), quantity("300 K")
    number, side, size, _ = case

    # The van der Waals `b`: four times the volume of the balls, as a share of
    # the box.
    share = number * 4 * pi / 6 * size**3 / side**3
    return (
        not pressure_of_molecules.applies(*case)
        and exact("0.1")
        < pressure_of_molecules.raw(*case) / pressure_of_molecules.formula(*case) - 1
        and pressure_of_molecules.raw(*case) < pressure_of_molecules.formula(*case) / (1 - share)
    )


@theorem
def nitrogen_cannot_be_liquid_in_a_room():
    """Its measured critical temperature is 126.2 K."""
    critical = critical_temperature(nitrogen)

    # At its critical temperature, a mole in a litre still obeys van der Waals,
    # and the temperature is within 0.1 K of the measured one.
    return van_der_waals(
        real_pressure(quantity("1 L"), quantity("1 mol"), critical, nitrogen),
        quantity("1 L"),
        quantity("1 mol"),
        critical,
        nitrogen,
    ) and abs(critical - quantity("126.2 K")) < quantity("0.1 K")


@theorem
def the_critical_point_follows_from_size_and_attraction():
    """There, a mole fills three times the size of its molecules, at a pressure of a / 27 b^2."""
    size, attraction = carbon_dioxide.size, carbon_dioxide.attraction
    one = quantity("1 mol")
    pressure = real_pressure(
        3 * size * one, one, critical_temperature(carbon_dioxide), carbon_dioxide
    )
    return agrees(pressure, attraction / (27 * size**2))


# Hydrogen burns to steam, and nitrogen and hydrogen make ammonia.
_hydrogen, _oxygen, _steam = molecule(H * 2), molecule(O * 2), molecule(H * 2 + O)
_dinitrogen, _ammonia = molecule(N * 2), molecule(N + H * 3)


@theorem
def gases_react_in_volumes_of_small_whole_numbers():
    """Two volumes of hydrogen and one of oxygen make two of steam (Gay-Lussac).

    Three of hydrogen and one of nitrogen make two of ammonia. `balance` finds the numbers from the
    atoms alone, and the ideal gas law turns them into volumes. The ratios are the same at any
    pressure and temperature.
    """
    p, t = unknown("p", "Pa", above=0), unknown("T", "K", above=0)
    burn = balance(_hydrogen + _oxygen >> _steam)
    make = balance(_dinitrogen + _hydrogen >> _ammonia)
    (used, made), (taken, given_) = (combining_volumes(r, p, t) for r in (burn, make))
    return (
        show(used[_hydrogen] == 2 * used[_oxygen])
        and show(made[_steam] == 2 * used[_oxygen])
        and show(taken[_hydrogen] == 3 * taken[_dinitrogen])
        and show(given_[_ammonia] == 2 * taken[_dinitrogen])
    )


@theorem
def volumes_show_that_oxygen_comes_in_pairs():
    """If oxygen were single atoms, one volume of it would make one of steam, and not two.

    That is what Avogadro read from Gay-Lussac's volumes: as many molecules in each volume, so a
    molecule of oxygen must split.
    """
    p, t = quantity("1 bar"), quantity("400 K")
    single = molecule(O)
    pairs, alone = (balance(_hydrogen + oxygen >> _steam) for oxygen in (_oxygen, single))
    (used, made), (used_alone, made_alone) = (combining_volumes(r, p, t) for r in (pairs, alone))
    return made[_steam] == 2 * used[_oxygen] and made_alone[_steam] == used_alone[single]


@theorem
def a_mixture_needs_a_gas_and_a_real_gas_needs_room():
    """No gas, a negative pressure, and molecules that do not fit are refused, not found wrong."""
    one, many = quantity("100 kPa"), [quantity("79 kPa"), quantity("21 kPa")]
    case = quantity("100 kPa"), quantity("24 L"), quantity("1 mol"), quantity("300 K"), nitrogen
    return (
        dalton.applies(one, many)
        and van_der_waals.applies(*case)
        and not dalton.applies(one, [])
        and not dalton.applies(one, [quantity("-1 kPa")])
        and not van_der_waals.applies(case[0], quantity("0.01 L"), *case[2:])
        and not van_der_waals.applies(*case[:3], quantity("0 K"), nitrogen)
    )
