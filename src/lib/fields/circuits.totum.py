"""Electric circuits: voltage, current, resistance, and capacitance."""

_constants = use("constants")

# The speed of light sets when a circuit counts as small, and the vacuum
# permittivity sets how much charge a capacitor holds.
_c, _eps = _constants.speed_of_light, _constants.vacuum_permittivity
_electromagnetism = use("electromagnetism")


_ohm_voltage = unknown("V", "V")
_ohm_current = unknown("I", "A")
_ohm_resistance = unknown("R", "ohm")
_ohm_slope = unknown("resistance slope", "ohm/A")
_flat_resistance = quantity("0 ohm/A")


def _constant_resistance(voltage, current, resistance, resistance_slope):
    """The resistance has zero slope with respect to current throughout the current interval."""
    return resistance_slope == _flat_resistance


@law(
    when=_constant_resistance,
    over=(_ohm_voltage, _ohm_current, _ohm_resistance, _ohm_slope),
    source="OpenStax, University Physics Volume 2, §9.4, Ohm's Law",
    agreement=True,
)
def ohm(voltage, current, resistance, resistance_slope):
    """The current through a resistor is proportional to the voltage across it.

    Give voltage, current, and resistance as quantities in volts, amperes, and ohms.
    Give the slope dR/dI in ohms per ampere. It must be zero throughout the current interval,
    as for an ideal resistor or a metal held at steady temperature.
    """
    return voltage, current * resistance


def _small(size, frequency, currents):
    """The circuit is at most a tenth as long as the waves its signals would make."""
    return size * frequency * 10 <= _c


@law(when=_small, source="OpenStax, University Physics Volume 2, §10.3, Kirchhoff's Rules")
def currents_balance(size, frequency, currents):
    """As much current flows into a junction as out of it (Kirchhoff).

    Currents that flow in are positive, and those that flow out are negative.
    """
    return agrees(sum(currents), quantity("0 A"))


@law(when=_small, source="OpenStax, University Physics Volume 2, §10.3, Kirchhoff's Rules")
def voltages_balance(size, frequency, voltages):
    """Around any closed loop the voltages add up to zero (Kirchhoff).

    This needs no changing magnetic flux through the loop.
    """
    return agrees(sum(voltages), quantity("0 V"))


def in_series(*resistances):
    """The resistance of resistors one after another."""
    return sum(resistances)


def in_parallel(*resistances):
    """The resistance of resistors side by side."""
    return 1 / sum(1 / r for r in resistances)


def power(voltage, current):
    """The energy per time that a part takes from the circuit."""
    return voltage * current


def heat_per_time(current, resistance):
    """The heat that a resistor gives off per time: the current squared times R (Joule).

    It is `power` with the voltage of Ohm's law, so it holds where that does.
    """
    return current**2 * resistance


def plate_capacitance(area, gap):
    """The capacitance of two wide plates that are close together, in a vacuum."""
    return _eps * area / gap


def stored_energy(capacitance, voltage):
    """The energy in a charged capacitor."""
    return capacitance * voltage**2 / 2


def discharging(start_voltage, resistance, capacitance, time):
    """The voltage of a capacitor that empties through a resistor."""
    return start_voltage * exp(-time / (resistance * capacitance))


# A circuit on a desk, a metre across, run at 50 Hz, the frequency of mains
# power in many countries. Its waves are 6000 km long, so Kirchhoff's rules
# hold on it.
_desk, _mains = quantity("1 m"), quantity("50 Hz")


@theorem
def a_divider_shares_its_voltage():
    """Two resistors in series across 12 V, carrying the same current."""
    first, second, supply = quantity("100 ohm"), quantity("200 ohm"), quantity("12 V")
    current = supply / in_series(first, second)

    # Round the loop, the supply raises the voltage by 12 V and each resistor
    # lowers it.
    drops = [supply, -current * first, -current * second]
    case = (quantity("4 V"), current, first)
    return (
        ohm(*case, _flat_resistance)
        and not ohm.applies(*case, quantity("1 ohm/A"))
        and voltages_balance(_desk, _mains, drops)
    )


@theorem
def side_by_side_resistors_split_the_current():
    """Resistors of 3 and 6 ohms side by side act as one of 2 ohms.

    Each takes the full 6 V, so 2 A and 1 A flow through them. Their currents
    add up to the 3 A from the supply.
    """
    first, second, supply = quantity("3 ohm"), quantity("6 ohm"), quantity("6 V")
    total = supply / in_parallel(first, second)
    return total == quantity("3 A") and currents_balance(
        _desk, _mains, [total, -supply / first, -supply / second]
    )


@theorem
def resistors_spend_exactly_what_the_supply_gives():
    """Two resistors in series turn into heat the 20 W the supply gives out.

    Energy is conserved: no power is lost or made inside the circuit.
    """
    current, supply = quantity("2 A"), quantity("10 V")
    parts = [quantity("1 ohm"), quantity("4 ohm")]
    spent = sum(power(current * r, current) for r in parts)
    return power(supply, current) == spent == quantity("20 W")


@theorem
def radio_waves_need_more_than_circuit_rules():
    """At 3 GHz a wave is 10 cm long, so `electromagnetism` must take over on a desk."""
    laws = (currents_balance, voltages_balance)
    return not any(law_.applies(_desk, quantity("3 GHz"), []) for law_ in laws)


@theorem
def a_capacitor_follows_from_gauss():
    """The field between the plates follows from the charge, and the energy from the field."""
    area, gap, voltage = quantity("1 cm^2"), quantity("0.1 mm"), quantity("10 V")

    # Plates of 1 cm^2, 0.1 mm apart, at 10 V. The field between them is the
    # voltage over the gap.
    capacitance, between = plate_capacitance(area, gap), voltage / gap

    # The energy that the field holds is its energy per volume times the volume
    # between the plates.
    held = _electromagnetism.energy_density(between, quantity("0 T")) * area * gap
    return (
        # Gauss: the flux of the field, field times area, is the charge on a
        # plate, C V, over eps.
        _electromagnetism.gauss_law(between * area, capacitance * voltage)
        and agrees(held, stored_energy(capacitance, voltage))
        and quantity("8.85 pF") < capacitance < quantity("8.86 pF")
    )


@theorem
def a_capacitor_is_almost_empty_after_five_time_constants():
    """A capacitor that empties through a resistor keeps under 1% after 5 RC.

    RC, the resistance times the capacitance, is the time constant: here 1 ms.
    After five of them the voltage has fallen by a factor of e^5, about 148.
    """
    left = discharging(quantity("5 V"), quantity("1 kohm"), quantity("1 uF"), quantity("5 ms"))
    return left < quantity("5 V") / 100


@theorem
def heat_grows_with_the_square_of_the_current():
    """Ohm's voltage times the current is I^2 R, and V^2 / R, for any current and resistance.

    So twice the current through one resistor makes four times the heat.
    """
    current, resistance = unknown("I", "A"), unknown("R", "ohm", above=0)
    heat, voltage = heat_per_time(current, resistance), current * resistance
    return (
        show(power(voltage, current) == heat)
        and show(voltage**2 / resistance == heat)
        and show(heat_per_time(2 * current, resistance) == 4 * heat)
    )


@theorem
def what_a_capacitor_loses_comes_out_as_heat():
    """At every moment, for any start, resistance, and capacitance.

    The energy in the capacitor is that of `stored_energy`, which follows from the field between its
    plates and knows nothing of a resistor. It falls as fast as Joule's heat comes out.
    """
    start, time = unknown("V", "V", above=0), unknown("t", "s", above=0)
    resistance = unknown("R", "ohm", above=0)
    capacitance = unknown("C", "F", above=0)
    voltage = discharging(start, resistance, capacitance, time)
    lost = -change(stored_energy(capacitance, voltage), [(time, 1)])
    return show(lost == heat_per_time(voltage / resistance, resistance))
