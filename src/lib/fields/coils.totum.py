"""Coils in circuits: the flux that gives a coil its inductance, the energy in its field, and how
a coil behaves with a resistor, a capacitor, an alternating source, or a second coil.

Every circuit here is a lumped one, with ideal parts. The formulas are held against the same
circuits followed step by step, with Kirchhoff's voltage law and Faraday's law at each step.
"""

from totum.numbers.units import middle

use("sources")

# The laws this program builds on, and mu0, the magnetic constant of the vacuum.
_magnetism = use("magnetism")
_circuits = use("circuits")
_counting = use("counting")
_electromagnetism = use("electromagnetism")
_mu = use("constants").vacuum_permeability

# One, give or take 1e-45. Exact fractions grow at every step, and a tiny error stops that.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))

# The same, give or take only 1e-400, for the long run with an alternating
# source.
_TINY = Quantity.bounded(exact(1), pi.dimension, exact("1e-400"))
_second, _ohm = quantity("1 s"), quantity("1 ohm")


def _like(value, unit):
    """Whether `value` is a quantity in this unit, such as "1 s", and not a bare number."""
    return isinstance(value, Quantity) and value.dimension == quantity(unit).dimension


def _above_zero(**parts):
    """Refuse a part that is not above zero, naming it: the inductance must be above zero."""
    for name, value in parts.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _tried(*cases):
    """Cases for a reduction, written as one text per quantity."""
    return [tuple(quantity(text) for text in case) for case in cases]


def solenoid_inductance(turns, area, length):
    """The inductance of a long coil: turns squared, times the vacuum permeability and the
    area, over the length."""
    _counting.no_truth_values(turns=turns)
    _above_zero(turns=turns, area=area, length=length)
    return _mu * turns**2 * area / length


def energy_in_coil(inductance, current):
    """The energy that a current holds in a coil."""
    return inductance * current**2 / 2


def resonant_frequency(inductance, capacitance):
    """The frequency at which a coil and capacitor swing by themselves."""
    _above_zero(inductance=inductance, capacitance=capacitance)
    return 1 / (2 * pi * sqrt(inductance * capacitance))


def reactance(inductance, capacitance, frequency):
    """What the coil and capacitor in series hold back: the coil's part less the capacitor's."""
    _above_zero(inductance=inductance, capacitance=capacitance, frequency=frequency)
    omega = 2 * pi * frequency
    return omega * inductance - 1 / (omega * capacitance)


def impedance(resistance, inductance, capacitance, frequency):
    """How strongly a resistor, coil, and capacitor in series hold back an alternating current."""
    if resistance < 0 * resistance:
        raise ChemError(f"the resistance must not be below zero: it is {resistance}")
    return sqrt(resistance**2 + reactance(inductance, capacitance, frequency) ** 2)


def power_factor(resistance, inductance, capacitance, frequency):
    """The share of volts times amps that is really spent: resistance over impedance."""
    _above_zero(resistance=resistance)
    total = impedance(resistance, inductance, capacitance, frequency)
    return resistance / total


# Laws


@law(
    always=(
        "Inductance is defined as the flux through all the turns per amp, "
        "so the claim holds for every coil and every current."
    ),
    source="OpenStax, University Physics Volume 2, §14.2, Self-Inductance and Inductors",
)
def inductance_from_flux(inductance, turns, flux_per_turn, current):
    """A coil's inductance is the flux through all its turns, per amp."""
    _counting.no_truth_values(turns=turns)
    return agrees(inductance * current, turns * flux_per_turn)


def _long(inductance, turns, area, length):
    """The coil is at least ten times as long as it is wide."""
    return area > 0 * area and length > 0 * length and length**2 * pi >= 400 * area


@law(
    when=_long,
    source=(
        "OpenStax, University Physics Volume 2, §14.2, Self-Inductance and Inductors (solenoid)"
    ),
)
def long_coil(inductance, turns, area, length):
    """A long coil has the inductance turns squared times mu0 times area over length.

    Approximate: it needs a field that is the same across the coil, so it fails for short coils,
    which hold less, because the field thins out near their ends. A sum over thin rings (Maxwell's
    mutual inductance, done outside this program) gives about 5% too high at ten widths long, and
    20% at two widths; the coils of the last theorem are about that long.
    """
    return agrees(inductance, solenoid_inductance(turns, area, length))


@law(
    always=(
        "Bringing a current up through a coil of fixed inductance stores half the inductance "
        "times the current squared, for every inductance and every current."
    ),
    source="OpenStax, University Physics Volume 2, §14.3, Energy in a Magnetic Field",
)
def coil_energy(energy, inductance, current):
    """A coil with a current holds half its inductance times the current squared."""
    return agrees(energy, energy_in_coil(inductance, current))


def _a_transformer_with_turns(
    primary_volts, secondary_volts, primary_turns, secondary_turns, primary_amps, secondary_amps
):
    """Both numbers of turns are above zero."""
    return primary_turns > 0 and secondary_turns > 0


@law(
    when=_a_transformer_with_turns,
    source="OpenStax, University Physics Volume 2, §15.6, Transformers",
)
def ideal_transformer(
    primary_volts, secondary_volts, primary_turns, secondary_turns, primary_amps, secondary_amps
):
    """Volts go in proportion to turns, and amp-turns balance, so power in is power out.

    This is the ideal transformer: the volts follow the turns exactly, with no leakage of flux
    and no resistance in the wire. A real one drops some volts, and it is not tested here against
    one. The amp-turns balance up to what magnetises the core, which is at most a tenth of the
    primary's amp-turns for a transformer under load; the law holds them to that tenth, a share
    set here and not by the caller.
    """
    _counting.no_truth_values(primary_turns=primary_turns, secondary_turns=secondary_turns)
    volts = agrees(primary_volts * secondary_turns, secondary_volts * primary_turns)
    sent = primary_amps * primary_turns
    return volts and abs(sent - secondary_amps * secondary_turns) <= abs(sent) / 10


@law(
    always=(
        "The power factor is defined as the average power over the volts times the amps, "
        "so the claim holds for any waveform."
    ),
    source="OpenStax, University Physics Volume 2, §15.4, Power in an AC Circuit",
)
def average_power(power_, volts_rms, amps_rms, factor):
    """An alternating source gives, on average, volts times amps times the power factor."""
    return agrees(power_, volts_rms * amps_rms * factor)


# Raw physics: follow each circuit in small steps.


def _follow_rise(voltage, resistance, inductance, time):
    """Close the switch and follow the current in 400 steps.

    At each step, Kirchhoff's voltage law gives the push on the coil, which is the source less the
    drop across the resistor, and Faraday's law says that this push is the inductance times the
    rate of change of current.
    """
    # Start with no current; `_ROUND` keeps the exact fractions from growing at
    # each step.
    step, current = time / 400, 0 * voltage / resistance * _ROUND
    for _ in range(400):
        # Each step guesses the current at its end, then moves by the mean rate
        # at its two ends.
        rate = (voltage - resistance * current) / inductance
        guess = current + rate * step
        current += ((rate + (voltage - resistance * guess) / inductance) / 2) * step
    return current


def _gentle(voltage, resistance, inductance, time):
    """The time is from 0 to 400 times L / R, so each of the 400 steps is shorter than L / R."""
    return (
        _like(voltage, "1 V")
        and _like(resistance, "1 ohm")
        and _like(inductance, "1 H")
        and _like(time, "1 s")
        and resistance > 0 * resistance
        and inductance > 0 * inductance
        and 0 * time <= time
        and time * resistance <= 400 * inductance
    )


@reduction(
    of=_follow_rise,
    when=_gentle,
    tried=_tried(
        # Four circuits. The last is at the edge of the range: 40 s is 400 times
        # L / R.
        ("12 V", "10 ohm", "0.2 H", "5 ms"),
        ("5 V", "1 kohm", "50 mH", "0.2 ms"),
        ("1 V", "0.5 ohm", "1 H", "4 s"),
        ("1 V", "1 ohm", "0.1 H", "40 s"),
    ),
    within=exact("1e-5"),
)
def rising_current(voltage, resistance, inductance, time):
    """The current in a coil and resistor, `time` after a steady voltage is switched on.

    The coil lets the current in slowly, along an exponential. The formula is exact; the range
    is that in which the 400 steps of the raw run are stable.
    """
    return voltage / resistance * (1 - exp(-time * resistance / inductance))


def _follow_swing(start, inductance, capacitance, time):
    """Let a charged capacitor push current through a coil, and follow it in 2000 steps.

    The capacitor's voltage is its charge over C, and Faraday's law says that voltage drives the
    coil's current. Each step moves the current half a step, then the charge, then the current.
    """
    # The capacitor starts with all of its charge, and the coil with no current.
    step, charge, current = time / 2000, start * _ROUND, 0 * start / sqrt(inductance * capacitance)
    for _ in range(2000):
        current -= charge / (inductance * capacitance) * step / 2
        charge += current * step
        current -= charge / (inductance * capacitance) * step / 2
    return charge


def _early_swing(start, inductance, capacitance, time):
    """The time is from 0 to 8 radians of the swing, and the charge is at least half its start."""
    if not (
        _like(start, "1 C")
        and _like(inductance, "1 H")
        and _like(capacitance, "1 F")
        and _like(time, "1 s")
        and inductance > 0 * inductance
        and capacitance > 0 * capacitance
        and 0 * time <= time
    ):
        return False

    # How many radians the swing has turned by then: the time over sqrt(L C).
    turned = time / sqrt(inductance * capacitance)
    return turned <= 8 and abs(cos(turned)) >= exact("1/2")


@reduction(
    of=_follow_swing,
    when=_early_swing,
    tried=_tried(
        ("1 uC", "10 mH", "1 uF", "0.1 ms"),
        ("3 mC", "2 H", "50 uF", "60 ms"),
        ("1 nC", "1 uH", "100 pF", "2 ns"),
        ("1 uC", "10 mH", "1 uF", "0.58 ms"),
    ),
    within=exact("5e-5"),
)
def swinging_charge(start, inductance, capacitance, time):
    """The charge on a capacitor joined to a coil, let go with no current.

    A coil and capacitor pass their charge to and fro, as a cosine, and it never dies away.
    Approximate: the formula is exact. The raw run drifts in phase by about t^3 / 2.4e7 radians
    after t radians of swing, and near a zero of the cosine that is a big share of the charge,
    so the range keeps to where 5e-5 holds.
    """
    return start * cos(time / sqrt(inductance * capacitance))


def _follow_alternating(voltage, resistance, inductance, capacitance, frequency):
    """Switch on a source of peak `voltage` and follow the loop, at least 400 steps to a cycle.

    Kirchhoff's voltage law gives the push on the coil: the source less the resistor's drop and
    the capacitor's voltage. Faraday's law ties that push to the rate of change of current. Once
    the start has died away (fifteen times its slowest time constant), the peak is read from the
    mean square current over one more whole cycle.
    """
    # At least 400 steps a cycle, doubled until each step is under a 40th of the
    # circuit's fastest time: sqrt(L C), or L / R.
    cut = 400
    while 1 / frequency / cut > min(sqrt(inductance * capacitance), inductance / resistance) / 40:
        cut *= 2
    step = 1 / frequency / cut

    def rates(time, charge, current):
        """The rates of change of the charge and the current, at a time."""
        push = (
            voltage * cos(2 * pi * frequency * time) - resistance * current - charge / capacitance
        )
        return current, push / inductance

    # Start with no charge and no current; `_TINY` keeps the exact fractions
    # from growing.
    time, charge = 0 * _second * _TINY, 0 * voltage / resistance * _second * _TINY
    current = 0 * voltage / resistance * _TINY

    # The start dies away at the rate R / (2 L), or slower when the resistance
    # overdamps the swing (when that rate squared is above 1 / (L C)). Wait
    # fifteen times its time.
    decay, pull = resistance / (2 * inductance), 1 / (inductance * capacitance)
    slowest = decay - sqrt(decay**2 - pull) if decay**2 > pull else decay
    settled, total, counted = 15 / slowest, 0 * current**2, 0

    # Step as in the rise above. Once settled, add up the square of the current
    # for one cycle.
    while counted < cut:
        dq, di = rates(time, charge, current)
        dq2, di2 = rates(time + step, charge + dq * step, current + di * step)
        if time >= settled:
            total += current**2
            counted += 1
        time += step
        charge += (dq + dq2) / 2 * step
        current += (di + di2) / 2 * step

    # The mean of the square of a cosine is half the square of its peak.
    return sqrt(2 * total / counted)


def _steady_range(voltage, resistance, inductance, capacitance, frequency):
    """The resistance is between half and twice sqrt(L / C), and the frequency between half and
    four times that of the swing, all in their units and above zero."""
    if not (
        _like(voltage, "1 V")
        and _like(resistance, "1 ohm")
        and _like(inductance, "1 H")
        and _like(capacitance, "1 F")
        and _like(frequency, "1 Hz")
        and resistance > 0 * resistance
        and inductance > 0 * inductance
        and capacitance > 0 * capacitance
        and frequency > 0 * frequency
    ):
        return False
    swing = resonant_frequency(inductance, capacitance)
    return (
        4 * resistance**2 * capacitance >= inductance
        and resistance**2 * capacitance <= 4 * inductance
        and 2 * frequency >= swing
        and frequency <= 4 * swing
    )


@reduction(
    of=_follow_alternating,
    when=_steady_range,
    tried=_tried(
        # The circuit of the theorems below, also at its swing (1.59 kHz) and at
        # the edges of the range: half the swing (796 Hz), and twice sqrt(L / C)
        # (200 ohm) near four times the swing.
        ("10 V", "50 ohm", "10 mH", "1 uF", "1 kHz"),
        ("10 V", "50 ohm", "10 mH", "1 uF", "1.59 kHz"),
        ("3 V", "200 ohm", "0.1 H", "2 uF", "300 Hz"),
        ("5 V", "100 ohm", "1 mH", "100 nF", "20 kHz"),
        ("10 V", "50 ohm", "10 mH", "1 uF", "796 Hz"),
        ("10 V", "200 ohm", "10 mH", "1 uF", "6.3 kHz"),
    ),
    within=exact("1e-3"),
)
def current_peak(voltage, resistance, inductance, capacitance, frequency):
    """The biggest current that a source of peak `voltage` drives, once it has settled.

    It drives a coil, resistor, and capacitor in series with the peak volts over the impedance.
    The formula is exact. The range is where the raw run can be done: with less resistance than
    half of sqrt(L / C) the bounds of the run swell until nothing can be said, and so they do
    with more than twice that, or with a drive slower than half the swing.
    """
    return voltage / impedance(resistance, inductance, capacitance, frequency)


# Theorems

# A coil of 1000 turns, 1 cm^2 across and 50 cm long, long enough for
# `long_coil`.
_metre, _hertz = quantity("1 m"), quantity("1 Hz")
_coil_shape = (1000, quantity("1 cm^2"), quantity("50 cm"))

# A source, a resistor, a coil, and a capacitor, for the circuits below.
_volts, _ohms, _henries, _farads = (quantity(t) for t in ("10 V", "50 ohm", "10 mH", "1 uF"))


@theorem
def a_long_coils_flux_gives_its_inductance():
    """The field is from `magnetism`, and the inductance follows from the flux it makes."""
    turns, area, length = _coil_shape

    # A current of 2 A, and the flux it makes through one turn: the field inside
    # times the area.
    current = quantity("2 A")
    flux = _magnetism.field_in_coil(current, turns / length) * area

    # The inductance is the flux through all the turns, per amp.
    inductance = turns * flux / current
    return (
        inductance_from_flux(inductance, turns, flux, current)
        and long_coil(inductance, turns, area, length)
        # It comes to about a quarter of a millihenry, and double or half of it
        # is false.
        and quantity("0.25 mH") < inductance < quantity("0.26 mH")
        and not long_coil(2 * inductance, turns, area, length)
        and not long_coil(inductance / 2, turns, area, length)
        and not inductance_from_flux(inductance, turns, 2 * flux, current)
    )


@theorem
def the_energy_of_a_coil_is_the_energy_of_its_field():
    """The field inside holds energy, from `electromagnetism`, and so does the current."""
    turns, area, length = _coil_shape
    current = quantity("2 A")
    field = _magnetism.field_in_coil(current, turns / length)

    # The energy in the field is its energy per volume, times the volume inside
    # the coil.
    held = _electromagnetism.energy_density(quantity("0 V/m"), field) * area * length
    inductance = solenoid_inductance(turns, area, length)
    return coil_energy(held, inductance, current) and not coil_energy(2 * held, inductance, current)


@theorem
def a_rising_current_obeys_kirchhoff_and_faraday():
    """At every moment the source's volts are split between the resistor and the coil.

    The rate of change of the current is taken from the formula a microsecond either side. The
    coil's flux is L I, and Faraday's law gives its push as L dI/dt, which with the resistor's
    drop must make the source's volts, to a millionth. A wrong sign for the push is refused.
    """
    # A 12 V source, a 10 ohm resistor, and a 0.2 H coil, 15 ms after the switch
    # is closed.
    volts, ohms, henries = quantity("12 V"), quantity("10 ohm"), quantity("0.2 H")
    time, nudge = quantity("15 ms"), quantity("1 us")
    current = rising_current(volts, ohms, henries, time)
    before = rising_current(volts, ohms, henries, time - nudge)
    after = rising_current(volts, ohms, henries, time + nudge)

    # The coil's push, L dI/dt, from the slope of the current across two
    # microseconds.
    push = henries * (after - before) / (2 * nudge)

    # What the resistor leaves of the source's volts must be that push.
    close, left = volts * exact("1e-6"), volts - current * ohms
    return (
        abs(left - push) < close
        and not abs(left + push) < close
        and not abs(left - 2 * push) < close
    )


@theorem
def the_steps_of_the_raw_circuits_are_refused_where_they_fail():
    """Past 400 time constants the raw rise gives 0 A, at 20 radians the raw swing has drifted,
    near a zero of the charge a share of it is out, and the alternating run is refused beyond Q."""
    # 100 s is 1000 times L / R for this coil, past the 400 that the raw rise
    # can take.
    over = rising_current.applies(quantity("1 V"), _ohm, quantity("0.1 H"), quantity("100 s"))

    # And there the raw run is far from the 1 A that the current reaches.
    broken = abs(
        rising_current.raw(quantity("1 V"), _ohm, quantity("0.1 H"), quantity("100 s"))
        - quantity("1 A")
    )

    # sqrt(L C) is 0.1 ms here, so 2 ms is 20 radians of swing; at 0.47 ms the
    # charge is near zero.
    swing = (quantity("1 uC"), _henries, _farads)
    late, zero = quantity("2 ms"), quantity("0.47 ms")

    # sqrt(L / C): three times it, a third of it, and a drive at 100 Hz are out
    # of range.
    z = sqrt(_henries / _farads)
    q_low = (_volts, 3 * z, _henries, _farads, quantity("1.5 kHz"))
    q_high = (_volts, z / 3, _henries, _farads, quantity("1.5 kHz"))
    slow = (_volts, z, _henries, _farads, quantity("100 Hz"))
    return (
        # Refused: a long time, a time or resistance below zero, bare numbers,
        # and the cases above.
        not over
        and not rising_current.applies(quantity("1 V"), _ohm, quantity("0.1 H"), quantity("-1 s"))
        and not rising_current.applies(quantity("1 V"), -_ohm, quantity("0.1 H"), quantity("1 s"))
        and not rising_current.applies(1, 1, quantity("0.1 H"), 1)
        and not swinging_charge.applies(*swing, quantity("-1 ms"))
        and not current_peak.applies(_volts, -_ohms, _henries, _farads, quantity("1 kHz"))
        and broken > quantity("0.5 A")
        and not swinging_charge.applies(*swing, late)
        and swinging_charge.gap(*swing, late) > exact("5e-5")
        and not swinging_charge.applies(*swing, zero)
        and swinging_charge.gap(*swing, zero) > exact("5e-5")
        and not current_peak.applies(*q_low)
        and not current_peak.applies(*q_high)
        and not current_peak.applies(*slow)
    )


@theorem
def one_time_constant_gets_two_thirds_of_the_way():
    """After one time constant, L / R, the current is 1 - 1/e, about 63%, of
    where it ends up."""
    volts, ohms, henries = quantity("12 V"), quantity("10 ohm"), quantity("0.2 H")
    current = rising_current(volts, ohms, henries, henries / ohms)
    start = rising_current(volts, ohms, henries, quantity("0 s"))
    return agrees(current, volts / ohms * (1 - 1 / exp(exact(1)))) and (
        quantity("0.75 A") < current < quantity("0.76 A") and start == quantity("0 A")
    )


@theorem
def a_quarter_swing_empties_the_capacitor_and_keeps_the_energy():
    """The coil's energy and the capacitor's, from `circuits`, add up to the same all the time."""
    start, henries, farads = quantity("2 uC"), _henries, _farads

    # A quarter of a period, and sqrt(L C), the time in which the swing turns
    # one radian.
    quarter = 1 / resonant_frequency(henries, farads) / 4
    omega = sqrt(henries * farads)
    time = quantity("0.07 ms")
    charge = swinging_charge(start, henries, farads, time)

    # The current is the rate of change of the charge, so it goes as minus the
    # sine.
    current = -start / omega * sin(time / omega)

    # The energy in the capacitor and in the coil, 0.07 ms after letting go.
    held = _circuits.stored_energy(farads, charge / farads) + energy_in_coil(henries, current)
    return (
        # A quarter period empties the capacitor, the energy stays what it was
        # at the start, and the swing is between 1.5 and 1.6 kHz.
        abs(start * cos(quarter / omega)) < start * exact("1e-9")
        and agrees(held, _circuits.stored_energy(farads, start / farads))
        and quantity("1.5 kHz") < resonant_frequency(henries, farads) < quantity("1.6 kHz")
    )


@theorem
def resonance_lets_the_most_current_through():
    """At resonance the coil and capacitor cancel, and only the resistor holds the current back."""
    peak = resonant_frequency(_henries, _farads)

    # The peak current at the swing, and 10% below and above it.
    amps = {
        k: current_peak(_volts, _ohms, _henries, _farads, peak * exact(k))
        for k in ("1", "0.9", "1.1")
    }
    return (
        agrees(impedance(_ohms, _henries, _farads, peak), _ohms)
        and agrees(amps["1"], _volts / _ohms)
        and amps["0.9"] < amps["1"]
        and amps["1.1"] < amps["1"]
        # Below the swing the capacitor holds back more than the coil; above it,
        # the coil does.
        and reactance(_henries, _farads, peak / 2) < quantity("0 ohm")
        and reactance(_henries, _farads, 2 * peak) > quantity("0 ohm")
    )


@theorem
def only_the_resistor_spends_power():
    """The source gives volts times amps times the power factor; the resistor spends all of it."""
    # Drive the circuit at 1.2 kHz, off its swing, so the power factor is below
    # one.
    peak = quantity("1.2 kHz")
    amps = current_peak(_volts, _ohms, _henries, _farads, peak)
    factor = power_factor(_ohms, _henries, _farads, peak)

    # The root mean square volts and amps: the peaks over the square root of
    # two.
    rms = (_volts / sqrt(exact(2)), amps / sqrt(exact(2)))

    # The resistor spends the current squared times its resistance: half the
    # peak's on average.
    spent = amps**2 / 2 * _ohms
    return average_power(spent, *rms, factor) and not average_power(spent, *rms, exact(1))


@theorem
def a_transformer_steps_volts_down_and_amps_up():
    """Mains of 230 V on 1000 turns, and 50 turns on the other side, with a 4 A load."""
    # 230 V on 1000 turns gives 11.5 V on 50.
    volts = (quantity("230 V"), quantity("11.5 V"), 1000, 50)

    # The primary's amps, with 4 A in the load.
    amps = lambda i: (quantity(i), quantity("4 A"))  # noqa: E731
    return (
        # 0.2 A balances the amp-turns, and 0.215 A is within the tenth that
        # magnetises the core.
        ideal_transformer(*volts, *amps("0.2 A"))
        and ideal_transformer(*volts, *amps("0.215 A"))
        and volts[0] * quantity("0.2 A") == quantity("46 W") == volts[1] * quantity("4 A")
        # A wrong secondary voltage is false, and so is a primary current of 0.3
        # A or 0.1 A.
        and not ideal_transformer(quantity("230 V"), quantity("23 V"), 1000, 50, *amps("0.2 A"))
        and not ideal_transformer(*volts, *amps("0.3 A"))
        and not ideal_transformer(*volts, *amps("0.1 A"))
    )


@theorem
def a_transformer_needs_turns_on_both_sides():
    """No turns on either side is refused, and not found to fail."""
    volts, amps = (quantity("230 V"), quantity("11.5 V")), (quantity("0.2 A"), quantity("4 A"))
    return ideal_transformer.applies(*volts, 1000, 50, *amps) and not any(
        ideal_transformer.applies(*volts, *turns, *amps) for turns in ((0, 50), (1000, 0))
    )


@theorem
def the_lhc_dipole_circuit_holds_a_gigajoule():
    """The talk gives 99 mH for a dipole at 11.85 kA, and 1.1 GJ for the 154 dipoles of a circuit.

    The 1.1 GJ is rounded to two digits. It was surely worked out from the same inductance and
    current, so this checks the arithmetic and the factor of a half, not the physics.
    """
    # The inductance of one dipole and its current, as the talk gives them.
    inductance = measured("99(1) mH", "verweij-2015")
    current = measured("11.85(1) kA", "verweij-2015")

    # A circuit has 154 dipoles.
    circuit = 154 * energy_in_coil(inductance, current)

    # Within 0.1 GJ of the talk's figure, while twice or four times it is far
    # out.
    return abs(circuit - quantity("1.1 GJ")) < quantity("0.1 GJ") and all(
        abs(wrong * circuit - quantity("1.1 GJ")) > quantity("0.3 GJ") for wrong in (2, 4)
    )


# Durdaut, Wolframm and Hoft, arXiv:2006.08515, Table I


@theorem
def short_fat_coils_hold_less_than_the_long_coil_formula_says():
    """Two coils 15 cm long and about 7 cm across, with 720 and 600 turns.

    The paper gives 13.1 mH and 13.7 mH from the formula, and measures 10.4 mH and 10.2 mH. They
    are only twice as long as wide, so `long_coil` refuses them, and the formula is 25% too high.
    """
    # Both coils are 15 cm long. Each has its turns, its width, and its measured
    # inductance.
    length = quantity("15 cm")
    coils = [
        (720, quantity("6.2 cm"), measured("10.4(1) mH", "durdaut-2006-08515")),
        (600, quantity("7.6 cm"), measured("10.2(1) mH", "durdaut-2006-08515")),
    ]
    refused, too_high = [], []
    for turns, width, real in coils:
        # The area of a round coil, and what the long-coil formula gives for it.
        area = pi * (width / 2) ** 2
        formula = solenoid_inductance(turns, area, length)

        # The range refuses each coil, and the formula is 20% to 40% above what
        # was measured.
        refused.append(not long_coil.applies(real, turns, area, length))
        too_high.append(formula > real * exact("1.2") and formula < real * exact("1.4"))
    return all(refused) and all(too_high)


# Table 1 of 'Teaching forced damped oscillator using RLC circuit' (arXiv:1908.01891)

# The inductance of the lab's coil and the capacitance of its capacitor, as
# labelled.
_coil, _capacitor = quantity("4.83 mH"), quantity("4.7 uF")

# The frequencies of the table, in hertz.
_frequencies = [100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1044, 1200, 1800]
_frequencies += [2400, 3000, 3600, 4200, 5400]

# The currents the lab measured, in milliamps, in the order of the frequencies
# above. There is one run for each setting of the resistance dial, in ohms: 6,
# 20, 50, and 100.
_table = {
    6: """5.32 10.38 14.85 18.66 21.72 24.1 25.77 26.91 27.6 27.82 27.84 27.61
          24.29 20.54 17.43 15.04 13.18 10.49""",
    20: """5.27 10.01 13.88 16.89 19.09 20.63 21.67 22.32 22.69 22.85 22.86 22.72
           20.72 18.26 15.97 14.07 12.5 11.2""",
    50: """5.16 9.24 12.05 13.82 14.95 15.66 16.1 16.35 16.5 16.55 16.6 16.5
           15.69 14.52 13.28 12.12 11.07 10.13""",
    100: """4.91 7.99 9.57 10.4 10.85 11.11 11.26 11.34 11.39 11.4 11.402 11.38
            11.1 10.66 10.13 9.58 9.03 8.49""",
}


def _row(resistance):
    """What the lab measured at each frequency, in milliamps.

    The table gives no uncertainty, so each is one unit of its last printed digit.
    """
    return [
        measured(f"{text}(1) mA", "teaching-rlc-1908-01891") for text in _table[resistance].split()
    ]


def _at(number):
    """A frequency in hertz, from a bare number."""
    return number * _hertz


@theorem
def the_lab_current_peaks_near_where_the_coil_and_capacitor_swing():
    """In each of four runs the current is higher at 1044 Hz than at 500 or 3600 Hz.

    The paper reads the peak at 1044 Hz. The swing of the coil and capacitor is at 1056 Hz, so the
    peak is 1.2% below it. A series circuit peaks at the swing whatever the resistance, so the
    real coil or capacitor differs a little from its label.
    """
    # 1044 Hz in the table; six rows before it is 500 Hz, and five after it is
    # 3600 Hz.
    spot = _frequencies.index(1044)
    peaks = True
    for resistance in _table:
        row = _row(resistance)
        peaks = peaks and row[spot] > row[spot - 6] and row[spot] > row[spot + 5]

    # The swing of the labelled coil and capacitor is within 2% of 1044 Hz, and
    # above it.
    swing = resonant_frequency(_coil, _capacitor)
    return peaks and abs(swing / _at(1044) - 1) < exact("0.02") and swing > _at(1044)


def _fit(coil):
    """The source's volts and the whole resistance of the first run, from it alone.

    They are not given. Two points of the first run, at 100 Hz and 1044 Hz, fix them: the ratio of
    those two currents gives the resistance, and the current at 1044 Hz then gives the volts.
    The fit is an estimate, so it takes the middle of each of the two currents, and its own
    uncertainty is not carried on (it would swell to 7% by the repeated use of the same data,
    which says nothing about the circuit).
    """
    first = _row(6)

    # The middle of the first run's current at 100 Hz and at 1044 Hz.
    low, top = middle(first[0]), middle(first[_frequencies.index(1044)])
    ratio = top / low

    # With the volts V and the resistance R unknown, each current is V /
    # sqrt(R^2 + X^2), with X the reactance. Their ratio leaves only R to solve
    # for.
    at_low = reactance(coil, _capacitor, _at(100)) ** 2
    at_top = reactance(coil, _capacitor, _at(1044)) ** 2
    total = sqrt((at_low - ratio**2 * at_top) / (ratio**2 - 1))

    # The volts are then the current at 1044 Hz times the impedance there.
    return top * impedance(total, coil, _capacitor, _at(1044)), total


def _misfits(coil, spots):
    """Predict the currents at some frequencies, in all four runs, from the fit to the first.

    The other runs differ only in the dial, so their resistance is the first run's with the
    change of dial added. Gives, for each run, the biggest share by which a prediction misses
    its measured current, counting the rounding of the table against the formula.
    """
    volts, total = _fit(coil)
    result = {}
    for resistance in _table:
        # The dial reads 6 ohm in the first run, and the rest of the resistance
        # carries over.
        ohms = resistance * _ohm + total - quantity("6 ohm")
        worst = exact(0)
        for number, seen in zip(_frequencies, _row(resistance), strict=True):
            if number in spots:
                drive = volts / impedance(ohms, coil, _capacitor, _at(number))

                # The largest the miss can be, over the smallest the measured
                # current can be.
                worst = max(worst, abs(drive - seen).most / seen.least)
        result[resistance] = worst
    return result


# Every frequency of the table but the last.
_BELOW_5400 = [number for number in _frequencies if number < 5400]


@theorem
def the_lab_currents_follow_the_impedance_up_to_4200_hz():
    """Predict the lab's currents from the circuit, from 100 to 4200 Hz, to within 5%.

    The source's volts and the resistance beyond the dial are not given, so they are fitted to
    two points of the first run. That leaves 16 of its currents, and all 17 of each other run,
    as predictions. The fit finds about 59 ohm beyond the 6 ohm dial, which is what a
    50 ohm signal generator and the wire of the coil would give; the paper does not say.
    Approximate: the middle of each prediction is under 0.5% off up to 1 kHz, and the misfit
    grows with the frequency to 1.5% at 4200 Hz. Counting the rounding of the table, at three
    times its last digit as `measured` does, the worst is 4%. The cause of the growth is not
    known; the resistance and capacitance of the coil change with frequency. A tolerance of 5%
    is a round number above that, and an inductance 5% or 10% out fails it.
    """
    return all(share < exact("0.05") for share in _misfits(_coil, _BELOW_5400).values())


@theorem
def the_lab_row_at_5400_hz_disagrees_with_the_circuit_in_the_runs_with_more_resistance():
    """At 5400 Hz the 20, 50 and 100 ohm runs read 8%, 6% and 4% above the circuit.

    The 6 ohm run is 1.6% off there, as at 4200 Hz. With the rounding of the table counted, the
    20 and 50 ohm runs are off by 11% and 7%, over the 5% that holds elsewhere.
    In the table the 20 ohm run reads 11.2 mA, above the 10.49 mA of the 6 ohm run, which no
    series circuit gives at one source voltage.
    The rows above 5400 Hz, which are not listed here, show the same in those three columns, and
    the last row of the table repeats its first. So this is not one misprint. The table is not
    trusted there, and the disagreement is stated and left in.
    """
    # The 20 ohm and the 6 ohm runs, and the last row of the table.
    row_6, row_20 = _row(6), _row(20)
    last = _frequencies.index(5400)

    # Predict that row alone, from the same fit.
    misses = _misfits(_coil, [5400])
    return (
        row_20[last] > row_6[last]
        and misses[6] < exact("0.05")
        and all(misses[r] > exact("0.05") for r in (20, 50))
    )


@theorem
def a_coil_with_the_wrong_inductance_does_not_fit_the_lab_currents():
    """A coil 10% too big, 5% too small, or half as big, fails the 5% that the real one passes."""
    # Each wrong coil misses some current of some run by more than 5%.
    return all(
        any(share > exact("0.05") for share in _misfits(_coil * factor, _BELOW_5400).values())
        for factor in (exact("1.1"), exact("0.95"), exact("1/2"))
    )
