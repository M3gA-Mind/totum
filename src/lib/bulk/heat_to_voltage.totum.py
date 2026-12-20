"""A temperature difference across two homogeneous metals generates a voltage.

Integrate the local Seebeck response along the temperature path of each metal.
The same reference cancels around a closed path. NIST types K and T check the
integration against voltages from the reference functions that define their
coefficients. The free-electron Mott model captures the sign and order for sodium
and potassium and misses the sign for copper, silver and gold. A constant-property
generator's best load gives Ioffe's efficiency.
"""

from bisect import bisect_right as _bisect_right
from dataclasses import dataclass as _dataclass
from fractions import Fraction as _Fraction

from totum import *

use("sources")
_constants = use("constants")
_transport = use("transport")
_identical = use("identical_particles")
_electron = use("particles").electron.mass
_k, _e = _constants.boltzmann, _constants.elementary_charge
_K, _V = quantity("1 K"), quantity("1 V")
_MV = quantity("1 mV")
_ZERO_C = quantity("273.15 K")


def _has_unit(value, unit):
    return isinstance(value, Quantity) and value.dimension == unit.dimension


def _temperature(value):
    return _has_unit(value, _K) and value.error == 0 and value > 0 * _K


def _check_temperature(value):
    if not _temperature(value):
        raise ChemError("temperature must be a positive exact quantity in K")


def _polynomial(coefficients, x):
    value = 0
    for coefficient in reversed(coefficients):
        value = value * x + coefficient
    return value


@_dataclass(frozen=True, eq=False)
class TemperatureReference:
    """A primitive of a temperature-dependent coefficient on a closed interval.

    Supply a function of exact Kelvin quantities and a nonnegative exact bound,
    in the output unit, on its pointwise model error throughout the interval.
    The callable must give a stable value for each temperature. Its own
    numerical or measurement bounds are carried in addition to the model error.
    The same reference instance denotes the same function, including its error.
    """

    primitive: object
    low: Quantity
    high: Quantity
    bound: Quantity

    def __post_init__(self):
        _check_temperature(self.low)
        _check_temperature(self.high)
        if self.high <= self.low:
            raise ChemError("the reference needs increasing temperature limits")
        if not callable(self.primitive):
            raise ChemError("the reference primitive must be callable")
        if not isinstance(self.bound, Quantity) or self.bound.error or self.bound.value < 0:
            raise ChemError("the reference bound must be a nonnegative exact quantity")

    def covers(self, temperature):
        """Whether an exact absolute temperature lies inside the calibration interval."""
        return _temperature(temperature) and self.low <= temperature <= self.high

    def __call__(self, temperature):
        """Evaluate the bounded reference at one absolute temperature."""
        _check_temperature(temperature)
        if not self.covers(temperature):
            raise ChemError("temperature is outside the reference interval")
        value = self.primitive(temperature)
        if not _has_unit(value, self.bound):
            raise ChemError("the reference primitive must return a quantity in the bound's unit")
        return value + Quantity.bounded(exact(0), self.bound.dimension, self.bound.value)


def _reference_rows(rows, bound):
    if not isinstance(rows, list | tuple) or len(rows) < 2:
        raise ChemError("a reference table needs at least two temperature and value rows")
    temperatures, values = [], []
    for row in rows:
        if not isinstance(row, list | tuple) or len(row) != 2:
            raise ChemError("each reference row needs a temperature and a value")
        temperature, value = row
        _check_temperature(temperature)
        if temperatures and temperature <= temperatures[-1]:
            raise ChemError("reference temperatures must increase strictly")
        if not isinstance(bound, Quantity) or not _has_unit(value, bound):
            raise ChemError("reference values and their bound must have the same unit")
        temperatures.append(temperature)
        values.append(value)
    return temperatures, values


def tabulated_reference(rows, bound):
    """Interpolate a table of primitive values at strictly increasing Kelvin knots.

    Use at least two (temperature, value) rows. The bound covers the interpolation
    and calibration model between knots. Each value retains its own measurement error.
    """
    temperatures, values = _reference_rows(rows, bound)

    def interpolate(temperature):
        i = min(_bisect_right(temperatures, temperature), len(temperatures) - 1)
        share = (temperature - temperatures[i - 1]) / (temperatures[i] - temperatures[i - 1])
        return (1 - share) * values[i - 1] + share * values[i]

    return TemperatureReference(interpolate, temperatures[0], temperatures[-1], bound)


def tabulated_coefficient(rows, bound):
    """Integrate a linearly interpolated table of coefficients at exact Kelvin knots.

    Supply a pointwise coefficient error bound for the interpolation model, in
    addition to any measurement error on the values. Multiplying that bound by
    the full interval width bounds the primitive error at every temperature.
    """
    temperatures, values = _reference_rows(rows, bound)
    prefix = [0 * bound * _K]
    for before, after, left, right in zip(
        temperatures[:-1], temperatures[1:], values[:-1], values[1:], strict=True
    ):
        prefix.append(prefix[-1] + (after - before) * (left + right) / 2)

    def primitive(temperature):
        i = min(_bisect_right(temperatures, temperature), len(temperatures) - 1)
        width = temperatures[i] - temperatures[i - 1]
        share = (temperature - temperatures[i - 1]) / width
        quadratic = share**2 / 2
        return prefix[i - 1] + width * ((share - quadratic) * values[i - 1] + quadratic * values[i])

    return TemperatureReference(
        primitive, temperatures[0], temperatures[-1], (temperatures[-1] - temperatures[0]) * bound
    )


def temperature_integral(legs):
    """Sum oriented integrals on contiguous legs (reference, start, stop).

    Each leg uses a primitive for its coefficient. With one reference, any closed
    path has integral zero, even if the primitive is bounded. Cancel repeated
    endpoints of each reference before evaluating it, so shared errors cancel too.
    """
    if not isinstance(legs, list | tuple) or not legs:
        raise ChemError("a temperature path needs at least one leg")
    endpoints = {}
    previous = unit = None
    for leg in legs:
        if not isinstance(leg, list | tuple) or len(leg) != 3:
            raise ChemError("each leg needs a reference, start and stop")
        reference, start, stop = leg
        if not isinstance(reference, TemperatureReference):
            raise ChemError("each leg needs a TemperatureReference")
        for temperature in (start, stop):
            _check_temperature(temperature)
            if not reference.covers(temperature):
                raise ChemError("temperature is outside the reference interval")
        if previous is not None and previous != start:
            raise ChemError("temperature path legs must meet at the same temperature")
        if unit is not None and unit.dimension != reference.bound.dimension:
            raise ChemError("temperature path references must have the same output unit")
        previous, unit = stop, reference.bound
        for temperature, sign in ((start, -1), (stop, 1)):
            key = (reference, temperature)
            endpoints[key] = endpoints.get(key, 0) + sign
    return sum((count * ref(t) for (ref, t), count in endpoints.items() if count), 0 * unit)


@theorem
def every_prefix_has_only_its_two_endpoints():
    """A closed path of any length in one homogeneous material has zero voltage.

    Use arbitrary reference values at the first, current and next temperatures.
    The next value may vary freely at each step. On return to the start the
    reference takes its original value, so the certified difference is zero.
    """
    first, here, next_value, total = (
        unknown(name, "V") for name in ("first", "here", "next", "sum")
    )
    return repeats(
        [(here, next_value), (total, total + (next_value - here))],
        start=[(here, first), (total, 0 * _V)],
        keeps=[total == here - first],
        new=[next_value],
    )


def _junction_range(voltage, first, second, cold, hot):
    """Observation is a voltage. Both references give voltages and cover the exact
    junction temperatures. Hot is above cold."""
    return (
        _has_unit(voltage, _V)
        and all(
            isinstance(ref, TemperatureReference)
            and _has_unit(ref.bound, _V)
            and ref.covers(cold)
            and ref.covers(hot)
            for ref in (first, second)
        )
        and hot > cold
    )


@law(
    when=_junction_range,
    source="Wikipedia, Thermocouple, https://en.wikipedia.org/wiki/Thermocouple",
)
def thermocouple_voltage(voltage, first, second, cold, hot):
    """Open-circuit voltage is the integral of the second Seebeck coefficient minus the first.

    Follow the first homogeneous leg from cold to hot and the second from hot
    to cold. The local relation in transport uses S = -dV/dT, so potential
    rise is the negative of the oriented integral along this path. Use
    linear response at zero magnetic field and a coefficient depending only
    on temperature in each leg. Compare voltages within their stated bounds.
    """
    return agrees(voltage, -temperature_integral([(first, cold, hot), (second, hot, cold)]))


# Monograph 175, tables 7.3.1 and 9.3.1. The coordinate is degrees Celsius, the output mV.
_K_COEFFICIENTS = tuple(
    map(
        exact,
        (
            "-0.176004136860e-1",
            "0.389212049750e-1",
            "0.185587700320e-4",
            "-0.994575928740e-7",
            "0.318409457190e-9",
            "-0.560728448890e-12",
            "0.560750590590e-15",
            "-0.320207200030e-18",
            "0.971511471520e-22",
            "-0.121047212750e-25",
        ),
    )
)
_T_COEFFICIENTS = tuple(
    map(
        exact,
        (
            "0",
            "0.387481063640e-1",
            "0.332922278800e-4",
            "0.206182434040e-6",
            "-0.218822568460e-8",
            "0.109968809280e-10",
            "-0.308157587720e-13",
            "0.454791352900e-16",
            "-0.275129016730e-19",
        ),
    )
)


def _type_k(temperature):
    t = (temperature - _ZERO_C) / _K
    correction = exact("0.118597600000") * exp(
        -exact("0.0001183432") * (t - exact("126.9686")) ** 2
    )
    return _MV * (_polynomial(_K_COEFFICIENTS, t) + correction)


def _type_t(temperature):
    return _MV * _polynomial(_T_COEFFICIENTS, (temperature - _ZERO_C) / _K)


# These implement the printed reference functions themselves. Zero model error
# here describes the defined function, which does not bound an individual probe.
type_k_reference = TemperatureReference(_type_k, _ZERO_C, _ZERO_C + 1372 * _K, 0 * _V)
type_t_reference = TemperatureReference(_type_t, _ZERO_C, _ZERO_C + 400 * _K, 0 * _V)
_zero_reference = TemperatureReference(lambda t: 0 * _V, _ZERO_C, _ZERO_C + 1372 * _K, 0 * _V)


@theorem
def nist_type_k_and_t_junction_voltages():
    """Monograph 175's sensitivities and voltages share one reference function per type.

    Their agreement checks the integral and its sign, and does not establish
    the accuracy of a real probe. Tables 7.3.3 and 9.3.3 round each printed
    voltage to 0.1 microvolt. Each displayed reading carries a rounding bound.
    The coefficient data separately check a three-point Simpson estimate
    against the same table, to 1% on these 100 and 200 K spans only.
    """
    for ref, cold, hot, e_cold, e_hot, s in (
        (type_k_reference, 0, 100, "0", "4096.2", ("39.450", "41.246", "41.369")),
        (type_k_reference, 0, 200, "0", "8138.5", ("39.450", "41.369", "39.965")),
        (type_k_reference, 100, 300, "4096.2", "12208.6", ("41.369", "39.965", "41.446")),
        (type_k_reference, 50, 250, "2023.1", "10153.4", ("41.246", "40.279", "40.710")),
        (type_k_reference, 800, 1000, "33275.4", "41275.6", ("41.000", "40.005", "38.981")),
        (type_t_reference, 0, 100, "0", "4278.5", ("38.748", "42.820", "46.785")),
        (type_t_reference, 0, 200, "0", "9288.1", ("38.748", "46.785", "53.150")),
        (type_t_reference, 100, 300, "4278.5", "14861.9", ("46.785", "53.150", "58.088")),
    ):
        cold_t, hot_t = _ZERO_C + cold * _K, _ZERO_C + hot * _K
        # 0.02 uV standard uncertainty encloses half of the last printed digit after tripling.
        low = measured(f"{exact(e_cold) * 100}(2)e-2 uV", "nist-monograph-175", temperature=cold_t)
        high = measured(f"{exact(e_hot) * 100}(2)e-2 uV", "nist-monograph-175", temperature=hot_t)
        expected = high - low
        s_cold, s_mid, s_hot = (measured(f"{v}(1) uV/K", "nist-monograph-175") for v in s)
        estimate = (hot_t - cold_t) * (s_cold + 4 * s_mid + s_hot) / 6
        if not (
            thermocouple_voltage(expected, _zero_reference, ref, cold_t, hot_t)
            and not thermocouple_voltage(-expected, _zero_reference, ref, cold_t, hot_t)
            and not thermocouple_voltage.applies(expected, _zero_reference, ref, hot_t, cold_t)
            and abs(estimate - expected) < expected / 100
        ):
            return False
    return not thermocouple_voltage.applies(
        _V, _zero_reference, type_t_reference, _ZERO_C, 700 * _K
    )


@theorem
def kelvin_for_a_pair_is_the_difference_of_the_two_local_responses():
    """Apply transport's Kelvin relation to both legs and subtract at the junction.

    The copper-nickel comparison below uses separate junction heat and
    voltage measurements. Amagai et al. also report direct bismuth telluride
    measurements (https://doi.org/10.1016/j.measurement.2023.114002).
    """
    t = quantity("300 K")
    a, b = quantity("-5 uV/K"), quantity("35 uV/K")
    conductivity = quantity("2 S/m")
    for s in (a, b):
        cross = conductivity * s * t
        if not _transport.kelvin_relation(conductivity, cross, cross, t, s, t * s):
            return False
    return (b * t - a * t) == quantity("12 mV")


_ENERGY = quantity("1 J")
_SEEBECK = _V / _K
_POWERS = (1, exact("3/2"))


def _degenerate(temperature, filling_level, scattering):
    """Exact temperature is positive, filling energy exceeds 50 k T, and power is 1 or 3/2."""
    return (
        _temperature(temperature)
        and _has_unit(filling_level, _ENERGY)
        and filling_level.least > (50 * _k * temperature).most
        and type(scattering) in (int, _Fraction)
        and scattering in _POWERS
    )


@theorem
def the_relaxation_response_weights_each_energy_by_its_collision_time():
    """At fixed driving, the normalized departure from equilibrium is proportional to tau."""
    second = quantity("1 s")
    time = unknown("collision time", "s", above=0)
    response = unknown("population departure")
    with given(_transport.boltzmann_relaxation(-1 / second, response, 0, time)):
        return show(response == time / second)


def _fermi_transport(temperature, filling_level, scattering):
    """Sum the conductivity-weighted carrier heat and divide by the weighted charge."""
    # Linearized relaxation-time moments for a 3D parabolic band. Spectral
    # density of states times velocity squared is proportional to E^(3/2).
    # The relaxation response above weights this factor by tau(E).
    # The sum uses x = (E - mu)/(k T), with |x| <= 30 and spacing 1/2.
    ratio = _k * temperature / filling_level
    top = bottom = 0
    for i in range(-60, 61):
        x = exact(i) / 2
        f = _identical.mean_occupation(_k * temperature * x, 0 * _ENERGY, temperature, True)
        energy = 1 + ratio * x
        speed = sqrt(energy)
        relaxation = 1 / speed if scattering == 1 else 1
        spectral_density = energy * speed
        weight = f * (1 - f) * spectral_density * relaxation
        top += weight * x
        bottom += weight
    return -(_k / _e) * top / bottom


_ROOM = quantity("300 K")


@reduction(
    of=_fermi_transport,
    tried=[
        (_ROOM, quantity("3.24 eV"), 1),
        (_ROOM, quantity("2.12 eV"), exact("3/2")),
        (_ROOM, quantity("1.3 eV"), exact("3/2")),
        (_ROOM, quantity("1.3 eV"), 1),
        (quantity("20 K"), quantity("7 eV"), exact("3/2")),
    ],
    within=exact("0.0008"),
    when=_degenerate,
)
def mott_thermopower(temperature, filling_level, scattering):
    """Leading Sommerfeld term for degenerate electrons with a smooth transport weight.

    For spectral conductivity proportional to E**p, its logarithmic slope at
    the chemical potential is p/mu. Mott gives -(pi^2/3)(k/e)(kT/mu)p.
    Powers 1 and 3/2 model constant mean free path and constant relaxation time.
    The discrete Fermi-window trials check the leading term to 0.08% in the
    listed cases. They do not establish a uniform error bound in the range.
    """
    return -(pi**2) / 3 * (_k / _e) * (_k * temperature / filling_level) * scattering


def _mott_range(coefficient, temperature, filling_level, scattering):
    """Coefficient is in V/K and exact temperature is positive. Filling energy exceeds
    50 k T and scattering power is 1 or 3/2."""
    return _has_unit(coefficient, _SEEBECK) and _degenerate(temperature, filling_level, scattering)


@law(
    when=_mott_range,
    source="Cutler and Mott, Phys. Rev. 181, 1336 (1969), doi:10.1103/PhysRev.181.1336",
)
def mott(coefficient, temperature, filling_level, scattering):
    """The free-electron Mott coefficient is the leading term in k T / chemical potential.

    This compares against the term itself, with numerical or input bounds.
    Corrections from finite temperature and real electronic bands are separate
    from those bounds. The range uses two smooth scattering models.
    """
    return agrees(coefficient, mott_thermopower(temperature, filling_level, scattering))


@theorem
def mott_stops_when_the_fermi_window_is_not_narrow():
    """The model accepts 3 eV at 300 K and refuses 1 eV, where mu is below 50 k T."""
    high, low = quantity("3 eV"), quantity("1 eV")
    calculated = mott_thermopower(_ROOM, high, 1)
    return (
        mott(calculated, _ROOM, high, 1)
        and not mott(-calculated, _ROOM, high, 1)
        and not mott.applies(calculated, _ROOM, low, 1)
        and not mott_thermopower.applies(_ROOM, low, 1)
        and not mott_thermopower.applies(_ROOM, high, 2)
    )


def _generator_range(merit, hot, cold):
    """Exact mean-temperature ZT is in (0, 10]. Exact temperatures satisfy 0 K < cold < hot."""
    return (
        type(merit) in (int, _Fraction)
        and 0 < merit <= 10
        and _temperature(hot)
        and _temperature(cold)
        and hot > cold
    )


def _load_search(merit, hot, cold):
    """Search the load at fixed material properties using electrical power and hot-side heat."""
    # Set S = 1 V/K and internal R = 1 ohm. The conductance then comes
    # from ZT = S^2 * mean T / (R * conductance). Normalize temperatures
    # to kelvins and calculate currents in amperes and powers in watts.
    hot_k, cold_k = (hot / _K).value, (cold / _K).value
    drop = hot_k - cold_k
    conductance = (hot_k + cold_k) / (2 * merit)
    best = 0
    for i in range(100, 401):
        load = exact(i) / 100
        current = drop / (1 + load)
        power = current**2 * load
        # Fourier conduction plus Kelvin junction heat minus half the Joule heat.
        heat = conductance * drop + hot_k * current - current**2 / 2
        best = max(best, power / heat)
    return best


@reduction(
    of=_load_search,
    tried=[
        (1, quantity("500 K"), _ROOM),
        (exact("0.1"), quantity("400 K"), _ROOM),
        (10, quantity("1000 K"), _ROOM),
        (3, quantity("320 K"), _ROOM),
        (exact("0.02"), quantity("500 K"), _ROOM),
    ],
    within=exact("0.00002"),
    when=_generator_range,
)
def generator_efficiency(merit, hot, cold):
    """Ioffe's maximum efficiency for constant Seebeck coefficient, resistance and conductance.

    Take ZT at the mean junction temperature. Use one-dimensional steady heat
    flow, with half of the internal Joule heat returned to each junction and
    Kelvin's junction heat. Trials search loads from 1 to 4 times the internal
    resistance in steps of 0.01 and agree to 0.002% in the listed cases.
    """
    root = sqrt(1 + merit)
    # Rationalize root - 1 so a small positive ZT does not disappear into its error.
    return (1 - cold / hot) * merit / ((root + 1) * (root + cold / hot))


def _ioffe_range(merit, hot, cold, efficiency):
    """Exact mean-temperature ZT is in (0, 10]. Exact temperatures satisfy
    0 K < cold < hot and efficiency is dimensionless."""
    return _generator_range(merit, hot, cold) and (
        type(efficiency) in (int, _Fraction) or _has_unit(efficiency, pi)
    )


@law(
    when=_ioffe_range,
    source="Kim et al., https://pmc.ncbi.nlm.nih.gov/articles/PMC4500231/",
)
def ioffe_efficiency(merit, hot, cold, efficiency):
    """The best efficiency equals Carnot efficiency times (s - 1)/(s + cold/hot).

    Here s = sqrt(1 + ZT), with constant transport properties and ZT at
    the mean temperature. The maximizing load is s times the internal
    resistance. See Kim et al., https://pmc.ncbi.nlm.nih.gov/articles/PMC4500231/.
    """
    return agrees(efficiency, generator_efficiency(merit, hot, cold))


@theorem
def load_matching_maximizes_efficiency():
    """The reciprocal efficiency is minimized at load s = sqrt(1 + ZT).

    Divide the heat/power ratio by its positive common prefactor. The
    load-dependent part is m + (1 + ZT)/m. Subtracting its value at s
    gives (m - s)^2/m, nonnegative at every positive load.
    """
    m, s = unknown("load", above=0), unknown("matched load", above=1)
    return show(m + s**2 / m - 2 * s == (m - s) ** 2 / m) and show(m + s**2 / m >= 2 * s)


@theorem
def a_generator_is_below_carnot_for_every_figure_of_merit():
    """The Ioffe factor multiplying the Carnot efficiency is below one."""
    root, ratio = unknown("matched load", above=1), unknown("cold to hot ratio", above=0)
    return show((root - 1) / (root + ratio) < 1)


@theorem
def the_best_generator_efficiency_is_below_carnot():
    """At 500 K and 300 K, ZT of one yields 8.2%, against a 40% Carnot limit."""
    hot = quantity("500 K")
    efficiency = generator_efficiency(1, hot, _ROOM)
    return (
        ioffe_efficiency(1, hot, _ROOM, efficiency)
        and not ioffe_efficiency(1, hot, _ROOM, 2 * efficiency)
        and exact("0.08") < efficiency < exact("0.083")
        and efficiency < 1 - _ROOM / hot
        and not generator_efficiency.applies(11, hot, _ROOM)
        and not ioffe_efficiency.applies(0, hot, _ROOM, efficiency)
    )


@theorem
def copper_nickel_junction_heat_gives_an_independent_kelvin_comparison():
    """Newnham Table 21.1 compares junction calorimetry with open-circuit voltage slopes.

    Peltier heat came from the junction temperature change with a known current,
    correcting Joule heat. Seebeck came from the thermocouple voltage curve.
    Measured minus predicted heat per charge at 273, 302 and 373 K is about
    -0.49, +0.18 and -0.19 mV respectively. The table gives only printed
    precision, so the bounds below cover rounding and not experimental error.
    """
    key = "newnham-thermoelectricity"
    conductivity = quantity("1 S/m")
    for kelvins, peltier, seebeck, residual in (
        (273, "5.080", "20.40", "-0.49"),
        (302, "6.730", "21.70", "0.18"),
        (373, "9.100", "24.90", "-0.19"),
    ):
        t = kelvins * _K
        observed = measured(f"{peltier}(2) mV", key, temperature=t, sample="Cu-Ni junction heat")
        s = measured(f"{seebeck}(2) uV/K", key, temperature=t, sample="Cu-Ni voltage slope")
        # Keep the slope bounds in the residual and instantiate Kelvin with its exact center.
        center = s.value * _SEEBECK
        cross = conductivity * center * t
        miss = observed - s * t
        if not (
            _transport.kelvin_relation(conductivity, cross, cross, t, center, center * t)
            and miss.least <= quantity(f"{residual} mV").value <= miss.most
            and not agrees(miss, 0 * _V)
        ):
            return False
    return True


@theorem
def platinum_thomson_heat_and_the_roberts_scale_share_kelvin():
    """Amagai's direct platinum Thomson result is -8.6 uV/K at 300 K.

    A four-point forward difference of Roberts' platinum thermopower, from
    Burkov et al. Table 1, gives about -9.2 uV/K after multiplying by 300 K.
    The scale was built from Thomson heat using Kelvin's Thomson relation.
    This is a comparison of data on that scale with another experiment.
    The four-point derivative has unquantified truncation error.
    """
    values = [
        measured(f"{s}(2) uV/K", "burkov-thermopower-scale", temperature=t * _K, sample="Pt")
        for t, s in ((300, "-4.920"), (350, "-6.330"), (400, "-7.530"), (450, "-8.590"))
    ]
    # Table-digit bounds only. Amagai reports expanded uncertainty 0.4 uV/K at two sigma.
    observed = measured("-8.6(2) uV/K", "amagai-platinum-thomson", temperature=_ROOM, sample="Pt")
    a, b, c, d = values
    finite_difference = _ROOM * (-11 * a + 18 * b - 9 * c + 2 * d) / (300 * _K)
    miss = finite_difference - observed
    return (
        finite_difference.least <= quantity("-9.23 uV/K").value <= finite_difference.most
        and miss.least <= quantity("-0.63 uV/K").value <= miss.most
    )


@theorem
def free_electron_mott_underestimates_alkalis_and_reverses_noble_metals():
    """Compare thermopower in uV/K at 273 K with free electrons, one per atom.

    Mizutani's thermopower table, reproduced in Deac's transport lectures,
    gives Na -5.8, K -12.8, Cu +1.5, Ag +1.38, and Au +1.74. These are
    tabulated absolute values. Their reference scale is unspecified there.
    The observed thermopowers were not fitted to the free-electron law.

    Using Nichol and Ackland's ambient lattice inputs for Na and K, and the
    USGS tables at 25 C for Cu, Ag and Au, the two scattering powers give,
    respectively, about -2.1 to -3.1, -3.2 to -4.8, -1.0 to -1.4,
    -1.2 to -1.8, and -1.2 to -1.8 uV/K. Thus the alkali misses are
    about 2.7 to 3.7 and 8.0 to 9.6 uV/K in magnitude. The noble-metal
    misses are about 2.5 to 2.9, 2.6 to 3.2, and 3.0 to 3.6 uV/K,
    with the wrong sign throughout. The tabulated thermopower precision
    bounds are rounding only, and the lattice inputs hold density fixed.
    """
    t = quantity("273 K")
    for metal, cells, lattice, lattice_source, coefficient, lo, hi in (
        ("Na", 2, "429.060(2)", "nichol-ackland-alkali", "-5.80(2)", "-3.9", "-2.5"),
        ("K", 2, "532.80(2)", "nichol-ackland-alkali", "-12.80(2)", "-9.8", "-7.8"),
        ("Cu", 4, "361.50(3)", "usgs-crystal-data", "1.50(2)", "2.3", "3.1"),
        ("Ag", 4, "408.62(2)", "usgs-crystal-data", "1.380(2)", "2.5", "3.3"),
        ("Au", 4, "407.86(2)", "usgs-crystal-data", "1.740(2)", "2.8", "3.7"),
    ):
        width = measured(f"{lattice} pm", lattice_source, sample=metal)
        filling = _identical.fermi_energy(cells / width**3, _electron)
        observed = measured(
            f"{coefficient} uV/K", "deac-metal-thermopower", temperature=t, sample=metal
        )
        for power in _POWERS:
            calculated = mott_thermopower(t, filling, power)
            if not (
                calculated < 0 * _SEEBECK
                and (observed < 0 * _SEEBECK) == (cells == 2)
                and quantity(f"{lo} uV/K") < observed - calculated < quantity(f"{hi} uV/K")
            ):
                return False
    return True
