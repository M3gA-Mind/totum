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
_conduction = use("conduction")
_identical = use("identical_particles")
_thermodynamics = use("thermodynamics")
_electron = use("particles").electron.mass
_k, _e = _constants.boltzmann, _constants.elementary_charge
_K, _V = quantity("1 K"), quantity("1 V")
_UV, _MV = quantity("1 uV"), quantity("1 mV")
_ZERO_C = quantity("273.15 K")


def _has_unit(value, unit):
    return isinstance(value, Quantity) and value.dimension == unit.dimension


def _temperature(value):
    return _has_unit(value, _K) and value.error == 0 and value > 0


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
        if not isinstance(self.bound, Quantity) or self.bound.error or self.bound < 0:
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


def tabulated_reference(rows, bound):
    """Interpolate a table of primitive values at strictly increasing Kelvin knots.

    Use at least two (temperature, value) rows. The bound covers the interpolation
    and calibration model between knots. Each value retains its own measurement error.
    """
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

    def interpolate(temperature):
        i = min(_bisect_right(temperatures, temperature), len(temperatures) - 1)
        share = (temperature - temperatures[i - 1]) / (temperatures[i] - temperatures[i - 1])
        return (1 - share) * values[i - 1] + share * values[i]

    return TemperatureReference(interpolate, temperatures[0], temperatures[-1], bound)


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
    first, here, next_value, total = (unknown(name, "V") for name in ("first", "here", "next", "sum"))
    return repeats(
        [(here, next_value), (total, total + (next_value - here))],
        start=[(here, first), (total, 0 * _V)],
        keeps=[total == here - first],
        new=[next_value],
    )


def _junction_range(voltage, first, second, cold, hot):
    """Two voltage references cover both exact junction temperatures, with the hot above the cold."""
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


@law(when=_junction_range)
def thermocouple_voltage(voltage, first, second, cold, hot):
    """Open-circuit voltage is the integral of the second Seebeck coefficient minus the first.

    Follow the first homogeneous leg from cold to hot and the second from hot
    to cold. The local relation in transport uses S = -dV/dT, so potential
    rise is the negative of the oriented integral along this path. Use
    linear response at zero magnetic field and a coefficient depending only
    on temperature in each leg. Compare voltages within their stated bounds.
    """
    return agrees(voltage, -temperature_integral([(first, cold, hot), (second, hot, cold)]))


# Monograph 175, tables 7.3.1 and 7.8.1. The coordinate is degrees Celsius, the output mV.
_K_COEFFICIENTS = tuple(map(exact, (
    "-0.176004136860e-1", "0.389212049750e-1", "0.185587700320e-4",
    "-0.994575928740e-7", "0.318409457190e-9", "-0.560728448890e-12",
    "0.560750590590e-15", "-0.320207200030e-18", "0.971511471520e-22",
    "-0.121047212750e-25",
)))
_T_COEFFICIENTS = tuple(map(exact, (
    "0", "0.387481063640e-1", "0.332922278800e-4", "0.206182434040e-6",
    "-0.218822568460e-8", "0.109968809280e-10", "-0.308157587720e-13",
    "0.454791352900e-16", "-0.275129016730e-19",
)))


def _type_k(temperature):
    t = (temperature - _ZERO_C) / _K
    correction = exact("0.118597600000") * exp(-exact("0.0001183432") * (t - exact("126.9686"))**2)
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
    the accuracy of a real probe. Tables 7.3.3 and 7.8.3 round each printed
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
        s_cold, s_mid, s_hot = (
            measured(f"{v}(1) uV/K", "nist-monograph-175") for v in s
        )
        estimate = (hot_t - cold_t) * (s_cold + 4 * s_mid + s_hot) / 6
        if not (
            thermocouple_voltage(expected, _zero_reference, ref, cold_t, hot_t)
            and not thermocouple_voltage(-expected, _zero_reference, ref, cold_t, hot_t)
            and not thermocouple_voltage.applies(expected, _zero_reference, ref, hot_t, cold_t)
            and abs(estimate - expected) < expected / 100
        ):
            return False
    return not thermocouple_voltage.applies(_V, _zero_reference, type_t_reference, _ZERO_C, 700 * _K)


@theorem
def kelvin_for_a_pair_is_the_difference_of_the_two_local_responses():
    """Apply transport's Kelvin relation to both legs and subtract at the junction.

    This is algebra. Amagai et al. (Measurement 225, 114002, 2024) report
    independent junction calorimetry on bismuth telluride using the ratio of
    Peltier and Joule temperature signals. The accessible report gives no
    numerical comparison here. Platinum Thomson heat at 300 K (Amagai et al.,
    AIP Advances 9, 065312, 2019) can be compared with a slope from Roberts'
    absolute scale, which was itself constructed using Kelvin's Thomson
    relation. Such a comparison cannot independently check that relation.
    """
    t = quantity("300 K")
    a, b = quantity("-5 uV/K"), quantity("35 uV/K")
    conductivity = quantity("2 S/m")
    for s in (a, b):
        cross = conductivity * s * t
        if not _transport.kelvin_relation(conductivity, cross, cross, t, s, t * s):
            return False
    return (b * t - a * t) == quantity("12 mV")
