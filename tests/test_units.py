from collections.abc import Callable
from fractions import Fraction
from typing import Any

import pytest

from totum import (
    ChemError,
    LogReading,
    MeasurementContext,
    Quantity,
    Source,
    TemperaturePoint,
    celsius,
    decibels,
    measured,
    ph,
    quantity,
    source,
    sqrt,
)
from totum.numbers.units import middle


def test_units_are_exact() -> None:
    assert quantity("1 atm") == quantity("101.325 kPa")
    assert quantity("22.4 L") == quantity("0.0224 m^3")
    assert quantity("8.314 J/mol/K") == quantity("8.314 J mol^-1 K^-1")
    assert quantity("1 kcal").to("J") == 4184
    assert quantity("500 nm").to("um") == Fraction(1, 2)


def test_hertz_and_becquerel_do_not_add() -> None:
    with pytest.raises(ChemError, match="frequency and activity"):
        quantity("1 Hz") + quantity("1 Bq")
    # A quantity without a named kind retains dimension-only behavior.
    assert quantity("1 s^-1") + quantity("1 s^-1") == quantity("2 s^-1")
    assert quantity("1 Hz") == quantity("1 s^-1")
    assert (quantity("1 Hz") + quantity("1 s^-1")).kind == "frequency"
    with pytest.raises(ChemError, match="frequency and activity"):
        quantity("1 Hz").to("Bq")
    with pytest.raises(ChemError, match="ambiguous unit"):
        quantity("1 Hz").to("s^-1")
    assert quantity("1 Hz").as_kind("activity").to("Bq") == 1
    assert quantity("1 Hz").to("s^-1", kind="frequency") == 1
    assert (quantity("1 Hz") * 2).kind == "frequency"


def test_energy_and_torque_need_an_explicit_kind_conversion() -> None:
    energy = quantity("1 J")
    torque = quantity("1 N m", kind="torque")
    with pytest.raises(ChemError, match="energy and torque"):
        energy + torque
    with pytest.raises(ChemError, match="energy and torque"):
        energy.to("N m", kind="torque")
    with pytest.raises(ChemError, match="ambiguous unit"):
        energy.to("N m")
    assert energy.as_kind("torque") == torque
    assert energy.to("N m", kind="energy") == 1
    with pytest.raises(ChemError, match="does not have units"):
        quantity("1 Hz", kind="torque")


def test_measured_value_keeps_registered_source_through_arithmetic() -> None:
    reference = source("unit-test-reference", "A unit test reference", year=2026)
    value = measured("1.00(1) m", reference.key)
    combined = value * 2
    assert combined.measured
    assert combined.sources == frozenset({reference})


def test_measurement_context_is_exact_and_survives_arithmetic() -> None:
    context = MeasurementContext(Fraction(293), Fraction(7), "sample A", "Escherichia coli")
    reading = measured(
        "1.00(1) m",
        "nist-codata-2022",
        temperature=quantity("293 K"),
        ph=7,
        sample="sample A",
        organism="Escherichia coli",
    )
    assert reading.contexts == frozenset({context})
    assert (reading * 2).contexts == reading.contexts
    assert sqrt(reading**2).contexts == reading.contexts
    assert (reading - reading).contexts == reading.contexts
    assert reading.as_kind(None).contexts == reading.contexts
    midpoint = middle(reading)
    assert isinstance(midpoint, Quantity)
    assert midpoint.contexts == reading.contexts
    assert str(context) == "temperature 293 K, pH 7, sample sample A, organism Escherichia coli"


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"temperature": quantity("293 m")}, "temperature must be an exact quantity in K"),
        (
            {"temperature": Quantity(Fraction(293), (0, 0, 0, 0, 1, 0, 0), Fraction(1))},
            "temperature must be an exact quantity in K",
        ),
        ({"ph": 7.0}, "pH must be an exact integer or fraction"),
        ({"ph": True}, "pH must be an exact integer or fraction"),
        ({"sample": "  "}, "sample label must be nonempty text"),
        ({"organism": "  "}, "organism must be nonempty text"),
    ],
)
def test_measurement_context_rejects_inexact_or_malformed_fields(
    kwargs: dict[str, Any], message: str
) -> None:
    with pytest.raises(ChemError, match=message):
        measured("1.00(1) m", "nist-codata-2022", **kwargs)


@pytest.mark.parametrize(
    "key", ["missing-reference", Source("missing-reference", "Missing reference")]
)
def test_an_unknown_source_key_is_refused(key: str | Source) -> None:
    with pytest.raises(ChemError, match="unknown source key"):
        measured("1.00(1) m", key)


def test_prefixes_do_not_clash_with_units() -> None:
    assert quantity("1 mmol").to("mol") == Fraction(1, 1000)
    assert quantity("1 min").to("s") == 60
    assert quantity("1 Pa") == quantity("1 N m^-2")
    assert quantity("1 Qm").to("m") == 10**30
    assert quantity("1 qm").to("m") == Fraction(1, 10**30)
    assert quantity("1 Å").to("m") == Fraction(1, 10**10)
    assert quantity("1 M") == quantity("1000 mol/m^3")


def test_dalton_conversion_propagates_its_measured_uncertainty() -> None:
    mass = quantity("1 Da")
    value = Fraction("1.66053906892e-27")
    error = 3 * Fraction("0.00000000052e-27")
    assert mass.least <= value - error <= value + error <= mass.most
    assert mass.measured
    assert {reference.key for reference in mass.sources} == {"nist-codata-2022"}
    assert (1 / quantity("1 kDa")).measured
    with pytest.raises(ChemError, match="uncertain conversion"):
        quantity("1 kg").to("Da")


def test_derived_units_fit_together() -> None:
    assert quantity("1 Wb") == quantity("1 V s") == quantity("1 T m^2")
    assert quantity("1 ohm") * quantity("1 F") == quantity("1 s")
    assert quantity("1 H") / quantity("1 ohm") == quantity("1 s")
    assert quantity("1 ly") == quantity("299792458 m/s") * quantity("1 yr")
    assert quantity("1 TeV") == quantity("1000 GeV")


def test_every_si_derived_unit_reads() -> None:
    units = {
        "rad": "",
        "sr": "",
        "Hz": "s^-1",
        "N": "kg m s^-2",
        "Pa": "kg m^-1 s^-2",
        "J": "kg m^2 s^-2",
        "W": "kg m^2 s^-3",
        "C": "A s",
        "V": "kg m^2 s^-3 A^-1",
        "F": "kg^-1 m^-2 s^4 A^2",
        "ohm": "kg m^2 s^-3 A^-2",
        "S": "kg^-1 m^-2 s^3 A^2",
        "Wb": "kg m^2 s^-2 A^-1",
        "T": "kg s^-2 A^-1",
        "H": "kg m^2 s^-2 A^-2",
        "lm": "cd",
        "lx": "cd m^-2",
        "Bq": "s^-1",
        "Gy": "m^2 s^-2",
        "Sv": "m^2 s^-2",
        "kat": "mol s^-1",
    }
    for unit, dimensions in units.items():
        assert quantity(f"1 {unit}") == quantity(f"1 {dimensions}")


def test_arithmetic_tracks_units() -> None:
    assert quantity("2 kg") * quantity("3 m") / quantity("1 s") ** 2 == quantity("6 N")
    assert (1 / quantity("2 s")).as_kind("frequency") == quantity("0.5 Hz")
    assert quantity("1 kJ") - quantity("1 J") == quantity("999 J")
    assert abs(-quantity("3 N")) == quantity("3 N")
    assert sum([quantity("1 m"), quantity("2 m")]) == quantity("3 m")


def test_adding_two_celsius_temperatures_is_refused() -> None:
    room, hot = celsius(20), celsius(30)
    with pytest.raises(ChemError, match="cannot add two temperature points"):
        room + hot
    assert isinstance(room, TemperaturePoint)
    assert room.kelvin.to("K") == Fraction("293.15")
    assert (hot - room).to("K") == 10
    assert (room + quantity("5 K")).kelvin.to("K") == Fraction("298.15")
    # Existing K quantities remain ordinary temperature differences.
    assert quantity("2 K") + quantity("3 K") == quantity("5 K")


def test_celsius_point_keeps_the_bound_and_source_of_its_coordinate() -> None:
    reference = source("unit-test-celsius-coordinate", "Celsius coordinate")
    point = celsius(measured("20.0(1)", reference))
    assert point.kelvin.measured
    assert point.kelvin.sources == frozenset({reference})
    assert point.kelvin.error >= Fraction("0.3")


def test_ph_from_concentration_uses_a_bounded_log() -> None:
    reading = ph(quantity("1e-7 M"))
    assert isinstance(reading, LogReading)
    assert reading.scale == "pH"
    assert reading.level.error > 0
    assert reading.level.least <= 7 <= reading.level.most


def test_decibels_from_power_ratio_use_a_bounded_log() -> None:
    reading = decibels(quantity("100"))
    assert reading.scale == "dB"
    assert reading.level.error > 0
    assert reading.level.least <= 20 <= reading.level.most


def test_affine_and_logarithmic_units_reject_wrong_inputs() -> None:
    with pytest.raises(ChemError, match="plain number of degrees"):
        celsius(quantity("20 K"))
    with pytest.raises(ChemError, match="concentration in mol/L"):
        ph(quantity("1 kg"))
    with pytest.raises(ChemError, match="dimensionless power ratio"):
        decibels(quantity("1 W"))
    with pytest.raises(ChemError, match="above zero"):
        ph(quantity("0 M"))


def test_a_ratio_of_like_quantities_is_a_plain_number() -> None:
    ratio = quantity("1 km") / quantity("1 m")
    assert ratio == 1000
    assert hash(ratio) == hash(1000)
    assert 1001 - ratio == 1
    assert 1 + ratio == 1001


def test_equal_quantities_hash_alike() -> None:
    assert len({quantity("1 L"), quantity("1000 mL")}) == 1


def test_ordering() -> None:
    small, large = quantity("1 J"), quantity("1 kJ")
    assert small < large
    assert small <= large
    assert large > small
    assert large >= small


@pytest.mark.parametrize("action", ["__add__", "__sub__", "__eq__", "__lt__", "__ge__"])
def test_mixing_kinds_is_an_error(action: str) -> None:
    with pytest.raises(ChemError, match="the units are m and s"):
        getattr(quantity("1 m"), action)(quantity("1 s"))


@pytest.mark.parametrize(
    "operation", [lambda q: q * 0.5, lambda q: q / 0.5, lambda q: 0.5 / q, lambda q: q**0.5]
)
def test_floats_cannot_enter_arithmetic(operation: Callable[[Quantity], object]) -> None:
    with pytest.raises(TypeError):
        operation(quantity("1 m"))


def test_rejects_impossible_operations() -> None:
    with pytest.raises(ChemError, match="not an exact number"):
        quantity("1 m") + 0.5
    with pytest.raises(ChemError, match="express in 's'"):
        quantity("1 m").to("s")
    with pytest.raises(ChemError, match="division by zero"):
        quantity("1 m") / quantity("0 s")


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("metre", "as a number with a unit"),
        ("1 parsec", "unknown unit 'parsec'"),
        ("1 kmin", "unknown unit 'kmin'"),
        ("1 J//K", "cannot read the unit"),
        ("1 m^x", "cannot read 'm\\^x'"),
        ("1 J/mol K", "one unit after each '/'"),
    ],
)
def test_rejects_malformed_quantities(text: str, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        quantity(text)


def test_printing() -> None:
    assert str(quantity("1.5 kJ/mol")) == "1500 kg m^2 s^-2 mol^-1"
    assert str(Quantity(Fraction(1, 2))) == "0.5"
