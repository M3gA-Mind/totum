from fractions import Fraction

import pytest

from totum import ChemError, certificates, quantity
from totum.checking.library import LIBRARY, check_once
from totum.prover.witness.book import Book


def test_bernoulli_and_stagnation_temperature_replay_from_euler() -> None:
    book = Book()
    for program, names in (
        ("compressible_flow", {"bernoulli_head", "gas_bernoulli", "stagnation_temperature_ratio"}),
        ("fluids", {"bernoulli_specific_volume"}),
    ):
        result = check_once(LIBRARY / "bulk" / f"{program}.totum.py")
        assert result.ok, result.problems
        laws = {item.name: item for item in result.laws}
        for name in names:
            assert laws[name].standing == "derived"
            book.add_law(laws[name])
    assert not certificates.check(book.data()).problems


def test_nozzle_area_distinguishes_sonic_and_supersonic_sections() -> None:
    result = check_once(LIBRARY / "bulk" / "compressible_flow.totum.py")
    assert result.ok, result.problems
    laws = {item.name: item for item in result.laws}
    area = laws["area_mach"]
    gamma = Fraction(7, 5)
    assert area(gamma, 1, 1)
    assert area(gamma, 2, Fraction(27, 16))
    assert not area(gamma, 2, 1)
    with pytest.raises(ChemError, match="Mach number is positive"):
        area(gamma, 0, 1)


def test_incompressible_bernoulli_compares_pressure_speed_and_height() -> None:
    result = check_once(LIBRARY / "bulk" / "fluids.totum.py")
    assert result.ok, result.problems
    bernoulli = next(law for law in result.laws if law.name == "bernoulli_specific_volume")
    volume = quantity("1 m^3/kg")
    datum = quantity("0 m")
    inlet = (quantity("2 Pa"), quantity("0 m/s"), datum)
    outlet = (quantity("0 Pa"), quantity("2 m/s"), datum)
    assert bernoulli(volume, *inlet, *outlet)
    assert not bernoulli(volume, *inlet, *inlet[:1], *outlet[1:])
    with pytest.raises(ChemError, match="specific volume is positive"):
        bernoulli(0 * volume, *inlet, *outlet)


def test_bernoulli_still_accepts_density_and_two_stations() -> None:
    result = check_once(LIBRARY / "bulk" / "fluids.totum.py")
    assert result.ok, result.problems
    density = quantity("1 kg/m^3")
    datum = quantity("0 m")
    inlet = (quantity("2 Pa"), quantity("0 m/s"), datum)
    outlet = (quantity("0 Pa"), quantity("2 m/s"), datum)
    assert result.public.bernoulli(density, inlet, outlet)
    assert not result.public.bernoulli(density, inlet, (inlet[0], *outlet[1:]))


def test_local_euler_check_requires_rate_units_and_sees_a_flux_imbalance() -> None:
    result = check_once(LIBRARY / "bulk" / "compressible_flow.totum.py")
    assert result.ok, result.problems
    euler = next(law for law in result.laws if law.name == "euler_equations")
    density = quantity("1 kg/m^3")
    mass_rate = quantity("1 kg/m^3/s")
    momentum_rate = quantity("1 Pa/m")
    energy_rate = quantity("1 Pa/s")
    mass, momentum, energy = ((rate, -rate) for rate in (mass_rate, momentum_rate, energy_rate))
    assert euler(density, mass, momentum, energy)
    assert not euler(density, mass, momentum, (energy_rate, energy_rate))
    with pytest.raises(ChemError, match="must use units of the conserved density per time"):
        euler(density, momentum, momentum, energy)
