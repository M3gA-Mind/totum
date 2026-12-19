"""Check nonlinear traveling profiles and the two ideal interface instabilities."""

from totum import certificates, quantity
from totum.library import LIBRARY, check_once
from totum.witness import Book


def test_traveling_profiles_satisfy_their_partial_differential_equations() -> None:
    result = check_once(LIBRARY / "motion" / "nonlinear_waves.totum.py")
    assert result.ok, result.problems
    required = {"kdv_soliton_solves_kdv", "burgers_shock_solves_viscous_burgers"}
    book = Book()
    for theorem in result.theorems:
        if theorem.name in required:
            assert book.add(theorem)
    data = book.data()
    replay = certificates.check(data)
    assert not replay.problems, replay.problems
    assert {name for name, _ in replay.theorems} == required
    assert {statement["rule"] for statement in data["statements"]} == {"partials"}


def test_interface_growth_and_absence_of_growth() -> None:
    result = check_once(LIBRARY / "motion" / "nonlinear_waves.totum.py")
    assert result.ok, result.problems
    laws = {law.name: law for law in result.laws}
    density = quantity("1 kg/m^3")
    speed = quantity("1 m/s")
    wave_number = quantity("1 m^-1")
    gravity = quantity("2 m/s^2")
    shear = laws["kelvin_helmholtz_growth"]
    gravity_driven = laws["rayleigh_taylor_growth"]
    assert shear(speed * wave_number, density, density, -speed, speed, wave_number)
    assert not shear.applies(speed * wave_number, density, density, speed, speed, wave_number)
    assert gravity_driven(speed * wave_number, 3 * density, density, gravity, wave_number)
    assert not gravity_driven.applies(speed * wave_number, density, 3 * density, gravity, wave_number)
