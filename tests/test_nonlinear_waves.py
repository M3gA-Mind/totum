"""Check nonlinear traveling profiles and the two ideal interface instabilities."""

from totum import certificates, exact, quantity, use
from totum.checking.library import LIBRARY, check_once
from totum.prover.witness.book import Book


def test_traveling_profiles_satisfy_their_partial_differential_equations() -> None:
    result = check_once(LIBRARY / "motion" / "nonlinear_waves.totum.py")
    assert result.ok, result.problems
    required = {
        "kdv_soliton_solves_kdv",
        "burgers_shock_solves_viscous_burgers",
        "the_kink_solves_the_sine_gordon_equation_at_any_speed_below_one",
        "the_mass_and_the_momentum_of_the_flow_are_carried_by_fluxes",
    }
    book = Book()
    for theorem in result.theorems:
        if theorem.name in required:
            assert book.add(theorem)
    data = book.data()
    replay = certificates.check(data)
    assert not replay.problems, replay.problems
    assert {name for name, _ in replay.theorems} == required
    assert {statement["rule"] for statement in data["statements"]} == {"partials"}


def test_a_kink_faster_than_the_field_is_refused() -> None:
    """Nothing in the field runs at or above its own wave speed, so the kink law stops there."""
    waves = use("nonlinear_waves")
    kink = waves.sine_gordon_kink
    place, time = exact(0), exact(0)
    middle = waves.kink(place, time, exact("1/2"))
    assert kink.applies(middle, exact("1/2"), place, time)
    assert kink(middle, exact("1/2"), place, time)
    assert not kink.applies(middle, exact(1), place, time)
    assert not kink.applies(middle, exact(2), place, time)
    assert not kink.applies(middle, exact(-1), place, time)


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
    assert not gravity_driven.applies(
        speed * wave_number, density, 3 * density, gravity, wave_number
    )


def test_instability_laws_replay_from_interface_dispersion() -> None:
    result = check_once(LIBRARY / "motion" / "nonlinear_waves.totum.py")
    assert result.ok, result.problems
    laws = {law.name: law for law in result.laws}
    book = Book()
    for name in ("kelvin_helmholtz_growth", "rayleigh_taylor_growth"):
        assert laws[name].standing == "derived"
        book.add_law(laws[name])
    data = book.data()
    assert [law["name"] for law in data["laws"]] == [
        "interface_dispersion",
        "kelvin_helmholtz_growth",
        "rayleigh_taylor_growth",
    ]
    assert not certificates.check(data).problems


def test_traveling_profiles_keep_their_limits_far_from_the_front() -> None:
    waves = check_once(LIBRARY / "motion" / "nonlinear_waves.totum.py").public
    speed, centre, time = quantity("1 m/s"), quantity("0 m"), quantity("0 s")
    far = quantity("1e6 m")
    dispersion, width = quantity("1 m^3/s"), quantity("1 m^-1")
    viscosity = quantity("1 m^2/s")

    for place in (far, -far):
        assert waves.kdv_soliton(0 * speed, dispersion, width, centre, place, time)
    assert waves.burgers_shock(3 * speed, viscosity, 3 * speed, speed, centre, -far, time)
    assert waves.burgers_shock(speed, viscosity, 3 * speed, speed, centre, far, time)


def test_the_nls_soliton_certificate_replays_and_ripples_need_a_band() -> None:
    result = check_once(LIBRARY / "motion" / "nonlinear_waves.totum.py")
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        if theorem.name == "nls_soliton_solves_the_focusing_equation":
            assert book.add(theorem)
    data = book.data()
    replay = certificates.check(data)
    assert not replay.problems, replay.problems
    assert [name for name, _ in replay.theorems] == ["nls_soliton_solves_the_focusing_equation"]
    laws = {law.name: law for law in result.laws}
    growth = laws["modulational_instability"]
    assert not growth.applies(1, 1, 3)
    assert not growth.applies(1, -1, 1)
    soliton = laws["nls_soliton"]
    assert soliton(1, 1, 0, 0, 0, 0)
    for far in (1000, -1000):
        assert not soliton(1, 1, 0, 0, far, 0)
