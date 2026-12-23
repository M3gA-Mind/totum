import pytest

from totum import ChemError, exact, quantity, use


def test_oseen_uses_diameter_reynolds_number_and_refuses_its_limit() -> None:
    flow = use("viscous_flow")

    assert flow.oseen_drag_coefficient(exact("1/4")) == exact("201/2")
    assert flow.oseen_sphere_drag(exact("201/2"), exact("1/4"))
    assert not flow.oseen_sphere_drag(96, exact("1/4"))
    for reynolds in (0, exact("2/5")):
        with pytest.raises(ChemError, match=r"below 0\.4"):
            flow.oseen_drag_coefficient(reynolds)


def test_flow_numbers_use_the_named_competing_scales() -> None:
    flow = use("viscous_flow")
    speed, length = quantity("6 m/s"), quantity("4 m")
    gravity, density = quantity("9 m/s^2"), quantity("2 kg/m^3")
    tension = quantity("12 N/m")

    assert flow.froude(speed, gravity, length) == 1
    sound = use("compressible_flow").ideal_gas_sound_speed(exact("7/5"), quantity("45 m^2/s^2") / 7)
    assert flow.mach(speed, sound) == 2
    assert flow.strouhal(quantity("3 Hz"), length, speed) == 2
    assert flow.weber(density, speed, length, tension) == 24
    assert flow.bond(density, gravity, length, tension) == 24
    assert flow.knudsen(quantity("1 mm"), length) == exact("1/4000")


def test_four_fifths_checks_a_signed_third_moment_inside_the_limit() -> None:
    flow = use("turbulent_flow")
    separation, dissipation = quantity("2 m"), quantity("5 m^2/s^3")
    moment = quantity("-8 m^3/s^3")
    assert flow.kolmogorov_four_fifths(moment, dissipation, separation, True, True, True)
    assert not flow.kolmogorov_four_fifths(-moment, dissipation, separation, True, True, True)
    with pytest.raises(ChemError, match="inertial limit"):
        flow.kolmogorov_four_fifths(moment, dissipation, separation, True, True, False)


def test_a_reciprocal_stroke_goes_nowhere_at_any_pace() -> None:
    flow = use("viscous_flow")
    primitives = (lambda theta: 2 * theta - theta**2,)
    for pace in ("1 ms", "3 s", "2 h"):
        stroke = tuple(((exact(x),), quantity(pace)) for x in ("0", "3/4", "1/4", "1", "0"))
        assert flow.scallop_theorem(primitives, stroke)
    assert flow.stroke_displacement(primitives, stroke[:3]) == exact("7/16")


def test_a_stroke_refuses_bad_steps() -> None:
    flow = use("viscous_flow")
    one = (lambda theta: theta,)
    with pytest.raises(ChemError, match="at least two shapes"):
        flow.stroke_displacement(one, (((exact(0),), quantity("1 s")),))
    with pytest.raises(ChemError, match="must take some time"):
        flow.stroke_displacement(one, (((0,), quantity("1 s")), ((1,), quantity("0 s"))))
    with pytest.raises(ChemError, match="needs a time"):
        flow.stroke_displacement(one, (((0,), quantity("1 s")), ((1,), quantity("1 m"))))
    two = (lambda a, b: a * b, lambda a, b: 0)
    with pytest.raises(ChemError, match="one angle at a time"):
        flow.stroke_displacement(two, (((0, 0), quantity("1 s")), ((1, 1), quantity("1 s"))))
