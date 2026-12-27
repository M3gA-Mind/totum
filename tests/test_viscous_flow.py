from fractions import Fraction

import pytest

from totum import ChemError, Quantity, exact, quantity, sqrt, use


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


@pytest.mark.library_program("bulk/turbulent_flow")
def test_critical_balance_refuses_a_cascade_the_field_cannot_order() -> None:
    flow = use("turbulent_flow")
    alfven, across = quantity("50 km/s"), quantity("1e-9 m^-1")
    turnover = quantity("4 km/s")
    along = across * turnover / alfven

    assert flow.critical_balance(along, across, alfven, turnover, True)
    assert not flow.critical_balance(2 * along, across, alfven, turnover, True)
    with pytest.raises(ChemError, match="at most"):
        flow.critical_balance(along, across, alfven, 2 * alfven, True)
    with pytest.raises(ChemError, match="inertial limit"):
        flow.critical_balance(along, across, alfven, turnover, False)


@pytest.mark.library_program("bulk/turbulent_flow")
def test_the_magnetised_increment_grows_as_the_fourth_root_of_the_separation() -> None:
    flow = use("turbulent_flow")
    alfven, separation = quantity("50 km/s"), quantity("1e9 m")
    increment = quantity("5 km/s")
    dissipation = increment**4 / (alfven * separation)

    assert flow.iroshnikov_kraichnan_increment(
        increment, dissipation, alfven, separation, True, True
    )
    # Sixteen times the separation gives twice the increment, and nothing else does.
    assert flow.iroshnikov_kraichnan_increment(
        2 * increment, dissipation, alfven, 16 * separation, True, True
    )
    assert not flow.iroshnikov_kraichnan_increment(
        2 * increment, dissipation, alfven, 8 * separation, True, True
    )
    with pytest.raises(ChemError, match="taken to stay isotropic"):
        flow.iroshnikov_kraichnan_increment(increment, dissipation, alfven, separation, False, True)


@pytest.mark.library_program("bulk/turbulent_flow")
def test_the_spectral_index_follows_from_how_fast_the_increment_grows() -> None:
    flow = use("turbulent_flow")

    assert flow.spectral_index(exact("1/3")) == exact("-5/3")
    assert flow.spectral_index(exact("1/4")) == exact("-3/2")
    assert flow.parallel_index(exact("-5/3"), exact("2/3")) == -2
    # An isotropic cascade is its own parallel spectrum.
    assert flow.parallel_index(exact("-5/3"), 1) == exact("-5/3")


def test_fahraeus_lindqvist_thins_blood_in_narrow_tubes() -> None:
    flow = use("viscous_flow")
    half = exact("0.45")
    wide = flow.relative_blood_viscosity(quantity("1 mm"), half)
    narrow = flow.relative_blood_viscosity(quantity("20 um"), half)
    assert narrow < wide
    assert flow.relative_blood_viscosity(quantity("20 um"), exact("0.2")) < narrow
    assert flow.fahraeus_lindqvist(narrow, quantity("20 um"), half)
    assert not flow.fahraeus_lindqvist(wide, quantity("20 um"), half)


def test_fahraeus_lindqvist_refuses_tubes_and_hematocrits_outside_the_data() -> None:
    law = use("viscous_flow").fahraeus_lindqvist
    assert law.applies(exact(2), quantity("3.3 um"), exact("0.9"))
    assert not law.applies(exact(2), quantity("3.2 um"), exact("0.45"))
    assert not law.applies(exact(2), quantity("40 um"), exact("-0.1"))
    with pytest.raises(ChemError, match="does not cover this case"):
        law(exact(2), quantity("2 mm"), exact("0.45"))


def test_the_mixing_length_needs_a_length_and_a_shear_in_their_units() -> None:
    flow = use("turbulent_flow")
    with pytest.raises(ChemError, match="the mixing length must be a quantity in m above zero"):
        flow.eddy_viscosity(quantity("0 m"), quantity("1 s^-1"))
    with pytest.raises(ChemError, match="the shear dU/dz must be a quantity in 1/s"):
        flow.eddy_viscosity(quantity("1 cm"), quantity("1 m/s"))
    with pytest.raises(ChemError, match="the height must be a quantity in m above zero"):
        flow.wall_mixing_length(quantity("-1 m"))
    # A measured height whose bounds reach below the wall is refused too.
    with pytest.raises(ChemError, match="the height must be a quantity in m above zero"):
        metre = quantity("1 m").dimension
        flow.wall_mixing_length(Quantity(Fraction(1), metre, Fraction(2), measured=True))
    # The eddy viscosity does not care which way the flow is sheared.
    length = quantity("2 cm")
    assert flow.eddy_viscosity(length, quantity("-3 s^-1")) == flow.eddy_viscosity(
        length, quantity("3 s^-1")
    )
    assert not flow.mixing_length.applies(
        quantity("1 m/s"), quantity("1000 kg/m^3"), length, quantity("3 s^-1")
    )


def test_colebrook_solves_its_own_equation_and_refuses_laminar_pipes() -> None:
    flow = use("viscous_flow")
    reynolds, rough = exact(50_000), exact("0.002")
    found = flow.colebrook_friction(reynolds, rough)
    assert abs(flow.colebrook_side(found, reynolds, rough) * sqrt(found) - 1) < exact("1e-8")
    assert flow.colebrook(found, reynolds, rough)
    assert flow.colebrook_friction(reynolds, exact("0.01")) > found
    # The bound holds the root: Colebrook's two sides cross between its ends.
    low, high = found.value - found.error, found.value + found.error
    assert flow.colebrook_side(low, reynolds, rough) < 1 / sqrt(low)
    assert flow.colebrook_side(high, reynolds, rough) > 1 / sqrt(high)
    with pytest.raises(ChemError, match="above 4000"):
        flow.colebrook_friction(exact(2000), exact(0))
    with pytest.raises(ChemError, match="no unit"):
        flow.colebrook_friction(quantity("1e5 m"), exact(0))
