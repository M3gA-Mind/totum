from fractions import Fraction

import pytest

from totum import ChemError, Quantity, agrees, exact, measured, pi, quantity, source, sqrt, use


def test_stress_tensor_keeps_exact_symmetric_shear_and_hydrostatic_stress() -> None:
    elasticity = use("elasticity")
    tensors = use("tensors")
    shear = exact("1/3000")
    strain = tensors.Table((3, 3), (shear, shear, 0, shear, shear, 0, 0, 0, shear))
    stress = elasticity.stress_tensor(strain, quantity("90 GPa"), quantity("30 GPa"))
    assert stress.sizes == (3, 3)
    assert all(agrees(stress.entries[k], quantity("90 MPa")) for k in (0, 4, 8))
    assert all(agrees(stress.entries[k], quantity("20 MPa")) for k in (1, 3))
    assert all(agrees(stress.entries[k], quantity("0 Pa")) for k in (2, 5, 6, 7))


def test_stress_tensor_refuses_asymmetric_and_large_strain() -> None:
    elasticity = use("elasticity")
    tensors = use("tensors")
    bulk, shear = quantity("90 GPa"), quantity("30 GPa")
    with pytest.raises(ChemError, match="strain tensor must be symmetric"):
        elasticity.stress_tensor(
            tensors.Table((3, 3), (0, exact("1/3000"), 0, 0, 0, 0, 0, 0, 0)), bulk, shear
        )
    with pytest.raises(ChemError, match="strain components must be below a thousandth"):
        elasticity.stress_tensor(
            tensors.Table((3, 3), (exact("-1/1000"), 0, 0, 0, 0, 0, 0, 0, 0)), bulk, shear
        )


def test_isotropic_moduli_are_certified_and_apply_to_auxetic_solids() -> None:
    elasticity = use("elasticity")
    bulk, shear = quantity("1 GPa"), quantity("3 GPa")
    assert elasticity.youngs_modulus(quantity("4.5 GPa"), bulk, shear)
    assert elasticity.poisson_ratio(exact("-1/4"), bulk, shear)
    assert not elasticity.youngs_modulus(quantity("4 GPa"), bulk, shear)
    for derived in (
        elasticity.youngs_modulus,
        elasticity.poisson_ratio,
        elasticity.bulk_modulus,
        elasticity.shear_modulus,
    ):
        assert derived.standing == "derived"
    with pytest.raises(ChemError, match="bulk and shear moduli are positive"):
        elasticity.poisson_ratio(0, quantity("0 Pa"), shear)


def test_youngs_modulus_and_poisson_ratio_determine_bulk_and_shear_moduli() -> None:
    elasticity = use("elasticity")
    young, poisson = quantity("4.5 GPa"), exact("-1/4")
    for law, modulus in (
        (elasticity.bulk_modulus_from_young, quantity("1 GPa")),
        (elasticity.shear_modulus_from_young, quantity("3 GPa")),
    ):
        assert law.standing == "derived"
        assert law(modulus, young, poisson)
        assert not law(2 * modulus, young, poisson)
        assert not law.applies(modulus, young, exact("1/2"))
        assert not law.applies(modulus, young, -1)


def test_legacy_hooke_accepts_bounded_stress_and_keeps_the_strict_strain_limit() -> None:
    solids = use("solids")
    stress, stiffness = (
        measured("-100(1) MPa", source("test-elasticity-stress", "Illustrative stress")),
        quantity("200 GPa"),
    )
    assert solids.hooke(stress, stiffness, exact("-0.0005"))
    assert not solids.hooke.applies(stress, stiffness, exact("-0.001"))
    assert use("elasticity").hooke.standing == "derived"


def test_legacy_hooke_accepts_stress_and_stiffness_in_the_same_implicit_unit() -> None:
    hooke = use("solids").hooke
    assert hooke(1, 2000, exact("1/2000"))
    assert hooke(quantity("1"), quantity("2000"), exact("1/2000"))
    assert not hooke(2, 2000, exact("1/2000"))
    assert not hooke.applies(2, 2000, exact("1/1000"))


def test_beam_bending_and_round_rod_torsion_reject_large_strain() -> None:
    elasticity = use("elasticity")
    assert elasticity.beam_bending.standing == "derived"
    stiffness = quantity("6 GPa")
    curvature = quantity("0.01 m^-1")
    moment = quantity("6 N m")
    assert elasticity.beam_bending(
        moment, stiffness, quantity("1e-7 m^4"), curvature, quantity("0.05 m")
    )
    assert not elasticity.beam_bending.applies(
        moment, stiffness, quantity("1e-7 m^4"), curvature, quantity("0.1 m")
    )
    torque = quantity("0.3 N m", kind="torque") * pi
    assert elasticity.round_rod_torsion(torque, stiffness, quantity("0.01 m"), curvature)
    assert not elasticity.round_rod_torsion.applies(torque, stiffness, quantity("0.2 m"), curvature)


def test_p_wave_is_faster_than_s_wave_in_the_same_solid() -> None:
    elasticity = use("elasticity")
    bulk, shear, density = quantity("11 GPa"), quantity("3 GPa"), quantity("3000 kg/m^3")
    assert elasticity.s_wave_speed.standing == "derived"
    assert elasticity.p_wave_speed.standing == "derived"
    assert elasticity.s_wave_speed(quantity("1000 m/s"), shear, density)
    assert elasticity.p_wave_speed(quantity("1000 m/s") * sqrt(5), bulk, shear, density)
    assert not elasticity.p_wave_speed(quantity("1000 m/s"), bulk, shear, density)
    assert not elasticity.p_wave_speed.applies(quantity("1000 m/s"), bulk, shear, -density)


def test_rayleigh_uses_the_sub_shear_root_of_the_elastic_cubic() -> None:
    elasticity = use("elasticity")
    s_speed = quantity("1000 m/s")
    p_speed = 16 * s_speed / sqrt(133)
    assert elasticity.rayleigh_wave_speed(sqrt(3) * s_speed / 2, p_speed, s_speed)
    assert not elasticity.rayleigh_wave_speed(quantity("900 m/s"), p_speed, s_speed)
    with pytest.raises(ChemError, match="Rayleigh speed is positive and sub-shear"):
        elasticity.rayleigh_wave_speed(s_speed, p_speed, s_speed)


def test_buckling_uses_effective_length_and_griffith_needs_energy_for_two_faces() -> None:
    elasticity = use("elasticity")
    young, area_moment = quantity("10 GPa"), quantity("1e-8 m^4")
    assert elasticity.euler_buckling(
        25 * pi**2 * quantity("1 N"), young, area_moment, quantity("2 m")
    )
    assert not elasticity.euler_buckling(
        100 * pi**2 * quantity("1 N"), young, area_moment, quantity("2 m")
    )
    half_crack = quantity("1 mm")
    surface_energy = quantity("1 J/m^2")
    assert not elasticity.griffith_fracture(quantity("2 MPa"), young, half_crack, surface_energy)
    assert elasticity.griffith_fracture(quantity("3 MPa"), young, half_crack, surface_energy)


def test_a_beams_tone_needs_positive_quantities_and_a_slender_beam() -> None:
    elasticity = use("elasticity")
    young, density = quantity("200 GPa"), quantity("7850 kg/m^3")
    second, area = quantity("2e-12 m^4"), quantity("2.5e-5 m^2")
    with pytest.raises(ChemError, match="the length must be a quantity in m above zero"):
        elasticity.beam_frequency(young, second, density, area, quantity("0 m"), 1)
    with pytest.raises(ChemError, match="the density must be a quantity in kg/m"):
        elasticity.beam_frequency(young, second, quantity("1 kg"), area, quantity("1 m"), 1)
    with pytest.raises(ChemError, match="the root must be above zero"):
        elasticity.beam_frequency(young, second, density, area, quantity("1 m"), 0)
    # Doubling the length lowers every tone four times.
    root = elasticity.cantilever_roots[0]
    short = elasticity.beam_frequency(young, second, density, area, quantity("1 m"), root)
    long = elasticity.beam_frequency(young, second, density, area, quantity("2 m"), root)
    assert agrees(short, 4 * long)
    assert not elasticity.beam_vibration.applies(
        short, young, second, density, area, quantity("1 mm"), root
    )


def test_a_hanging_chain_needs_weight_a_span_and_a_pull() -> None:
    elasticity = use("elasticity")
    weight, span, pull = quantity("10 N/m"), quantity("50 m"), quantity("500 N")
    with pytest.raises(ChemError, match="the span must be a quantity in m above zero"):
        elasticity.catenary_parameter(weight, quantity("0 m"), pull)
    with pytest.raises(ChemError, match="the horizontal tension must be a quantity in N"):
        elasticity.catenary_parameter(weight, span, quantity("500 kg"))
    beta = elasticity.catenary_parameter(weight, span, pull)
    assert beta == exact("1/2")
    # The chain is always longer than the span, and hangs lowest in the middle.
    assert elasticity.catenary_length(span, beta) > span
    middle = elasticity.catenary_height(span, beta, span / 2)
    assert middle < elasticity.catenary_height(span, beta, span / 4) < quantity("0 m")
    assert not elasticity.catenary.applies(span, span, weight, quantity("0 N"))
    # A weight whose bounds reach down to zero is refused; one held clear of zero is not.
    wide = Quantity(Fraction(1), weight.dimension, Fraction(1), measured=True)
    narrow = Quantity(Fraction(10), weight.dimension, Fraction(1), measured=True)
    assert not elasticity.catenary.applies(span, span, wide, pull)
    with pytest.raises(ChemError, match="the weight per length must be a quantity in N/m"):
        elasticity.catenary_parameter(wide, span, pull)
    assert elasticity.catenary_parameter(narrow, span, pull) > 0
