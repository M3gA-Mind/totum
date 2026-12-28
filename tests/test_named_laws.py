"""Programs for the laws that are named after people: cases that they do not try, and refusals."""

from collections.abc import Callable
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

from totum import (
    Al,
    ChemError,
    O,
    Quantity,
    agrees,
    certificates,
    exact,
    exp,
    log,
    matrix,
    molecule,
    pi,
    quantity,
    read_csv_table,
    read_smiles,
    source,
    sqrt,
    turn,
    use,
)
from totum.certificates import check, check_spectral_certificate
from totum.checking.library import LIBRARY, check_once
from totum.prover.motion import Shown
from totum.prover.witness.book import Book

G = quantity("9.81 m/s^2")


def test_markovnikov_picks_secondary_butyl_only_under_ionic_conditions() -> None:
    carbon = use("carbon_cations")
    butene = read_smiles("C=CCC")
    primary, secondary = read_smiles("[CH2+]CCC"), read_smiles("C[CH+]CC")
    assert set(carbon.cations(butene)) == {primary, secondary}
    assert carbon.markovnikov(butene, secondary)
    assert not carbon.markovnikov(butene, primary)
    assert not carbon.markovnikov.applies(butene, secondary, "peroxide")
    with pytest.raises(ChemError, match="ionic HX addition without peroxides"):
        carbon.markovnikov(butene, secondary, "peroxide")


def test_markovnikov_refuses_styrene_without_sourced_cation_energies() -> None:
    carbon = use("carbon_cations")
    styrene = read_smiles("C=Cc1ccccc1")
    cations = carbon.cations(styrene)
    terminal = read_smiles("[CH2+]Cc1ccccc1")
    assert terminal in cations
    assert not carbon.markovnikov.applies(styrene, terminal)
    with pytest.raises(ChemError, match="sourced gas-phase energy for every candidate cation"):
        carbon.markovnikov(styrene, terminal)


def test_a_heavier_wheel_slows_an_atwood_machine_and_equal_masses_stay_put() -> None:
    motion = use("guided_motion")
    light, heavy = quantity("1 kg"), quantity("3 kg")
    assert motion.atwood_acceleration(heavy, light, G) == G / 2
    slowed = motion.atwood_with_pulley(heavy, light, quantity("1 kg"), G)
    assert slowed == 2 * G / 5  # the wheel turns as one more kilogram would move
    assert motion.atwood_acceleration(light, light, G) == 0 * G


def test_a_wave_keeps_its_height_where_nothing_changes() -> None:
    waves, depth = use("shoaling_waves"), quantity("50 m")
    one = quantity("1 m")
    assert waves.step_height(one, depth, depth) == one
    grown = waves.step_height(one, 4 * depth, depth)
    assert grown == one * 4 / 3  # twice as fast before the step: 2 * 2 / (2 + 1)


@pytest.mark.parametrize(
    ("path", "name", "source_key"),
    [
        (
            "bulk/uneven_flow",
            "a_ball_in_a_real_pipe_lags_more_than_curvature_alone_predicts",
            "goldsmith-mason-1962",
        ),
        (
            "motion/shoaling_waves",
            "a_free_long_wave_on_a_beach_first_grows_then_loses_height",
            "van-dongeren-2007",
        ),
        (
            "chemistry/effusion",
            "helium_passes_through_a_nano_hole_about_three_times_as_fast_as_argon",
            "ierardi-2014",
        ),
    ],
)
def test_the_library_checks_the_published_measurement(
    path: str, name: str, source_key: str
) -> None:
    result = check_once(LIBRARY / f"{path}.totum.py")
    assert result.ok, result.problems
    checked = {theorem.name: theorem.evidence for theorem in result.theorems}
    assert name in checked
    assert source_key in {item.key for item in checked[name].sources}


def test_green_refuses_the_wave_on_the_measured_delft_slope() -> None:
    waves = use("shoaling_waves")
    deep, shallow = quantity("11.4 cm"), quantity("3.7 cm")
    case = (
        quantity("14.7 mm"),
        1 / quantity("0.1953 s^-1"),
        deep,
        shallow,
        quantity("1 m"),
        quantity("1 m"),
        35 * (deep - shallow),
    )
    with pytest.raises(ChemError, match="law 'green' does not cover this case"):
        waves.green(quantity("25.9 mm"), *case)


def test_free_ball_speed_refuses_the_sphere_in_the_narrowest_measured_pipe() -> None:
    flow = use("uneven_flow")
    with pytest.raises(ChemError, match="The ball is at most a fifth as wide as the pipe"):
        flow.free_ball_speed(
            quantity("1 cm/s"), quantity("0.053 cm"), quantity("0.100 cm"), quantity("0 cm")
        )


def test_light_takes_longer_around_a_corner_and_in_glass() -> None:
    light, m = use("least_time"), quantity("1 m")
    start, corner, end = (0 * m, 0 * m), (3 * m, 0 * m), (3 * m, 4 * m)
    straight = light.light_time([start, end], [1])
    assert agrees(light.light_time([start, corner, end], [1, 1]) / straight, exact("7/5"))
    assert agrees(light.light_time([start, end], [exact("3/2")]) / straight, exact("3/2"))


@pytest.mark.parametrize(
    ("program", "names"),
    [
        ("least_time", {"water_refraction_misses_the_readings_by_less_than_half_a_degree"}),
        (
            "rough_surfaces",
            {
                "lunar_sites_show_where_the_inverse_albedo_rule_breaks",
                "ivars_albedo_checks_the_line_outside_its_calibration_set",
            },
        ),
    ],
)
def test_optics_measurements_are_checked(program: str, names: set[str]) -> None:
    result = check_once(LIBRARY / "fields" / f"{program}.totum.py")
    assert result.ok, result.problems
    assert names <= {theorem.name for theorem in result.theorems}


def test_umov_refuses_the_albedo_gap_between_proclus_and_tranquillitatis() -> None:
    ground = use("rough_surfaces")
    with pytest.raises(
        ChemError, match=r"'umov' does not cover this case.*albedos are within a quarter"
    ):
        ground.umov(exact("0.037"), exact("0.180"), exact("0.136"), exact("0.064"))


def test_twice_the_wavelength_is_twice_the_photons_and_twice_the_current() -> None:
    metal, power = use("photocurrents"), quantity("1 mW")
    short, long = (metal.saturation_current(power, quantity(f"{n} nm"), 1) for n in (200, 400))
    assert agrees(long, 2 * short)


def test_levels_and_averages_of_an_ion_grow_with_its_charge() -> None:
    slopes = use("energy_slopes")
    assert slopes.hydrogen_level(1, 2, 3) == exact("-9/32")  # n = 4, so -z^2 / 32
    assert slopes.radial_average(1, 2, 3, -1) == exact("3/16")  # z / n^2


def test_a_swimmers_far_field_is_still_at_the_magic_angle_and_refuses_a_bad_viscosity() -> None:
    """At cos^2 theta = 1/3 the outward flow is zero; a puller draws water in ahead of it; the
    law refuses a wrong speed, and the flow a viscosity that is not above zero and a dipole that
    is only a force."""
    sand = use("seeping_flow")
    p, eta, r = quantity("2 pN um"), quantity("1 mPa s"), quantity("50 um")
    cell = quantity("5 um")
    still = sand.swimmer_flow(p, eta, r, use("calculus").arccosine(1 / sqrt(3)))
    assert agrees(still, quantity("0 m/s"))
    assert sand.swimmer_flow(-p, eta, r, exact(0)) < quantity("0 m/s")
    law = sand.swimmers_stir_as_force_dipoles
    ahead = sand.swimmer_flow(p, eta, r, exact(0))
    assert law(ahead, p, eta, r, exact(0), cell)
    assert not law(2 * ahead, p, eta, r, exact(0), cell)
    assert law.source and "arXiv:0812.2887" in law.source
    with pytest.raises(ChemError, match="the viscosity must be above zero"):
        sand.swimmer_flow(p, quantity("0 Pa s"), r, exact(0))
    with pytest.raises(ChemError, match="the dipole must be a force times a length"):
        sand.swimmer_flow(quantity("1 pN"), eta, r, exact(0))


def test_sand_of_twice_the_grain_lets_four_times_the_water_through() -> None:
    sand = use("seeping_flow")
    porosity = exact("2/5")
    fine, coarse = (sand.carman_permeability(porosity, quantity(f"{d} mm")) for d in (1, 2))
    assert coarse == 4 * fine
    # 0.4^3 (1 mm)^2 / (180 * 0.6^2), worked out by hand
    assert fine == quantity("1 mm^2") * exact("0.064") / exact("64.8")


def test_water_fingers_into_oil_and_oil_pushes_water_flat() -> None:
    sand = use("seeping_flow")
    push, gap, skin = quantity("0.1 mm/s"), quantity("1 mm"), quantity("33 mN/m")
    water, oil = quantity("1 mPa s"), quantity("100 mPa s")
    k = quantity("30 m^-1")
    growth = sand.finger_growth(push, water, oil, gap, skin, k)
    # 30 / 0.101 * (0.099 * 1e-4 - 1e-6 / 12 * 0.033 * 900), worked out by hand
    assert growth == quantity("1 s^-1") * exact("30") / exact("0.101") * exact("0.000007425")
    assert sand.saffman_taylor(growth, push, water, oil, gap, skin, k)
    assert sand.finger_growth(push, oil, water, gap, skin, k) < 0 * growth
    with pytest.raises(ChemError, match="the gap must be above zero"):
        sand.finger_growth(push, water, oil, 0 * gap, skin, k)


def test_a_lone_whirl_in_still_fluid_stays_where_it_is() -> None:
    flow = use("ideal_flow")
    here = (quantity("1 m"), quantity("2 m"))
    states = flow.follow_whirls([quantity("3 m^2/s")], [here], quantity("0.1 s"), 5)
    assert all(tuple(state) == here for state in states)


def test_twice_the_turns_give_four_times_the_inductance_and_a_flux_pulls_either_way() -> None:
    iron = use("magnetic_circuits")
    path = quantity("1e6 H^-1")
    assert iron.inductance(200, path) == 4 * iron.inductance(100, path)
    flux, area = quantity("1 mT m^2"), quantity("10 cm^2")
    assert agrees(iron.pull(flux, area), iron.pull(-flux, area))


def test_a_matte_ball_half_lit_looks_a_third_as_bright_as_a_full_one() -> None:
    ground = use("rough_surfaces")
    assert agrees(ground.ball_phase(0), 1)
    assert agrees(ground.ball_phase(pi / 2) * pi, 1)  # 1 / pi, and not a half
    assert ground.albedo(0, 0, 1) == 1  # grains that absorb nothing send all light back


def test_sersic_exponential_disc_total_and_fractional_profile() -> None:
    shapes = use("galaxy_shapes")
    radius, edge = quantity("2 m"), quantity("3 W m^-2")
    b = shapes.half_light_constant(1)
    total = shapes.total_light(1, edge, radius)
    assert agrees(total, 2 * pi * edge * exp(b) * (radius / b) ** 2)
    assert total.error < exact("1e-12")
    n = exact("13/7")
    assert shapes.light_inside(n, exact("2/3")) < exact("1/2")
    assert shapes.light_inside(n, exact("3/2")) > exact("1/2")
    assert agrees(shapes.total_light(n, edge, 2 * radius), 4 * shapes.total_light(n, edge, radius))


def test_schechter_counts_fall_off_past_l_star_and_need_a_slope_above_minus_two() -> None:
    """At L = L* the density is phi* / (e L*); at 3 L* it is 3^(-5/4) e^(-3) of phi* / L*; a slope
    of -2 and luminosities of two kinds are refused."""
    shapes = use("galaxy_shapes")
    star, phi = quantity("1e36 W"), quantity("1e-68 m^-3")
    at_star = shapes.schechter_density(star, star, phi)
    assert agrees(at_star, phi / (star * exp(1)))
    third = shapes.schechter_density(3 * star, star, phi)
    assert agrees(third, phi / star * exp(-exact("5/4") * log(3) - 3))
    assert shapes.schechter_luminosity_function(third, 3 * star, star, phi, exact("-5/4"))
    assert not shapes.schechter_luminosity_function(at_star, 3 * star, star, phi, exact("-5/4"))
    with pytest.raises(ChemError, match="the faint-end slope must be above -2"):
        shapes.light_per_volume(star, phi, -2)
    with pytest.raises(ChemError, match="luminosities must be quantities of one kind"):
        shapes.schechter_density(quantity("1 m"), star, phi)


@pytest.mark.parametrize("index", ["4", None, True, quantity("4 m"), 0, -1, 21])
def test_sersic_refuses_invalid_indices(index: object) -> None:
    shapes = use("galaxy_shapes")
    message = (
        "`n` must be a number, not True"
        if index is True
        else "index must be an exact dimensionless number from 1 to 20"
    )
    with pytest.raises(ChemError, match=message):
        shapes.half_light_constant(index)


def test_coincident_sheets_share_a_push_and_keep_momentum_through_wrap() -> None:
    crowds = use("charged_crowds")
    places = (exact("3/4"), exact("3/4"), 0)
    speeds = (1, 0, -1)
    assert crowds.sheet_pushes(places) == [exact("-1/12"), exact("-1/12"), exact("1/6")]
    # Pair potentials are proportional to (d - 1/2)², with separations 0, 1/4 and 1/4.
    assert crowds.sheet_energy(places, speeds) == 1 + exact("1/16")
    states = crowds.follow_sheets(places, speeds, 4, 6)
    assert states[0] == (places, speeds)
    assert states[2][0][0] < places[0]
    assert all(len(xs) == 3 and all(0 <= x < 1 for x in xs) and sum(vs) == 0 for xs, vs in states)


def test_volterra_prefix_for_a_constant_kernel_bounds_the_exponential() -> None:
    crowds = use("charged_crowds")
    # u(t) = 1 + integral_0^t u(s) ds has u(t) = exp(t) and |u(z)| <= exp(2) < 8
    # on the complex disk of radius 2.
    free, kernel = (1, *(0 for _ in range(12))), (1, *(0 for _ in range(11)))
    assert crowds.volterra_polynomial(free, kernel) == (1,) * 13
    samples = crowds.volterra_steps(free, kernel, 2, 8, exact("1/8"), 3)
    assert samples[0] == 1
    for i, sample in enumerate(samples[1:], 1):
        truth = exp(exact(i) / 8)
        assert sample.least <= truth.least <= truth.most <= sample.most
        assert sample.error < exact("1e-8")


def test_formula_counts_weight_exact_values_and_enclose_bounded_increments() -> None:
    heat = use("heat_of_compounds")
    alumina = molecule(Al * 2 + O * 3)
    unit = quantity("1 cm^3/mol")
    values = {"Al": 4 * unit / 3, "O": -unit / 2}
    assert heat.additive_property(alumina, values) == 7 * unit / 6

    values["Al"] = Quantity.bounded(exact("4/3") * unit.value, unit.dimension, unit.value / 100)
    bounded = heat.additive_property(alumina, values)
    assert bounded.least <= exact("7/6") * unit.value - exact("1/50") * unit.value
    assert bounded.most >= exact("7/6") * unit.value + exact("1/50") * unit.value

    with pytest.raises(ChemError, match="give a quantity for O"):
        heat.additive_property(alumina, {"Al": unit})
    with pytest.raises(ChemError, match="compatible units"):
        heat.additive_property(alumina, {"Al": unit, "O": quantity("1 K")})


def test_kopp_checks_every_element_cutoff_before_comparing_heat_capacities() -> None:
    heat = use("heat_of_compounds")
    alumina = molecule(Al * 2 + O * 3)
    debye = {"Al": quantity("400 K"), "O": quantity("60 K")}
    unit = quantity("1 J/mol/K")
    increments = {"Al": 23 * unit, "O": 17 * unit}
    assert heat.neumann_kopp(alumina, 100 * unit, increments, quantity("401 K"), debye)
    assert not heat.neumann_kopp(alumina, 90 * unit, increments, quantity("401 K"), debye)
    with pytest.raises(ChemError, match="above the Debye temperature of every elemental"):
        heat.neumann_kopp(alumina, 100 * unit, increments, quantity("400 K"), debye)
    assert not heat.neumann_kopp.applies(
        alumina, 100 * unit, increments, quantity("401 K"), {"Al": debye["Al"]}
    )


@pytest.mark.parametrize(
    "bad",
    [
        "100 J/mol/K",
        None,
        True,
        quantity("1 m"),
        0,
        -1,
        quantity("0 J/mol/K"),
        quantity("-1 J/mol/K"),
    ],
)
def test_kopp_refuses_heat_that_is_not_a_positive_heat_capacity(bad: object) -> None:
    heat = use("heat_of_compounds")
    alumina = molecule(Al * 2 + O * 3)
    unit = quantity("1 J/mol/K")
    increments = {"Al": 23 * unit, "O": 17 * unit}
    debye = {"Al": quantity("400 K"), "O": quantity("60 K")}
    message = (
        "`heat` must be a number, not True"
        if bad is True
        else "positive heat capacities in J/mol/K"
    )
    with pytest.raises(ChemError, match=message):
        heat.neumann_kopp(alumina, bad, increments, quantity("401 K"), debye)


def test_kopp_keeps_every_archived_compound_and_reports_both_mos2_residuals() -> None:
    report = use("heat_of_compounds").room_temperature_comparisons()
    assert set(report) == {
        "NaCl",
        "KCl",
        "CaF2",
        "MgO",
        "Al2O3",
        "NaF",
        "LiCl",
        "LiF",
        "MoS2",
        "KBr",
        "NaBr",
        "PbS",
        "CsCl",
        "CaO",
        "CuO",
        "MgF2",
        "SiO2",
        "FeS2",
        "Mg2Si",
    }
    status, historical, elemental = report["MoS2"]
    assert status == "at or below cutoff"
    assert historical.measured and elemental.measured
    assert exact("0.227") < historical.least <= historical.most < exact("0.228")
    elemental_centre = exact("69.329") / exact("63.555") - 1
    assert elemental.least <= elemental_centre <= elemental.most
    assert elemental.error < exact("0.0002")
    assert report["NaCl"][0] == "undetermined"
    assert report["PbS"][0] == "in range"


def test_drift_and_diffusion_share_face_transfers_on_an_uneven_grid() -> None:
    settling = use("settling")
    geometry = ([2, 3, 4], [1, 2], [1, 2], [0, exact("1/2")])
    amounts = [24, 0, 16]
    # Six particles cross the first face and one crosses the other in the opposite direction.
    assert settling.drift_diffusion(*geometry, 1, exact("1/2"), amounts, 1) == (18, 7, 15)
    final = settling.drift_diffusion(*geometry, 1, exact("1/2"), amounts, 19)
    assert all(value >= 0 for value in final)
    assert amounts == [24, 0, 16]
    assert sum(final) == sum(amounts)


def test_a_floater_has_positive_svedberg_mass_and_a_reversed_slope() -> None:
    settling = use("settling")
    mass = settling.svedberg_mass(
        quantity("-0.4 ps"),
        quantity("1e-10 m^2/s"),
        quantity("1.2 cm^3/g"),
        quantity("1 g/cm^3"),
        quantity("293.15 K"),
    )
    assert quantity("48 kg/mol") < mass < quantity("49 kg/mol")
    D, omega, inner, outer = (
        quantity("1e-10 m^2/s"),
        quantity("720 s^-1"),
        quantity("5 cm"),
        quantity("6 cm"),
    )
    forward = settling.slope_at_rest(quantity("0.4 ps"), D, omega, inner, outer)
    reverse = settling.slope_at_rest(quantity("-0.4 ps"), D, omega, inner, outer)
    assert reverse < 1 < forward
    assert agrees(forward * reverse, 1)


@pytest.mark.parametrize(
    ("rate", "message"),
    [
        ("fast", "diffusivity must be a quantity in m\\^2/s"),
        (None, "diffusivity must be a quantity in m\\^2/s"),
        (True, "`D` must be a number, not True"),
        (quantity("1 m/s"), "diffusivity must be a quantity in m\\^2/s"),
        (quantity("0 m^2/s"), "diffusivity must be above zero"),
        (quantity("-1 m^2/s"), "diffusivity must be above zero"),
    ],
)
def test_svedberg_mass_refuses_invalid_diffusivity(rate: object, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        use("settling").svedberg_mass(
            quantity("1 ps"), rate, quantity("0.7 cm^3/g"), quantity("1 g/cm^3"), quantity("300 K")
        )


@pytest.mark.parametrize(
    ("speed", "dt", "message"), [(3, 1, "refine the grid"), (0, 2, "shorten the time step")]
)
def test_counted_drift_refuses_invalid_jump_probabilities(
    speed: int, dt: int, message: str
) -> None:
    with pytest.raises(ChemError, match=message):
        use("settling").drift_diffusion([1, 1], [1], [1], [speed], 1, dt, [5, 0], 1)


def test_lamm_at_zero_spin_uses_the_radial_diffusion_term() -> None:
    settling = use("settling")
    radius, clock = quantity("2 m"), quantity("3 s")
    D, spin, s = quantity("2 m^2/s"), quantity("0 s^-1"), quantity("1 ps")
    metre = quantity("1 m")

    def radial_profile(r: Any, t: Any) -> Any:
        # The radial Laplacian of r^2 is four, giving time derivative 4 D.
        return (r**2 + 4 * D * t) / metre**2

    def flat_profile(r: Any, t: Any) -> Any:
        # This solves the Cartesian equation, whose Laplacian of r^2 is only two.
        return (r**2 + 2 * D * t) / metre**2

    assert settling.lamm_equation(radial_profile, s, D, spin, radius, clock)
    assert not settling.lamm_equation(flat_profile, s, D, spin, radius, clock)


def test_a_canonical_shear_mixes_both_creation_and_annihilation() -> None:
    paired = use("paired_excitations")
    mixing = matrix((1, 2), (0, 1))
    assert paired.bogoliubov_keeps_commutators(mixing)
    ((lower, raise_),) = paired.bosonic_modes(mixing)
    one, i = turn(0), turn(exact("1/4"))
    vacuum = {(0,): one}
    assert lower(vacuum) == {(1,): i}
    assert raise_(vacuum) == {(1,): one + i}
    with pytest.raises(ChemError, match="preserving the symplectic form"):
        paired.bosonic_modes(matrix((1, 2), (0, 2)))


def test_quadratic_spectrum_is_gapless_and_the_sound_speed_scales_with_density() -> None:
    paired = use("paired_excitations")
    density, mass, length = quantity("2e19 m^-3"), quantity("3e-26 kg"), quantity("2 nm")
    speed = paired.sound_speed(density, mass, length)
    assert paired.bogoliubov_sound(2 * speed, 4 * density, mass, length, exact("1/10"))
    assert paired.bogoliubov_spectrum(
        quantity("0 J"), quantity("0 kg m/s"), density, mass, length, 0
    )
    with pytest.raises(ChemError, match="at most a tenth of its atoms thermally depleted"):
        paired.bogoliubov_sound(speed, density, mass, length, exact("11/100"))


@pytest.mark.parametrize(
    "bad_density",
    ["density", None, True, quantity("1 s"), 0, -1, quantity("0 m^-3"), quantity("-1 m^-3")],
)
def test_sound_speed_refuses_inputs_that_are_not_positive_densities(bad_density: object) -> None:
    message = (
        "`density` must be a number, not True"
        if bad_density is True
        else r"the density must be a quantity in m\^-3 above zero"
    )
    with pytest.raises(ChemError, match=message):
        use("paired_excitations").sound_speed(bad_density, quantity("3e-26 kg"), quantity("2 nm"))


REFUSED: list[tuple[str, Callable[[Any], object], str]] = [
    ("effusion", lambda p: p.rate_ratio(0, 40), "both masses for effusion must be positive"),
    (
        "galaxy_shapes",
        lambda p: p.profile_magnitude(4, True, 1, 20),
        "`radius` must be a number, not True",
    ),
    ("galaxy_shapes", lambda p: p.light_inside(4, 0), "radius must be above zero"),
    ("galaxy_shapes", lambda p: p.light_inside(4, -1), "radius must be above zero"),
    ("galaxy_shapes", lambda p: p.sersic_law(4, 0, 1, 20, 20), "does not cover this case"),
    ("charged_crowds", lambda p: p.langmuir_response("wave", 1, 1), "wave number must be"),
    ("charged_crowds", lambda p: p.langmuir_response(None, 1, 1), "wave number must be"),
    (
        "charged_crowds",
        lambda p: p.langmuir_response(True, 1, 1),
        "`reach` must be a number, not True",
    ),
    ("charged_crowds", lambda p: p.langmuir_response(quantity("1 m"), 1, 1), "wave number must be"),
    ("charged_crowds", lambda p: p.langmuir_response(0, 1, 1), "wave number must be"),
    ("charged_crowds", lambda p: p.langmuir_response(-1, 1, 1), "wave number must be"),
    ("charged_crowds", lambda p: p.langmuir_response(1, 1, 1), "wave number must be at most 1/2"),
    (
        "charged_crowds",
        lambda p: p.volterra_steps([1], [], 1, 1, 1, 1),
        "inside the analytic radius",
    ),
    ("guided_motion", lambda p: p.atwood_acceleration(-1, 2, G), "first mass must be a quantity"),
    ("guided_motion", lambda p: p.wedge_accelerations(0, 3, 1, 0, 10), "mass must be above zero"),
    ("shoaling_waves", lambda p: p.step_height(quantity("1 m"), 4, 1), "must be a quantity in m"),
    (
        "ideal_flow",
        lambda p: p.sphere_pressure_force(quantity("1 s"), 1, 1),
        "radius must be a quantity in m",
    ),
    ("seeping_flow", lambda p: p.carman_permeability(1, quantity("1 mm")), "between 0 and 1"),
    ("glowing_molecules", lambda p: p.franck_condon(-1, 0), "Huang-Rhys factor must be"),
    ("glowing_molecules", lambda p: p.franck_condon(1, -1), "a whole number from 0"),
    (
        "glowing_molecules",
        lambda p: p.franck_condon(1, True),
        "`quanta` must be a number, not True",
    ),
    (
        "glowing_molecules",
        lambda p: p.huang_rhys(quantity("1 pm"), quantity("1 kg"), quantity("0 s^-1")),
        "must be above zero",
    ),
    ("seeping_flow", lambda p: p.bundle_permeability((), quantity("1 m^2")), "a bundle needs"),
    (
        "seeping_flow",
        lambda p: p.uniaxial_storage(quantity("1e-10 Pa^-1"), 2, quantity("10 MPa")),
        "Biot's coefficient is a plain number above 0 and at most 1",
    ),
    (
        "seeping_flow",
        lambda p: p.uniaxial_storage(quantity("-1e-10 Pa^-1"), 1, quantity("10 MPa")),
        "the storativity must not be below zero",
    ),
    (
        "seeping_flow",
        lambda p: p.consolidation_time(quantity("1e-8 m^2/s"), quantity("0 m")),
        "the drainage length must be above zero",
    ),
    ("magnetic_circuits", lambda p: p.in_series(), "at least one reluctance"),
    (
        "magnetic_circuits",
        lambda p: p.pull(True, quantity("1 m^2")),
        "`flux` must be a number, not True",
    ),
    ("rough_surfaces", lambda p: p.ball_phase(4), "from 0 .full. to pi .new."),
    ("rough_surfaces", lambda p: p.albedo(0, 0, 0), "light must be able to leave"),
    (
        "uneven_flow",
        lambda p: p.poiseuille(True, quantity("1 m")),
        "`centre_speed` must be a number, not True",
    ),
    (
        "crowd_correlations",
        lambda p: p.stiffening_spring(True),
        "`stiffness` must be a number, not True",
    ),
    ("crowd_correlations", lambda p: p.crowd({}, 4, "4"), "total of the places must be a whole"),
    ("least_time", lambda p: p.light_time([], [1]), "stops must be a non-empty list"),
    ("least_time", lambda p: p.into_glass(0), "index must be"),
    ("photocurrents", lambda p: p.saturation_current(1, 1, 1), "power must be a quantity in W"),
    ("energy_slopes", lambda p: p.hydrogen_level(-1, 0, 1), "need whole nodes"),
    ("energy_slopes", lambda p: p.radial_average(0, 0, 1, -3), "the integral blows up"),
]


@pytest.mark.parametrize(("program", "call", "message"), REFUSED)
def test_what_makes_no_sense_is_refused(
    program: str, call: Callable[[Any], object], message: str
) -> None:
    with pytest.raises(ChemError, match=message):
        call(use(program))


def test_density_theorem_covers_four_fermions_and_refuses_a_degenerate_chain() -> None:
    density = use("density_and_potential")
    assert density.hohenberg_kohn((1, 2, 3, 4, 5), 4)
    with pytest.raises(ChemError, match="positive hopping"):
        density.hohenberg_kohn((0, 0), 1)
    with pytest.raises(ChemError, match="fewer fermions than sites"):
        density.hohenberg_kohn((1, 2), 3)


def test_rayleigh_ritz_certifies_an_irrational_ground_energy_of_a_complex_matrix() -> None:
    matrices = use("matrices")
    assert matrices.ground_energy_polynomial(((1, 1), (1, 0))) == (1, -1, -1)
    assert matrices.ground_energy_polynomial(((1, 0), (0, 0)), ((0, 1), (-1, 0))) == (1, -1, -1)
    with pytest.raises(ChemError, match="skew-symmetric"):
        matrices.ground_energy_polynomial(((1, 0), (0, 0)), ((0, 1), (1, 0)))
    with pytest.raises(ChemError, match=r"real part .* symmetric"):
        matrices.ground_energy_polynomial(((0, 0), (1, 0)))
    with pytest.raises(ChemError, match="exact rational"):
        matrices.ground_energy_polynomial(((True,),))


def test_density_proof_replays_and_rejects_a_broken_occupation_witness() -> None:
    result = check_once(LIBRARY / "quantum/density_and_potential.totum.py")
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem), theorem.name
    replay = check(book.data())
    assert not replay.problems
    assert len(replay.theorems) == 3
    statement = result.theorems[0].shown[0]
    assert isinstance(statement, Shown)
    claim = statement.finite_spectrum
    assert claim is not None
    assert check_spectral_certificate(claim)
    assert not check_spectral_certificate({**claim, "parents": [-1] * 5})
    assert not check_spectral_certificate({**claim, "hopping": ["1", "0", "1", "3"]})


def test_rayleigh_ritz_rejects_an_excited_level_claimed_as_the_ground_energy() -> None:
    certificate = {
        "kind": "rayleigh_ritz",
        "real": [["1", "0"], ["0", "2"]],
        "imaginary": [],
        "polynomial": ["1", "-3", "2"],
    }
    assert check_spectral_certificate(certificate)
    # x = 2 is an eigenvalue, but the proposed (x - 2)^2 has dropped the lower one.
    assert not check_spectral_certificate({**certificate, "polynomial": ["1", "-4", "4"]})


def test_nondegenerate_ground_density_can_fail_to_fix_a_disconnected_potential() -> None:
    matrices = use("matrices")
    density = use("density_and_potential")
    # On two isolated sites these two potentials have the same unique ground
    # vector (1, 0) and density (1, 0), though their difference is not constant.
    assert matrices.ground_energy_polynomial(((0, 0), (0, 1))) == (1, -1, 0)
    assert matrices.ground_energy_polynomial(((0, 0), (0, 2))) == (1, -2, 0)
    assert not density.hohenberg_kohn.applies((0,), 1)


def test_displaced_ladders_can_have_missing_levels_and_unequal_scales() -> None:
    atoms = use("stripped_atoms")
    unit = quantity("1 cm^-1")
    before = {"a": unit, "b": 2 * unit, "missing": 3 * unit}
    after = {"a": 4 * unit, "b": 3 * unit, "extra": unit}
    missing, extra, reversed_pairs, unresolved, residuals = atoms.compare_ladders(before, after, 4)
    assert missing == {"missing"}
    assert extra == {"extra"}
    assert reversed_pairs == [("a", "b")]
    assert not unresolved
    assert residuals == {"a": 0, "b": exact("-5/8")}


@pytest.mark.parametrize("bad", ["3", None, True, quantity("3 m"), 0, -1])
def test_stripped_atoms_refuses_invalid_binding_wavenumbers(bad: object) -> None:
    atoms = use("stripped_atoms")
    message = "`observed` must be a number, not True" if bad is True else "does not cover"
    with pytest.raises(ChemError, match=message):
        atoms.hydrogen_like_outside_the_core(2, 3, 2, bad)
    with pytest.raises(ChemError, match="positive binding wavenumbers"):
        atoms.compare_ladders({"a": bad}, {"a": quantity("1 cm^-1")}, 2)


def test_bent_metals_checks_an_intermediate_hot_compression_case() -> None:
    metal = use("bent_metals")
    # Equation 13 at 650 K and 0.01/s gives about 47 MPa.
    rate, temperature = quantity("0.01 s^-1"), quantity("650 K")
    assert metal.zener_hollomon(quantity("47 MPa"), rate, temperature)
    assert not metal.zener_hollomon(quantity("110 MPa"), rate, temperature)


@pytest.mark.parametrize("strain", ["0.2", None, True, quantity("0.2 m"), 0, -1])
def test_bent_metals_refuses_outside_plastic_strain(strain: object) -> None:
    message = (
        "`strain` must be a number, not True"
        if strain is True
        else "law 'hollomon' does not cover this case"
    )
    with pytest.raises(ChemError, match=message):
        use("bent_metals").hollomon(quantity("750 MPa"), strain)


def test_bent_metals_compares_only_held_out_rows_as_independent_data(tmp_path: Path) -> None:
    metal = use("bent_metals")
    path = tmp_path / "stress.csv"
    path.write_text("x [1],stress [MPa]\n1,10.00(1)\n4,20.00(1)\n9,30.00(1)\n", encoding="utf-8")
    points = tuple(
        (row["x"], row["stress"])
        for row in read_csv_table(path, source("test-power-curve", "Synthetic power curve")).rows
    )
    curve = metal.fit_power_curve(points[:2])
    assert metal.within_relative_error(curve(9), points[2][1], exact("0.01"))
    with pytest.raises(ChemError, match="a fit cannot be tested on data it used"):
        metal.within_relative_error(curve(4), points[1][1], exact("0.01"))


def test_exchange_transfer_stops_where_the_orbitals_do() -> None:
    """Dexter's exponential holds while the two molecules nearly touch, and not beyond."""
    glow = use("glowing_molecules")
    law = glow.exchange_transfer_falls_off_exponentially
    radii, strength = quantity("400 pm"), quantity("1e9 s^-1")
    rate = glow.dexter_rate(strength, radii, radii)
    assert law.applies(rate, strength, radii, radii)
    assert law(rate, strength, radii, radii)
    # Past a nanometre nothing overlaps, and neither a separation nor a strength of zero means
    # anything; the dipole law is what holds out there.
    assert not law.applies(rate, strength, quantity("2 nm"), radii)
    assert not law.applies(rate, strength, quantity("0 nm"), radii)
    assert not law.applies(rate, 0 * strength, radii, radii)
    assert glow.forster_transfer.applies(exact("1/2"), quantity("5 nm"), quantity("5 nm"))


def test_ladder_absorption_from_an_interior_rung() -> None:
    glow = use("glowing_molecules")
    per_second = quantity("1 s^-1")
    rungs = glow.ladder(
        glow.state(3 * per_second, per_second, 0 * per_second),
        glow.state(2 * per_second, per_second, per_second),
        glow.state(0 * per_second, per_second, 0 * per_second, 2 * per_second, per_second),
    )
    arrivals = glow.arrivals(rungs, 1)
    assert arrivals[0, "photon"] == 0
    assert arrivals[1, "photon"] == exact("1/4")
    assert arrivals[1, "loss"] == exact("1/4")
    assert arrivals[2, "photon"] == exact("1/8")
    assert arrivals[2, "changed triplet"] == exact("1/4")
    assert arrivals[2, "same triplet"] == exact("1/8")
    assert sum(arrivals.values()) == 1
    assert glow.fluorescence_yield(rungs, 1) == exact("3/8")


@pytest.mark.parametrize("rate", ["1 s^-1", None, True, quantity("1 s")])
def test_ladder_refuses_rates_in_the_wrong_form(rate: object) -> None:
    glow = use("glowing_molecules")
    message = (
        "`down` must be a number, not True"
        if rate is True
        else "rate must be an exact quantity in s"
    )
    with pytest.raises(ChemError, match=message):
        glow.state(rate, quantity("1 s^-1"), quantity("0 s^-1"))


@pytest.mark.parametrize(
    ("rate", "message"),
    [
        (quantity("0 s^-1"), "a rung must have a positive total rate"),
        (quantity("-1 s^-1"), "a rate cannot be negative"),
    ],
)
def test_ladder_refuses_zero_total_and_negative_rates(rate: object, message: str) -> None:
    glow = use("glowing_molecules")
    with pytest.raises(ChemError, match=message):
        glow.state(quantity("0 s^-1"), rate, quantity("0 s^-1"))


def test_a_leaning_shock_in_monatomic_gas_has_an_exact_jump() -> None:
    shocks = use("leaning_shocks")
    ratio = exact("5/3")
    # Mach 3 at 45 degrees gives normal Mach squared 9/2 and normal speed ratio 5/12.
    turn, pressure, density, downstream = shocks.oblique_jump(ratio, 3, 1)
    assert (turn, pressure, density, downstream) == (
        exact("7/17"),
        exact("43/8"),
        exact("12/5"),
        exact("507/215"),
    )
    assert shocks.largest_turn(ratio, 3) > turn
    assert not shocks.detachment_criterion(ratio, 3, 1)
    assert shocks.mach_reflection(ratio, 3, 1)


@pytest.mark.parametrize("bad", ["1", None, True, quantity("1 m")])
def test_a_leaning_shock_refuses_non_numeric_or_unitful_slopes(bad: object) -> None:
    shocks = use("leaning_shocks")
    message = (
        "`slope` must be a number, not True"
        if bad is True
        else r"slope.*must be a plain number without a unit"
    )
    with pytest.raises(ChemError, match=message):
        shocks.oblique_jump(shocks.air, 3, bad)


@pytest.mark.parametrize("bad", [0, -1])
def test_a_leaning_shock_refuses_nonpositive_slopes(bad: int) -> None:
    shocks = use("leaning_shocks")
    with pytest.raises(ChemError, match="must lean steeper"):
        shocks.oblique_jump(shocks.air, 3, bad)


def test_oblique_shock_certificates_replay() -> None:
    result = check_once(LIBRARY / "bulk" / "leaning_shocks.totum.py")
    assert result.ok, result.problems
    names = {
        "the_oblique_jump_keeps_the_euler_fluxes",
        "the_turn_is_the_cross_product_over_the_dot_product",
        "the_maximum_lean_is_in_the_compression_range",
        "the_stationary_lean_gives_the_unique_largest_turn",
        "the_turn_rises_on_the_weak_branch_and_falls_on_the_strong_branch",
    }
    book = Book()
    for theorem in result.theorems:
        if theorem.name in names:
            assert book.add(theorem), theorem.name
    checked = certificates.check(book.data())
    assert not checked.problems
    assert {name for name, _ in checked.theorems} == names


def test_massless_phases_distinguish_unbounded_signed_helicity() -> None:
    from totum import turn

    limits = use("massless_limits")
    h, angle = exact("-7/2"), exact("1/11")
    assert limits.helicity_phase(h, exact("1/7")) == -1
    assert limits.opposite_momentum_phase(h, angle) == (
        limits.helicity_phase(h, -angle).conjugate * limits.helicity_phase(h, angle)
    )
    assert limits.relative_phase(h, -1, angle) == turn(-6 * angle)
    helicity = -(10**30)
    angle = limits.separating_turn(helicity, 2)
    assert angle * (2 * helicity - 2) == exact("1/2")
    assert limits.relative_phase(helicity, 2, angle) == -1


def test_weinberg_witten_bounds_apply_to_either_sign() -> None:
    limits = use("massless_limits")
    zero_mass, energy = quantity("0 kg"), 5
    charge = limits.charge_needs_helicity_up_to_half
    momentum = limits.momentum_needs_helicity_up_to_one
    assert charge(exact("-1/2"), zero_mass, energy, -3, True)
    assert charge(-3, zero_mass, energy, 0, True)
    assert not charge(-3, zero_mass, energy, -3, True)
    assert momentum(-1, zero_mass, energy, True)
    assert not momentum(exact("-3/2"), zero_mass, energy, True)
    with pytest.raises(ChemError, match="exactly massless positive-energy"):
        momentum(2, quantity("1 kg"), energy, True)
    with pytest.raises(ChemError, match="Lorentz-covariant conserved current"):
        charge(1, zero_mass, energy, -3, False)


@pytest.mark.parametrize("energy", ["5", None, True, quantity("5 s"), 0, -5])
def test_massless_laws_refuse_malformed_or_nonpositive_energy(energy: object) -> None:
    limits = use("massless_limits")
    message = (
        "`energy` must be a number, not True"
        if energy is True
        else "energy must be a positive exact number"
    )
    with pytest.raises(ChemError, match=message):
        limits.charge_needs_helicity_up_to_half(1, quantity("0 kg"), energy, 1, True)
    with pytest.raises(ChemError, match=message):
        limits.momentum_needs_helicity_up_to_one(2, quantity("0 kg"), energy, True)


def test_weinberg_witten_certifies_both_bounds_and_the_forward_path() -> None:
    checked_program = check_once(LIBRARY / "particles" / "massless_limits.totum.py")
    assert checked_program.ok, checked_program.problems
    names = {
        "weinberg_witten_current",
        "weinberg_witten_stress_tensor",
        "the_boost_and_spacelike_forward_path",
    }
    book = Book()
    for proof in checked_program.theorems:
        if proof.name in names:
            assert book.add(proof), proof.name
    replayed = certificates.check(book.data())
    assert not replayed.problems
    assert {name for name, _ in replayed.theorems} == names


def test_hovering_puddle_gap_grows_with_the_square_root_of_radius() -> None:
    drops = use("hovering_drops")
    liquid, plate = drops.boiling_water, quantity("573.15 K")
    steam = drops.steam_in_the_gap(plate, liquid)
    small, large = quantity("4 mm"), quantity("9 mm")
    gap = drops.film_gap(small, plate, liquid, steam)
    assert agrees(drops.film_gap(large, plate, liquid, steam), 3 * gap / 2)
    assert drops.leidenfrost_gap(3 * gap / 2, large, plate, liquid, steam)
    assert not drops.leidenfrost_gap(gap, large, plate, liquid, steam)
    time = drops.shrinking_time(large, small, plate, liquid, steam)
    assert quantity("200 s") < time < quantity("500 s")
    assert drops.leidenfrost_lifetime(time, large, small, plate, liquid, steam)


@pytest.mark.parametrize(
    "radius", ["5 mm", None, True, quantity("5 s"), 0, -1, quantity("0 mm"), quantity("-1 mm")]
)
def test_a_hovering_puddle_refuses_an_invalid_radius(radius: object) -> None:
    drops = use("hovering_drops")
    plate, liquid = quantity("473.15 K"), drops.boiling_water
    steam = drops.steam_in_the_gap(plate, liquid)
    message = "`radius` must be a number, not True" if radius is True else "positive radius in m"
    with pytest.raises(ChemError, match=message):
        drops.film_gap(radius, plate, liquid, steam)


def test_uniform_wall_injection_supports_the_mean_pressure_in_a_round_gap() -> None:
    flow = use("viscous_flow")
    fourth = flow.injected_gap_fourth_power(
        quantity("2 m"), quantity("1 Pa s"), quantity("3 m^2/s"), quantity("2 Pa")
    )
    assert fourth == quantity("9 m^4")


def test_fixed_energy_action_of_a_path_in_four_coordinates() -> None:
    paths = use("fixed_energy_paths")

    def kinetic(q: Any, w: Any) -> Any:
        return sum((i + 1) * v**2 for i, v in enumerate(w)) * exact("1/2")

    def potential(*q: Any) -> Any:
        return q[-1] ** 2

    def path(s: Any) -> Any:
        return (s, 0, 0, 1), (1, 0, 0, 0)

    assert agrees(paths.abbreviated_action(kinetic, potential, exact(3), path, 0, 1), 2)
    assert paths.maupertuis(kinetic, potential, exact(3), (0, 0, 0, 1), (2, 0, 0, 0))
    with pytest.raises(ChemError, match="E is strictly above V"):
        paths.abbreviated_action(kinetic, potential, exact(1), path, 0, 1)


@pytest.mark.parametrize("energy", [0, -1])
def test_jacobi_metric_refuses_energy_at_or_below_the_potential(energy: int) -> None:
    paths = use("fixed_energy_paths")
    args = (lambda q, w: w[0] ** 2 * exact("1/2"), lambda x: 0, energy, (0,), (1,))
    with pytest.raises(ChemError, match="E is strictly above V"):
        paths.jacobi_metric(*args)
    with pytest.raises(ChemError, match="E is strictly above V"):
        paths.jacobi_line_element_squared(*args)


def test_maupertuis_handles_a_position_dependent_mass_metric() -> None:
    paths = use("fixed_energy_paths")

    def kinetic(q: Any, w: Any) -> Any:
        return ((1 + q[0] ** 2) * w[0] ** 2 + (w[0] + w[1]) ** 2) * exact("1/2")

    def potential(x: Any, y: Any) -> Any:
        return x * y + y**3

    args = (kinetic, potential, exact(6), (1, 1), (1, -1))
    assert paths.maupertuis(kinetic, potential, exact(3), (1, 1), (1, -1))
    assert paths.jacobi_metric(*args)
    assert paths.path_without_time(*args, exact("3/2"))
    with pytest.raises(ChemError, match="T \\+ V equals E"):
        paths.maupertuis(*args)


def test_fixed_energy_certificates_replay() -> None:
    result = check_once(LIBRARY / "motion" / "fixed_energy_paths.totum.py")
    assert result.ok, result.problems
    names = {
        "jacobi_and_lagrange_have_the_same_equations_at_fixed_energy",
        "length_is_momentum_and_does_not_choose_a_clock",
        "the_reference_arcs_solve_newtons_force_equations",
    }
    book = Book()
    for theorem in result.theorems:
        if theorem.name in names:
            assert book.add(theorem), theorem.name
    checked = certificates.check(book.data())
    assert not checked.problems
    assert {name for name, _ in checked.theorems} == names


def test_fixed_energy_search_refuses_an_unchecked_orbit() -> None:
    paths = use("fixed_energy_paths")
    with pytest.raises(ChemError, match="stated dimensionless harmonic or Kepler arc"):
        paths.midpoint_by_action("pendulum")


@pytest.mark.library_program("quantum/self_polarizing_beams")
def test_spin_buildup_scales_with_energy_and_curvature() -> None:
    beam = use("self_polarizing_beams")
    energy, radius = quantity("6 GeV"), quantity("20 m")
    time = beam.build_up_time(energy, radius)
    assert agrees(beam.build_up_time(2 * energy, radius), time / 32)
    assert agrees(beam.build_up_time(energy, 2 * radius), 8 * time)
    assert beam.polarization_after(energy, radius, quantity("0 s")) == 0
    assert beam.sokolov_ternov(beam.polarization_limit, time, energy, radius)


@pytest.mark.library_program("quantum/self_polarizing_beams")
@pytest.mark.parametrize(
    ("radius", "message"),
    [
        ("20 m", "bending radius must be a quantity in m"),
        (None, "bending radius must be a quantity in m"),
        (True, "`radius` must be a number, not True"),
        (quantity("20 s"), "bending radius must be a quantity in m"),
        (quantity("0 m"), "bending radius must be above zero"),
        (quantity("-20 m"), "bending radius must be above zero"),
    ],
)
def test_spin_buildup_refuses_a_bad_bending_radius(radius: object, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        use("self_polarizing_beams").build_up_time(quantity("6 GeV"), radius)


@pytest.mark.library_program("quantum/self_polarizing_beams")
def test_spin_buildup_refuses_a_beam_outside_the_radiation_model() -> None:
    beam = use("self_polarizing_beams")
    with pytest.raises(ChemError, match="Lorentz factor must exceed 100"):
        beam.build_up_time(quantity("20 MeV"), quantity("1 m"))
    with pytest.raises(ChemError, match="critical photon energy must be below 1%"):
        beam.flip_rates(quantity("100 GeV"), quantity("1 m"))


def test_an_oblique_cell_uses_its_reciprocal_metric_for_faces() -> None:
    shapes = use("crystal_shapes")
    m = quantity("1 m")
    cell = (2 * m, 3 * m, 5 * m, 0, 0, exact("3/5"))
    assert shapes.axis_intercepts((2, -3, 0), 6) == (3, -2, None)
    assert shapes.plane_spacing(cell, (1, 0, 0)) == 8 * m / 5
    assert shapes.face_cosine(cell, (1, 0, 0), (0, 1, 0)) == exact("-3/5")
    angle = shapes.face_angle(cell, (1, 0, 0), (0, 1, 0))
    assert exact("1/3") < angle < exact("3/8")


@pytest.mark.parametrize(
    "edge", ["long", None, True, quantity("1 s"), quantity("0 m"), quantity("-1 m")]
)
def test_lattice_planes_refuse_invalid_edges(edge: object) -> None:
    shapes = use("crystal_shapes")
    m = quantity("1 m")
    with pytest.raises(ChemError, match="cell edges must be lengths above zero"):
        shapes.plane_spacing((edge, m, m, 0, 0, 0), (1, 0, 0))


def test_face_angles_are_exact_for_special_angles_in_a_cube() -> None:
    shapes = use("crystal_shapes")
    cell = (quantity("1 m"),) * 3 + (0, 0, 0)
    assert shapes.face_angle(cell, (1, 1, 0), (-1, 0, -1)) == exact("1/3")
    assert shapes.face_angle(cell, (1, 2, 3), (-2, -4, -6)) == exact("1/2")
    assert shapes.face_angle(cell, (1, 2, 3), (2, -1, 0)) == exact("1/4")


def test_vegard_refuses_the_size_limit_itself() -> None:
    shapes = use("crystal_shapes")
    form, a, b = "Fm-3m", quantity("10 Å"), quantity("11 Å")
    share = exact("1/2")
    assert shapes.vegard.applies(share, (form, a), (form, quantity("10.999 Å")), a)
    assert not shapes.vegard.applies(share, (form, a), (form, b), a)
    with pytest.raises(ChemError, match="end-member mismatch below 10%"):
        shapes.vegard(share, (form, a), (form, b), a)


def test_triclinic_planes_match_normals_from_cartesian_edges() -> None:
    shapes = use("crystal_shapes")
    m = quantity("1 m")
    # Cartesian edges (3, 0, 0), (3, 4, 0), (2, 3, 6).
    cell = (3 * m, 5 * m, 7 * m, exact("18/35"), exact("2/7"), exact("3/5"))
    assert shapes.plane_spacing(cell, (0, 0, 3)) == 2 * m
    # The b-axis reciprocal normal has components (0, 1/4, -1/8).
    assert agrees(shapes.face_cosine(cell, (0, 1, 0), (0, 0, 1)), -1 / sqrt(5))


def test_hauy_lattice_intercepts_have_a_replayable_universal_certificate() -> None:
    result = check_once(LIBRARY / "chemistry" / "crystal_shapes.totum.py")
    assert result.ok, result.problems
    name = "lattice_directions_give_universal_rational_intercepts"
    theorem = next(theorem for theorem in result.theorems if theorem.name == name)
    book = Book()
    assert book.add(theorem)
    checked = certificates.check(book.data())
    assert not checked.problems
    assert {claim for claim, _ in checked.theorems} == {name}


def test_fresnel_integrals_enclose_reference_values_and_are_odd() -> None:
    from totum import fresnel

    # NIST DLMF 7.2 defines the normalization. Reference values rounded to 15 decimal places.
    for x, expected in (
        (1, ("0.779893400376823", "0.438259147390355")),
        (7, ("0.545467092546970", "0.499704789453447")),
        (20, ("0.499987334972344", "0.484084535925954")),
    ):
        pair = fresnel(x)
        for value, negative, reference in zip(pair, fresnel(-x), expected, strict=True):
            assert abs(value - exact(reference)) < exact("1e-15")
            assert agrees(value, -negative)
    assert all(value == 0 for value in fresnel(0))


def test_near_field_patterns_away_from_the_library_examples() -> None:
    diffraction = use("near_diffraction")
    wavelength, distance = quantity("625 nm"), quantity("5 m")
    radius = quantity("2.5 mm")  # Fresnel number two.
    assert abs(diffraction.circular_intensity(radius, distance, wavelength)) < exact("1e-12")
    assert diffraction.arago_intensity(radius, distance, wavelength) == 1
    offset = quantity("1 mm")
    assert diffraction.edge_intensity(-offset, distance, wavelength) < exact("1/4")
    assert diffraction.edge_intensity(offset, distance, wavelength) > exact("1/4")


@pytest.mark.parametrize("bad", ["1 mm", None, True, quantity("1 s")])
def test_diffraction_refuses_non_lengths(bad: object) -> None:
    diffraction = use("near_diffraction")
    message = (
        "`radius` must be a number, not True"
        if bad is True
        else "radius must be a length quantity with a unit"
    )
    with pytest.raises(ChemError, match=message):
        diffraction.circular_intensity(bad, quantity("2 m"), quantity("500 nm"))


@pytest.mark.parametrize("bad", [quantity("0 m"), quantity("-1 mm")])
def test_diffraction_refuses_nonpositive_lengths(bad: object) -> None:
    diffraction = use("near_diffraction")
    with pytest.raises(ChemError, match="radius must be strictly positive"):
        diffraction.arago_intensity(bad, quantity("2 m"), quantity("500 nm"))


def test_a_tilted_boundary_cell_encloses_an_open_or_closed_patch() -> None:
    diffraction = use("near_diffraction")
    m, zero = quantity("1 m"), quantity("0 m")
    wavelength = quantity("500 nm")
    screen = (zero, zero, m)
    one = quantity("10 um")
    cell = ((zero, zero, zero), (one, zero, one / 2), (zero, one, zero))
    field = diffraction.wavelet_amplitude(wavelength, screen, [cell])
    boundary = diffraction.wavelet_amplitude(wavelength, screen, [], [cell])
    assert diffraction.wavelet_amplitude(wavelength, screen, []).probability == 0
    assert field.im.most < 0
    for edge, whole in ((boundary.re, field.re), (boundary.im, field.im)):
        assert edge.least < 0 < edge.most
        assert edge.least < whole.least <= whole.most < edge.most


def test_temperature_paths_cancel_shared_reference_errors_and_keep_other_legs() -> None:
    heat = use("heat_to_voltage")
    a, b, c = (quantity(f"{t} K") for t in (300, 325, 400))
    joule = quantity("1 J")
    table = heat.tabulated_reference([(a, 0 * joule), (c, 8 * joule)], joule / 10)
    assert heat.temperature_integral([(table, a, b), (table, b, c), (table, c, a)]) == 0 * joule

    other = heat.tabulated_reference([(a, 0 * joule), (c, 4 * joule)], 0 * joule)
    result = heat.temperature_integral([(table, a, b), (other, b, a)])
    assert agrees(result, joule, within=joule / 4)
    assert result.error > 0


@pytest.mark.parametrize("bad", ["300 K", None, True, quantity("300 s"), 0, -1])
def test_heat_to_voltage_refuses_bad_temperatures(bad: object) -> None:
    heat = use("heat_to_voltage")
    with pytest.raises(ChemError, match="temperature must be a positive exact quantity in K"):
        heat.temperature_integral([(heat.type_t_reference, quantity("300 K"), bad)])
    message = "`temperature` must be a number, not True" if bad is True else "does not cover"
    with pytest.raises(ChemError, match=message):
        heat.mott(quantity("-2 uV/K"), bad, quantity("3 eV"), 1)
    message = "`cold` must be a number, not True" if bad is True else "does not cover"
    with pytest.raises(ChemError, match=message):
        heat.ioffe_efficiency(exact(1), quantity("500 K"), bad, exact("0.08"))


def test_temperature_path_induction_certificate_replays() -> None:
    result = check_once(LIBRARY / "bulk" / "heat_to_voltage.totum.py")
    assert result.ok, result.problems
    book = Book()
    name = "every_prefix_has_only_its_two_endpoints"
    proof = next(theorem for theorem in result.theorems if theorem.name == name)
    assert book.add(proof)
    checked = certificates.check(book.data())
    assert not checked.problems
    assert {label for label, _ in checked.theorems} == {name}


def test_thermocouple_voltage_reverses_with_the_legs_and_checks_the_reference_range() -> None:
    heat = use("heat_to_voltage")
    cold, hot = quantity("300 K"), quantity("340 K")
    volt = quantity("1 V")
    first = heat.TemperatureReference(
        lambda t: volt * ((t - cold) / (hot - cold)) ** 2, cold, hot, 0 * volt
    )
    second = heat.tabulated_reference([(cold, volt), (hot, 3 * volt)], 0 * volt)
    assert heat.thermocouple_voltage(volt, first, second, cold, hot)
    assert heat.thermocouple_voltage(-volt, second, first, cold, hot)
    with pytest.raises(ChemError, match="temperature is outside the reference interval"):
        heat.temperature_integral([(first, cold, quantity("341 K"))])
    with pytest.raises(ChemError, match="temperature path legs must meet"):
        heat.temperature_integral([(first, cold, hot), (first, cold, hot)])


def test_ioffe_efficiency_at_a_rational_matched_load() -> None:
    heat = use("heat_to_voltage")
    # ZT = 3 gives matched load 2. At cold/hot = 1/2, efficiency is 1/5.
    hot, cold = quantity("600 K"), quantity("300 K")
    assert heat.ioffe_efficiency(3, hot, cold, exact("1/5"))
    assert not heat.ioffe_efficiency(3, hot, cold, exact("1/4"))


def test_tabulated_coefficient_integrates_the_linear_interpolant() -> None:
    heat = use("heat_to_voltage")
    a, b, c = (quantity(f"{t} K") for t in (300, 310, 330))
    unit = quantity("1 uV/K")
    ref = heat.tabulated_coefficient([(a, unit), (b, 3 * unit), (c, 7 * unit)], 0 * unit)
    # From 305 to 320 K, the areas are 5 K times 2.5 uV/K and 10 K times 4 uV/K.
    assert heat.temperature_integral([(ref, quantity("305 K"), quantity("320 K"))]) == quantity(
        "52.5 uV"
    )


def test_positive_generator_efficiency_at_tiny_figure_of_merit() -> None:
    heat = use("heat_to_voltage")
    result = heat.generator_efficiency(exact("1e-100"), quantity("600 K"), quantity("300 K"))
    assert result.least > 0


def _pole_box(
    re_low: str, re_high: str, im_low: str, im_high: str
) -> tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]:
    return (exact(re_low), exact(re_high)), (exact(im_low), exact(im_high))


@pytest.mark.library_program("quantum/resonance_poles")
def test_shell_poles_certify_two_s_wave_levels_separately() -> None:
    poles = use("resonance_poles")
    shells = [(1, -7), (2, 100)]
    first = poles.resonance_pole(
        shells, 0, _pole_box("1.08957362", "1.08957363", "-6.4e-10", "-6.3e-10")
    )
    second = poles.resonance_pole(
        shells, 0, _pole_box("5.04833274", "5.04833275", "-2.58e-8", "-2.57e-8")
    )
    assert exact("2.78e-9") < first.width < exact("2.79e-9")
    assert exact("5.20e-7") < second.width < exact("5.21e-7")
    assert first.k.re.error < exact("1e-19")
    assert second.k.im.error < exact("1e-19")

    with pytest.raises(ChemError, match="cannot certify exactly one simple pole"):
        poles.resonance_pole(shells, 0, _pole_box("0.5", "6", "-1e-4", "-1e-10"))


@pytest.mark.library_program("quantum/resonance_poles")
def test_shell_pole_and_area_for_a_d_wave() -> None:
    poles = use("resonance_poles")
    shells = ((1, -exact("20.19")),)
    box = _pole_box("0.020907061", "0.020907063", "-1.28e-8", "-1.27e-8")
    pole = poles.resonance_pole(shells, 2, box)
    assert exact("0.00043710523") < pole.center < exact("0.00043710524")
    assert exact("1.0649e-9") < pole.width < exact("1.0650e-9")
    assert poles.shell_breit_wigner(shells, 2, box, exact("0.020907062"))
    assert not poles.shell_breit_wigner.applies(shells, 2, box, exact("0.03"))

    center, width = poles.resonance_energy(shells, 2, box, quantity("1 nm"), quantity("1 kg"))
    assert center.dimension == width.dimension == quantity("1 J").dimension
    assert exact("2.43e-6") < width / center < exact("2.44e-6")


@pytest.mark.library_program("quantum/resonance_poles")
@pytest.mark.parametrize(
    ("shells", "orbital", "message"),
    [
        ("smooth", 0, "shells must be a nonempty"),
        (None, 0, "shells must be a nonempty"),
        ([(1, True)], 0, "shell potential must be an exact rational"),
        ([(1, "deep")], 0, "shell potential must be an exact rational"),
        ([(1, quantity("1 m"))], 0, "shell potential must be an exact rational"),
        ([(quantity("1 J"), 2)], 0, "shell radius must be an exact rational"),
        ([(0, 1)], 0, "radii must be positive and strictly increasing"),
        ([(-1, 1)], 0, "radii must be positive and strictly increasing"),
        ([(1, 1), (1, -1)], 0, "radii must be positive and strictly increasing"),
        ([(1, 1)], True, "`orbital` must be a number, not True"),
        ([(1, 1)], -1, "orbital must be a nonnegative integer"),
        ([(1, 0)], 0, "wave number box contains no pole"),
    ],
)
def test_shell_pole_refuses_an_invalid_model_or_empty_box(
    shells: object, orbital: object, message: str
) -> None:
    poles = use("resonance_poles")
    with pytest.raises(ChemError, match=message):
        poles.resonance_pole(shells, orbital, _pole_box("1", "1.001", "-0.1", "-0.099"))


@pytest.mark.library_program("quantum/resonance_poles")
def test_shell_pole_refuses_a_box_touching_the_real_axis_and_wrong_units() -> None:
    poles = use("resonance_poles")
    with pytest.raises(ChemError, match="entire wave number box"):
        poles.resonance_pole([(1, 0)], 0, _pole_box("1", "2", "-0.1", "0"))
    with pytest.raises(ChemError, match="box end must be an exact rational"):
        poles.resonance_pole([(1, 0)], 0, ((1, quantity("1 m")), (-1, 0)))
    with pytest.raises(ChemError, match="the length must be a quantity in m"):
        poles.resonance_energy([(1, 0)], 0, None, quantity("1 s"), quantity("1 kg"))
    with pytest.raises(ChemError, match="incident wave number must be positive"):
        poles.exact_shell_fraction([(1, 0)], 0, 0)


def test_a_triaxial_condensate_has_one_chemical_potential_and_three_radii() -> None:
    trapped = use("trapped_condensates")
    paired = use("paired_excitations")
    mass, length = quantity("1.44e-25 kg"), quantity("5 nm")
    frequencies = tuple(quantity(f"{rate} s^-1") for rate in (150, 220, 310))
    number = 240_000
    mu, radii, peak, energy = trapped.thomas_fermi_ground_state(number, mass, length, frequencies)
    assert radii[0] > radii[1] > radii[2]
    assert all(
        agrees(mass * (rate * radius) ** 2 / 2, mu)
        for rate, radius in zip(frequencies, radii, strict=True)
    )
    assert agrees(8 * pi * peak * radii[0] * radii[1] * radii[2] / 15, number)
    assert agrees(energy, 5 * number * mu / 7)
    local = trapped.centre_sound_speed(number, mass, length, frequencies)
    assert paired.bogoliubov_sound(local, peak, mass, length, 0)
    healing = trapped.centre_healing_length(number, mass, length, frequencies)
    assert agrees(8 * pi * peak * length * healing**2, 1)
    with pytest.raises(ChemError, match="both transverse frequencies"):
        paired.trapped_axial_sound_speed(number, mass, length, frequencies)


@pytest.mark.parametrize("bad", ["5 nm", None, quantity("1 s"), quantity("-5 nm")])
def test_thomas_fermi_refuses_nonpositive_or_nonlength_scattering(bad: object) -> None:
    with pytest.raises(ChemError, match=r"scattering length.*positive.*Attractive"):
        use("trapped_condensates").thomas_fermi_ground_state(
            240_000, quantity("1.44e-25 kg"), bad, (quantity("220 s^-1"),) * 3
        )


def test_thomas_fermi_refuses_a_truth_value_for_the_scattering_length() -> None:
    with pytest.raises(ChemError, match="`length` must be a number, not True"):
        use("trapped_condensates").thomas_fermi_ground_state(
            240_000, quantity("1.44e-25 kg"), True, (quantity("220 s^-1"),) * 3
        )


def test_thomas_fermi_refuses_zero_atoms_temperature_and_other_interactions() -> None:
    solve = use("trapped_condensates").thomas_fermi_ground_state
    trap = quantity("1.44e-25 kg"), quantity("5 nm"), (quantity("220 s^-1"),) * 3
    with pytest.raises(ChemError, match="positive whole number of atoms"):
        solve(0, *trap)
    with pytest.raises(ChemError, match="zero temperature"):
        solve(240_000, *trap, quantity("1 nK"))
    for model in ("dipolar", "Lee-Huang-Yang"):
        with pytest.raises(ChemError, match=r"Dipolar.*Lee-Huang-Yang"):
            solve(240_000, *trap, 0, model)


def test_thomas_fermi_certificates_replay() -> None:
    result = check_once(LIBRARY / "quantum" / "trapped_condensates.totum.py")
    assert result.ok, result.problems
    names = {
        "thomas_fermi_normalization_and_energy",
        "the_positive_fifth_root_solves_the_normalization",
    }
    book = Book()
    for theorem in result.theorems:
        if theorem.name in names:
            assert book.add(theorem)
    replayed = certificates.check(book.data())
    assert not replayed.problems
    assert {name for name, _ in replayed.theorems} == names


def test_thomas_fermi_rejects_weak_tightly_confined_and_dense_clouds() -> None:
    trapped = use("trapped_condensates")
    mass, length, rate = quantity("1.44e-25 kg"), quantity("5 nm"), quantity("220 s^-1")
    with pytest.raises(ChemError, match="use ladder_states in the ideal-gas limit"):
        trapped.thomas_fermi_ground_state(1, mass, length, (rate,) * 3)
    with pytest.raises(ChemError, match="three level spacings along every axis"):
        trapped.thomas_fermi_ground_state(240_000, mass, length, (rate, rate, 1000 * rate))
    with pytest.raises(ChemError, match="peak gas parameter"):
        trapped.thomas_fermi_ground_state(240_000, mass, 100 * length, (rate,) * 3)
