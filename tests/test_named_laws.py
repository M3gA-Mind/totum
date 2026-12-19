"""Programs for the laws that are named after people: cases that they do not try, and refusals."""

from collections.abc import Callable
from typing import Any

import pytest

from totum import ChemError, agrees, exact, exp, pi, quantity, use
from totum.certificates import check, check_spectral_certificate
from totum.library import LIBRARY, check_once
from totum.prover_motion import Shown
from totum.witness import Book

G = quantity("9.81 m/s^2")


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
    assert agrees(grown, one * 4 / 3)  # twice as fast before the step: 2 * 2 / (2 + 1)


def test_light_takes_longer_around_a_corner_and_in_glass() -> None:
    light, m = use("least_time"), quantity("1 m")
    start, corner, end = (0 * m, 0 * m), (3 * m, 0 * m), (3 * m, 4 * m)
    straight = light.light_time([start, end], [1])
    assert agrees(light.light_time([start, corner, end], [1, 1]) / straight, exact("7/5"))
    assert agrees(light.light_time([start, end], [exact("3/2")]) / straight, exact("3/2"))


def test_twice_the_wavelength_is_twice_the_photons_and_twice_the_current() -> None:
    metal, power = use("photocurrents"), quantity("1 mW")
    short, long = (metal.saturation_current(power, quantity(f"{n} nm"), 1) for n in (200, 400))
    assert agrees(long, 2 * short)


def test_levels_and_averages_of_an_ion_grow_with_its_charge() -> None:
    slopes = use("energy_slopes")
    assert slopes.hydrogen_level(1, 2, 3) == exact("-9/32")  # n = 4, so -z^2 / 32
    assert slopes.radial_average(1, 2, 3, -1) == exact("3/16")  # z / n^2


def test_sand_of_twice_the_grain_lets_four_times_the_water_through() -> None:
    sand = use("seeping_flow")
    porosity = exact("2/5")
    fine, coarse = (sand.carman_permeability(porosity, quantity(f"{d} mm")) for d in (1, 2))
    assert coarse == 4 * fine
    # 0.4^3 (1 mm)^2 / (180 * 0.6^2), worked out by hand
    assert fine == quantity("1 mm^2") * exact("0.064") / exact("64.8")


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


REFUSED: list[tuple[str, Callable[[Any], object], str]] = [
    ("charged_crowds", lambda p: p.langmuir_response("wave", 1, 1), "wave number must be"),
    ("charged_crowds", lambda p: p.langmuir_response(None, 1, 1), "wave number must be"),
    ("charged_crowds", lambda p: p.langmuir_response(True, 1, 1), "wave number must be"),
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
    ("seeping_flow", lambda p: p.bundle_permeability((), quantity("1 m^2")), "a bundle needs"),
    ("magnetic_circuits", lambda p: p.in_series(), "at least one reluctance"),
    ("magnetic_circuits", lambda p: p.pull(True, quantity("1 m^2")), "flux must be a quantity"),
    ("rough_surfaces", lambda p: p.ball_phase(4), "from 0 .full. to pi .new."),
    ("rough_surfaces", lambda p: p.albedo(0, 0, 0), "light must be able to leave"),
    ("uneven_flow", lambda p: p.poiseuille(True, quantity("1 m")), "speed on the axis must be"),
    ("crowd_correlations", lambda p: p.stiffening_spring(True), "a stiffness above zero"),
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
    assert len(replay.theorems) == 2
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
