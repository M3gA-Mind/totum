"""Programs for the laws that are named after people: cases that they do not try, and refusals."""

from collections.abc import Callable
from typing import Any

import pytest

from totum import ChemError, agrees, exact, exp, pi, quantity, use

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
        (True, "diffusivity must be a quantity in m\\^2/s"),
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
