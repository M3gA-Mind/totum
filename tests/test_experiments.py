"""What the raw sums in the experiments must get right beyond the cases that the programs show."""

from pathlib import Path

import pytest

from totum import exact, quantity
from totum.checking.checker import check_file

EXPERIMENTS = Path(__file__).resolve().parents[1] / "examples" / "experiments"


@pytest.mark.parametrize("late", (60, 750, 1500, 3000))
def test_photons_far_apart_do_not_seem_to_meet_again(late: int) -> None:
    """With a fixed number of colors, all their phases were whole turns at 1500 fs."""
    result = check_file(EXPERIMENTS / "two_photons_at_a_mirror.totum.py")
    assert result.problems == []
    delay = late * quantity("1 fs")
    by_color = result.names["color_by_color"](delay)
    assert abs(by_color - result.names["chance_apart"](delay)) < exact("1e-6")


def _compton() -> dict[str, object]:
    result = check_file(EXPERIMENTS / "compton_scattering.totum.py")
    assert result.problems == []
    return result.names


def test_gamma_rays_go_forwards_slightly_less_than_seven_in_ten() -> None:
    """Klein and Nishina give 0.69876 at 0.022 nm, so "more than 0.7" was never true."""
    names = _compton()
    forward_share = names["forward_share"]
    angstrom = names["angstrom"]
    share = forward_share(exact("0.022") * angstrom)  # type: ignore[operator]
    assert exact("0.6987") < share < exact("0.6988")
    soft = forward_share(exact("0.708") * angstrom)  # type: ignore[operator]
    assert exact("0.5182") < soft < exact("0.5183")


@pytest.mark.parametrize("seed", (1, 2, 3, 4))
def test_shot_light_goes_forwards_as_klein_and_nishina_say_for_any_seed(seed: int) -> None:
    """A claim about the share that held only for seed 1923 would fail for some of these."""
    names = _compton()
    angstrom = names["angstrom"]
    dice = names["simulation"].Dice(seed)  # type: ignore[attr-defined]
    shots = names["shoot"](exact("0.022") * angstrom, 3000, dice)  # type: ignore[operator]
    share = names["forward_share"](exact("0.022") * angstrom)  # type: ignore[operator]
    seen = exact(sum(1 for level, _ in shots if level > 0)) / 3000
    # The standard error at 3000 shots is 0.0084, so 4 of them is 0.034.
    assert abs(seen - share) < exact("0.034")


def test_a_wrong_recoil_angle_breaks_the_conservation_check(tmp_path: Path) -> None:
    """The electron's side is worked out apart from `hit`, so a wrong angle shows up."""
    source = (EXPERIMENTS / "compton_scattering.totum.py").read_text()
    wrong = source.replace(
        "tangent = sqrt(exact(3)) / (1 + energy / rest)",
        'tangent = sqrt(exact(3)) / (1 + exact("0.99") * energy / rest)',
    )
    assert wrong != source
    path = tmp_path / "wrong_recoil.totum.py"
    path.write_text(wrong)
    problems = check_file(path).problems
    assert any("each_hit_keeps_energy_and_momentum" in str(p) for p in problems)


def test_millikans_slope_is_held_to_h_over_e_and_a_wrong_one_is_refused(tmp_path: Path) -> None:
    """The measured slope tests h / e, so a slope 3% off, beyond its bound, fails."""
    source = (EXPERIMENTS / "photoelectric_effect.totum.py").read_text()
    assert check_file(EXPERIMENTS / "photoelectric_effect.totum.py").problems == []
    wrong = source.replace('"4.124(7)e-15 V s"', '"4.248(7)e-15 V s"')
    assert wrong != source
    path = tmp_path / "wrong_slope.totum.py"
    path.write_text(wrong)
    problems = check_file(path).problems
    assert any("millikans_measured_slope" in str(p) for p in problems)
