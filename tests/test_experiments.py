"""What the raw sums in the experiments must get right beyond the cases that the programs show."""

from pathlib import Path

import pytest

from totum import exact, quantity
from totum.checker import check_file

EXPERIMENTS = Path(__file__).resolve().parents[1] / "examples" / "experiments"


@pytest.mark.parametrize("late", (60, 750, 1500, 3000))
def test_photons_far_apart_do_not_seem_to_meet_again(late: int) -> None:
    """With a fixed number of colors, all their phases were whole turns at 1500 fs."""
    result = check_file(EXPERIMENTS / "two_photons_at_a_mirror.totum.py")
    assert result.problems == []
    delay = late * quantity("1 fs")
    by_color = result.names["color_by_color"](delay)
    assert abs(by_color - result.names["chance_apart"](delay)) < exact("1e-6")
