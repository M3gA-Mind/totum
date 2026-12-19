"""Power fractions at a boundary of transparent dielectrics."""

import pytest

from totum import ChemError, exact, use

pytestmark = pytest.mark.library_program("fields/polarization")


def test_grazing_limits_keep_the_finite_power_ratios() -> None:
    optics = use("polarization")
    assert optics.reflected(1, 2, 0, exact("4/5")) == (1, 1)
    assert optics.reflected(2, 1, exact("4/5"), 0) == (1, 1)


def test_signed_fresnel_amplitudes_distinguish_the_two_polarizations() -> None:
    optics = use("polarization")
    sine, cosine = exact("4/5"), exact("3/5")
    across, within = optics.fresnel_amplitudes(1, exact("4/3"), cosine, sine)

    assert across == (exact("-7/25"), exact("18/25"))
    assert within == (0, 1)
    assert optics.reflected(1, exact("4/3"), cosine, sine) == (exact("49/625"), 0)


def test_brewster_tangent_is_certified_by_the_p_amplitude() -> None:
    optics = use("polarization")
    brewster = optics.brewster_tangent
    tangent = optics.glare_angle_tangent(1, exact("4/3"))

    assert brewster(1, exact("4/3"), tangent)
    assert not brewster(1, exact("4/3"), 1)
    assert not brewster.applies(1, 0, tangent)
    assert brewster.standing == "derived"
    assert brewster.declaration is not None and brewster.declaration.proof is not None


@pytest.mark.parametrize("value", [False, True])
def test_fresnel_numeric_arguments_refuse_truth_values(value: bool) -> None:
    optics = use("polarization")
    with pytest.raises(ChemError, match="`cosine_out` must be a number"):
        optics.fresnel_amplitudes(1, 2, 1, value)
    with pytest.raises(ChemError, match="`index_b` must be a number"):
        optics.glare_angle_tangent(1, value)
