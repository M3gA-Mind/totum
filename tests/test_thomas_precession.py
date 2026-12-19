"""The rotation left by successive Lorentz boosts."""

import pytest

from totum import ChemError, exact, quantity, use


@pytest.mark.parametrize("sign", [1, -1, 0])
def test_perpendicular_boosts_leave_the_certified_thomas_rotation(sign: int) -> None:
    spacetime = use("spacetime")
    relativity = use("relativity")
    c = use("constants").speed_of_light
    beta_x, beta_y = exact("3/5"), sign * exact("5/13")
    gamma_x = spacetime.gamma(beta_x * c)
    gamma_y = spacetime.gamma(beta_y * c)
    now, zero, metre = quantity("0 s"), quantity("0 m"), quantity("1 m")
    # Transform the two spatial basis vectors, first along x and then along y.
    time_x, xx = spacetime.seen_from((now, metre), beta_x * c)
    _, yx = spacetime.seen_from((time_x, zero), beta_y * c)
    time_y, xy = spacetime.seen_from((now, zero), beta_x * c)
    _, yy = spacetime.seen_from((time_y, metre), beta_y * c)
    assert xy == zero
    trace, skew = (xx + yy) / metre, (yx - xy) / metre
    # With both speeds positive the numerator is 5/16 and the trace is 7/3.
    tangent = sign * exact("15/112")
    assert skew == tangent * trace
    law = relativity.thomas_precession
    assert law.standing == "derived"
    assert law.declaration is not None and law.declaration.proof is not None
    case = beta_x, gamma_x, beta_y, gamma_y, xx / metre, yy / metre, skew
    assert law(*case)
    assert not law(*case[:-1], skew + 1)
    assert not law.applies(beta_x, 1, *case[2:])
    assert not law.applies(*case[:4], 0, 0, skew)
    with pytest.raises(ChemError, match="Both boosts are subluminal"):
        law(1, *case[1:])
