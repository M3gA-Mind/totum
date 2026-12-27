from itertools import pairwise

from totum import exact, quantity, use


def test_knight_current_grows_with_the_drop_up_to_its_ceiling() -> None:
    iono = use("ionosphere")
    n, t = quantity("1 cm^-3"), quantity("1 keV")
    j0 = iono.thermal_current(n, t)
    currents = [iono.knight_current(n, t, quantity(f"{v} kV"), 20) for v in (0, 1, 5, 20)]
    assert all(a < b for a, b in pairwise(currents))
    assert all(c <= 20 * j0 for c in currents)
    assert iono.knight_current(n, t, quantity("5 kV"), 50) > currents[2]


def test_knight_relation_refuses_what_is_not_its_case() -> None:
    law = use("ionosphere").knight_relation
    n, t, drop = quantity("1 cm^-3"), quantity("1 keV"), quantity("1 kV")
    j = quantity("1 uA/m^2")
    assert law.applies(j, n, t, drop, exact("1.5"))
    assert not law.applies(j, 0 * n, t, drop, 10)
    assert not law.applies(j, n, 0 * t, drop, 10)
    assert not law.applies(j, n, t, drop, exact("0.5"))
