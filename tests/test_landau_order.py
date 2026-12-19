from fractions import Fraction

from totum import use


def test_quartic_responses_are_derived_for_both_phases() -> None:
    landau = use("landau_order")

    assert landau.landau_curie_weiss.standing == "derived"
    assert landau.landau_curie_weiss(2, 3, 5, 4, Fraction(1, 2))
    assert not landau.landau_curie_weiss(2, 3, 5, 4, Fraction(1, 3))
    assert not landau.landau_curie_weiss.applies(2, 3, 4, 4, 1)

    assert landau.ordered_susceptibility.standing == "derived"
    assert landau.ordered_susceptibility(-3, 3, 1, Fraction(1, 6))
    assert not landau.ordered_susceptibility.applies(-3, 3, 0, Fraction(1, 6))

    assert landau.ordered_heat_capacity.standing == "derived"
    assert landau.disordered_heat_capacity.standing == "derived"
    assert landau.ordered_heat_capacity(2, 2, 3, 4, 3)
    assert landau.disordered_heat_capacity(2, 2, 5, 4, 0)
    assert not landau.ordered_heat_capacity.applies(2, 2, 4, 4, 4)
    assert not landau.disordered_heat_capacity.applies(2, 2, 4, 4, 0)


def test_sextic_coexistence_and_tricritical_order_are_derived() -> None:
    landau = use("landau_order")

    assert landau.sextic_coexistence_order.standing == "derived"
    assert landau.sextic_coexistence_coefficient.standing == "derived"
    assert landau.sextic_coexistence_order(1, -4, 3, -1)
    assert landau.sextic_coexistence_coefficient(1, -4, 3, 1)
    assert not landau.sextic_coexistence_order.applies(1, 4, 3, 1)

    assert landau.tricritical_order.standing == "derived"
    assert landau.tricritical_order(-3, 0, 3, 1)
    assert not landau.tricritical_order.applies(-3, -1, 3, 1)
