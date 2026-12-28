"""The Kardar-Parisi-Zhang exponents of a growing front."""

from fractions import Fraction

from totum import use


def test_the_line_exponents_and_the_galilean_relation() -> None:
    rd = use("reaction_diffusion")
    alpha, beta, z = rd.KPZ_LINE
    assert (alpha, beta, z) == (Fraction(1, 2), Fraction(1, 3), Fraction(3, 2))
    assert rd.kpz_line_exponents(alpha, beta, z)
    assert rd.kpz_galilean_relation(alpha, z)
    assert not rd.kpz_line_exponents(alpha, Fraction(1, 4), z)


def test_any_roughness_fixes_the_dynamic_exponent() -> None:
    rd = use("reaction_diffusion")
    for alpha in (Fraction(1, 2), Fraction(2, 5), Fraction(3, 10)):
        assert rd.kpz_galilean_relation(alpha, 2 - alpha)
        assert not rd.kpz_galilean_relation(alpha, 2)


def test_exponents_of_zero_are_outside_the_laws() -> None:
    rd = use("reaction_diffusion")
    assert not rd.kpz_galilean_relation.applies(Fraction(1, 2), 0)
    assert not rd.kpz_line_exponents.applies(0, Fraction(1, 3), Fraction(3, 2))
