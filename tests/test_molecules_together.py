"""What the crystal, complex, spectrum, and weak-pull programs refuse, and what was wrong."""

import math
from fractions import Fraction

import pytest

from totum import ChemError, exact, quantity, use


def _refused(match: str, ask: object) -> None:
    with pytest.raises(ChemError, match=match):
        ask()  # type: ignore[operator]


def _in_the_xz_plane(degrees: float) -> tuple[Fraction, int, Fraction]:
    """The unit vector that is this many degrees from the z axis, with a millionth of rounding."""
    angle = math.radians(degrees)
    return (
        Fraction(math.sin(angle)).limit_denominator(10**6),
        0,
        Fraction(math.cos(angle)).limit_denominator(10**6),
    )


# The angle from the z axis where u1.u2 - 3 u1z u2z is zero for two parallel dipoles: tan^2 = 2.
_MAGIC = math.degrees(math.atan(math.sqrt(2)))


@pytest.mark.parametrize("off", [0, 3])
def test_two_dipoles_where_the_leading_term_vanishes_are_outside_the_range(off: float) -> None:
    """At tan^2 = 2 the gap was 0.9993 and 3 degrees off it was 1.15%, over the 0.5% claimed."""
    w = use("weak_attractions")
    q, d, r = quantity("1.6e-19 C"), quantity("0.1 nm"), quantity("2.0001 nm")
    u = _in_the_xz_plane(_MAGIC + off)
    assert w.dipole_dipole.gap(q, d, u, u, r).value > exact("0.005")
    assert not w.dipole_dipole.applies(q, d, u, u, r)


@pytest.mark.parametrize("degrees", [0, 20, 40, 90, 150])
def test_dipoles_that_keep_a_leading_term_stay_inside_the_range_and_inside_within(
    degrees: float,
) -> None:
    w = use("weak_attractions")
    q, d, r = quantity("1.6e-19 C"), quantity("0.1 nm"), quantity("2.0001 nm")
    u = _in_the_xz_plane(degrees)
    assert w.dipole_dipole.applies(q, d, u, u, r)
    assert w.dipole_dipole.gap(q, d, u, u, r).value < exact("0.005")


def test_the_d_electrons_of_second_and_third_row_ions_come_from_their_own_shells() -> None:
    """Rh(3+) gave 9 and Pd(2+) 10, for the 3d shell they do not have."""
    m = use("metal_complexes")
    from totum import Mo, Pd, Rh, W

    assert m.d_count(Rh, 3) == 6
    assert m.d_count(Pd, 2) == 8
    assert m.d_count(Mo, 6) == 0
    assert m.d_count(W, 6) == 0


def test_molybdenum_and_tungsten_carbonyls_have_eighteen_electrons() -> None:
    from totum import Mo, W

    m = use("metal_complexes")
    assert m.count_electrons(Mo, ("CO",) * 6) == 18
    assert m.count_electrons(W, ("CO",) * 6) == 18
    assert m.eighteen_electrons(Mo, ("CO",) * 6, 0, 0)
    assert m.eighteen_electrons(W, ("CO",) * 6, 0, 0)


def test_an_element_without_a_d_shell_or_an_ion_that_cannot_exist_is_refused() -> None:
    from totum import Fe, O, Zn

    m = use("metal_complexes")
    _refused("d block", lambda: m.d_count(O, 2))
    _refused("d block", lambda: m.count_electrons(O, ("CO",)))
    _refused("charge", lambda: m.d_count(Zn, 4))
    _refused("charge", lambda: m.d_count(Fe, 9))
    _refused("charge", lambda: m.d_count(Fe, -3))
    assert not m.eighteen_electrons.applies(O, ("CO",) * 6, 0, 0)
    assert not m.eighteen_electrons.applies(Fe, (), 0, 0)
    _refused("ligand", lambda: m.count_electrons(Fe, ()))


def test_a_gap_within_ten_percent_of_the_pairing_energy_is_no_test_of_the_spin() -> None:
    """The docstring said so, but 1.05 P was still taken by the law."""
    m = use("metal_complexes")
    pairing = quantity("20000 cm^-1")
    assert not m.spin_follows_the_gap.applies("octahedral", 6, pairing * exact("1.05"), pairing, 0)
    assert not m.spin_follows_the_gap.applies("octahedral", 6, pairing * exact("0.95"), pairing, 4)
    assert m.spin_follows_the_gap.applies("octahedral", 6, pairing * exact("1.2"), pairing, 0)
    assert m.spin_follows_the_gap.applies("octahedral", 6, pairing * exact("0.8"), pairing, 4)


def test_a_distance_in_the_wrong_unit_is_refused_by_the_crystal_formulas() -> None:
    """A distance in seconds or kilograms, or a bare number, gave an energy."""
    c = use("ionic_crystals")
    for wrong in (quantity("282 s"), quantity("282 kg"), 282):
        _refused("length", lambda wrong=wrong: c.coulomb_energy(1, wrong))
        _refused(
            "length", lambda wrong=wrong: c.born_lande_energy(c.rock_salt_madelung, 1, 1, wrong, 8)
        )


def test_charges_of_the_wrong_sign_do_not_give_a_negative_lattice_energy() -> None:
    c = use("ionic_crystals")
    distance = quantity("282 pm")
    _refused("charge", lambda: c.born_lande_energy(c.rock_salt_madelung, 1, -1, distance, 8))
    _refused("charge", lambda: c.born_lande_energy(c.rock_salt_madelung, -1, -1, distance, 8))
    _refused(
        "charge",
        lambda: c.born_mayer_energy(c.rock_salt_madelung, 1, -1, distance, 1 * distance / 10),
    )
    _refused("charge", lambda: c.coulomb_energy(0, distance))


def test_a_spectrum_that_makes_no_sense_is_refused_and_the_rotor_law_has_a_range() -> None:
    """J = 30 raised that bounds overlap, T < 0 gave a level, and v = 200 a B below zero."""
    s = use("molecular_spectra")
    b = s.level_constant(s.co_turn, s.co_turn_loss)
    line = s.rotation_line(b, s.co_stretch, 12)
    assert s.rotation_lines_are_two_b_apart(line, b, s.co_stretch, 12)
    assert not s.rotation_lines_are_two_b_apart.applies(line, b, s.co_stretch, 13)
    assert not s.rotation_lines_are_two_b_apart.applies(line, b, s.co_stretch, 30)
    assert not s.rotation_lines_are_two_b_apart.applies(line, b, s.co_stretch, -1)
    _refused("above zero", lambda: s.likeliest_level(b, quantity("-1 K")))
    _refused("above zero", lambda: s.likeliest_level(b, quantity("0 K")))
    _refused("above zero", lambda: s.level_constant(s.co_turn, s.co_turn_loss, 200))
    _refused("J must be", lambda: s.band_lines(b, b, b, -1))
    _refused(
        "under 1",
        lambda: s.shift_follows_shielding(s.shifts["chloroform"], exact("1/100000"), exact(1)),
    )


def test_a_born_exponent_near_one_is_outside_the_range_of_the_crystal_law() -> None:
    """At 1.1 the allowed gap was about 100 times the energy, so anything passed."""
    c = use("ionic_crystals")
    case = (c.Na, c.Cl, 1, 1, c.rock_salt_madelung, quantity("282 pm"))
    assert not c.born_lande.applies(quantity("787 kJ/mol"), *case, exact("1.1"))
    assert c.born_lande.applies(quantity("787 kJ/mol"), *case, 8)
    _refused("Born exponent", lambda: c.allowed_gap(exact("1.1")))


def test_an_unknown_salt_is_refused_by_name() -> None:
    c = use("ionic_crystals")
    _refused("KBr", lambda: c.measured_lattice_energy("KBr"))
    _refused("KBr", lambda: c.model_lattice_energy("KBr"))


def test_a_ligand_charge_of_zero_or_a_mean_r2_over_the_root_of_r4_is_refused() -> None:
    m = use("metal_complexes")
    a, r2, r4 = quantity("0.2 nm"), quantity("5e-21 m^2"), quantity("4e-41 m^4")
    _refused("ligand charge", lambda: m.field_splitting.formula("octahedral", 0, a, r2, r4))
    _refused("ligand charge", lambda: m.field_splitting.formula("octahedral", -1, a, r2, r4))
    _refused(
        "squared", lambda: m.field_splitting.formula("octahedral", 1, a, quantity("1e-20 m^2"), r4)
    )
    assert not m.field_splitting.applies("octahedral", 0, a, r2, r4)
    assert not m.field_splitting.applies("octahedral", 1, a, quantity("1e-20 m^2"), r4)


def test_a_dipole_with_two_components_or_a_negative_distance_is_outside_the_weak_pulls() -> None:
    w = use("weak_attractions")
    e, d, r = quantity("1.6e-19 C"), quantity("0.1 nm"), quantity("2.5 nm")
    _refused("3 components", lambda: w.point_dipoles(e, d, (0, 1), (0, 0, 1), r))
    assert not w.dipole_dipole.applies(e, d, (0, 1), (0, 0, 1), r)
    p, room = quantity("1e-29 C m"), quantity("300 K")
    assert not w.keesom.applies(p, p, room, -r)
    assert not w.keesom.applies(p, p, 0 * room, r)


def test_a_direction_that_is_not_one_unit_long_is_refused() -> None:
    """With (0, 0, 3) for both the range let it in, and the gap was 0.0225."""
    w = use("weak_attractions")
    e, d, r = quantity("1.6e-19 C"), quantity("0.1 nm"), quantity("2.0001 nm")
    long, short = (0, 0, 3), (0, 0, exact("9/10"))
    for u, v in ((long, long), (short, short), ((0, 0, 1), long)):
        assert not w.dipole_dipole.applies(e, d, u, v, r)
        _refused("one unit long", lambda u=u, v=v: w.point_dipoles(e, d, u, v, r))


def test_the_worst_directions_in_the_range_of_two_dipoles_are_within_what_it_says() -> None:
    """Both in one plane at 45 degrees: 0.404%, where the docstring had said 0.37% at most."""
    w = use("weak_attractions")
    e, d, r = quantity("1.6e-19 C"), quantity("0.1 nm"), quantity("2.0001 nm")
    u = (exact("696/985"), 0, exact("697/985"))
    assert w.dipole_dipole.applies(e, d, u, u, r)
    assert exact("0.004") < w.dipole_dipole.gap(e, d, u, u, r).value < exact("0.0042")
