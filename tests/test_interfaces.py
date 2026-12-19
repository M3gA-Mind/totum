"""Plane-interface laws at propagation, interference, and conductor boundaries."""

import pytest

from totum import ChemError, agrees, amplitude, exact, quantity, use

pytestmark = pytest.mark.library_program("fields/interfaces")


def test_total_internal_reflection_retains_polarization_phase() -> None:
    interfaces = use("interfaces")
    (s, transmitted_s), (p, transmitted_p) = interfaces.evanescent_amplitudes(2, 1, exact("4/5"))
    assert agrees(transmitted_s.re, 1 + s.re)
    assert agrees(transmitted_p.im, p.im)
    assert agrees(s.probability, 1)
    assert agrees(p.probability, 1)
    balance = interfaces.reactive_reflection_balance
    assert balance.standing == "derived"
    assert balance.declaration is not None and balance.declaration.proof is not None
    assert balance(1, 0, -1)
    assert balance(-1, 0, 1)
    assert not balance.applies(0, 0, -1)
    assert s.im < 0 < p.im
    assert not interfaces.total_internal_reflection.applies(1, 2, 1, exact("1/2"))
    with pytest.raises(ChemError, match="above the critical angle"):
        interfaces.evanescent_amplitudes(2, 1, exact("1/2"))


def test_coherent_film_and_etalon_keep_the_round_trip_phase() -> None:
    interfaces = use("interfaces")
    assert interfaces.film_reflection(0, 1, 2, 4, -1)
    assert interfaces.film_reflection(exact("9/25"), 1, 2, 4, 1)
    assert interfaces.fabry_perot_transmission(1, exact("1/2"), 1)
    assert interfaces.fabry_perot_transmission(exact("1/9"), exact("1/2"), -1)
    assert not interfaces.fabry_perot_transmission.applies(1, 1, 1)


def test_grounded_plane_cancels_the_potential_and_keeps_the_normal_field() -> None:
    interfaces = use("interfaces")
    zero, metre = quantity("0 m"), quantity("1 m")
    charges = interfaces.plane_image(quantity("1 nC"), (zero, zero, metre))
    electrostatics = use("electrostatics")
    on_plane = (metre, zero, zero)
    assert agrees(electrostatics.potential(charges, on_plane), quantity("0 V"))
    assert electrostatics.field(charges, on_plane)[2] < quantity("0 V/m")
    with pytest.raises(ChemError, match="above the grounded plane"):
        interfaces.plane_image(quantity("1 nC"), (zero, zero, zero))


def test_conducting_half_space_attenuates_and_lags() -> None:
    interfaces = use("interfaces")
    depth = interfaces.skin_depth(quantity("1 H/m"), quantity("2 S/m"), quantity("1 Hz"))
    assert agrees(depth, quantity("1 m"))
    value = interfaces.eddy_current(amplitude(quantity("1 A/m^2")), depth, depth)
    assert value.re > quantity("0 A/m^2")
    assert value.im > quantity("0 A/m^2")
    assert not interfaces.conducting_skin_depth.applies(
        depth, quantity("1 H/m"), quantity("0 S/m"), quantity("1 Hz")
    )
