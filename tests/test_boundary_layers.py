from fractions import Fraction
from typing import Any

import pytest

from totum import ChemError, Quantity, certificates, exact, quantity, use
from totum.checking.library import LIBRARY, check_once
from totum.prover.witness.book import Book


def test_blasius_wall_shear_uses_the_enclosed_shot_and_its_tail() -> None:
    boundary_layers = use("boundary_layers")
    assert boundary_layers.blasius_wall_shear_bounds() == (exact("0.3315"), exact("0.3325"))

    result = check_once(LIBRARY / "bulk/boundary_layers.totum.py")
    names = {"blasius_shot_has_a_limit", "blasius_rescaled_shear_is_bounded"}
    book = Book()
    for proof in result.theorems:
        if proof.name in names:
            assert book.add(proof)
    checked = certificates.check(book.data())
    assert not checked.problems
    assert {name for name, _ in checked.theorems} == names


def test_blasius_equation_checks_the_sign_and_refuses_negative_wall_distance() -> None:
    boundary_layers = use("boundary_layers")
    assert boundary_layers.blasius_equation(2, 3, 4, -6)
    assert not boundary_layers.blasius_equation(2, 3, 4, 6)
    with pytest.raises(ChemError, match="distance from the plate is nonnegative"):
        boundary_layers.blasius_equation(-1, 3, 4, -6)


def test_prandtl_checks_continuity_and_both_pressure_gradients() -> None:
    boundary_layers = use("boundary_layers")
    law = boundary_layers.prandtl_boundary_layer
    aspect, viscosity = exact("0.1"), exact("0.01")

    def velocity(x: Any, y: Any) -> tuple[Any, int]:
        return 2 * y - y**2, 0

    def pressure(x: Any, y: Any) -> Any:
        return -2 * viscosity * x

    assert law(aspect, True, viscosity, velocity, pressure, 1, 0)
    assert not law(aspect, True, viscosity, velocity, lambda x, y: pressure(x, y) + y, 1, 0)
    assert not law(aspect, True, viscosity, velocity, lambda x, y: 0, 1, 0)
    with pytest.raises(ChemError, match="thickness at most a tenth"):
        law(exact("0.11"), True, viscosity, velocity, pressure, 1, 0)


def test_the_ekman_layer_needs_a_turning_a_viscosity_and_a_height_above_the_floor() -> None:
    layers = use("boundary_layers")
    nu, f = quantity("5 m^2/s"), quantity("1e-4 s^-1")
    with pytest.raises(ChemError, match="the Coriolis parameter must be above zero"):
        layers.ekman_depth(nu, quantity("0 s^-1"))
    with pytest.raises(ChemError, match="the viscosity must be a quantity in 1 m"):
        layers.ekman_depth(quantity("5 m^2"), f)
    with pytest.raises(ChemError, match="the depth must be above zero"):
        layers.ekman_profile(quantity("10 m/s"), quantity("0 m"), quantity("1 m"))
    speed, depth = quantity("10 m/s"), layers.ekman_depth(nu, f)
    u, v = layers.ekman_profile(speed, depth, depth)
    assert quantity("8.0 m/s") < u < quantity("8.1 m/s")
    assert quantity("3.0 m/s") < v < quantity("3.1 m/s")
    assert not layers.ekman_layer.applies(u, v, quantity("0 m/s"), f, nu, depth)
    assert not layers.ekman_layer.applies(u, v, speed, f, nu, quantity("1 s"))
    with pytest.raises(ChemError, match="the height must not be below the floor"):
        layers.ekman_profile(exact(10), exact(1), exact(-1))
    # A viscosity whose bounds reach down to zero is refused, though its centre is above zero.
    wide = Quantity(Fraction(1), nu.dimension, Fraction(2), measured=True)
    with pytest.raises(ChemError, match="the viscosity must be above zero"):
        layers.ekman_depth(wide, f)
    assert not layers.ekman_layer.applies(u, v, speed, f, wide, quantity("0 m"))
    assert layers.ekman_layer.applies(u, v, speed, f, nu, quantity("0 m"))
