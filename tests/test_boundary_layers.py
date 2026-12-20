from typing import Any

import pytest

from totum import ChemError, certificates, exact, use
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
