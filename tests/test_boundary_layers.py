import pytest

from totum import ChemError, certificates, exact, use
from totum.library import LIBRARY, check_once
from totum.witness import Book


def test_blasius_wall_shear_uses_the_enclosed_shot_and_its_tail() -> None:
    boundary_layers = use("boundary_layers")
    assert boundary_layers.blasius_wall_shear_bounds() == (exact("0.3320"), exact("0.3321"))

    result = check_once(LIBRARY / "bulk/boundary_layers.totum.py")
    proof = next(claim for claim in result.theorems if claim.name == "blasius_shot_has_a_limit")
    book = Book()
    assert book.add(proof)
    assert not certificates.check(book.data()).problems


def test_blasius_equation_checks_the_sign_and_refuses_negative_wall_distance() -> None:
    boundary_layers = use("boundary_layers")
    assert boundary_layers.blasius_equation(2, 3, 4, -6)
    assert not boundary_layers.blasius_equation(2, 3, 4, 6)
    with pytest.raises(ChemError, match="distance from the plate is nonnegative"):
        boundary_layers.blasius_equation(-1, 3, 4, -6)
