"""Wave-aware FTC composition for polynomials in t, sin(t), and cos(t)."""

import json
from collections.abc import Callable
from typing import Any, cast

import pytest

from chemlean import (
    angle,
    certificates,
    cos,
    integer,
    integral,
    show,
    sin,
    whole_turn,
)
from chemlean.checker import check
from chemlean.prover import Unknown
from chemlean.witness import Book


def _sine_and_cosine_cases() -> list[
    tuple[Callable[[Any], Any], str, str, Callable[[Any], Any]]
]:
    return [
        (lambda t: sin(t), "sin(t)", "0", lambda a: sin(a)),
        (lambda t: -cos(t), "-cos(t)", "0", lambda a: 1 - cos(a)),
        (lambda t: sin(t), "sin(t)", "whole_turn(k)", lambda a: 0),
        (lambda t: -cos(t), "-cos(t)", "whole_turn(k)", lambda a: 0),
    ]


@pytest.mark.parametrize("which", range(4))
def test_prover_composes_sine_and_cosine_at_the_ends(which: int) -> None:
    t, a, k = angle("t"), angle("a"), integer("k")
    antiderivative, _, end, expected = _sine_and_cosine_cases()[which]
    last = whole_turn(k) if end == "whole_turn(k)" else 0
    area = integral(antiderivative(t), [(t, 1)], by=t, start=0, end=last)
    assert show(area == expected(a))


def test_prover_composes_the_signed_k7_linear_combination() -> None:
    t, alpha, k = angle("t"), angle("alpha"), integer("k")
    a, b = angle("a"), angle("b")
    antiderivative = t + a * sin(t) - b * cos(t)
    window = integral(antiderivative, [(t, 1)], by=t, start=0, end=alpha)
    assert show(window == alpha + a * sin(alpha) + b * (1 - cos(alpha)))
    turn = whole_turn(k)
    full = integral(antiderivative, [(t, 1)], by=t, start=0, end=turn)
    assert show(full == turn)


def test_prover_composes_quadratic_wave_products_over_both_windows() -> None:
    t, alpha, k = angle("t"), angle("alpha"), integer("k")
    antiderivative = t / 2 + sin(t) * cos(t) / 2
    turn = whole_turn(k)
    full = integral(antiderivative, [(t, 1)], by=t, start=0, end=turn)
    assert show(full == turn / 2)
    window = integral(antiderivative, [(t, 1)], by=t, start=alpha, end=turn)
    assert show(window == turn / 2 - alpha / 2 - sin(alpha) * cos(alpha) / 2)


def test_prover_composes_cubic_wave_antiderivatives() -> None:
    t, k = angle("t"), integer("k")
    turn = whole_turn(k)
    cubic_sine = integral(-cos(t) + cos(t) ** 3 / 3, [(t, 1)], by=t, start=0, end=turn)
    assert show(cubic_sine == 0)
    sine_cubed = integral(sin(t) ** 3 / 3, [(t, 1)], by=t, start=0, end=turn)
    assert show(sine_cubed == 0)


def _written(body: str) -> dict[str, Any]:
    """Serialize one proved wave integral, then read the certificate back as JSON."""
    result = check("from chemlean import *\n" + body, "wave_integrals.chem.py")
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem)
    return cast(dict[str, Any], json.loads(json.dumps(book.data())))


@pytest.mark.parametrize("which", range(4))
def test_certificates_check_sine_and_cosine_wave_integrals(which: int) -> None:
    antiderivative, end, _ = _sine_and_cosine_cases()[which]
    source = "sin(t)" if antiderivative(0, 0).top == sin(angle("unused")).top else "-cos(t)"
    data = _written(
        f"""
t, a, k = angle("t"), angle("a"), integer("k")
area = integral({source}, [(t, 1)], by=t, start=0, end={end})

@theorem
def it():
    return show(area == area)
"""
    )
    assert not certificates.check(data).problems


def test_certificates_check_the_k7_quadratic_and_cubic_wave_integrals() -> None:
    data = _written(
        """
t, alpha, k = angle("t"), angle("alpha"), integer("k")
a, b = angle("a"), angle("b")
turn = whole_turn(k)
linear = integral(t + a * sin(t) - b * cos(t), [(t, 1)], by=t, start=0, end=alpha)
full_linear = integral(t + a * sin(t) - b * cos(t), [(t, 1)], by=t, start=0, end=turn)
quadratic = t / 2 + sin(t) * cos(t) / 2
full_quadratic = integral(quadratic, [(t, 1)], by=t, start=0, end=turn)
window_quadratic = integral(quadratic, [(t, 1)], by=t, start=alpha, end=turn)
cubic = integral(-cos(t) + cos(t)**3 / 3, [(t, 1)], by=t, start=0, end=turn)
sine_cubed = integral(sin(t)**3 / 3, [(t, 1)], by=t, start=0, end=turn)

@theorem
def it():
    assert linear == alpha + a * sin(alpha) + b * (1 - cos(alpha))
    assert full_linear == turn
    assert full_quadratic == turn / 2
    assert window_quadratic == turn / 2 - alpha / 2 - sin(alpha) * cos(alpha) / 2
    assert cubic == 0
    return show(sine_cubed == 0)
"""
    )
    assert not certificates.check(data).problems


def test_symbolic_endpoint_waves_are_genuine_atoms_before_the_integral() -> None:
    data = _written(
        """
t, a = angle("t"), angle("a")
area = integral(sin(t), [(t, 1)], by=t, start=0, end=a)

@theorem
def it():
    return show(area == sin(a))
"""
    )
    assert not certificates.check(data).problems
    [statement] = data["statements"]
    atoms = statement["atoms"]
    n, integral_atom = next((n, atom["integral"]) for n, atom in enumerate(atoms) if "integral" in atom)
    endpoint = integral_atom["at_to"][0][1]
    assert any(atom.get("sin") == endpoint for atom in atoms[:n])
    assert all("integral" not in atom for atom in atoms[:n])
