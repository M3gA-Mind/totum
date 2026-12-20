"""Certified periodic orbits and Hopf bifurcations of planar polynomial systems."""

import json
from pathlib import Path
from typing import Any

import pytest

from totum import ChemError, certificates, unknown
from totum.checking.checker import check
from totum.motions.hopf import hopf_at
from totum.prover.witness.book import Book

BRUSSELATOR = """
x = unknown("x", role="state", description="Amount of X")
y = unknown("y", role="state", description="Amount of Y")
b = exact("11/5")
rates = [(x, 1 - (b + 1)*x + x*x*y), (y, b*x - x*x*y)]

@theorem
def cycle():
    return periodic_orbit(rates, section=x, level=1,
                          interval=(exact("2.7267"), exact("2.7268")), within=7, digits=6)

@theorem
def forever():
    return comes_back(cycle, rates)
"""


def test_brusselator_has_a_periodic_orbit(tmp_path: Path) -> None:
    result = check(BRUSSELATOR, "cycle.totum.py")
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(theorem) for theorem in result.theorems])
    data: dict[str, Any] = book.data()
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    assert [name for name, _ in checked.theorems] == ["cycle", "forever"]
    path = tmp_path / "cycle.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert certificates.check_file(path) == checked
    data["statements"][0]["section"][2] = "10907/4000"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert (
        "the start differs from the section interval" in certificates.check_file(path).problems[0]
    )


def test_periodic_orbit_accepts_a_decreasing_crossing_of_the_other_axis() -> None:
    result = check(
        """
x, y = unknown("x"), unknown("y")
radial = 1 - x**2 - y**2

@theorem
def circle():
    return periodic_orbit(
        [(x, -y + x * radial), (y, x + y * radial)],
        section=y, level=0, interval=(-1001/1000, -999/1000), direction="decreasing",
        within=7, digits=6,
    )
"""
    )
    assert result.ok, result.problems


def test_an_existential_return_cannot_be_used_for_every_start() -> None:
    result = check(
        BRUSSELATOR
        + """
@theorem
def every_start_returns():
    return joined(
        [cycle], rates, start=[x == 1, y == exact("2.7267")],
        once=[x == 1],
    )
"""
    )
    assert not result.ok
    assert "an existential return cannot be used for every start" in str(result.problems[0])


def test_a_center_has_no_isolated_fixed_point_of_its_return_map() -> None:
    result = check(
        """
x, y = unknown("x"), unknown("y")

@theorem
def center():
    return periodic_orbit(
        [(x, -y), (y, x)], section=x, level=0,
        interval=(-1001/1000, -999/1000), within=7, digits=6,
    )
"""
    )
    assert not result.ok
    assert "the Krawczyk interval does not fit inside" in str(result.problems[0])


def test_hopf_uses_trace_along_the_moving_equilibrium() -> None:
    x, y, mu = unknown("x"), unknown("y"), unknown("mu")
    z = x - mu
    radius = z**2 + y**2
    assert hopf_at(
        [-y + x * z - z * radius, z - y * radius],
        [x, y],
        mu,
        [0, 0, 0],
        kind="supercritical",
        crossing="increasing",
    )


def test_hopf_checks_the_quadratic_contribution_to_the_lyapunov_coefficient() -> None:
    x, y, mu = unknown("x"), unknown("y"), unknown("mu")
    assert hopf_at(
        [-2 * y - mu * x + x**2 + x * y, x],
        [x, y],
        mu,
        [0, 0, 0],
        kind="subcritical",
        crossing="decreasing",
    )


def test_brusselator_hopf_is_supercritical() -> None:
    x, y, b = unknown("x"), unknown("y"), unknown("b")
    assert hopf_at(
        [1 - (b + 1) * x + x**2 * y, b * x - x**2 * y],
        [x, y],
        b,
        [1, 2, 2],
        kind="supercritical",
        crossing="increasing",
    )


@pytest.mark.parametrize(
    ("first_rate", "second_rate", "point", "message"),
    [
        ("1 - y + mu*x - x**3", "x", (0, 0, 0), "not an equilibrium"),
        ("y + mu*x - x**3", "x", (0, 0, 0), "determinant must be positive"),
        ("-y + mu*x - x**3", "x", (0, 0, 1), "trace must be zero"),
        ("-y + mu**2*x - x**3", "x", (0, 0, 0), "trace derivative is zero"),
        ("-y + mu*x", "x", (0, 0, 0), "Lyapunov coefficient is zero"),
        ("-y - mu*x - x**3", "x", (0, 0, 0), "trace crosses in the wrong direction"),
        ("-y + mu*x + x**3", "x", (0, 0, 0), "Lyapunov coefficient has the wrong sign"),
    ],
)
def test_hopf_refuses_unverified_conditions(
    first_rate: str, second_rate: str, point: tuple[int, int, int], message: str
) -> None:
    result = check(
        f"""
x, y, mu = unknown("x"), unknown("y"), unknown("mu")
@theorem
def crossing():
    return hopf_at(
        [{first_rate}, {second_rate}], [x, y], mu, {point},
        kind="supercritical", crossing="increasing",
    )
"""
    )
    assert not result.ok
    assert message in str(result.problems[0])


def test_hopf_replays_and_rejects_a_forged_classification() -> None:
    result = check(
        """
x, y, mu = unknown("x"), unknown("y"), unknown("mu")
@theorem
def crossing():
    return hopf_at(
        [-y + mu*x - x**3, x], [x, y], mu, [0, 0, 0],
        kind="supercritical", crossing="increasing",
    )
"""
    )
    assert result.ok, result.problems
    book = Book()
    assert book.add(result.theorems[0])
    data = book.data()
    replay = certificates.check(data)
    assert not replay.problems
    assert any("supercritical Hopf" in word for word in replay.theorems[0][1][0])
    data["statements"][0]["hopf"]["kind"] = "subcritical"
    assert "Lyapunov coefficient has the wrong sign" in certificates.check(data).problems[0]


def test_hopf_requires_two_state_variables() -> None:
    x, mu = unknown("x"), unknown("mu")
    with pytest.raises(ChemError, match="two state variables and two rates"):
        hopf_at([mu * x], [x], mu, [0, 0, 0], kind="supercritical", crossing="increasing")
