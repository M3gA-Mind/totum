import pytest

from totum import ChemError, agrees, exact, measured, pi, quantity, source, use


def test_eccentric_kepler_orbit_returns_after_one_revolution() -> None:
    orbit = use("orbital_closure")
    pull, spin = quantity("2 m^3/s^2"), quantity("2 m^2/s")
    eccentricity = exact("1/2")
    inverse_radius, radial_speed = orbit.kepler_radial_state(pull, spin, eccentricity, pi / 2)
    assert agrees(inverse_radius, quantity("1 m^-1") / 2)
    assert agrees(radial_speed, quantity("1 m/s") / 2)
    assert orbit.kepler_orbit_closes(pull, spin, eccentricity)
    spread = measured("0.50(1)", source("synthetic-eccentricity", "Synthetic eccentricity"))
    assert orbit.kepler_orbit_closes(pull, spin, spread)
    assert orbit.kepler_orbit_closes(pull, -spin, 0)
    with pytest.raises(ChemError, match="does not cover this case"):
        orbit.kepler_orbit_closes(pull, spin, 1)
    with pytest.raises(ChemError, match="does not cover this case"):
        orbit.kepler_orbit_closes(pull, 0 * spin, 0)


def test_isotropic_quadratic_orbit_returns_in_position_and_velocity() -> None:
    orbit = use("orbital_closure")
    frequency = quantity("2 s^-1")
    position = (quantity("2 m"), quantity("1 m"))
    velocity = (quantity("1 m/s"), quantity("3 m/s"))
    r, v = orbit.harmonic_state(frequency, position, velocity, pi / (2 * frequency))
    assert all(agrees(a, b / frequency) for a, b in zip(r, velocity, strict=True))
    assert all(agrees(a, -b * frequency) for a, b in zip(v, position, strict=True))
    assert orbit.harmonic_orbit_closes(frequency, position, velocity)
    measured_frequency = measured(
        "2.00(1) s^-1", source("synthetic-frequency", "Synthetic frequency")
    )
    assert orbit.harmonic_orbit_closes(measured_frequency, position, velocity)
    with pytest.raises(ChemError, match="does not cover this case"):
        orbit.harmonic_orbit_closes(0 * frequency, position, velocity)
