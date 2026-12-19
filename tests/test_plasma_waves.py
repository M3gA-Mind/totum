import pytest

from totum import ChemError, Quantity, agrees, exact, quantity, use


def test_plasma_waves_obey_their_dispersion_and_keep_alfven_speed() -> None:
    waves = use("plasma_waves")
    plasma = use("plasma")
    field, density = quantity("-13 T"), quantity("6370 kg/m^3")
    speed = plasma.alfven_speed(field, density)
    assert quantity("144 m/s") < speed < quantity("146 m/s")
    assert waves.alfven_dispersion.standing == "derived"
    assert waves.alfven_dispersion(speed, field, density, use("constants").vacuum_permeability)
    assert agrees(plasma.alfven_speed(quantity("0 T"), density), quantity("0 m/s"))
    with pytest.raises(ChemError, match="mass_density must be above zero"):
        plasma.alfven_speed(field, quantity("0 kg/m^3"))

    sound = quantity("2 m/s")
    fast, slow = waves.magnetosonic_speeds(sound, quantity("3 m/s"), 0)
    assert waves.magnetosonic_dispersion(fast, sound, quantity("3 m/s"), 0)
    assert agrees(fast**2, quantity("13 m^2/s^2"))
    assert agrees(slow, quantity("0 m/s"))
    with pytest.raises(ChemError, match="does not cover this case"):
        waves.magnetosonic_dispersion(fast, sound, quantity("3 m/s"), exact("11/10"))


def test_vlasov_keeps_a_distribution_fixed_along_a_constant_force() -> None:
    waves = use("plasma_waves")
    mass, acceleration = quantity("2 kg"), quantity("3 m/s^2")
    velocity = quantity("4 m/s")
    thermal_speed = quantity("2 m/s")
    # For f = exp((a x - v²/2)/σ²), evaluate where a x = v²/2, so f = 1.
    stream = acceleration * velocity / thermal_speed**2
    force_slope = -mass * stream
    assert waves.vlasov(0 * stream, stream, force_slope, mass)
    assert not waves.vlasov(0 * stream, stream, -force_slope, mass)
    with pytest.raises(ChemError, match="positive particle mass"):
        waves.vlasov(0 * stream, stream, force_slope, -mass)


def test_oblique_magnetosonic_waves_give_distinct_fast_and_slow_roots() -> None:
    waves = use("plasma_waves")
    scale, cosine = quantity("5 m/s"), exact("3/5")
    fast, slow = waves.magnetosonic_speeds(scale, scale, cosine)
    assert waves.magnetosonic_dispersion(fast, scale, scale, cosine)
    assert waves.magnetosonic_dispersion(slow, scale, scale, cosine)
    assert agrees(fast**2, quantity("45 m^2/s^2"))
    assert agrees(slow**2, quantity("5 m^2/s^2"))
    zero = quantity("0 m/s")
    assert waves.magnetosonic_speeds(zero, zero, cosine) == (zero, zero)
    with pytest.raises(ChemError, match="`cosine` must be a number, not True"):
        waves.magnetosonic_speeds(scale, scale, True)
    with pytest.raises(ChemError, match="`cosine` must be a number, not False"):
        waves.magnetosonic_dispersion(slow, scale, scale, False)


def test_landau_damping_remains_negative_below_the_exponential_resolution() -> None:
    waves = use("plasma_waves")
    cold, x = quantity("1000 s^-1"), exact("1/400")
    zero = quantity("0 s^-1")
    assert waves.landau_damping.applies(zero, cold, x)
    assert not waves.landau_damping(zero, cold, x)

    # The asymptotic expression multiplied by 2**115405 is -5752617.9964... s^-1.
    rounded = Quantity.bounded(exact(-5752618), cold.dimension, exact(1)) / 2**115405
    assert waves.landau_damping(rounded, cold, x)
    assert not waves.landau_damping(-rounded, cold, x)
    assert not waves.landau_damping(2 * rounded, cold, x)
