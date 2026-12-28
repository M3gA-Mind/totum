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


def test_ionospheric_conductivities_split_by_collisions_and_refuse_a_plasma_without_ions() -> None:
    """With electrons and ions both hit exactly as often as they turn, each carries n e / (2 B)
    along the field, n e / B in all, and the Hall currents cancel; a list of no ions and a density
    in the wrong unit are refused."""
    sky = use("ionosphere")
    field, n, mass = quantity("40 uT"), quantity("2e10 m^-3"), quantity("30 Da")
    rad = quantity("1 rad")
    electron = use("particles").electron.mass
    e_rate = sky.cyclotron_frequency(electron, field) * rad
    i_rate = sky.cyclotron_frequency(mass, field) * rad
    electrons, ions = (n, e_rate), [(n, mass, i_rate)]
    unit = n * use("constants").elementary_charge / field
    assert agrees(sky.pedersen_conductivity(field, electrons, ions), unit)
    assert agrees(sky.hall_conductivity(field, electrons, ions), 0 * unit)
    assert sky.currents_cross_the_field(unit, 0 * unit, field, electrons, ions)
    assert not sky.currents_cross_the_field(2 * unit, 0 * unit, field, electrons, ions)
    with pytest.raises(ChemError, match="at least one kind of ion"):
        sky.pedersen_conductivity(field, electrons, [])
    with pytest.raises(ChemError, match="the density must be a quantity in m\\^-3"):
        sky.pedersen_conductivity(field, (exact(1), e_rate), ions)


def test_spitzer_resistivity_falls_as_the_plasma_heats_and_ignores_its_density() -> None:
    plasma = use("plasma")
    ev = quantity("1 eV") / use("constants").boltzmann
    cool, hot = plasma.spitzer_resistivity(ev, 10), plasma.spitzer_resistivity(4 * ev, 10)
    assert agrees(cool, 8 * hot)
    assert plasma.spitzer(cool, ev, 10, 1)
    assert not plasma.spitzer(2 * cool, ev, 10, 1)
    thin = plasma.coulomb_logarithm(quantity("1e16 m^-3"), ev)
    thick = plasma.coulomb_logarithm(quantity("1e20 m^-3"), ev)
    assert thick < thin
    with pytest.raises(ChemError, match="temperature must be"):
        plasma.spitzer_resistivity(quantity("1 eV"), 10)
