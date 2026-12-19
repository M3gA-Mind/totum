from totum import exact, quantity, use


def test_refrigerator_coefficient_respects_the_carnot_bound() -> None:
    thermo = use("thermodynamics")
    hot, cold = quantity("600 K"), quantity("300 K")
    assert thermo.refrigerator_carnot_limit(1, hot, cold)
    assert not thermo.refrigerator_carnot_limit(exact("101/100"), hot, cold)
    assert not thermo.refrigerator_carnot_limit.applies(1, cold, cold)


def test_air_standard_cycles_refuse_wrong_efficiencies_and_degenerate_ratios() -> None:
    thermo = use("thermodynamics")
    assert thermo.otto_efficiency(exact("3/4"), 4)
    assert not thermo.otto_efficiency(exact("1/2"), 4)
    assert not thermo.otto_efficiency.applies(0, 1)
    assert thermo.diesel_efficiency(exact("5/8"), 4, 2, 2, 2)
    assert not thermo.diesel_efficiency(exact("3/4"), 4, 2, 2, 2)
    assert not thermo.diesel_efficiency.applies(0, 4, 1, 1, 2)


def test_cycle_proofs_accept_bounded_factors_for_a_noninteger_gamma() -> None:
    thermo = use("thermodynamics")
    gamma = exact("7/5")
    cutoff = thermo.adiabatic_volume_factor(32, gamma)
    compression = thermo.adiabatic_volume_factor(243, gamma)
    assert thermo.otto_efficiency(exact("3/4"), cutoff)
    assert thermo.diesel_efficiency(exact("1318/1953"), compression, 32, cutoff, gamma)


def test_cycle_premises_refuse_nonpositive_temperatures_and_heat_capacities() -> None:
    thermo = use("thermodynamics")
    positive = quantity("300 K")
    heat, rise = quantity("300 J"), quantity("100 K")
    assert thermo.heat_at_fixed_volume_or_pressure(heat, quantity("3 J/K"), rise)
    assert not thermo.heat_at_fixed_volume_or_pressure.applies(heat, quantity("0 J/K"), rise)
    assert thermo.ideal_gas_adiabatic_temperature(positive, 2 * positive, 2, 1)
    assert not thermo.ideal_gas_adiabatic_temperature.applies(positive, 2 * positive, 0, 1)
    assert thermo.reservoir_entropy(heat, positive, quantity("1 J/K"))
    assert not thermo.reservoir_entropy.applies(heat, quantity("0 K"), quantity("1 J/K"))


def test_diesel_derivation_uses_both_adiabats_and_the_isobar() -> None:
    thermo = use("thermodynamics")
    derivation = thermo.diesel_efficiency.declaration
    assert derivation.proof is not None
    assert {item.law.name for item in derivation.applications} == {
        "diesel_heat_input",
        "diesel_heat_rejection",
        "first_law",
    }
    for name in ("diesel_temperature_after_heat_input", "diesel_temperature_after_expansion"):
        temperature = getattr(thermo, name).declaration
        assert temperature.proof is not None
        assert "ideal_gas_adiabatic_temperature" in {
            item.law.name for item in temperature.applications
        }
    assert "charles" in {
        item.law.name
        for item in thermo.diesel_temperature_after_heat_input.declaration.applications
    }
