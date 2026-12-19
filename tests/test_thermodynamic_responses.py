import pytest

from totum import ChemError, quantity, unknown, use


def test_thermodynamic_response_laws_are_derived() -> None:
    thermo = use("fundamental_thermodynamics")
    for name in (
        "euler_energy",
        "heat_capacity_difference",
        "thermal_stability",
        "mechanical_stability",
        "joule_thomson_coefficient",
        "ideal_gas_throttling",
        "dilute_van_der_waals_inversion",
    ):
        law = getattr(thermo, name)
        assert law.standing == "derived"
        assert law.declaration.proof is not None


def test_throttling_changes_sign_with_isobaric_expansion() -> None:
    thermo = use("fundamental_thermodynamics")
    v, n, t = quantity("2 m^3"), quantity("1 mol"), quantity("4 K")
    cp = quantity("2 J/K")
    slope = quantity("1 m^3/K")
    jt = quantity("1 K/Pa")
    assert thermo.joule_thomson_coefficient(v, n, t, cp, slope, jt)
    assert not thermo.joule_thomson_coefficient(v, n, t, cp, slope, -jt)
    assert thermo.joule_thomson_coefficient(v, n, t, cp, -slope, -3 * jt)

    with pytest.raises(ChemError, match="does not cover this case"):
        thermo.joule_thomson_coefficient(v, n, t, 0, slope, jt)


def test_maxwell_relations_accept_coupled_unitful_energy_and_reject_a_singular_chart() -> None:
    thermo = use("fundamental_thermodynamics")
    s, v, n = unknown("S", "J/K"), unknown("V", "m^3"), unknown("N", "mol", above=0)
    entropy, volume = s / quantity("1 J/K"), v / quantity("1 m^3")
    amount = n / quantity("1 mol")
    energy = quantity("1 J") * (entropy**2 + entropy * volume + volume**2) / amount
    for law in (
        thermo.maxwell_internal_energy,
        thermo.maxwell_enthalpy,
        thermo.maxwell_helmholtz,
        thermo.maxwell_gibbs,
    ):
        assert bool(law(energy, s, v, n))

    singular = quantity("1 J") * (entropy + volume) ** 2 / amount
    assert not thermo.maxwell_gibbs.applies(singular, s, v, n)
    with pytest.raises(ChemError, match="nonsingular"):
        thermo.maxwell_gibbs(singular, s, v, n)
