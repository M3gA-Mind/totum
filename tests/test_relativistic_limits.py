"""The relativistic free-wave laws recover the Schrödinger energy with a proved error bound."""

import pytest

from totum import ChemError, agrees, exact, quantity, use


@pytest.mark.parametrize(
    ("program", "premise"),
    [("klein_gordon", "klein_gordon_equation"), ("dirac", "dirac_component")],
)
def test_slow_free_wave_limit_has_a_named_proof_and_an_enforced_range(
    program: str, premise: str
) -> None:
    limit = use(program).schrodinger_limit
    assert limit.declaration.proof is not None
    assert {application.law.name for application in limit.declaration.applications} == {premise}

    assert limit(0, 0)
    assert limit(exact("42/440"), exact("2/440"))
    assert not limit(exact("1/10"), 0)
    with pytest.raises(ChemError, match="does not cover this case"):
        limit(exact("1/9"), exact("1/200"))
    with pytest.raises(ChemError, match="does not cover this case"):
        limit(exact("1/10"), exact("-1/200"))


def test_klein_step_transmits_an_outgoing_negative_energy_wave() -> None:
    dirac = use("dirac")
    energy, mass = exact("5/4"), exact("3/4")
    height = 2 * energy
    assert agrees(dirac.klein_step_transmission(energy, height, mass), exact("16/25"))
    with pytest.raises(ChemError, match="step height must exceed"):
        dirac.klein_step_transmission(energy, energy + mass, mass)
    with pytest.raises(ChemError, match="incident energy must exceed"):
        dirac.klein_step_transmission(mass, height, mass)
    eV, nm = quantity("1 eV"), quantity("1 nm")
    assert agrees(
        dirac.klein_step_transmission(energy * eV, height * eV, mass * eV), exact("16/25")
    )
    with pytest.raises(ChemError, match="all in energy units"):
        dirac.klein_step_transmission(energy * nm, height * nm, mass * nm)
