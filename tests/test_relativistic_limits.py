"""The relativistic free-wave laws recover the Schrödinger energy with a proved error bound."""

import pytest

from totum import ChemError, exact, use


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
