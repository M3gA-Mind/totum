"""Check the abstract tumour population model through the library and proof checker."""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from totum import ChemError, certificates, use
from totum.checking.library import LIBRARY
from totum.cli import main


@pytest.fixture(scope="module")
def checked_proofs(tmp_path_factory: pytest.TempPathFactory) -> str:
    tmp_path = tmp_path_factory.mktemp("tumour-proofs")
    model = LIBRARY / "cells" / "tumour_populations.totum.py"
    proof = tmp_path / "proof.json"
    assert main(["--no-sorry", "--proofs", str(proof), str(model)]) == 0
    shutil.copytree(
        Path(certificates.__file__).parent,
        tmp_path / "certificates",
        ignore=shutil.ignore_patterns("__pycache__"),
    )
    checked = subprocess.run(
        [sys.executable, "-I", "-m", "certificates", str(proof)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=True,
    )
    return checked.stdout


def test_the_tumour_population_claims_have_standalone_certificates(checked_proofs: str) -> None:
    """The independent checker confirms the named model claims."""
    assert "greater_loss_cannot_lower_the_resistant_share" in checked_proofs
    assert "the_untreated_total_follows_the_logistic_equation" in checked_proofs
    assert "the_untreated_population_approaches_capacity" in checked_proofs
    assert "nonnegative_losses_preserve_positive_populations_below_capacity" in checked_proofs
    assert "delaying_an_onset_reduces_exposure_within_the_observation_window" in checked_proofs


def test_tumour_populations_refuse_negative_losses() -> None:
    """Loss parameters represent nonnegative removal rates in the model."""
    model = use("tumour_populations")
    with pytest.raises(ChemError, match="abstract losses must be nonnegative"):
        model.resistant_share_derivative(1, 1, 1, -1)


def test_the_resistant_share_never_falls_under_treatment(checked_proofs: str) -> None:
    assert "the_resistant_share_never_falls_under_treatment" in checked_proofs


def test_the_population_returns_after_treatment_stops(checked_proofs: str) -> None:
    assert "the_mixed_medium_preserves_the_feed_total" in checked_proofs
    assert "the_treatment_phase_preserves_the_recovery_start" in checked_proofs
    assert "untreated_recovery_coordinates_give_the_full_mixed_motion" in checked_proofs
    assert "untreated_mixed_biomass_follows_the_logistic_equation_on_the_balanced_medium" in (
        checked_proofs
    )
    _, recovery = checked_proofs.split("\nthe_population_returns_after_treatment_stops\n")
    assert "continues for all time" in recovery
    assert "from that moment on" in recovery


def test_two_populations_draw_on_and_return_biomass_to_the_same_medium() -> None:
    rates = use("tumour_populations").mixed_medium_rates
    assert rates(1, 2, 3, 6, 2, 1, 1, 3, 1) == (1, 6, -7)
    assert rates(1, 2, 3, 7, 2, 1, 1, 3, 1) == (1, 6, -6)
    assert rates(1, 2, 3, 6, 2, 1, 1, 0, 0) == (4, 8, -12)
    with pytest.raises(ChemError, match="treatment losses must be nonnegative"):
        rates(1, 2, 3, 6, 2, 1, 1, 0, -1)
    single_population = use("cells_populations").medium_rates
    biomass, substrate = single_population(1, 5, 6, 2, 1, 1)
    assert rates(1, 0, 5, 6, 2, 1, 1, 0, 0) == (biomass, 0, substrate)
    with pytest.raises(ChemError, match="nonnegative pools and positive feed"):
        rates(1, 2, -3, 6, 2, 1, 1, 3, 1)
    with pytest.raises(ChemError, match="positive uptake and dilution and nonnegative death"):
        rates(1, 2, 3, 6, 0, 1, 1, 3, 1)


@pytest.mark.parametrize("index", range(9))
def test_mixed_medium_rates_reject_truth_values(index: int) -> None:
    rates = use("tumour_populations").mixed_medium_rates
    pools_and_rates: list[int] = [1, 2, 3, 6, 2, 1, 1, 3, 1]
    pools_and_rates[index] = True
    with pytest.raises(ChemError, match="must be a number"):
        rates(*pools_and_rates)
