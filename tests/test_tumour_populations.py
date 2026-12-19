"""Check the abstract tumour population model through the library and proof checker."""

import subprocess
import sys
from pathlib import Path

import pytest

from totum import ChemError, certificates, use
from totum.cli import main
from totum.library import LIBRARY


def test_the_tumour_population_claims_have_standalone_certificates(tmp_path: Path) -> None:
    """The independent checker confirms the named model claims."""
    model = LIBRARY / "cells" / "tumour_populations.totum.py"
    proof = tmp_path / "proof.json"
    assert main(["--no-sorry", "--proofs", str(proof), str(model)]) == 0
    checked = subprocess.run(
        [sys.executable, "-I", certificates.__file__, str(proof)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "greater_loss_cannot_lower_the_resistant_share" in checked.stdout
    assert "the_untreated_total_follows_the_logistic_equation" in checked.stdout
    assert "the_untreated_population_approaches_capacity" in checked.stdout
    assert "nonnegative_losses_preserve_positive_populations_below_capacity" in checked.stdout
    assert "delaying_an_onset_reduces_exposure_within_the_observation_window" in checked.stdout


def test_tumour_populations_refuse_negative_losses() -> None:
    """Loss parameters represent nonnegative removal rates in the model."""
    model = use("tumour_populations")
    with pytest.raises(ChemError, match="abstract losses must be nonnegative"):
        model.resistant_share_derivative(1, 1, 1, -1)
