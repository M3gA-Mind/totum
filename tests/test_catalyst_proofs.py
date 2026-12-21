import json
from pathlib import Path

import pytest

from totum import certificates, exact
from totum.checking.library import LIBRARY, check_once
from totum.prover.witness.book import Book

pytestmark = pytest.mark.xdist_group("catalysts")


def test_michaelis_menten_monotonicity_and_saturation_have_replayable_proofs(
    tmp_path: Path,
) -> None:
    result = check_once(LIBRARY / "chemistry" / "catalysts.totum.py")
    assert result.ok, result.problems
    names = {
        "michaelis_menten_rate_stays_between_zero_and_top_speed",
        "michaelis_menten_rate_rises_with_substrate",
        "michaelis_menten_rate_approaches_top_speed",
    }
    book = Book()
    for theorem in result.theorems:
        if theorem.name in names:
            assert theorem.instance_checked, theorem.name
            assert book.add(theorem), theorem.name
    proof = tmp_path / "catalysts-proofs.json"
    proof.write_text(json.dumps(book.data()), encoding="utf-8")
    checked = certificates.check_file(proof)
    assert not checked.problems, checked.problems
    assert {name for name, _ in checked.theorems} == names


def test_catalyst_theorem_reports_the_organism_of_its_measurement() -> None:
    result = check_once(LIBRARY / "chemistry" / "catalysts.totum.py")
    assert result.ok, result.problems
    [claim] = [
        claim
        for claim in result.theorems
        if claim.name == "carbonic_anhydrase_is_perfect_and_the_average_enzyme_is_not"
    ]
    assert {reference.key for reference in claim.evidence.sources} >= {
        "carbonic-anhydrase-pmc4353399"
    }
    [human_reading] = [context for context in claim.evidence.contexts if context.organism]
    assert human_reading.organism == "Homo sapiens"
    assert human_reading.temperature == exact("298.15")
