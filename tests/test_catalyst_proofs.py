import json
from pathlib import Path

from totum import certificates
from totum.library import LIBRARY, check_once
from totum.witness import Book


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
