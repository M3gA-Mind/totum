"""Check the range and named premises in the quadratic inflation model."""

from totum import certificates, exact, use
from totum.checking.checker import check_file
from totum.checking.library import LIBRARY
from totum.prover.witness.book import Book


def test_quadratic_inflation_counts_e_folds_within_the_slow_roll_range() -> None:
    inflation = use("inflation")
    assert inflation.efolds(60, 17, 7, exact("1/20"))
    assert not inflation.efolds(59, 17, 7, exact("1/20"))
    assert not inflation.efolds.applies(60, 17, 7, exact("1/30"))
    assert not inflation.efolds.applies(60, 7, 17, exact("1/20"))
    assert not inflation.efolds.applies(60, 17, 0, exact("1/20"))
    assert inflation.efolds(60, 16, 4, exact("1/8"))


def test_quadratic_roll_rate_and_the_e_fold_integral_have_checked_proofs() -> None:
    path = LIBRARY / "cosmos" / "inflation.totum.py"
    result = check_file(path)
    assert result.ok, result.problems
    book = Book()
    for law in result.laws:
        if law.standing:
            book.add_law(law, str(path))
    for theorem in result.theorems:
        book.add(theorem, str(path))
    assert not certificates.check(book.data()).problems
    proved = {law["name"] for law in book.laws if law["standing"] == "derived"}
    assert {"quadratic_slow_roll", "slow_roll_friedmann", "quadratic_roll_rate"} <= proved
    laws = {law["name"]: law for law in book.laws}
    assert any(
        len(binding) == 2 and book.laws[binding[0]]["name"] == "friedmann_constraint"
        for binding in laws["slow_roll_friedmann"]["uses"]
    )
    assert "the_roll_integral_counts_the_e_folds" in {one["name"] for one in book.theorems}
