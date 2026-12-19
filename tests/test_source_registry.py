"""The foundations library registers precise, structured physical references."""

from pathlib import Path

import pytest

from totum import ChemError, Source, measured, quantity, source, use
from totum.checker import check, check_file, run


def test_sources_exports_separate_editions_with_retrievable_details() -> None:
    references = use("sources")

    assert references.codata_2022 == Source(
        "nist-codata-2022",
        "CODATA recommended values",
        year=2022,
        url="https://physics.nist.gov/cuu/Constants",
    )
    assert references.planck_2018_i == Source(
        "planck-2018-i",
        "Planck 2018 results I",
        year=2020,
        doi="10.1051/0004-6361/201833880",
    )
    assert references.planck_2018_vi == Source(
        "planck-2018-vi",
        "Planck 2018 results VI",
        year=2020,
        doi="10.1051/0004-6361/201833910",
    )
    assert references.ame_2020 == Source(
        "ame-2020",
        "Atomic mass evaluation",
        edition="AME2020",
        year=2021,
        doi="10.1088/1674-1137/abddaf",
    )
    assert references.nubase_2020 == Source(
        "nubase-2020",
        "NUBASE nuclear data evaluation",
        edition="NUBASE2020",
        year=2021,
        doi="10.1088/1674-1137/abddae",
    )


def test_a_library_source_key_refuses_another_edition() -> None:
    result = check(
        """
use('sources')
source('nist-codata-2022', 'CODATA recommended values', year=2018)
"""
    )
    assert not result.ok
    assert "source key 'nist-codata-2022' already names" in result.problems[0].message


def test_a_measurement_needs_a_citation() -> None:
    with pytest.raises(ChemError, match=r"say where .* was measured"):
        measured("1.00(1) m", " ")


def test_source_refuses_an_unknown_registry_key() -> None:
    with pytest.raises(ChemError, match="unknown source key 'missing-table'"):
        source("missing-table")


def test_dalton_and_the_library_share_the_same_codata_source() -> None:
    assert quantity("1 Da").sources == {use("sources").codata_2022}


def test_checked_programs_do_not_share_private_source_keys() -> None:
    first = check("source('private-edition', 'First title', year=2020)")
    second = check("source('private-edition', 'Second title', year=2021)")
    assert first.ok and second.ok
    unregistered = check("source('private-edition')")
    assert "unknown source key" in unregistered.problems[0].message


def test_main_sees_the_same_sources_as_the_checked_program(
    capsys: pytest.CaptureFixture[str],
) -> None:
    result = check(
        """
source('run-edition', 'Runtime reference')

@main
def read_reference():
    print(source('run-edition').title)
"""
    )
    assert result.ok
    assert not run(result)
    assert capsys.readouterr().out == "Runtime reference\n"


def test_cached_library_programs_supply_their_registered_sources() -> None:
    for _ in range(2):
        result = check(
            """
use('sources')
assert source('planck-2018-i').key == 'planck-2018-i'
"""
        )
        assert result.ok, result.problems


def test_two_loaded_programs_cannot_use_one_key_for_different_editions(tmp_path: Path) -> None:
    (tmp_path / "first_edition.totum.py").write_text(
        "source('sample-book', 'A book', edition='first')\n"
    )
    (tmp_path / "second_edition.totum.py").write_text(
        "source('sample-book', 'A book', edition='second')\n"
    )
    combined = tmp_path / "combined.totum.py"
    combined.write_text("use('first_edition')\nuse('second_edition')\n")

    result = check_file(combined)

    [problem] = result.problems
    assert problem.line == 2
    assert problem.message == "source key 'sample-book' already names A book first"
