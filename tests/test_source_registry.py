"""The foundations library registers precise, structured physical references."""

from pathlib import Path

import pytest

from totum import ChemError, Source, exact, measured, quantity, source, use
from totum.checking.checker import check, check_file, run
from totum.checking.library import LIBRARY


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


def test_library_measurement_evidence_uses_the_registered_edition() -> None:
    result = check(
        """
use("sources")
radius = use("constants").earth_equatorial_radius

@theorem
def earth_radius_is_above_six_thousand_kilometres():
    return radius > quantity("6000 km")
"""
    )
    assert result.ok, result.problems
    [claim] = result.evidence
    assert {reference.key for reference in claim.sources} == {"nasa-earth-fact-sheet"}
    [reference] = claim.sources
    assert reference.url.endswith("/earthfact.html")


def test_biochemical_measurement_evidence_records_reported_conditions() -> None:
    result = check(
        """
energies = use("bioenergetics")

@theorem
def atp_hydrolysis_lowers_gibbs_energy():
    return energies.atp_split < quantity("0 kJ/mol")
"""
    )
    assert result.ok, result.problems
    [claim] = result.evidence
    assert {reference.key for reference in claim.sources} == {"equilibrator-3"}
    [context] = claim.contexts
    assert context.temperature == exact("298.15")
    assert context.ph == exact("7.5")
    assert context.organism is None


@pytest.mark.parametrize(
    ("path", "theorem", "expected_sources"),
    [
        (
            "bulk/magnetic_materials",
            "oxygen_gas_is_two_unpaired_spins",
            {"wikipedia-magnetic-susceptibility"},
        ),
        (
            "bulk/magnetic_materials",
            "manganese_and_gadolinium_salts_count_their_spins",
            {"crc-magnetic-susceptibility"},
        ),
        (
            "bulk/opposite_spins",
            "manganese_oxide_and_fluoride_have_a_larger_theta_than_their_neel_point",
            {"crc-magnetic-susceptibility"},
        ),
        (
            "bulk/semiconductors",
            "three_crystals_have_the_carriers_of_their_gaps_to_within_a_fifth_of_what_is_printed",
            {"ioffe-silicon", "ioffe-germanium", "ioffe-gaas", "uri-ele-533", "wikipedia-doping"},
        ),
        (
            "bulk/waves_of_atoms",
            "cold_diamond_holds_heat_as_the_cube_of_temperature",
            {"corruccini-gniewek-1960"},
        ),
        (
            "chemistry/solutions",
            "oxygen_in_water_follows_henry_and_dalton",
            {"openstax-chemistry-2e", "machta-hughes-1970", "usgs-twri-9-a6"},
        ),
        (
            "chemistry/solutions",
            "ions_in_dilute_salts_follow_the_limiting_law",
            {"crc-handbook-93"},
        ),
        (
            "bulk/fundamental_thermodynamics",
            "nitrogen_inversion_temperature_is_overestimated",
            {"deming-deming-1935"},
        ),
    ],
)
def test_library_theorems_keep_the_original_table_citations(
    path: str, theorem: str, expected_sources: set[str]
) -> None:
    result = check_file(LIBRARY / f"{path}.totum.py")
    assert result.ok, result.problems
    [claim] = [claim for claim in result.theorems if claim.name == theorem]
    keys = {reference.key for reference in claim.evidence.sources}
    assert expected_sources <= keys
    assert "corruccini-gniewek-1961" not in keys
