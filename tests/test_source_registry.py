"""The foundations library registers precise, structured physical references."""

from totum import Source, use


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
