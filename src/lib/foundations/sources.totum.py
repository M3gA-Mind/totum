"""Named publications used for physical measurements.

Each name is one published edition, not a loose label. A measurement cites the source itself;
its row, table, or equation belongs in the claim that explains how that value was chosen.
"""

codata_2022 = source(
    "nist-codata-2022",
    "CODATA recommended values",
    year=2022,
    url="https://physics.nist.gov/cuu/Constants",
)

planck_2018_i = source(
    "planck-2018-i",
    "Planck 2018 results I",
    year=2020,
    doi="10.1051/0004-6361/201833880",
)

planck_2018_vi = source(
    "planck-2018-vi",
    "Planck 2018 results VI",
    year=2020,
    doi="10.1051/0004-6361/201833910",
)


@theorem
def codata_key_keeps_its_edition():
    """Looking up the CODATA key gives the same registered 2022 edition."""
    return (
        source(
            "nist-codata-2022",
            "CODATA recommended values",
            year=2022,
            url="https://physics.nist.gov/cuu/Constants",
        )
        == codata_2022
    )


@theorem
def planck_releases_are_separate_sources():
    """The overview and cosmological-parameters papers have distinct source keys."""
    return planck_2018_i.key != planck_2018_vi.key
