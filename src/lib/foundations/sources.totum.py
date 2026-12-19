"""Named publications used for physical measurements.

Each name is one published edition, not a loose label. A measurement cites the source itself;
its row, table, or equation belongs in the claim that explains how that value was chosen.
"""

codata_2022 = source("nist-codata-2022")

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

ame_2020 = source(
    "ame-2020",
    "Atomic mass evaluation",
    edition="AME2020",
    year=2021,
    doi="10.1088/1674-1137/abddaf",
)

nubase_2020 = source(
    "nubase-2020",
    "NUBASE nuclear data evaluation",
    edition="NUBASE2020",
    year=2021,
    doi="10.1088/1674-1137/abddae",
)


@theorem
def codata_key_keeps_its_edition():
    """Looking up the CODATA key gives the same registered 2022 edition."""
    return source(codata_2022.key) == codata_2022


@theorem
def planck_releases_are_separate_sources():
    """The overview and cosmological-parameters papers have distinct source keys."""
    return planck_2018_i.key != planck_2018_vi.key
