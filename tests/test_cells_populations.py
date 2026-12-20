"""Replay the shared-medium population proofs with the independent checker."""

from typing import cast

import pytest

from totum import ChemError, Quantity, certificates, quantity, theorem, use
from totum.checking.checker import check_file
from totum.checking.library import LIBRARY
from totum.numbers.tables import read_csv_table
from totum.prover.witness.book import Book


@pytest.fixture(scope="module")
def certified_claims() -> dict[str, list[list[str]]]:
    result = check_file(LIBRARY / "cells" / "cells_populations.totum.py")
    assert not result.problems
    assert not result.unproved
    book = Book()
    for claim in result.theorems:
        assert book.add(claim), claim.name
    data = book.data()
    checked = certificates.check(data)
    assert not checked.problems
    assert {name for name, _ in checked.theorems} == {claim.name for claim in result.theorems}
    return dict(checked.theorems)


def test_a_population_never_goes_negative(certified_claims: dict[str, list[list[str]]]) -> None:
    [positive] = certified_claims["a_seeded_population_stays_positive"]
    assert positive[-1] == "so, from then on: biomass > 0"
    [unseeded] = certified_claims["zero_biomass_stays_zero"]
    assert unseeded[-1].startswith("so, from then on: ")
    assert "biomass == 0" in unseeded[-1]
    assert "substrate - feed == 0" in unseeded[-1]


def test_a_population_on_a_bounded_medium_stays_bounded(
    certified_claims: dict[str, list[list[str]]],
) -> None:
    [balanced] = certified_claims["the_feed_total_is_preserved"]
    assert balanced[-1].startswith("so, from then on: ")
    assert "-biomass - substrate + feed == 0" in balanced[-1]
    [bounded] = certified_claims["a_population_on_a_bounded_medium_stays_bounded"]
    assert any("biomass changes at the rate biomass * substrate" in claim for claim in bounded)
    assert bounded[-1].startswith("so, from then on: ")
    assert "biomass >= 0 and substrate >= 0 and -biomass + feed >= 0" in bounded[-1]


def test_the_population_settles_for_both_feed_regimes(
    certified_claims: dict[str, list[list[str]]],
) -> None:
    [persists] = certified_claims["a_seeded_population_settles_above_the_threshold"]
    [washes_out] = certified_claims["a_population_washes_out_at_or_below_the_threshold"]
    for case in (persists, washes_out):
        assert "the unique forward solution from each such start continues for all time" in case
    assert persists[-1] == (
        "so, from that moment on: -biomass + (feed minus break even) + margin > 0"
        " and biomass - (feed minus break even) + margin > 0"
    )
    assert washes_out[-1] == (
        "so, from that moment on: -biomass + margin > 0 and biomass + margin > 0"
    )


@pytest.mark.parametrize(
    ("name", "day_18", "day_38"),
    [("gompertz_tumour_volume", 285, 1453), ("logistic_tumour_volume", 202, 1207)],
)
def test_tumour_fits_enforce_the_observation_window_and_mark_calibration(
    name: str, day_18: int, day_38: int
) -> None:
    model = use("cells_populations")
    curve = getattr(model, name)
    for day, lower in [(18, day_18), (38, day_38)]:
        assert (
            quantity(f"{lower} mm^3")
            < curve(quantity(f"{day} day"))
            < quantity(f"{lower + 1} mm^3")
        )
    for day in (17, 39):
        with pytest.raises(ChemError, match="from day 18 to day 38"):
            curve(quantity(f"{day} day"))

    table = read_csv_table(
        LIBRARY / "cells" / "tumour_growth_parameters.csv", "benzekry-2014-breast-growth"
    )
    with pytest.raises(ChemError, match="a fit cannot be tested on data it used"):

        @theorem
        def compares_to_its_calibration_volume() -> bool:
            return cast(Quantity, curve(quantity("18 day"))) == table.rows[0]["initial volume"]


def test_medium_rates_count_uptake_death_and_dilution() -> None:
    rates = use("cells_populations").medium_rates
    assert rates(1, 2, 3, 2, 1, 1) == (2, -2)
    assert rates(2, 0, 2, 2, 0, 1) == (-2, 2)
    assert rates(0, 3, 3, 2, 1, 1) == (0, 0)
    for args in [(-1, 2, 3, 2, 1, 1), (1, -2, 3, 2, 1, 1), (1, 2, 0, 2, 1, 1)]:
        with pytest.raises(ChemError, match="nonnegative biomass and substrate and positive feed"):
            rates(*args)
    for args in [(1, 2, 3, 0, 1, 1), (1, 2, 3, 2, -1, 1), (1, 2, 3, 2, 1, 0)]:
        with pytest.raises(ChemError, match="positive uptake and dilution and nonnegative death"):
            rates(*args)
