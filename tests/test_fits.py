"""A fitted formula cannot be compared with data that went into it."""

from pathlib import Path
from typing import cast

import pytest

from totum import ChemError, Quantity, fit, source, theorem
from totum.numbers.tables import read_csv_table


def test_a_fit_cannot_be_tested_on_its_own_data(tmp_path: Path) -> None:
    path = tmp_path / "points.csv"
    path.write_text("x [m],y [m]\n1,2\n3,6\n", encoding="utf-8")
    data = read_csv_table(path, source("fit-test", "Fit test data"))

    @fit(using=(data["x"].cells[0], data["y"].cells[0]))
    def doubled(x: object) -> object:
        """Double the input, fitted to the first point."""
        return x * 2  # type: ignore[operator]

    with pytest.raises(ChemError, match="a fit cannot be tested on data it used"):

        @theorem
        def first_point() -> bool:
            return doubled(data["x"].cells[0]) == data["y"].cells[0]


def test_a_fit_accepts_disjoint_rows_from_the_same_source(tmp_path: Path) -> None:
    path = tmp_path / "points.csv"
    path.write_text("x [m],y [m]\n1,2\n3,6\n", encoding="utf-8")
    data = read_csv_table(path, source("fit-disjoint", "Fit test data"))

    @fit(using=(data["x"].cells[0], data["y"].cells[0]))
    def doubled(x: object) -> object:
        """Double the input, fitted to the first point."""
        return x * 2  # type: ignore[operator]

    @theorem
    def second_point() -> bool:
        return doubled(data["x"].cells[1]) == data["y"].cells[1]

    assert doubled(data["x"].cells[1]) == data["y"].cells[1]


def test_a_fit_rejects_an_arithmetic_transform_of_its_training_data(tmp_path: Path) -> None:
    path = tmp_path / "points.csv"
    path.write_text("x [m],y [m]\n1,2\n", encoding="utf-8")
    data = read_csv_table(path, source("fit-transform", "Fit test data"))

    @fit(using=(data["x"].cells[0], data["y"].cells[0]))
    def doubled(x: object) -> object:
        """Double the input, fitted to the point."""
        return x * 2  # type: ignore[operator]

    observed = cast(Quantity, data["y"].cells[0]) * 1
    with pytest.raises(ChemError, match="a fit cannot be tested on data it used"):

        @theorem
        def transformed_point() -> bool:
            return doubled(data["x"].cells[0]) == observed
