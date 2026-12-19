"""CSV tables keep units, bounds, and citations attached to their cells."""

from pathlib import Path
from typing import cast

import pytest

from totum import ChemError, Quantity, Source, source, use
from totum.tables import Table, read_csv_table


def test_read_csv_table_keeps_units_bounds_text_and_sources(tmp_path: Path) -> None:
    citation = source("table-test", "A test table")
    path = tmp_path / "values.csv"
    path.write_text("mass [kg],name [text]\n1.20(3),sample\n2,other\n", encoding="utf-8")

    table = read_csv_table(path, citation)

    assert isinstance(table, Table)
    assert table.names == ("mass", "name")
    assert cast(Quantity, table["mass"].cells[0]).show("kg") == "1.2 ± 0.091 kg"
    assert cast(Quantity, table["mass"].cells[1]).to("kg") == 2
    assert table["name"].cells == ("sample", "other")
    assert cast(Quantity, table.rows[0]["mass"]).sources == frozenset({citation})
    assert table.sources == frozenset({citation})


def test_a_table_refuses_a_cell_without_a_unit(tmp_path: Path) -> None:
    path = tmp_path / "values.csv"
    path.write_text("mass, count [1]\n1, 2\n", encoding="utf-8")

    with pytest.raises(ChemError, match="write each heading as 'name \\[unit\\]'"):
        read_csv_table(path, Source("test", "Test"))


@pytest.mark.parametrize(
    ("contents", "message"),
    [
        ("mass [kg],name [text]\n1\n", "has 1 cells, but the header has 2"),
        ("mass [kg]\nnot-a-number\n", "cannot read 'not-a-number kg' as a number with a unit"),
        ("mass [unknown]\n1\n", "unknown unit 'unknown'"),
        ("mass [kg],mass [m]\n1,2\n", "column names must be unique"),
        ('mass [kg]\n"1.2', "cannot read CSV"),
    ],
)
def test_a_table_refuses_bad_csv_data(tmp_path: Path, contents: str, message: str) -> None:
    path = tmp_path / "values.csv"
    path.write_text(contents, encoding="utf-8")

    with pytest.raises(ChemError, match=message):
        read_csv_table(path, Source("test", "Test"))


def test_a_measured_column_needs_a_source(tmp_path: Path) -> None:
    path = tmp_path / "values.csv"
    path.write_text("mass [kg]\n1.2(3)\n", encoding="utf-8")

    with pytest.raises(ChemError, match="no source was given for 'mass'"):
        read_csv_table(path, {})


def test_nuclides_from_the_data_file_match_the_old_table() -> None:
    nuclides = use("nuclides")

    assert len(nuclides.nuclides()) == 3340
    neutron = nuclides.nuclide(0, 1)
    assert neutron.name == "n-1"
    assert neutron.half_life.show("s") == "609.8 ± 1.9 s"
    assert neutron.half_life.sources == frozenset(
        {
            Source(
                "nubase-2020",
                "NUBASE nuclear data evaluation",
                edition="NUBASE2020",
                year=2021,
                doi="10.1088/1674-1137/abddae",
            )
        }
    )
    hydrogen = nuclides.nuclide(1, 1)
    assert hydrogen.daltons.show("") == "1.007825032 ± 1.5e-10"
    assert hydrogen.daltons.sources == frozenset(
        {
            Source(
                "ame-2020",
                "Atomic mass evaluation",
                edition="AME2020",
                year=2021,
                doi="10.1088/1674-1137/abddaf",
            )
        }
    )
    assert nuclides.nuclide(6, 12).daltons == 12
