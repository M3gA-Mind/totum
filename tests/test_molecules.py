"""Common molecules that need no definition."""

import pytest

import totum
from totum import (
    C,
    H,
    O,
    conserved,
    double,
    ethanol,
    formula,
    mass,
    molecule,
    oxygen,
    read_smiles,
    water,
    write_smiles,
)
from totum.chemistry import molecules

# Molecular formulas from PubChem, written with carbon and hydrogen first.
FORMULAS = {
    "acetic_acid": "C2H4O2",
    "acetone": "C3H6O",
    "acetylene": "C2H2",
    "ammonia": "H3N",
    "aspirin": "C9H8O4",
    "benzene": "C6H6",
    "bromine": "Br2",
    "butane": "C4H10",
    "caffeine": "C8H10N4O2",
    "carbon_dioxide": "CO2",
    "carbon_monoxide": "CO",
    "carbonic_acid": "CH2O3",
    "chlorine": "Cl2",
    "ethane": "C2H6",
    "ethanol": "C2H6O",
    "ethylene": "C2H4",
    "fluorine": "F2",
    "formaldehyde": "CH2O",
    "glucose": "C6H12O6",
    "hydrogen": "H2",
    "hydrogen_chloride": "ClH",
    "hydrogen_fluoride": "FH",
    "hydrogen_peroxide": "H2O2",
    "hydrogen_sulfide": "H2S",
    "iodine": "I2",
    "isobutane": "C4H10",
    "methane": "CH4",
    "methanol": "CH4O",
    "nitric_acid": "HNO3",
    "nitric_oxide": "NO",
    "nitrogen": "N2",
    "nitrogen_dioxide": "NO2",
    "nitrous_oxide": "N2O",
    "oxygen": "O2",
    "ozone": "O3",
    "phosphoric_acid": "H3O4P",
    "propane": "C3H8",
    "sucrose": "C12H22O11",
    "sulfur_dioxide": "O2S",
    "sulfur_trioxide": "O3S",
    "sulfuric_acid": "H2O4S",
    "urea": "CH4N2O",
    "water": "H2O",
}


def hill(name: str) -> str:
    """The formula with carbon, then hydrogen, then the rest by symbol, as PubChem writes it."""
    counts = {element.symbol: n for element, n in getattr(totum, name).atoms.items()}
    first = ["C", "H"] if "C" in counts else []
    order = [s for s in first if s in counts] + sorted(set(counts) - set(first))
    return "".join(f"{s}{counts[s] if counts[s] > 1 else ''}" for s in order)


def test_every_molecule_is_exported_and_listed_here() -> None:
    assert set(FORMULAS) == set(molecules.__all__) <= set(totum.__all__)


@pytest.mark.parametrize(("name", "formula"), FORMULAS.items())
def test_molecules_have_the_published_formula(name: str, formula: str) -> None:
    assert hill(name) == formula
    assert getattr(totum, name).charge == 0


# SMILES from PubChem, which were written by others and so check how each molecule is drawn.
SMILES = {
    "acetic_acid": "CC(=O)O",
    "acetone": "CC(=O)C",
    "acetylene": "C#C",
    "ammonia": "N",
    "aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "benzene": "C1=CC=CC=C1",
    "bromine": "BrBr",
    "butane": "CCCC",
    "caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "carbon_dioxide": "C(=O)=O",
    "carbon_monoxide": "[C-]#[O+]",
    "carbonic_acid": "C(=O)(O)O",
    "chlorine": "ClCl",
    "ethane": "CC",
    "ethanol": "CCO",
    "ethylene": "C=C",
    "fluorine": "FF",
    "formaldehyde": "C=O",
    "glucose": "C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O",
    "hydrogen": "[H][H]",
    "hydrogen_chloride": "Cl",
    "hydrogen_fluoride": "F",
    "hydrogen_peroxide": "OO",
    "hydrogen_sulfide": "S",
    "iodine": "II",
    "isobutane": "CC(C)C",
    "methane": "C",
    "methanol": "CO",
    "nitric_acid": "[N+](=O)(O)[O-]",
    "nitric_oxide": "[N]=O",
    "nitrogen": "N#N",
    "nitrogen_dioxide": "N(=O)[O]",
    "nitrous_oxide": "[N-]=[N+]=O",
    "oxygen": "O=O",
    "ozone": "[O-][O+]=O",
    "phosphoric_acid": "OP(=O)(O)O",
    "propane": "CCC",
    "sucrose": "OC[C@H]1O[C@H](O[C@]2(CO)O[C@H](CO)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O",
    "sulfur_dioxide": "O=S=O",
    "sulfur_trioxide": "O=S(=O)=O",
    "sulfuric_acid": "OS(=O)(=O)O",
    "urea": "C(=O)(N)N",
    "water": "O",
}


@pytest.mark.parametrize("name", sorted(molecules.__all__))
def test_molecules_are_drawn_as_published(name: str) -> None:
    drawn = getattr(totum, name)
    assert drawn == read_smiles(SMILES[name])
    assert read_smiles(write_smiles(drawn)) == drawn


def test_no_two_names_mean_the_same_molecule() -> None:
    assert len({getattr(totum, name) for name in molecules.__all__}) == len(molecules.__all__)


def test_they_equal_the_molecules_a_program_would_draw() -> None:
    assert water == H - O - H == molecule(O(H * 2))
    assert oxygen == O - double - O
    assert oxygen != O


def test_isomers_stay_apart() -> None:
    ether = molecule(C(H * 3) - O - C(H * 3))
    assert ethanol != ether
    assert conserved(ethanol, ether) and mass(ethanol) == mass(ether)
    assert formula(ethanol) == formula(ether) == C * 2 + H * 6 + O
    assert len({ethanol, ether, totum.butane, totum.isobutane}) == 4
