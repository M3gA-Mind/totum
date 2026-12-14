"""Reading SMILES and InChI, and writing SMILES."""

from typing import Any

import pytest

from totum import (
    C,
    ChemError,
    Cl,
    F,
    H,
    N,
    Na,
    O,
    S,
    caffeine,
    clockwise,
    double,
    electron,
    ethanol,
    formula,
    ion,
    molecule,
    read_inchi,
    read_smiles,
    same_bonds,
    water,
    write_smiles,
)

# One molecule on each line, written in different ways.
SAME = [
    ["CCO", "OCC", "C(O)C", "[CH3][CH2][OH]", "C-C-O", "[H]OCC"],
    ["c1ccccc1", "C1=CC=CC=C1", "C=1C=CC=CC1", "c1:c:c:c:c:c:1", "c%10ccccc%10"],
    ["c1ccc2ccccc2c1", "C1=CC=C2C=CC=CC2=C1"],
    ["c1cc[nH]c1", "N1C=CC=C1"],
    ["O=c1cc[nH]cc1", "O=C1C=CNC=C1"],
    ["c1ccc(-c2ccccc2)cc1", "c1ccccc1c2ccccc2"],
    ["C[N+](=O)[O-]", "C[N+]([O-])=O"],
    ["[nH]1c[n+](C)cc1", "C[n+]1c[nH]cc1", "Cn1c[nH+]cc1"],
    ["N[C@@H](C)C(=O)O", "C[C@H](N)C(=O)O", "OC(=O)[C@@H](N)C", "[C@@H](C)(N)C(=O)O"],
    ["F/C=C/F", "F\\C=C\\F", "C(\\F)=C/F", "[H]/C(F)=C(\\F)[H]"],
    ["C/C=C\\C=C\\C", "C\\C=C/C=C/C"],
    ["C/1=C/CCCCCC1", "C\\1=C\\CCCCCC1", "C/1=C/CCCCCC\\1", "C1=C/CCCCCC\\1"],
    ["[2H]C", "C[2H]", "[CH3][2H]"],
    ["CS(C)=O", "C[S+](C)[O-]"],
    ["O=S(=O)(O)O", "OS(O)(=O)=O"],
    ["[CH3]", "[H][C]([H])[H]"],
]
DIFFERENT = [
    ("C1=C/CCCCCC/1", "C1=C/CCCCCC\\1"),
    ("CCO", "COC"),
    ("N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O"),
    ("F/C=C/F", "F/C=C\\F"),
    ("C/C=C\\C=C\\C", "C/C=C/C=C/C"),
    ("CC(=O)C", "CC(O)=C"),
    ("[13CH4]", "C"),
    ("C[S@](=O)CC", "C[S@@](=O)CC"),
    ("C[C@H]1CC[C@@H](C)CC1", "C[C@H]1CC[C@H](C)CC1"),
]


@pytest.mark.parametrize("ways", SAME, ids=lambda ways: ways[0])
def test_every_way_to_write_a_molecule_reads_the_same(ways: list[str]) -> None:
    first = read_smiles(ways[0])
    for text in ways:
        found = read_smiles(text)
        assert found == first
        assert hash(found) == hash(first)
        assert read_smiles(write_smiles(found)) == first


@pytest.mark.parametrize(("one", "other"), DIFFERENT)
def test_different_molecules_read_differently(one: str, other: str) -> None:
    assert read_smiles(one) != read_smiles(other)


def test_smiles_agrees_with_drawings() -> None:
    assert read_smiles("CCO") == ethanol
    assert read_smiles("[Na+]") == ion(Na, 1)
    assert read_smiles("[O-]S(=O)(=O)[O-]") == ion(
        S(double - O, double - O, O(charge=-1), O(charge=-1))
    )
    # @@ means clockwise, seen from the atom before.
    assert read_smiles("N[C@@H](C)C(=O)O") == (
        N(H * 2) - C(H, C(H * 3), turn=clockwise) - C(double - O) - O - H
    )
    assert read_smiles("F/C=C/Cl") == F - C(H) - double.trans - C(H) - Cl


def test_smiles_is_written_without_needless_brackets() -> None:
    assert write_smiles(ethanol) == "CCO"
    assert write_smiles(water) == "O"
    assert write_smiles(ion(Na, 1)) == "[Na+]"
    assert write_smiles(read_smiles("[H][H]")) == "[H][H]"


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "a SMILES is text"),
        ("[Na+].[Cl-]", "read each part between dots on its own"),
        ("C1CC", "left open"),
        ("C(C", "left open"),
        ("CC=", "left open"),
        ("C)C", "closes without opening"),
        ("C()C", "a bracket is empty"),
        ("C(=)C", "a bond leads nowhere"),
        ("=CC", "starts with a bond|has to start with an atom"),
        ("1CC", "has to start with an atom"),
        ("C==C", "two bonds follow each other"),
        ("C11", "joins an atom to itself"),
        ("C12CC12", "or to another twice"),
        ("C=1CC-1", "ring bond 1 disagree"),
        ("C/1=C/CCCCCC/1", "ring bond 1 disagree"),
        ("C*", "'\\*' starts with something it cannot hold"),
        ("C$C", "cannot hold"),
        ("[CH3:1]", "cannot hold"),
        ("F[Pt@SP1](F)(Cl)Cl", "cannot hold"),
        ("[Xx]", "there is no element Xx"),
        ("C:C", "joins two aromatic atoms"),
        ("c1cccc1", r"a hydrogen is missing, as in c1cc\[nH\]c1"),
        ("[CH2]", "does not say whether they are a pair"),
        ("C(C)(C)(C)(C)C", "C has too many bonds"),
        ("CN(=O)=O", r"give it a charge, as in C\[N\+\]\(=O\)\[O-\]"),
        ("C/C=C", "needs another one at the other end"),
        ("C/C=C(/C)/F", "on the same side of one end"),
        ("C[C@H](C)O", "means nothing"),
        ("C[N@](F)Cl", "does not keep a hand"),
    ],
)
def test_refuses_smiles_it_cannot_read_exactly(text: str, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        read_smiles(text)


@pytest.mark.parametrize("value", [molecule(C * 2 + H * 6 + O), electron])
def test_writes_only_what_has_bonds(value: Any) -> None:
    with pytest.raises(ChemError, match="as SMILES"):
        write_smiles(value)


def test_what_smiles_would_change_is_not_written() -> None:
    """Between two double bonds with sides, SMILES would give the middle one sides as well."""
    half = F - C(H) - double.trans - C(H)
    unclear = molecule(half - C(H) - double - C(H) - C(H) - double.trans - C(H) - F)
    with pytest.raises(ChemError, match="would not say exactly what is known"):
        write_smiles(unclear)
    with pytest.raises(ChemError, match="as SMILES"):
        write_smiles(molecule(C(H * 2, unpaired=2)))


# InChI and SMILES as PubChem and the official InChI program write them.
INCHI = {
    "InChI=1S/H2O/h1H2": "O",
    "InChI=1S/H2/h1H": "[H][H]",
    "InChI=1S/p+1": "[H+]",
    "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3": "CCO",
    "InChI=1S/CO/c1-2": "[C-]#[O+]",
    "InChI=1S/O3/c1-3-2": "[O-][O+]=O",
    "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)": "CC(=O)O",
    "InChI=1S/H3O4P/c1-5(2,3)4/h(H3,1,2,3,4)": "OP(=O)(O)O",
    "InChI=1S/H2O4S/c1-5(2,3)4/h(H2,1,2,3,4)": "OS(=O)(=O)O",
    "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)/p-1": "CC(=O)[O-]",
    "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1": "CC[NH3+]",
    "InChI=1S/CH3NO2/c1-2(3)4/h1H3": "C[N+](=O)[O-]",
    "InChI=1S/C5H5/c1-2-4-5-3-1/h1-5H/q-1": "C1=CC=C[CH-]1",
    "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3": (
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"
    ),
    "InChI=1S/C4H4O4/c5-3(6)1-2-4(7)8/h1-2H,(H,5,6)(H,7,8)/b2-1+": "OC(=O)/C=C/C(=O)O",
    "InChI=1S/C6H12O6/c7-1-2-3(8)4(9)5(10)6(11)12-2/h2-11H,1H2/t2-,3-,4+,5-,6-/m1/s1": (
        "C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O"
    ),
    "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1": "C[C@H](N)C(=O)O",
    "InChI=1S/C3H8OS/c1-3-5(2)4/h3H2,1-2H3/t5-/m0/s1": "C[S@](=O)CC",
    "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i1+1": "[13CH3]CO",
    "InChI=1S/CH4O/c1-2/h2H,1H3/i1D2": "[2H]C([2H])O",
}


@pytest.mark.parametrize(("inchi", "smiles"), INCHI.items())
def test_inchi_and_smiles_agree(inchi: str, smiles: str) -> None:
    assert read_inchi(inchi) == read_smiles(smiles)


def test_an_unstated_side_stays_unstated() -> None:
    found = read_inchi("InChI=1S/C2H2F2/c3-1-2-4/h1-2H/b2-1?")
    assert same_bonds(found, read_smiles("F/C=C/F"))
    assert write_smiles(found) == "C(=CF)F"


ETHANE = "InChI=1S/C2H6/c1-2/h1-2H3"


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("CCO", "starts with InChI=1S/"),
        ("InChI=1S/CH4N2O/c2-1(3)4/h(H4,2,3,4)", "does not say which atoms some hydrogens are on"),
        ("InChI=1S/NO/c1-2", "draw it with unpaired="),
        ("InChI=1S/CH2/h1H2", "draw it with unpaired="),
        ("InChI=1S/C4H8/c1-3-4-2/h1-4H2", "draw it with unpaired="),
        ("InChI=1S/2H2O/h2*1H2", "not that of one substance"),
        ("InChI=1S/ClH.Na/h1H;/q;+1/p-1", "not that of one substance"),
        ("InChI=1S/Cl2Fe/c1-3-2", "does not keep the bonds of metals such as Fe"),
        ("InChI=1S/Xx/h1H", "there is no element Xx"),
        ("InChI=1S/C2H6/c1-2/h1-2H2", "do not place the 6 hydrogens"),
        ("InChI=1S/C2H6/c1-3/h1-2H3", "there is no atom 3"),
        ("InChI=1S/C2H6/h1-2H3", "joined to nothing"),
        ("InChI=1S/C2H6/c1-1-2/h1-2H3", "joins two atoms twice, or one to itself"),
        ("InChI=1S/C2H6/c1;2/h1-2H3", "the layer '/c1;2' is not supported"),
        ("InChI=1S/C2H6/c1-2)/h1-2H3", "is not supported"),
        ("InChI=1S/C2H6/c1-2/h1-2Q3", "is not supported"),
        (ETHANE + "/q+x", "is not a charge"),
        (ETHANE + "/f/h1H", "the layer '/f' is not supported"),
        (ETHANE + "/t1*", "is not supported"),
        (ETHANE + "/t1-/m2", "is not supported"),
        (ETHANE + "/t1-/m0/s2", "only relative to itself"),
        (ETHANE + "/t1-/m0/s1", "means nothing"),
        (ETHANE + "/i1", "the isotopes '1' are not supported"),
        (ETHANE + "/i1D4", "more deuterium than hydrogen"),
        (ETHANE + "/i1D/t1-", "the layer '/t1-' is not supported"),
    ],
)
def test_refuses_inchi_it_cannot_read_exactly(text: str, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        read_inchi(text)


def test_a_long_chain_is_compared_quickly() -> None:
    assert read_smiles("C" * 600 + "O") == read_smiles("O" + "C" * 600)
    assert formula(caffeine) == C * 8 + H * 10 + N * 4 + O * 2


def test_many_groups_that_could_be_swapped_are_no_obstacle() -> None:
    """Each valine has two alike methyl groups, so there are 2 ** 150 ways to pair them up."""
    protein = "N[C@@H](C(C)C)C(=O)" * 150 + "O"
    mirrored = protein.replace("@@", "@", 1)
    assert read_smiles(protein) == read_smiles(protein)
    assert read_smiles(protein) != read_smiles(mirrored)


def test_an_inchi_too_large_to_work_out_is_refused() -> None:
    order = "-".join(map(str, [*range(1, 1001, 2), *range(1000, 0, -2)]))
    with pytest.raises(ChemError, match="too large"):
        read_inchi(f"InChI=1S/C1000H2002/c{order}/h3-1000H2,1-2H3")
