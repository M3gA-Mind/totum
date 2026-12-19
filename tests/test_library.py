import ast
import json
import math
import subprocess
import sys
from graphlib import TopologicalSorter
from pathlib import Path
from types import SimpleNamespace
from typing import Any, cast

import pytest

from totum import (
    ChemError,
    Fe,
    H,
    He,
    N,
    O,
    acetylene,
    ammonia,
    carbon_monoxide,
    certificates,
    exact,
    hydrogen,
    law,
    library,
    nitrogen,
    oxygen,
    quantity,
    reaction,
    use,
)
from totum.checker import _allows_import, check, check_file
from totum.cli import main
from totum.library import LIBRARY, check_once
from totum.witness import Book

HEADER = "from totum import *\n"


def test_library_imports_only_the_allowlist() -> None:
    """Check import statements even in functions that the checked cases do not run."""
    root = Path(__file__).resolve().parents[1]
    outside = []
    for folder in ("src/lib", "examples"):
        programs = sorted((root / folder).rglob("*.totum.py"))
        assert programs, folder
        for path in programs:
            for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"), filename=str(path))):
                if isinstance(node, ast.Import):
                    allowed = all(_allows_import(name.name) for name in node.names)
                elif isinstance(node, ast.ImportFrom):
                    allowed = not node.level and _allows_import(
                        node.module or "", tuple(name.name for name in node.names)
                    )
                else:
                    continue
                if not allowed:
                    outside.append(f"{path.relative_to(root)}:{node.lineno}: {ast.unparse(node)}")
    assert not outside, "imports outside the allowlist:\n" + "\n".join(outside)


@pytest.mark.xdist_group("library")
def test_the_whole_library_checks_with_no_step_missing_and_its_proofs_checked_again(
    capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    """As CI wants it: nothing unfinished, and each proof about every case checked from its file."""
    proofs = tmp_path / "proofs.json"
    assert main(["--no-sorry", "--proofs", str(proofs), str(LIBRARY)]) == 0
    printed = capsys.readouterr().out
    assert "conservation.totum.py: ok (3 laws, " in printed
    assert f"{proofs}: ok (" in printed


@pytest.mark.xdist_group("library")
def test_every_library_program_is_tested_by_theorems() -> None:
    programs = sorted(LIBRARY.rglob("*.totum.py"))
    assert programs
    for path in programs:
        result = check_once(path)
        assert result.theorems, path.name
        assert not result.outside_imports, (path, sorted(result.outside_imports))


@pytest.mark.xdist_group("library")
@pytest.mark.parametrize(
    ("path", "names"),
    [
        ("bulk/diffusion", {"the_cloud_solves_the_diffusion_equation_everywhere"}),
        (
            "chemistry/kinetics",
            {
                "zero_order_concentration_is_linear",
                "first_and_second_order_concentrations_obey_their_rates",
                "third_order_concentration_obeys_its_rate",
                "a_fixed_partner_gives_the_bimolecular_rate_at_every_time",
            },
        ),
        ("nuclei/decay", {"exponential_decay_has_its_rate_at_every_time"}),
        (
            "chemistry/electrochemistry",
            {
                "cell_voltage_falls_as_the_reaction_quotient_rises",
                "cell_voltage_is_zero_exactly_at_equilibrium",
            },
        ),
        ("genetics/dna_melting", {"more_strands_melt_higher"}),
        ("genetics/jukes_cantor", {"transition_probabilities_obey_the_forward_equation"}),
        (
            "life/membrane_transport",
            {
                "gates_stay_between_zero_and_one",
                "ghk_voltage_follows_the_weighted_concentrations",
            },
        ),
    ],
)
def test_library_models_have_replayable_universal_proofs(path: str, names: set[str]) -> None:
    result = check_once(LIBRARY / f"{path}.totum.py")
    assert not result.problems
    book = Book()
    for theorem in result.theorems:
        if theorem.name in names:
            assert book.add(theorem), theorem.name
    checked = certificates.check(book.data())
    assert not checked.problems
    assert {name for name, _ in checked.theorems} == names


def test_one_layer_greenhouse_at_most_doubles_t4() -> None:
    result = check_file(LIBRARY / "earth" / "greenhouse.totum.py")
    assert not result.problems
    [proved] = [
        theorem
        for theorem in result.theorems
        if theorem.name == "one_layer_greenhouse_at_most_doubles_t4"
    ]
    book = Book()
    assert book.add(proved), "the one-layer bound must have a proof for every case"
    checked = certificates.check(book.data())
    assert not checked.problems
    [(name, statements)] = checked.theorems
    assert name == proved.name

    given_range = "given: emission >= 0 and absorptivity >= 0 and -absorptivity + 1 >= 0"
    # Replay the two nonnegative gaps, ground minus emission and twice emission minus ground.
    assert [
        given_range,
        "so: (1/2) * emission * absorptivity * (1 / (-(1/2) * absorptivity + 1)) >= 0",
    ] in statements
    assert [
        given_range,
        "so: -emission * absorptivity * (1 / (-(1/2) * absorptivity + 1))"
        " + emission * (1 / (-(1/2) * absorptivity + 1)) >= 0",
    ] in statements


def _library_replay_partitions(profile_path: Path, count: int) -> list[list[str]]:
    """Balance replay roots by the measured cost of each root's complete `use` closure."""
    profile: dict[str, Any] = json.loads(profile_path.read_text(encoding="utf-8"))
    actual = {path.relative_to(LIBRARY).as_posix() for path in LIBRARY.rglob("*.totum.py")}
    assert set(profile) == actual, "the measured profile must name every current library program"
    assert 1 <= count <= len(profile), "the partition count must fit the measured program set"
    seconds: dict[str, float] = {}
    dependencies: dict[str, list[str]] = {}
    for name, entry in profile.items():
        assert isinstance(entry, dict) and set(entry) == {"seconds", "dependencies"}, name
        elapsed = entry["seconds"]
        uses = entry["dependencies"]
        assert type(elapsed) in (int, float) and math.isfinite(elapsed) and elapsed >= 0, name
        assert isinstance(uses, list) and all(
            type(use) is str and use in profile for use in uses
        ), name
        seconds[name] = float(elapsed)
        dependencies[name] = uses
    TopologicalSorter(dependencies).prepare()

    closures: dict[str, set[str]] = {}
    for root in profile:
        found = {root}
        pending = [root]
        while pending:
            for dependency in dependencies[pending.pop()]:
                if dependency not in found:
                    found.add(dependency)
                    pending.append(dependency)
        closures[root] = found

    roots: list[set[str]] = [set() for _ in range(count)]
    included: list[set[str]] = [set() for _ in range(count)]

    def cost(names: set[str]) -> float:
        return math.fsum(seconds[name] for name in sorted(names))

    # Largest isolated closures go first. Add each root to the partition whose checked closure
    # would be lightest, counting a dependency once per fresh process.
    ordered = sorted(profile, key=lambda name: (-cost(closures[name]), name))
    for root in ordered:
        partition = min(
            range(count),
            key=lambda part: (cost(included[part] | closures[root]), len(roots[part]), part),
        )
        roots[partition].add(root)
        included[partition].update(closures[root])
    return [sorted(part) for part in roots]


def test_zero_profile_times_still_give_each_partition_a_replay_root(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    names = ["one.totum.py", "two.totum.py"]
    for name in names:
        (tmp_path / name).touch()
    profile = tmp_path / "profile.json"
    profile.write_text(json.dumps({name: {"seconds": 0, "dependencies": []} for name in names}))
    monkeypatch.setattr(sys.modules[__name__], "LIBRARY", tmp_path)

    assert _library_replay_partitions(profile, len(names)) == [[name] for name in names]


def test_library_proof_replay_partition(
    library_replay_partition: int, pytestconfig: pytest.Config, tmp_path: Path
) -> None:
    """Replay this part's theorems in a fresh process, with each root's full dependency closure."""
    profile = pytestconfig.getoption("--library-replay-profile")
    assert profile is not None
    count = pytestconfig.getoption("--library-replay-partitions")
    partitions = _library_replay_partitions(profile, count)
    roots = partitions[library_replay_partition]
    proofs = tmp_path / f"library-part-{library_replay_partition + 1}-of-{count}.json"
    programs = [str(LIBRARY / name) for name in roots]
    result = subprocess.run(
        [sys.executable, "-m", "totum", "--no-sorry", "--proofs", str(proofs), *programs],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    lines = result.stdout.splitlines()
    assert all(any(line.startswith(f"{program}: ok (") for line in lines) for program in programs)
    assert any(line.startswith(f"{proofs}: ok (") and "checked again" in line for line in lines)


def test_use_shares_what_a_program_defines() -> None:
    conservation = use("conservation")
    assert "atoms_are_conserved" in vars(conservation)
    assert not any(name.startswith("_") for name in vars(conservation))
    assert use("conservation") is conservation


def test_chemical_conservation_laws_explain_their_model_domain() -> None:
    conservation = use("conservation")

    assert all(
        law.always
        for law in (
            conservation.atoms_are_conserved,
            conservation.charge_is_conserved,
            conservation.mass_is_conserved,
        )
    )


def test_use_finds_a_program_beside_the_caller(tmp_path: Path) -> None:
    (tmp_path / "old_numbers.chem.py").write_text(HEADER)
    program = tmp_path / "main.totum.py"
    program.write_text(HEADER + "use('old_numbers')\n")
    [problem] = check_file(program).problems
    rename = (
        "programs end in '.totum.py' now: rename 'old_numbers.chem.py' to 'old_numbers.totum.py'"
