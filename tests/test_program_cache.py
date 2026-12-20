from pathlib import Path

import pytest

from totum.checking import library
from totum.checking import program_cache
from totum.checking.checker import Result, check_file
from totum.cli import main


def test_a_cached_verdict_is_reused_only_when_nothing_it_rests_on_changed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    lib = tmp_path / "lib"
    lib.mkdir()
    monkeypatch.setattr(library, "LIBRARY", lib)
    leaf = lib / "cache_leaf.totum.py"
    middle = tmp_path / "cache_middle.totum.py"
    root = tmp_path / "cache_root.totum.py"
    leaf.write_text("answer = 42\n")
    middle.write_text("item = use('cache_leaf')\n")
    root.write_text("item = use('cache_middle')\nassert item.item.answer == 42\n")
    arguments = ["--program-cache", str(tmp_path / "cache"), str(root)]
    checks: list[Path] = []

    def traced(path: Path) -> Result:
        checks.append(path)
        return check_file(path)

    monkeypatch.setattr(library, "check_file", traced)

    def checked(*, cached: bool, exit_code: int = 0) -> None:
        checks.clear()
        assert main(arguments) == exit_code
        assert checks == ([] if cached else [root, middle, leaf])
        output = capsys.readouterr()
        assert ("cached verdict" in output.out + output.err) == cached
        assert ("0 theorems" in output.out) == (exit_code == 0)
        assert ("this is false" in output.err) == (exit_code == 1)

    checked(cached=False)
    checked(cached=True)

    (tmp_path / "unrelated.totum.py").write_text("assert False\n")
    checked(cached=True)
    leaf.write_text("answer = 43\n")
    checked(cached=False, exit_code=1)
    checked(cached=True, exit_code=1)
    leaf.write_text("answer = 42\n")
    root.write_text("item = use('cache_middle')\nassert item.item.answer >= 42\n")
    checked(cached=False)
    checked(cached=True)

    identity = program_cache._toolchain
    monkeypatch.setattr(program_cache, "_toolchain", lambda: identity() + "changed")
    checked(cached=False)
    checked(cached=True)

    assert main(["--no-cache", *arguments]) == 0
    assert "cached verdict" not in capsys.readouterr().out

    # A new local candidate hides the library dependency even though no old source changed.
    shadow = tmp_path / leaf.name
    shadow.write_text("answer = 42\n")
    assert main(arguments) == 1
    output = capsys.readouterr()
    assert "cannot hide the library program" in output.err
    assert "cached verdict" not in output.err


def test_a_verdict_cannot_supply_exports_or_a_proof_file(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    child = tmp_path / "exports_child.totum.py"
    parent = tmp_path / "exports_parent.totum.py"
    child.write_text("answer = 42\n")
    parent.write_text("assert use('exports_child').answer == 42\n")
    cache = ["--program-cache", str(tmp_path / "cache")]
    assert main([*cache, str(child)]) == 0
    capsys.readouterr()
    assert main([*cache, str(child), str(parent)]) == 0
    output = capsys.readouterr().out
    assert "exports_child.totum.py: ok (0 theorems) [cached verdict]" in output
    assert "exports_parent.totum.py: ok (1 assertions, 0 theorems)\n" in output

    proofs = tmp_path / "proofs.json"
    assert main([*cache, "--proofs", str(proofs), str(parent)]) == 0
    output = capsys.readouterr().out
    assert "cached verdict" not in output
    assert "checked again" in output
    assert proofs.is_file()


@pytest.mark.parametrize(
    ("source", "diagnostic"),
    [
        ("from pathlib import Path\nassert Path(__file__).with_suffix('.txt').exists()\n", True),
        ("from os import path\nassert path.exists(__file__ + '.txt')\n", True),
        ("@main\ndef start():\n    print('started')\n", False),
        ("print('started')\n", False),
    ],
)
def test_programs_with_external_inputs_or_output_run_each_time(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], source: str, diagnostic: bool
) -> None:
    program = tmp_path / "effect.totum.py"
    program.write_text(source)
    cache = tmp_path / "cache"
    arguments = ["--program-cache", str(cache), str(program)]
    for _ in range(2):
        assert main(arguments) == int(diagnostic)
        output = capsys.readouterr()
        assert "cached verdict" not in output.out + output.err
        assert "this is false" in output.err if diagnostic else "started\n" in output.out
    assert not cache.exists()


def test_a_corrupt_verdict_is_checked_afresh(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program = tmp_path / "broken.totum.py"
    program.write_text("assert False\n")
    cache = tmp_path / "cache"
    arguments = ["--program-cache", str(cache), str(program)]
    assert main(arguments) == 1
    capsys.readouterr()
    [entry] = cache.iterdir()
    entry.write_text("[")
    assert main(arguments) == 1
    output = capsys.readouterr()
    assert "this is false" in output.err
    assert "cached verdict" not in output.err


def test_a_verdict_uses_the_current_dependency_bytes_even_in_one_run(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    child = tmp_path / "changed_child.totum.py"
    updater = tmp_path / "change_child.totum.py"
    parent = tmp_path / "changed_parent.totum.py"
    child.write_text("answer = 42\n")
    updater.write_text(
        f"with open({str(child)!r}, 'w') as stream:\n    stream.write('answer = 43\\n')\n"
    )
    parent.write_text("assert use('changed_child').answer == 43\n")
    cache = ["--program-cache", str(tmp_path / "cache")]

    assert main([*cache, str(child), str(updater), str(parent)]) == 0
    capsys.readouterr()
    assert main([*cache, str(parent)]) == 0
    assert "cached verdict" in capsys.readouterr().out


def test_a_verdict_keys_each_use_resolution_within_its_closure(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    first = tmp_path / "first.totum.py"
    second = tmp_path / "second.totum.py"
    first.write_text("answer = 42\n")
    second.write_text("answer = 43\n")
    left, right = (tmp_path / f"{name}.totum.py" for name in ("left_alias", "right_alias"))
    left.symlink_to(first)
    right.symlink_to(second)
    program = tmp_path / "resolution.totum.py"
    program.write_text(
        "assert use('left_alias').answer == 42\nassert use('right_alias').answer == 43\n"
    )
    arguments = ["--program-cache", str(tmp_path / "cache"), str(program)]

    assert main(arguments) == 0
    capsys.readouterr()
    left.unlink()
    right.unlink()
    left.symlink_to(second)
    right.symlink_to(first)
    assert main(arguments) == 1
    output = capsys.readouterr()
    assert "this is false" in output.err
    assert "cached verdict" not in output.out + output.err


def test_cyclic_programs_do_not_reuse_diagnostics_from_another_root(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    first = tmp_path / "cycle_first.totum.py"
    second = tmp_path / "cycle_second.totum.py"
    first.write_text("use('cycle_second')\n")
    second.write_text("use('cycle_first')\n")
    arguments = ["--program-cache", str(tmp_path / "cache")]

    assert main([*arguments, str(first), str(second)]) == 1
    capsys.readouterr()
    assert main([*arguments, str(second)]) == 1
    diagnostic = capsys.readouterr().err
    assert "cycle_second.totum.py -> cycle_first.totum.py -> cycle_second.totum.py" in diagnostic
    assert "cached verdict" not in diagnostic


def test_optional_proof_search_does_not_cache_its_verdict(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    program = tmp_path / "optional_search.totum.py"
    program.write_text(
        'x = unknown("x")\n@theorem\ndef nonnegative():\n    return show(x**2 >= 0, sos=True)\n'
    )
    cache = tmp_path / "cache"
    main(["--program-cache", str(cache), str(program)])
    capsys.readouterr()
    assert not cache.exists()


def test_a_program_reading_nist_levels_uses_the_current_file(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    data = tmp_path / "levels.csv"
    header = "Configuration,Term,J,Prefix,Level (cm-1),Suffix,Uncertainty (cm-1)\n"
    data.write_text(header + "2p6.3s,2S,1/2,,0.00,,0\n")
    program = tmp_path / "levels.totum.py"
    program.write_text(
        'table = read_nist_levels("levels.csv", source("asd-test", "ASD test"))\n'
        'assert table["Level"].cells[0].value == 0\n'
    )
    arguments = ["--program-cache", str(tmp_path / "cache"), str(program)]

    assert main(arguments) == 0
    capsys.readouterr()
    data.write_text(header + "2p6.3s,2S,1/2,,1.00,,0\n")
    assert main(arguments) == 1
    assert "this is false" in capsys.readouterr().err
