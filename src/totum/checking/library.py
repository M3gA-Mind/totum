"""Building programs on other programs, including the library of natural laws.

`use` checks another program and returns what it defines. `check_once` remembers the result
of each file until `forget` drops it. The library in `src/lib/` is reached through `use`.
"""

import sys
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

from totum.checking.checker import OLD_SUFFIX, SUFFIX, Result, _take_imports, check_file
from totum.errors import ChemError
from totum.numbers.sources import _import_sources
from totum.prover import reached, take_choices

_HERE = Path(__file__).parent.parent
"""The `totum` package folder."""
# An installed package carries the library inside it; a checkout keeps it beside the package.
LIBRARY = _HERE / "lib" if (_HERE / "lib").is_dir() else _HERE.parent / "lib"
"""The folder that holds the library of natural laws."""

_checked: dict[Path, Result] = {}
_loading: list[Path] = []
_library_files: dict[Path, bytes] = {}
"""What the library held when its programs were last looked at afresh."""
_check_seconds: dict[Path, float] = {}
"""How long each program took to check most recently, excluding its dependency checks."""
_check_dependencies: dict[Path, set[Path]] = {}
"""The resolved programs each check reached through `use`, including existing results."""
_dependency_seconds: list[float] = []


def _name(path: Path) -> str:
    return path.name.removesuffix(SUFFIX)


def check_once(path: Path) -> Result:
    """Check the program in a file, or return the result from when it was last checked.

    The command and `use` share these results, so one run checks each program only once.
    """
    path = path.resolve()
    if path in _checked:
        return _checked[path]
    if path in _loading:
        cycle = " -> ".join(p.name for p in [*_loading[_loading.index(path) :], path])
        raise ChemError(f"programs cannot use each other in a circle: {cycle}")
    _loading.append(path)
    _dependency_seconds.append(0.0)
    _check_dependencies[path] = set()
    started = perf_counter()
    try:
        result = _checked[path] = check_file(path)
    finally:
        elapsed = perf_counter() - started
        _check_seconds[path] = elapsed - _dependency_seconds.pop()
        if _dependency_seconds:
            _dependency_seconds[-1] += elapsed
        _loading.pop()
    return result


def forget(*, retain_library: bool = True) -> None:
    """Drop every result that may be out of date, so that programs which changed are checked again.

    The programs of the library use only each other. So while not one file of it has changed, been
    added, or been removed, checking them again would only repeat the same work.
    Pass `retain_library=False` to start a fresh check even in the same Python process.
    """
    global _library_files
    files = {path.resolve(): path.read_bytes() for path in LIBRARY.rglob(f"*{SUFFIX}")}
    kept = _checked if retain_library and files == _library_files else {}
    _library_files = files
    stay = {path: result for path, result in kept.items() if path in files}
    _checked.clear()
    _checked.update(stay)


def _resolve_use(name: str, caller: str | None) -> Path:
    """Resolve a use identically for live checks and verdict keys."""
    folders = [Path(caller).resolve().parent] if caller else []
    # A program beside it with the old suffix is found, and refused with the name to give it.
    candidates = [folder / f"{name}{end}" for folder in folders for end in (SUFFIX, OLD_SUFFIX)]
    local = next((path.resolve() for path in candidates if path.is_file()), None)
    library = next(
        (path.resolve() for path in sorted(LIBRARY.rglob(f"*{SUFFIX}")) if _name(path) == name),
        None,
    )
    if local is not None and library is not None and local != library:
        raise ChemError(
            f"'{local.name}' cannot hide the library program '{name}'; rename the local program"
        )
    path = local or library
    if path is None:
        raise ChemError(f"cannot find '{name}{SUFFIX}' beside this program or in the library")
    return path


def use(name: str) -> SimpleNamespace:
    """Check another program and return what it defines.

    `use("gases")` looks for `gases.totum.py` beside the program that calls it, and then
    in the library. A local program cannot have the same name as a library program. The returned
    namespace contains the public names defined by the checked program. A program with any problem
    cannot be used.
    """
    caller = sys._getframe(1).f_globals.get("__file__")
    path = _resolve_use(name, caller)
    if _loading:
        _check_dependencies[_loading[-1]].add(path)
    result = check_once(path)
    if not result.ok:
        problems = (f"{path}:{p.line}: {p.message}" for p in result.problems)
        raise ChemError("\n  ".join([f"'{name}' has problems", *problems]))
    _import_sources(result._sources)
    take_choices(result.choices)
    _take_imports(result.imports, result.outside_imports)
    reached(result.public, name)
    return result.public
