"""Disk verdicts for explicitly opted-in, reproducible command-line checks.

A verdict is keyed by the sources of a program and of the programs it `use`s, so a changed
source is checked again. Entries are written atomically, so several writers can share a directory.
"""

import ast
import hashlib
import json
import os
import platform
import sys
from contextlib import suppress
from dataclasses import dataclass
from graphlib import TopologicalSorter
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from tempfile import NamedTemporaryFile

from totum.checking import library
from totum.checking.checker import SUFFIX, Problem
from totum.errors import ChemError
from totum.numbers import balls

# This scan rejects common external inputs and effects. Python can reach either indirectly,
# so opting in still requires programs whose result depends only on the keyed inputs.
_UNCACHED_NAMES = {
    "Record",
    "__import__",
    "breakpoint",
    "delattr",
    "eval",
    "exec",
    "getattr",
    "hash",
    "id",
    "globals",
    "input",
    "locals",
    "main",
    "open",
    "print",
    "read_csv_table",
    "read_fasta",
    "read_gene_set",
    "read_genotypes",
    "read_nist_levels",
    "record",
    "reduction",
    "setattr",
    "sorry",
    "vars",
}
_HELPERS = {
    "array",
    "bisect",
    "collections",
    "collections.abc",
    "dataclasses",
    "fractions",
    "functools",
    "itertools",
    "math",
    "operator",
    "textwrap",
    "types",
    "zlib",
}
_TOTUM_HELPERS = {
    "totum.numbers.exactness": {"integer_product", "integer_sumprod"},
    "totum.checking.library_inputs": {"check_numbers"},
    "totum.numbers.units": {"Quantity", "as_quantity", "middle"},
}


def _digest(value: object) -> str:
    return hashlib.sha256(json.dumps(value, separators=(",", ":")).encode()).hexdigest()


def _toolchain() -> str:
    """Identify the interpreter, platform, arithmetic precision, and actual checker sources."""
    package = Path(__file__).resolve().parent.parent
    try:
        release = version("totum")
    except PackageNotFoundError:
        release = None
    files = [
        (str(path.relative_to(package)), hashlib.sha256(path.read_bytes()).hexdigest())
        for path in sorted(package.rglob("*.py"))
        if path.relative_to(package).parts[0] != "lib"
    ]
    return _digest(
        (
            1,
            release,
            sys.implementation.name,
            sys.version,
            sys.flags.optimize,
            platform.platform(),
            balls.PRECISION,
            files,
        )
    )


def _uses(source: bytes) -> list[str] | None:
    """Read literal use calls, or decline code with obvious untracked inputs or effects."""
    tree = ast.parse(source.decode("utf-8"))
    calls: dict[ast.Name, str] = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "use":
            if (
                len(node.args) != 1
                or node.keywords
                or not isinstance(argument := node.args[0], ast.Constant)
                or not isinstance(argument.value, str)
            ):
                return None
            calls[node.func] = argument.value

    for node in ast.walk(tree):
        if isinstance(node, ast.keyword) and node.arg in {"sos", None}:
            return None
        if isinstance(node, ast.Name) and (
            node.id in _UNCACHED_NAMES
            or node.id.startswith("__")
            or (node.id == "use" and node not in calls)
        ):
            return None
        if isinstance(node, ast.Attribute) and (
            node.attr.startswith("_") or node.attr in _UNCACHED_NAMES | {"use"}
        ):
            return None
        if isinstance(node, ast.Import) and any(alias.name not in _HELPERS for alias in node.names):
            return None
        if isinstance(node, ast.ImportFrom):
            module = node.module or ""
            names = {alias.name for alias in node.names}
            if node.level or (
                module not in _HELPERS
                and not (module == "totum" and names == {"*"})
                and not names <= _TOTUM_HELPERS.get(module, set())
            ):
                return None
    return list(calls.values())


@dataclass(frozen=True)
class Verdict:
    """A top-level CLI summary or diagnostics, with no live Python exports."""

    summary: str
    problems: list[Problem]


type _Source = tuple[str, tuple[Path, ...]]


@dataclass(frozen=True)
class ProgramInputs:
    """Sources and resolved use edges that determine a verdict and its cache filename."""

    entry: Path
    sources: dict[Path, _Source]


class ProgramCache:
    """Read and write source-verdict files in a trusted directory."""

    def __init__(self, directory: Path) -> None:
        """Prepare this invocation to look up verdicts for its toolchain."""
        self.directory = directory
        self._checked_sources: dict[Path, _Source] = {}
        self.identity: str | None
        try:
            self.identity = _toolchain()
        except OSError:
            self.identity = None

    def inputs(self, program: Path) -> ProgramInputs | None:
        """Identify this source and the complete graph of its resolved literal uses."""
        if self.identity is None:
            return None
        sources: dict[Path, _Source] = {}
        try:
            root = program.resolve()
            pending = [root]
            while pending:
                path = pending.pop()
                if path in sources:
                    continue
                if not path.name.endswith(SUFFIX):
                    return None
                source = path.read_bytes()
                uses = _uses(source)
                if uses is None:
                    return None
                resolved = tuple(library._resolve_use(name, str(path)) for name in uses)
                sources[path] = hashlib.sha256(source).hexdigest(), resolved
                pending.extend(resolved)
            # Circular-use diagnostics depend on which program started the check.
            TopologicalSorter({path: edges for path, (_, edges) in sources.items()}).prepare()
        except ChemError, OSError, SyntaxError, UnicodeError, ValueError:
            return None
        key = _digest(
            (
                self.identity,
                str(root),
                [
                    (str(path), digest, tuple(map(str, resolved)))
                    for path, (digest, resolved) in sorted(sources.items())
                ],
            )
        )
        return ProgramInputs(self.directory / f"program-{key}.json", sources)

    def discard_stale_exports(self, inputs: ProgramInputs) -> None:
        """Clear live results if a file in this closure changed or was checked outside it."""
        if any(
            path in library._checked and self._checked_sources.get(path) != source
            for path, source in inputs.sources.items()
        ):
            library._checked.clear()
            self._checked_sources.clear()

    def confirm(self, program: Path, inputs: ProgramInputs) -> bool:
        """Associate live results with their inputs only when the graph still matches."""
        if self.inputs(program) != inputs:
            # The just-computed exports may no longer match any of the recorded inputs.
            library._checked.clear()
            self._checked_sources.clear()
            return False
        self._checked_sources.update(
            (path, source) for path, source in inputs.sources.items() if path in library._checked
        )
        return True


def read_verdict(path: Path) -> Verdict | None:
    """Read an entry only if its key and verdict data have the expected form."""
    try:
        key, summary, problems = json.loads(path.read_text(encoding="utf-8"))
    except OSError, UnicodeError, ValueError, TypeError, RecursionError:
        return None
    if key != path.name or not isinstance(summary, str) or not isinstance(problems, list):
        return None
    if not all(
        isinstance(problem, list)
        and len(problem) == 2
        and type(problem[0]) is int
        and problem[0] > 0
        and isinstance(problem[1], str)
        for problem in problems
    ):
        return None
    if (problems and not summary) or (not problems and summary.startswith("ok (")):
        return Verdict(summary, [Problem(line, message) for line, message in problems])
    return None


def write_verdict(path: Path, verdict: Verdict) -> None:
    """Publish the whole entry atomically, including with several writers."""
    temporary = None
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=path.parent, prefix=".totum-program-", delete=False
        ) as target:
            temporary = target.name
            problems = [(problem.line, problem.message) for problem in verdict.problems]
            json.dump([path.name, verdict.summary, problems], target)
            target.write("\n")
        os.replace(temporary, path)
    except OSError:
        if temporary is not None:
            with suppress(OSError):
                os.unlink(temporary)
