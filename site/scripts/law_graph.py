"""Read law declarations for the site without executing any library programs."""

import ast
import json
from pathlib import Path
from typing import TypedDict


class Entry(TypedDict):
    """A node and the distinct premises used in its proof, in first-use order."""

    standing: str
    source: str
    uses: list[str]


class _Program:
    def __init__(self, path: Path):
        self.path = path
        self.module = path.name.removesuffix(".totum.py")
        self.theorems: set[str] = set()
        self.bindings: dict[str, ast.expr] = {}

    def _unknown(self, node: ast.AST) -> ValueError:
        return ValueError(
            f"{self.path}:{node.lineno}: cannot read law declaration {ast.unparse(node)}"
        )

    def _resolve(self, value: ast.expr) -> ast.expr:
        seen = set()
        while isinstance(value, ast.Name) and value.id in self.bindings:
            if value.id in seen:
                raise self._unknown(value)
            seen.add(value.id)
            value = self.bindings[value.id]
        return value

    def _text(self, value: ast.expr, reading: tuple[int, ...] = ()) -> str:
        value = self._resolve(value)
        if isinstance(value, ast.Constant) and isinstance(value.value, str):
            return value.value
        if (
            isinstance(value, ast.BinOp)
            and isinstance(value.op, ast.Add)
            and id(value) not in reading
        ):
            reading = (*reading, id(value))
            return self._text(value.left, reading) + self._text(value.right, reading)
        raise self._unknown(value)

    def _reference(self, value: ast.expr) -> str:
        value = self._resolve(value)
        if isinstance(value, ast.Tuple) and len(value.elts) == 2:
            value = self._resolve(value.elts[0])
        if isinstance(value, ast.Name):
            return f"{self.module}.{value.id}"
        if isinstance(value, ast.Attribute):
            base = self._resolve(value.value)
            if (
                isinstance(base, ast.Call)
                and isinstance(base.func, ast.Name)
                and base.func.id == "use"
                and len(base.args) == 1
            ):
                return f"{self._text(base.args[0])}.{value.attr}"
        raise self._unknown(value)

    def _declaration(self, decorator: ast.expr) -> Entry | None:
        head = decorator.func if isinstance(decorator, ast.Call) else decorator
        if not isinstance(head, ast.Name) or head.id != "law":
            return None
        if isinstance(decorator, ast.Call):
            for field in decorator.keywords:
                if field.arg in ("source", "fitted_on"):
                    kind = "core" if field.arg == "source" else "empirical"
                    return Entry(standing=kind, source=self._text(field.value), uses=[])
                if field.arg == "from_":
                    items = self._resolve(field.value)
                    if not isinstance(items, (ast.List, ast.Tuple)):
                        raise self._unknown(items)
                    refs = dict.fromkeys(self._reference(item) for item in items.elts)
                    return Entry(standing="derived", source="", uses=list(refs))
                if field.arg is None:
                    raise self._unknown(field.value)
        return Entry(standing="unclassified", source="", uses=[])

    def entries(self) -> dict[str, Entry]:
        """Read top-level declarations in order, as assignments can change their meaning."""
        result = {}
        tree = ast.parse(self.path.read_text(encoding="utf-8"), filename=str(self.path))
        for statement in tree.body:
            if isinstance(statement, ast.Assign):
                for target in statement.targets:
                    if isinstance(target, ast.Name):
                        self.bindings[target.id] = statement.value
            if isinstance(statement, ast.FunctionDef):
                for decorator in statement.decorator_list:
                    head = decorator.func if isinstance(decorator, ast.Call) else decorator
                    if isinstance(head, ast.Name) and head.id == "theorem":
                        self.theorems.add(f"{self.module}.{statement.name}")
                    entry = self._declaration(decorator)
                    if entry is not None:
                        result[f"{self.module}.{statement.name}"] = entry
        return result


def index(root: Path) -> dict[str, Entry]:
    """Build a graph with a checked destination for every link."""
    graph: dict[str, Entry] = {}
    theorems: set[str] = set()
    for path in sorted(root.rglob("*.totum.py")):
        program = _Program(path)
        for name, entry in program.entries().items():
            if name in graph:
                raise ValueError(f"duplicate law {name} in {path}")
            graph[name] = entry
        theorems.update(program.theorems)
    for name, entry in graph.items():
        for premise in entry["uses"]:
            if premise not in graph and premise not in theorems:
                raise ValueError(f"{name} names an unknown law or theorem {premise}")
    return graph


if __name__ == "__main__":
    print(json.dumps(index(Path(__file__).resolve().parents[2] / "src" / "lib")))
