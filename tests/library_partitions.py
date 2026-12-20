"""Schedule library roots using the measured cost of their dependency closures."""

import ast
import json
import math
from collections import Counter
from pathlib import Path
from typing import Any

from totum.checking.checker import SUFFIX
from totum.checking.library import LIBRARY

PROFILE = Path(__file__).with_name("library-profile.json")


def library_partitions(
    profile_path: Path, count: int
) -> tuple[tuple[tuple[Path, ...], float], ...]:
    """Return each partition's roots and the estimated cost of checking its closure."""
    profile: dict[str, Any] = json.loads(profile_path.read_text(encoding="utf-8"))
    files = sorted(LIBRARY.rglob(f"*{SUFFIX}"))
    actual = {path.relative_to(LIBRARY).as_posix(): path for path in files}
    paths: dict[str, Path] = {}
    for path in files:
        paths.setdefault(path.name.removesuffix(SUFFIX), path)
    assert 1 <= count <= len(actual), "the partition count must fit the library"
    seconds = {name: profile.get(name, {}).get("seconds", 1.0) for name in actual}
    dependencies: dict[str, set[str]] = {}
    for name, path in actual.items():
        observed = profile.get(name, {}).get("dependencies", [])
        # New and edited programs contribute literal calls immediately. The last measured profile
        # also accounts for calls made indirectly during checking.
        literal = {
            paths[node.args[0].value].relative_to(LIBRARY).as_posix()
            for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "use"
            and node.args
            and isinstance(node.args[0], ast.Constant)
            and isinstance(node.args[0].value, str)
            and node.args[0].value in paths
        }
        dependencies[name] = (literal | (set(observed) & actual.keys())) - {name}

    closures: dict[str, set[str]] = {}
    for root in actual:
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
    ordered = sorted(actual, key=lambda name: (-cost(closures[name]), name))
    for root in ordered:
        partition = min(
            range(count),
            key=lambda part: (cost(included[part] | closures[root]), len(roots[part]), part),
        )
        roots[partition].add(root)
        included[partition].update(closures[root])
    # The greedy pass cannot see later overlap. Move roots when that improves the
    # slowest partition, or avoids duplicated checking at the same maximum cost.
    counts = [Counter(name for root in part for name in closures[root]) for part in roots]
    loads = [cost(set(counter)) for counter in counts]

    def score(loads: list[float]) -> tuple[float, float]:
        return round(max(loads), 6), round(math.fsum(loads), 6)

    while True:
        best = score(loads)
        move: tuple[str, int, int] | None = None
        for origin, members in enumerate(roots):
            if len(members) == 1:
                continue
            for root in sorted(members):
                needed = closures[root]
                saved = cost({name for name in needed if counts[origin][name] == 1})
                for target in range(count):
                    if target == origin:
                        continue
                    added = cost(needed - counts[target].keys())
                    proposed = loads.copy()
                    proposed[origin] -= saved
                    proposed[target] += added
                    if score(proposed) < best:
                        best = score(proposed)
                        move = root, origin, target
        if move is None:
            break
        root, origin, target = move
        roots[origin].remove(root)
        roots[target].add(root)
        counts[origin].subtract(closures[root])
        counts[origin] = +counts[origin]
        counts[target].update(closures[root])
        loads[origin] = cost(set(counts[origin]))
        loads[target] = cost(set(counts[target]))
    return tuple(
        (tuple(actual[name] for name in sorted(part)), load)
        for part, load in zip(roots, loads, strict=True)
    )
