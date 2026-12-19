import os
from pathlib import Path
import pytest
from conftest import Tried
from totum.library import LIBRARY, check_once
import test_world as w

SCOPE = os.environ["SCOPE"].split(",")


@pytest.mark.xdist_group("library")
def test_scope(tried_by_the_library: Tried) -> None:
    bad = []
    for path in sorted(LIBRARY.rglob("*.totum.py")):
        if path.stem.removesuffix(".totum") not in SCOPE:
            continue
        result = check_once(path)
        if not result.ok:
            bad.append(("problems", path.stem, result.problems))
            continue
        for law in result.laws:
            file = law.test.__code__.co_filename
            if law.when is None or Path(file).resolve() != path.resolve():
                continue
            if law.name not in os.environ["LAWS"].split(","):
                continue
            row = [
                f"`{law.name}`",
                f"`{path.stem.removesuffix('.totum')}`",
                w.first_paragraph(law.when.__doc__),
            ]
            if row not in w.RANGES:
                bad.append(("row", row))
            if tried_by_the_library[file, law.name] != {True, False}:
                bad.append(("sides", law.name, tried_by_the_library[file, law.name]))
    assert not bad, "\n".join(map(str, bad))
