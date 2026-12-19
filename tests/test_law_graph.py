"""Keep the site's law graph aligned with the declarations checked by Totum."""

from pathlib import Path
from runpy import run_path

import pytest

from totum.library import LIBRARY, check_once

_index = run_path(str(Path(__file__).parents[1] / "site/scripts/law_graph.py"))["index"]


def test_graph_follows_bound_arguments_and_qualified_names_without_running_code(
    tmp_path: Path,
) -> None:
    (tmp_path / "one.totum.py").write_text(
        'raise RuntimeError("do not execute")\n'
        'citation = "data"\n'
        '@law(fitted_on=citation + " table")\ndef fit(x): pass\n'
        "@law\ndef waiting(x): pass\n"
    )
    (tmp_path / "two.totum.py").write_text(
        'other = use("one")\n'
        '@law(source="paper")\ndef core(x): pass\n'
        "premises = [core, (other.fit, (x,)), (other.fit, (y,))]\n"
        "@law(from_=premises)\ndef result(x): pass\n"
    )
    graph = _index(tmp_path)
    assert graph["one.waiting"]["standing"] == "unclassified"
    assert graph["one.fit"] == {"standing": "empirical", "source": "data table", "uses": []}
    assert graph["two.result"]["uses"] == ["two.core", "one.fit"]


@pytest.mark.xdist_group("library")
def test_graph_matches_the_checked_library() -> None:
    programs = {
        p.name.removesuffix(".totum.py"): check_once(p) for p in LIBRARY.rglob("*.totum.py")
    }
    names = {
        id(law): f"{program}.{law.name}"
        for program, result in programs.items()
        for law in result.laws
    }
    expected = {}
    for result in programs.values():
        for law in result.laws:
            uses = law.declaration.applications if law.declaration else ()
            expected[names[id(law)]] = {
                "standing": law.standing or "unclassified",
                "source": law.source,
                "uses": list(dict.fromkeys(names[id(application.law)] for application in uses)),
            }
    assert _index(LIBRARY) == expected
