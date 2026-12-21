"""Keep the site's law graph aligned with the declarations checked by Totum."""

from pathlib import Path
from runpy import run_path

from totum.checking import library
from totum.checking.library import LIBRARY, check_once

_index = run_path(str(Path(__file__).parents[1] / "site/scripts/law_graph.py"))["index"]


def test_graph_follows_bound_arguments_and_qualified_names_without_running_code(
    tmp_path: Path,
) -> None:
    (tmp_path / "one.totum.py").write_text(
        'raise RuntimeError("do not execute")\n'
        'citation = "data"\n'
        '@law(fitted_on=citation + " table")\ndef fit(x): pass\n'
        "@law\ndef waiting(x): pass\n"
        "@theorem\ndef checked(): pass\n"
    )
    (tmp_path / "two.totum.py").write_text(
        'other = use("one")\n'
        '@law(source="paper")\ndef core(x): pass\n'
        "premises = [core, (other.fit, (x,)), (other.fit, (y,)), other.checked]\n"
        "@law(from_=premises)\ndef result(x): pass\n"
    )
    graph = _index(tmp_path)
    assert graph["one.waiting"]["standing"] == "unclassified"
    assert graph["one.fit"] == {"standing": "empirical", "source": "data table", "uses": []}
    assert graph["two.result"]["uses"] == ["two.core", "one.fit", "one.checked"]


def check_law_graph(roots: tuple[Path, ...]) -> None:
    """Match the site graph against checked declarations in these roots."""
    programs = {
        p.name.removesuffix(".totum.py"): check_once(p)
        for p in library._checked
        if p.is_relative_to(LIBRARY)
    }
    names = {
        id(law): f"{program}.{law.name}"
        for program, result in programs.items()
        for law in result.laws
    }
    theorem_names = {
        id(theorem): f"{program}.{theorem.name}"
        for program, result in programs.items()
        for theorem in result.theorems
    }
    expected = {}
    for root in roots:
        for law in check_once(root).laws:
            declaration = law.declaration
            uses = (
                []
                if declaration is None
                else [
                    *(names[id(one.law)] for one in declaration.applications),
                    *(theorem_names[id(one.theorem)] for one in declaration.theorems),
                ]
            )
            expected[names[id(law)]] = {
                "standing": law.standing or "unclassified",
                "source": law.source,
                "uses": list(dict.fromkeys(uses)),
            }
    root_names = {root.name.removesuffix(".totum.py") for root in roots}
    assert {k: v for k, v in _index(LIBRARY).items() if k.split(".")[0] in root_names} == expected


def test_theorem_import_and_analytic_law_bindings_replay(tmp_path: Path) -> None:
    from totum import certificates
    from totum.prover.witness.book import Book

    (tmp_path / "premise.totum.py").write_text(
        """
t = unknown("t")

@theorem
def exponential_is_positive():
    return show(exp(t) > 0)
""",
        encoding="utf-8",
    )
    program = tmp_path / "derived.totum.py"
    program.write_text(
        """
premise = use("premise")
t = premise.t
z = unknown("z")

@law(over=(t,), from_=[premise.exponential_is_positive])
def positive(t):
    "The exponential is positive."
    return exp(t) > 0

@law(over=(z,), from_=[(positive, (sin(z),))])
def positive_at_a_wave(z):
    "The exponential of a sine is positive."
    return exp(sin(z)) > 0
""",
        encoding="utf-8",
    )
    result = check_once(program)
    assert result.ok, result.problems
    book = Book()
    book.add_law(result.laws[-1])
    replayed = certificates.check(book.data())
    assert not replayed.problems
    words = dict(replayed.law_words)
    assert any("from theorem exponential_is_positive" in line for line in words["positive"])
    assert any("exp(sin(z))" in line for line in words["positive_at_a_wave"])
