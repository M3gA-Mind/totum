"""Claims that a search proposes, the questions that judge them, and the record of their fate."""

import json
from collections.abc import Callable, Mapping
from pathlib import Path

import pytest

from totum import ChemError, Question, Record, exact, measured, quantity, question, source, sqrt
from totum.checking.checker import check, check_file, run
from totum.checking.library import forget
from totum.cli import main
from totum.search.claims import read_claim
from totum.search.records import record

PROGRAM = """from totum import *

@question(holds=["total <= count**2"], fails=["total >= count**2"])
def sums():
    "How large is the sum of the first whole numbers?"
    return {f"up to {n}": {"count": n, "total": n * (n + 1) / 2} for n in range(1, 9)}

tried = record(sums, "sums.jsonl")

@main
def search():
    for guess in ("total <= 2 * count", "2 * total == count**2 + count", "total <= 5 * count"):
        tried.try_claim(guess)
    tried.note("2 * total == count**2 + count", "known", where="school")
    print(tried)
"""


def sums() -> Mapping[str, Mapping[str, object]]:
    """How large is the sum of the first whole numbers?"""
    return {f"up to {n}": {"count": n, "total": n * (n + 1) // 2} for n in range(1, 9)}


def asked(
    cases: Callable[[], Mapping[str, Mapping[str, object]]] = sums,
    holds: str = "total <= count**2",
    fails: str = "total >= count**2",
) -> Question:
    return question(holds=[holds], fails=[fails])(cases)


def kept(path: Path, *lines: Mapping[str, object]) -> Path:
    file = path / "sums.jsonl"
    written = [json.dumps({"question": "sums", **line}) + "\n" for line in lines]
    file.write_text("".join(written), encoding="utf-8")
    return file


# Claims.


@pytest.mark.parametrize(
    ("text", "written"),
    [
        ("b >= a", "a <= b"),
        ("a + a <= 2 * b", "a <= b"),
        ("a / 2 - b / 3 < 1", "3 * a < 6 + 2 * b"),
        ("(a + b)**2 <= 0", "2 * a * b + a**2 + b**2 <= 0"),
        ("b == a", "b == a"),
        ("-a <= -3", "3 <= a"),
        ("a**0 + a > 2", "1 < a"),
    ],
)
def test_claims_that_say_the_same_are_written_the_same(text: str, written: str) -> None:
    assert str(read_claim(text)) == written
    assert read_claim(written) == read_claim(text)


def test_an_equation_is_the_same_both_ways() -> None:
    assert read_claim("a == b") == read_claim("b == a") == read_claim("2 * a - 2 * b == 0")


@pytest.mark.parametrize(
    "text",
    [
        "__import__('os').system('true') <= a",
        "a.real <= b",
        "a[0] <= b",
        "(lambda: a)() <= b",
        "[a for a in b] <= b",
        "'a' <= b",
        "True <= a",
        "(a if b else a) <= b",
        "a % 2 <= b",
        "(a := 1) <= b",
    ],
)
def test_a_claim_cannot_hold_code(text: str) -> None:
    with pytest.raises(ChemError, match="a claim holds names, whole numbers"):
        read_claim(text)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("a <=", "cannot read the claim"),
        ("a", "compares two sides once"),
        ("a <= b <= 2", "compares two sides once"),
        ("a != b", "uses <=, <, >=, >, or =="),
        ("a <= 0.5 * b", "0.5 in .* is a rounded float; write a fraction"),
        ("a <= 1 / b", "divides by b, which could be zero"),
        ("a <= b / (2 - 2)", "divides by zero"),
        ("a <= b**-1", "a whole number from 0 to 12"),
        ("a <= b**99999999", "a whole number from 0 to 12"),
        ("a <= b**12 * a", "powers up to 12"),
        ("a <= ((2**12)**12)**12", "numbers of 512 bits"),
        ("a <= (a + b + c + d + e + f)**12", "at most 200 terms"),
        ("a * (b + c + d + e + f + g)**3 * 987654321 <= 0", "once it is multiplied out"),
        ("a + 1 <= a + 2", "the same for every case"),
        ("a <= " + "b" * 500, "at most 500 characters"),
        ("-" * 450 + "a <= b", "|"),
    ],
)
def test_what_a_claim_cannot_be_is_refused_with_a_reason(text: str, message: str) -> None:
    if message == "|":  # Deep, but harmless: it is either read or refused, and never breaks.
        assert read_claim(text) == read_claim("a <= b")
        return
    with pytest.raises(ChemError, match=message):
        read_claim(text)


# Questions.


def test_one_case_is_enough_to_reject_and_is_the_reason() -> None:
    verdict = asked().judge("total <= 2 * count")
    assert (verdict.fate, verdict.case) == ("rejected", "up to 4")
    assert str(verdict) == "total <= 2 * count: rejected by up to 4, where count = 4, total = 10"


def test_a_claim_that_no_case_breaks_holds_in_these_cases() -> None:
    assert str(asked().judge("total >= count")) == "count <= total: holds in all 8 cases"


def test_bounds_that_overlap_leave_a_claim_undecided() -> None:
    def roots() -> Mapping[str, Mapping[str, object]]:
        """How large is a root?"""
        return {"two": {"x": exact(2), "root": sqrt(2)}, "five": {"x": exact(3), "root": sqrt(5)}}

    asks = asked(roots, "root <= x", "root >= x")
    verdict = asks.judge("root**2 >= x")
    assert (verdict.fate, verdict.case) == ("undecided", "two")
    assert "where the sides differ by" in verdict.why
    # A later case that surely breaks the claim still decides it.
    assert asks.judge("root**2 == x").case == "five"


def test_a_claim_whose_units_do_not_fit_is_rejected() -> None:
    def rods() -> Mapping[str, Mapping[str, object]]:
        """How do the sizes of a rod go together?"""
        return {"short": {"length": quantity("1 m"), "area": quantity("2 m^2")}}

    asks = asked(rods, "length**2 <= area", "length**2 >= area")
    assert "rejected by its units" in str(asks.judge("length <= area"))
    assert asks.judge("length <= 3").fate == "rejected"


def test_a_question_must_tell_true_from_false() -> None:
    with pytest.raises(ChemError, match="cannot be trusted: 'total <= count' should be found to"):
        asked(holds="total <= count")
    with pytest.raises(ChemError, match="'total >= count' should be rejected, but is holds"):
        asked(fails="total >= count")
    with pytest.raises(ChemError, match="known to hold and one that is known to fail"):
        question(holds=[], fails=["total >= count**2"])(sums)


@pytest.mark.parametrize(
    ("cases", "message"),
    [
        ({}, "needs cases"),
        ({"one": 1}, "a name and numbers for each case"),
        ({"one": {"a": 0.5}}, "'a' of one .* is not an exact number"),
        ({"one": {"a b": 1}}, "not a name that a claim can use"),
        ({"one": {"lambda": 1}}, "not a name that a claim can use"),
        ({"one": {}}, "has other numbers"),
        ({"one": {"a": 1}, "two": {"b": 1}}, "two .* has other numbers"),
        ({"one": {"a": 1}, "two": {"a": quantity("1 m")}}, "another unit"),
    ],
)
def test_the_cases_of_a_question_must_be_alike(cases: object, message: str) -> None:
    def odd() -> Mapping[str, Mapping[str, object]]:
        """What is this?"""
        return cases  # type: ignore[return-value]

    with pytest.raises(ChemError, match=message):
        asked(odd, "a <= 1", "a > 1")


def test_a_question_needs_to_be_asked_in_words() -> None:
    def silent() -> Mapping[str, Mapping[str, object]]:
        return sums()

    with pytest.raises(ChemError, match="needs a docstring that asks it"):
        asked(silent)


def test_a_claim_can_only_speak_of_what_the_question_lists() -> None:
    with pytest.raises(ChemError, match="has no mass; a claim can speak of count, total"):
        asked().judge("mass <= count")


def test_shuffling_breaks_the_links_and_keeps_the_numbers() -> None:
    asks = asked()
    mixed = asks.shuffled(seed=1)
    for name in asks.names:
        numbers = [sorted(row[name].value for row in q.cases.values()) for q in (asks, mixed)]
        assert numbers[0] == numbers[1]
    assert asks.judge("2 * total == count**2 + count").fate == "holds"
    assert mixed.judge("2 * total == count**2 + count").fate == "rejected"
    assert mixed.judge("total <= 36").fate == "holds"  # This never spoke of a link.
    assert mixed.cases == asks.shuffled(seed=1).cases != asks.shuffled(seed=2).cases


# Records.


def test_every_claim_is_kept_and_counted_once(tmp_path: Path) -> None:
    file = tmp_path / "sums.jsonl"
    tried = Record(asked(), file)
    assert str(tried) == "0 claims tried: 0 rejected, 0 undecided, 0 hold"
    for guess in ("total <= 2 * count", "2 * count >= total", "total >= count"):
        tried.try_claim(guess)
    assert str(tried) == "2 claims tried: 1 rejected, 0 undecided, 1 holds"
    assert [json.loads(line) for line in file.read_text().splitlines()] == [
        {
            "question": "sums",
            "claim": "total <= 2 * count",
            "fate": "rejected",
            "case": "up to 4",
        },
        {"question": "sums", "claim": "count <= total", "fate": "holds"},
    ]
    before = file.read_text()
    again = Record(asked(), file)
    again.try_claim("total >= count")
    assert len(again) == 2
    assert file.read_text() == before


def test_a_record_is_judged_again_and_never_believed(tmp_path: Path) -> None:
    file = kept(
        tmp_path,
        {"claim": "total <= 2 * count", "fate": "holds"},
        {"claim": "count <= total", "fate": "rejected", "case": "up to 2"},
        {"claim": "total <= 3 * count", "fate": "rejected", "case": "up to 7"},
    )
    tried = Record(asked(), file)
    assert tried["total <= 2 * count"].verdict.fate == "rejected"
    assert (
        tried["total <= 3 * count"].verdict.case == "up to 7"
    )  # And not the first that breaks it.
    assert tried.problems == [
        "total <= 2 * count is recorded as 'holds', but now it is "
        "rejected by up to 4, where count = 4, total = 10",
        "count <= total is recorded as 'rejected', but now it is holds in all 8 cases",
    ]
    for entry in tried:
        tried.try_claim(entry.verdict.claim)
    assert tried.problems == Record(asked(), file).problems == []


def test_two_records_are_joined_by_joining_their_files(tmp_path: Path) -> None:
    texts = []
    for name, guess in (("a", "total >= count"), ("b", "total <= count")):
        Record(asked(), tmp_path / name).try_claim(guess)
        texts.append((tmp_path / name).read_text())
    (tmp_path / "both").write_text("".join([*texts, texts[0]]))
    both = Record(asked(), tmp_path / "both")
    assert (len(both), both.problems) == (2, [])


def test_notes_say_who_was_asked_and_are_kept(tmp_path: Path) -> None:
    file = tmp_path / "sums.jsonl"
    tried = Record(asked(), file)
    tried.try_claim("total >= count")
    # One line for JSON, and two for `splitlines`.
    how = "by induction\N{LINE SEPARATOR}on paper"
    for _ in range(2):  # Saying it twice adds nothing.
        tried.note("total >= count", "not found", where="the OEIS", on="2026-12-10")
        tried.note("total >= count", "survived", attempt="all numbers up to 1000")
        tried.note("total >= count", "known", where="school")
        tried.note("total >= count", "confirmed", by="a friend", how=how)
    assert len(file.read_text().split("\n")) == 6
    assert str(Record(asked(), file)["total >= count"]) == (
        "count <= total: holds in all 8 cases; not found in the OEIS on 2026-12-10; "
        "survived an attempt to break it: all numbers up to 1000; known already, from school; "
        f"confirmed by a friend: {how}"
    )


@pytest.mark.parametrize(
    ("claim", "kind", "told", "message"),
    [
        ("total >= count", "new", {}, "a note is one of 'known', 'not found'"),
        ("total >= count", "not found", {"where": "a list"}, "needs where and on"),
        ("total >= count", "not found", {"where": "a list", "on": "today"}, "not a date"),
        ("total >= count", "known", {"where": " "}, "needs where, in words"),
        ("total <= count", "known", {"where": "a list"}, "nothing to say about .* rejected"),
        ("total <= 7 * count", "known", {"where": "a list"}, "was not tried yet"),
    ],
)
def test_a_note_that_says_too_little_is_refused(
    tmp_path: Path, claim: str, kind: str, told: dict[str, str], message: str
) -> None:
    tried = Record(asked(), tmp_path / "sums.jsonl")
    tried.try_claim("total >= count")
    tried.try_claim("total <= count")
    with pytest.raises(ChemError, match=message):
        tried.note(claim, kind, **told)


def test_notes_in_the_file_must_be_about_a_claim_that_holds(tmp_path: Path) -> None:
    note = {"claim": "total <= count", "note": "known", "where": "a list"}
    assert "does not say what became of it" in Record(asked(), kept(tmp_path, note)).problems[0]
    fate = {"claim": "total <= count", "fate": "rejected", "case": "up to 2"}
    assert "a note as if it held" in Record(asked(), kept(tmp_path, fate, note)).problems[0]


@pytest.mark.parametrize(
    ("line", "message"),
    [
        ("{", "is not an entry"),
        ("[1]", "is not an entry"),
        ('{"question": "other", "claim": "a <= b"}', "about question 'other'"),
        ('{"question": "sums"}', "has no claim"),
        ('{"question": "sums", "claim": "mass <= 1", "fate": "holds"}', "has no mass"),
        ('{"question": "sums", "claim": "count <= total", "fate": "new"}', "an entry says what"),
        ('{"question": "sums", "claim": "count <= total", "note": ["x"]}', "a note is one of"),
        ('{"question": "sums", "claim": "print(1) <= total", "fate": "holds"}', "a claim holds"),
    ],
)
def test_a_line_that_cannot_be_read_is_named(tmp_path: Path, line: str, message: str) -> None:
    file = tmp_path / "sums.jsonl"
    file.write_text(f"\n{line}\n")
    with pytest.raises(ChemError, match=rf"sums\.jsonl:2: .*{message}"):
        Record(asked(), file)


def test_a_file_without_a_last_line_end_is_not_spoiled(tmp_path: Path) -> None:
    file = tmp_path / "sums.jsonl"
    file.write_text('{"question": "sums", "claim": "count <= total", "fate": "holds"}')
    Record(asked(), file).try_claim("total <= count")
    assert len(Record(asked(), file)) == 2


def test_a_record_that_cannot_be_read_or_written_is_an_error(tmp_path: Path) -> None:
    with pytest.raises(ChemError, match="cannot read the record"):
        Record(asked(), tmp_path)
    with pytest.raises(ChemError, match="cannot write the record"):
        Record(asked(), tmp_path / "nowhere" / "sums.jsonl").try_claim("total <= count")


def test_what_is_known_and_was_not_tried_is_named(tmp_path: Path) -> None:
    tried = Record(asked(), tmp_path / "sums.jsonl")
    assert [str(claim) for claim in tried.missed] == ["total <= count**2"]
    tried.try_claim("2 * total <= 2 * count**2")
    assert tried.missed == []


def test_a_record_lies_beside_its_program() -> None:
    for name in ("sums.txt", "../sums.jsonl", "/tmp/sums.jsonl"):
        with pytest.raises(ChemError, match="a file beside the program"):
            record(asked(), name)
    with pytest.raises(ChemError, match="belongs to a question"):
        record(sums, "sums.jsonl")  # type: ignore[arg-type]


# Programs.


def test_the_command_shows_what_is_left(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    path = tmp_path / "search.totum.py"
    path.write_text(PROGRAM)
    for _ in range(2):  # The second run finds the same, and writes nothing.
        assert main(["--records", str(path)]) == 0
        shown = capsys.readouterr().out
        assert shown.splitlines()[0] == "3 claims tried: 1 rejected, 0 undecided, 2 hold"
        assert "ok (1 question, 0 theorems)" in shown
        assert (
            "    2 * total == count + count**2: holds in all 8 cases; known already, from school\n"
        ) in shown
        assert "    known, but never tried: total <= count**2\n" in shown
        assert "total <= 2 * count" not in shown
        assert len((tmp_path / "sums.jsonl").read_text().splitlines()) == 4


def test_a_program_with_a_wrong_record_does_not_start(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    path = tmp_path / "search.totum.py"
    path.write_text(PROGRAM)
    kept(tmp_path, {"claim": "total <= 2 * count", "fate": "holds"})
    assert main([str(path)]) == 1
    shown = capsys.readouterr()
    assert shown.out == ""
    assert (
        "search.totum.py:8: error: the record sums.jsonl is wrong: total <= 2 * count" in shown.err
    )
    assert "take out that line, or try the claim again" in shown.err
    # Trying it again at the top of the program corrects the record.
    path.write_text(PROGRAM.replace("@main", 'tried.try_claim("total <= 2 * count")\n\n@main'))
    assert main([str(path)]) == 0


def test_a_wrong_record_is_found_wherever_it_is_opened(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Also inside `@main`, where no name of the program leads to it."""
    path = tmp_path / "search.totum.py"
    opened_inside = PROGRAM.replace('tried = record(sums, "sums.jsonl")\n', "").replace(
        "def search():\n", 'def search():\n    tried = record(sums, "sums.jsonl")\n'
    )
    path.write_text(opened_inside)
    kept(tmp_path, {"claim": "count <= total", "fate": "rejected", "case": "up to 2"})
    assert main([str(path)]) == 1
    assert "the record sums.jsonl is wrong: count <= total" in capsys.readouterr().err


def test_a_claim_about_a_question_rests_on_its_numbers(tmp_path: Path) -> None:
    path = tmp_path / "search.totum.py"
    path.write_text(
        "from totum import *\n"
        "source('test-records-a-scale', 'A scale')\n"
        "heavy = measured('2.0(1) g', 'test-records-a-scale')\n"
        "@question(holds=['a <= b'], fails=['a >= b'])\n"
        "def weights():\n    'Which is heavier?'\n"
        "    return {'both': {'a': quantity('1 g'), 'b': heavy}}\n"
        "@theorem\ndef one(): return weights.judge('2 * a <= 3 * b').fate == 'holds'\n"
        "@theorem\ndef two(): return len(weights.names) == 2\n"
    )
    forget()
    result = check_file(path)
    assert result.problems == run(result) == []
    assert [theorem.evidence.measured for theorem in result.theorems] == [True, False]


def test_numbers_measured_before_the_question_keep_their_citations() -> None:
    scale = source("test-records-a-scale", "A scale")
    heavy = measured("2.0(1)", scale, sample="sample A")

    def weights() -> Mapping[str, Mapping[str, object]]:
        """How heavy is it?"""
        return {"it": {"a": heavy}}

    evidence = asked(weights, "a >= 1", "a <= 1").evidence
    assert evidence.measured
    assert evidence.sources == {scale}
    assert evidence.contexts == heavy.contexts


def test_a_frozen_record_must_already_say_everything(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    path, file = tmp_path / "search.totum.py", tmp_path / "sums.jsonl"
    path.write_text(PROGRAM)
    assert main(["--frozen", str(path)]) == 1
    assert "the record sums.jsonl would change" in capsys.readouterr().err
    assert not file.exists()
    assert main([str(path)]) == 0
    assert "4 entries written to sums.jsonl" in capsys.readouterr().out
    assert main(["--frozen", str(path)]) == 0
    assert "written" not in capsys.readouterr().out


def test_a_frozen_run_does_not_correct_a_wrong_record(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Trying the claim again would hide from CI that the file in the repository is wrong."""
    path = tmp_path / "search.totum.py"
    path.write_text(PROGRAM.replace("@main", 'tried.try_claim("total <= 2 * count")\n\n@main'))
    file = kept(tmp_path, {"claim": "total <= 2 * count", "fate": "holds"})
    before = file.read_text()
    assert main(["--frozen", str(path)]) == 1
    assert "total <= 2 * count" in capsys.readouterr().err
    assert file.read_text() == before


def test_a_program_without_a_file_keeps_its_record_in_memory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.chdir(tmp_path)
    for filename in ("<totum>", "nowhere.totum.py"):
        result = check(PROGRAM, filename)
        assert result.problems == run(result) == []
        assert capsys.readouterr().out == "3 claims tried: 1 rejected, 0 undecided, 2 hold\n"
    assert list(tmp_path.iterdir()) == []


def test_a_line_that_was_cut_off_says_how_to_repair_the_file(tmp_path: Path) -> None:
    file = tmp_path / "sums.jsonl"
    file.write_text('{"question": "sums", "claim": "count <= total", "fate": "holds"}\n{"quest')
    with pytest.raises(ChemError, match=r"sums\.jsonl:2: .*cut off.*; take it out and run"):
        Record(asked(), file)
    file.write_text('{"quest\n')
    with pytest.raises(ChemError, match=r"sums\.jsonl:1: .*; correct this line or take it out"):
        Record(asked(), file)


def test_a_name_that_python_rewrites_is_refused() -> None:
    def odd() -> Mapping[str, Mapping[str, object]]:
        """What is this?"""
        return {"one": {"\N{LATIN SMALL LIGATURE FI}x": 1}}

    with pytest.raises(ChemError, match="Python reads it as 'fix'"):
        asked(odd, "fix <= 1", "fix > 1")


@pytest.mark.parametrize("seed", [None, "1", True, 1.0])
def test_shuffling_needs_a_seed_that_can_be_used_again(seed: object) -> None:
    with pytest.raises(ChemError, match="a whole number as its seed"):
        asked().shuffled(seed)  # type: ignore[arg-type]
