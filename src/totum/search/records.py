"""Records: every claim that a search tried, and what became of it, in one shared file.

One success says little without the number of tries, and a reason that was thrown away is found
again at full cost. So a record keeps all of them. It is plain text with one entry on each line, so
many machines can write to one, and two records are joined by joining their files.

**A record is not believed.** It says what was found once, perhaps by a program with a mistake, or
by someone who wanted a claim to pass. So each claim in it is judged again when it is read, and
where the two differ, the record is wrong.

It never says that something is new. It says who was asked, and when.
"""

import json
import sys
from collections import Counter
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path

from totum.search.claims import Claim
from totum.errors import ChemError
from totum.search.questions import HOLDS, REJECTED, UNDECIDED, Question, Verdict

_NOTES = {
    "known": ("where",),
    "not found": ("where", "on"),
    "survived": ("attempt",),
    "confirmed": ("by", "how"),
}
"""What can be said about a claim that holds, and what must be told with it."""

_frozen = False
_written: Counter[str] = Counter()
_opened: list[list[Record]] = []


@contextmanager
def frozen() -> Iterator[None]:
    """Refuse to change any record inside the `with` block, so that each must be complete."""
    global _frozen
    before, _frozen = _frozen, True
    try:
        yield
    finally:
        _frozen = before


@contextmanager
def opened() -> Iterator[list[Record]]:
    """Collect the records that are opened inside the `with` block, wherever they are kept."""
    _opened.append([])
    try:
        yield _opened[-1]
    finally:
        _opened.pop()


def take_written() -> Counter[str]:
    """How many entries were added to each record since this was last asked."""
    found = _written.copy()
    _written.clear()
    return found


@dataclass(frozen=True)
class Note:
    """What someone found out about a claim, other than whether it holds."""

    kind: str
    told: tuple[tuple[str, str], ...]

    def __str__(self) -> str:
        told = dict(self.told)
        match self.kind:
            case "known":
                return f"known already, from {told['where']}"
            case "not found":
                return f"not found in {told['where']} on {told['on']}"
            case "survived":
                return f"survived an attempt to break it: {told['attempt']}"
        return f"confirmed by {told['by']}: {told['how']}"


@dataclass
class Entry:
    """One claim of a record."""

    verdict: Verdict
    """What becomes of the claim now. This is worked out, and not read."""
    recorded: str | None = None
    """What the file says last became of it."""
    notes: list[Note] = field(default_factory=list)

    def __str__(self) -> str:
        return "; ".join([str(self.verdict), *map(str, self.notes)])

    @property
    def problem(self) -> str | None:
        """Where the file and the judge disagree, if they do."""
        claim, now = self.verdict.claim, f"{self.verdict.fate} {self.verdict.why}"
        if self.recorded is None:
            return f"{claim} has a note, but the record does not say what became of it"
        if self.recorded != self.verdict.fate:
            return f"{claim} is recorded as '{self.recorded}', but now it is {now}"
        if self.notes and self.recorded != HOLDS:
            return f"{claim} has a note as if it held, but it is {now}"
        return None


class Record:
    """What was tried for one question, kept in a file, or only in memory without one."""

    def __init__(self, question: Question, path: Path | None, line: int = 1) -> None:
        """Read the file, if there is one, and judge every claim in it again."""
        self.question, self.path, self.line = question, path, line
        self.name = path.name if path else f"of '{question.name}'"
        self._entries: dict[Claim, Entry] = {}
        text = _read_text(path) if path else ""
        self._ends_well = not text or text.endswith("\n")
        said: dict[Claim, tuple[str | None, str | None]] = {}
        notes: dict[Claim, list[Note]] = {}
        lines = text.split("\n")
        for number, written in enumerate(lines, 1):
            if written.strip():
                try:
                    claim, told = self._understand(written)
                except ChemError as error:
                    repair = "correct this line or take it out"
                    if number == len(lines):  # Every entry ends its line, and this has no end.
                        repair = (
                            "it may have been cut off while it was written; take it out and run "
                            "the search again"
                        )
                    raise ChemError(f"{path}:{number}: {error}; {repair}") from error
                said.setdefault(claim, (None, None))
                if isinstance(told, Note):
                    notes.setdefault(claim, []).append(told)
                else:
                    said[claim] = told
        for claim, (fate, case) in said.items():
            # The case that broke a claim once is the quickest way to see that it is broken.
            entry = self._entries[claim] = Entry(question.judge(claim, case), fate)
            entry.notes += dict.fromkeys(notes.get(claim, []))

    def __len__(self) -> int:
        """How many different claims were tried."""
        return len(self._entries)

    def __iter__(self) -> Iterator[Entry]:
        self.question.rest_on()
        return iter(list(self._entries.values()))

    def __getitem__(self, claim: str | Claim) -> Entry:
        found = self.question.read(str(claim))
        self.question.rest_on()
        if found not in self._entries:
            raise ChemError(f"{found} was not tried yet")
        return self._entries[found]

    @property
    def problems(self) -> list[str]:
        """Every place where the file says something that does not hold up."""
        return [entry.problem for entry in self if entry.problem]

    @property
    def missed(self) -> list[Claim]:
        """Claims that the question knows to hold, and that were not tried.

        A search that did not come across what is known may have missed more.
        """
        return [claim for claim in self.question.known if claim not in self._entries]

    def try_claim(self, claim: str | Claim) -> Entry:
        """Judge a claim and write down what became of it, unless the file says so already."""
        read = self.question.read(str(claim))
        entry = self._entries.get(read)
        if entry is None:
            entry = Entry(self.question.judge(read))
        if entry.recorded != entry.verdict.fate:
            fate, case = entry.verdict.fate, entry.verdict.case
            self._write({"claim": str(read), "fate": fate} | ({"case": case} if case else {}))
            entry.recorded = fate
            self._entries[read] = entry
        self.question.rest_on()
        return entry

    def note(self, claim: str | Claim, kind: str, **told: str) -> Entry:
        """Say more about a claim that holds, and write it down.

        record.note(claim, "known", where="Huckel 1931")
        record.note(claim, "not found", where="OEIS, House of Graphs", on="2026-12-10")
        record.note(claim, "survived", attempt="all 10,000 graphs with 12 atoms")
        record.note(claim, "confirmed", by="another group", how="a proof")
        """
        entry = self[claim]
        if entry.verdict.fate != HOLDS:
            raise ChemError(f"there is nothing to say about {entry.verdict}")
        note = _note(kind, told)
        if note not in entry.notes:
            self._write({"claim": str(entry.verdict.claim), "note": kind, **dict(note.told)})
            entry.notes.append(note)
        return entry

    def __str__(self) -> str:
        fates = [entry.verdict.fate for entry in self]
        counts = [f"{fates.count(fate)} {fate}" for fate in (REJECTED, UNDECIDED)]
        counts.append(f"{fates.count(HOLDS)} {'holds' if fates.count(HOLDS) == 1 else 'hold'}")
        tries = f"{len(self)} {'claim' if len(self) == 1 else 'claims'} tried"
        return f"{tries}: {', '.join(counts)}"

    def _understand(self, line: str) -> tuple[Claim, Note | tuple[str, str | None]]:
        """Read one line. It may come from anyone, so nothing in it is taken on trust."""
        try:
            entry = json.loads(line)
        except (ValueError, RecursionError) as error:
            raise ChemError("this line is not an entry of a record") from error
        if not isinstance(entry, dict):
            raise ChemError("this line is not an entry of a record")
        asked, text = entry.pop("question", None), entry.pop("claim", None)
        if asked != self.question.name:
            raise ChemError(f"this is about question {asked!r}, and not '{self.question.name}'")
        if not isinstance(text, str):
            raise ChemError("this line has no claim")
        claim = self.question.read(text)
        if "note" in entry:
            return claim, _note(entry.pop("note"), entry)
        fate, case = entry.pop("fate", None), entry.pop("case", None)
        if entry or fate not in (REJECTED, UNDECIDED, HOLDS) or not isinstance(case, str | None):
            raise ChemError("an entry says what became of a claim, or has a note about it")
        return claim, (fate, case)

    def _write(self, entry: dict[str, str]) -> None:
        line = json.dumps({"question": self.question.name, **entry}, ensure_ascii=False) + "\n"
        if self.path is None:
            return
        if _frozen:
            raise ChemError(
                f"the record {self.name} would change, as it does not have this: {line.strip()}; "
                "run the program without --frozen, and keep the file that it writes"
            )
        try:
            # One write at the end of the file, so that lines of two programs do not mix.
            with self.path.open("a", encoding="utf-8", newline="\n") as file:
                file.write(line if self._ends_well else "\n" + line)
        except OSError as error:
            raise ChemError(f"cannot write the record {self.path}: {error}") from error
        self._ends_well = True
        _written[self.name] += 1


def record(question: Question, name: str) -> Record:
    """Open the record of a question: a file beside the program, which is made when needed.

    A program that is not in a file itself has nothing to keep one beside, so its record is only in
    memory.

    tried = record(sums, "sums.jsonl")
    tried.try_claim("sum <= count**2")
    print(tried)
    """
    caller = sys._getframe(1)
    if not isinstance(question, Question):
        raise ChemError("a record belongs to a question, so give it what `@question` made")
    if not name.endswith(".jsonl") or Path(name).name != name:
        raise ChemError(f"a record is a file beside the program, such as 'tried.jsonl': {name!r}")
    program = Path(caller.f_globals.get("__file__") or "")
    path = program.resolve().parent / name if program.is_file() else None
    found = Record(question, path, caller.f_lineno)
    if _opened:
        _opened[-1].append(found)
    return found


def _read_text(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8") if path.exists() else ""
    except (OSError, UnicodeDecodeError) as error:
        raise ChemError(f"cannot read the record {path}: {error}") from error


def _note(kind: object, told: dict[str, str]) -> Note:
    """Check that a note tells what it must."""
    if not isinstance(kind, str) or kind not in _NOTES:
        raise ChemError(f"a note is one of {', '.join(map(repr, _NOTES))}, and not {kind!r}")
    needed = _NOTES[kind]
    if told.keys() != set(needed) or not all(
        isinstance(text, str) and text.strip() for text in told.values()
    ):
        raise ChemError(f"a note {kind!r} needs {' and '.join(needed)}, in words")
    if "on" in told:
        try:
            date.fromisoformat(told["on"])
        except ValueError as error:
            raise ChemError(f"{told['on']!r} is not a date such as 2026-12-10") from error
    return Note(kind, tuple((name, told[name]) for name in needed))
