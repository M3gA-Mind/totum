"""Questions: what a search is about, and the judge that decides on each of its claims.

A question lists cases, with the same numbers for each. A claim is tried on all of them, and the
first that breaks it is its reason. Before it judges anything, a question must show that it can
tell true from false: it names claims that are known to hold, and claims that are known to fail.
"""

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from keyword import iskeyword
from random import Random
from unicodedata import normalize

from totum.search.claims import Claim, read_claim
from totum.errors import ChemError
from totum.checking.evidence import Evidence, body_of, gather, rest_on
from totum.numbers.units import Quantity, as_quantity

REJECTED, UNDECIDED, HOLDS = "rejected", "undecided", "holds"
"""What can become of a claim. There is no word for `new`, which no program can know."""


@dataclass(frozen=True)
class Verdict:
    """What became of a claim, and the case that decided it."""

    claim: Claim
    fate: str
    case: str | None
    """The case that broke the claim, or that could not be decided. `None` if it holds."""
    why: str

    def __str__(self) -> str:
        return f"{self.claim}: {self.fate} {self.why}"


@dataclass(frozen=True)
class Question:
    """Cases to try claims on. Call `judge` with a claim to learn what becomes of it."""

    name: str
    statement: str
    cases: Mapping[str, Mapping[str, Quantity]]
    evidence: Evidence
    """What the numbers in the cases rest on, and so whatever is found with them."""
    known: tuple[Claim, ...] = ()
    """Claims that were known to hold before any search began, which a good search finds again."""
    made_in: str | None = None
    """The file that states this question."""

    @property
    def names(self) -> tuple[str, ...]:
        """The numbers that a claim may speak of."""
        return tuple(next(iter(self.cases.values())))

    def read(self, text: str) -> Claim:
        """Read a claim, and refuse one that speaks of numbers which this question does not have."""
        claim = read_claim(text)
        if unknown := sorted(claim.names - set(self.names)):
            raise ChemError(
                f"question '{self.name}' has no {', '.join(unknown)}; "
                f"a claim can speak of {', '.join(self.names)}"
            )
        return claim

    def judge(self, claim: str | Claim, first: str | None = None) -> Verdict:
        """Try a claim on every case, beginning with the case `first` if one is named.

        One case that breaks it is enough to reject it. If none does, but the bounds of some case
        are too wide to tell, it is undecided. To hold in every case is not a proof for others.
        """
        claim = self.read(claim if isinstance(claim, str) else str(claim))
        self.rest_on()
        order = sorted(self.cases, key=lambda case: case != first)
        undecided: Verdict | None = None
        for case in order:
            numbers = self.cases[case]
            try:
                difference = claim.difference(numbers)
            except ChemError as error:
                # The units are the same in every case, so this says something about the claim.
                return Verdict(claim, REJECTED, case, f"by its units: {error}")
            holds = claim.holds(difference)
            if holds is False:
                shown = ", ".join(f"{name} = {numbers[name]}" for name in sorted(claim.names))
                return Verdict(claim, REJECTED, case, f"by {case}, where {shown}")
            if holds is None and undecided is None:
                why = f"at {case}, where the sides differ by {difference}"
                undecided = Verdict(claim, UNDECIDED, case, why)
        return undecided or Verdict(claim, HOLDS, None, f"in all {len(self.cases)} cases")

    def shuffled(self, seed: int) -> Question:
        """The same question with each number dealt out again among the cases, as a control.

        This breaks every link between the numbers. So a claim that holds here too says something
        about the numbers one by one, and nothing about how they go together.
        """
        if type(seed) is not int:
            raise ChemError(f"shuffling needs a whole number as its seed, not {seed!r}")
        generator, columns = Random(seed), {}
        for name in self.names:
            column = [numbers[name] for numbers in self.cases.values()]
            for last in range(len(column) - 1, 0, -1):
                # Python promises these bits for a seed, and not the order that `shuffle` gives.
                other = generator.getrandbits(64) * (last + 1) >> 64
                column[last], column[other] = column[other], column[last]
            columns[name] = column
        cases = {
            case: {name: column[i] for name, column in columns.items()}
            for i, case in enumerate(self.cases)
        }
        return Question(f"{self.name} shuffled", self.statement, cases, self.evidence)

    def rest_on(self) -> None:
        """Tell the claim that is being checked what the numbers of this question rest on."""
        rest_on(self.evidence)


Cases = Callable[[], Mapping[str, Mapping[str, object]]]


def question(*, holds: Iterable[str], fails: Iterable[str]) -> Callable[[Cases], Question]:
    """State a question for a search, by listing cases to try its claims on.

    The function gives a name to each case, and the same numbers for each. Its docstring is the
    question. `holds` and `fails` are claims whose answer is known, and at least one of each must
    come out right.

        @question(holds=["sum <= count**2"], fails=["sum >= count**2"])
        def sums():
            "How large is the sum of the first whole numbers?"
            return {f"up to {n}": {"count": n, "sum": sum(range(n + 1))} for n in range(1, 20)}
    """
    right, wrong = list(holds), list(fails)

    def state(cases: Cases) -> Question:
        """Work out the cases, try the known claims on them, and return the `Question`."""
        name = cases.__name__
        statement = (cases.__doc__ or "").strip()
        if not statement:
            raise ChemError(f"question '{name}' needs a docstring that asks it")
        if not right or not wrong:
            raise ChemError(
                f"question '{name}' needs a claim that is known to hold and one that is known to "
                "fail, to show that it can tell them apart"
            )
        with gather(f"question '{name}'", body_of(cases)) as evidence:
            table = _table(name, cases())
        if evidence.sorry:
            raise ChemError(
                f"question '{name}' judges the guesses of a search, so nothing in it can be left "
                f"to prove: {evidence.sorry[0].why}"
            )
        for row in table.values():
            for number in row.values():
                evidence.measured |= number.measured
                evidence.sources.update(number.sources)
                evidence.contexts.update(number.contexts)
        code = getattr(cases, "__code__", None)
        made_in = code.co_filename if code else None
        known = tuple(map(read_claim, right))
        result = Question(name, statement, table, evidence, known, made_in)
        for claims, fate in (right, HOLDS), (wrong, REJECTED):
            for claim in claims:
                verdict = result.judge(claim)
                if verdict.fate != fate:
                    raise ChemError(
                        f"question '{name}' cannot be trusted: {claim!r} should be "
                        f"{'found to hold' if fate == HOLDS else fate}, but is {verdict.fate} "
                        f"{verdict.why}"
                    )
        return result

    return state


def _table(name: str, cases: object) -> dict[str, dict[str, Quantity]]:
    """Check that every case has the same numbers, with the same units."""
    if not isinstance(cases, Mapping) or not cases:
        raise ChemError(f"question '{name}' needs cases: {{'a name': {{'a number': 1}}, ...}}")
    table: dict[str, dict[str, Quantity]] = {}
    first: dict[str, Quantity] = {}
    for case, numbers in cases.items():
        if not isinstance(case, str) or not case.strip() or not isinstance(numbers, Mapping):
            raise ChemError(f"question '{name}' needs a name and numbers for each case: {case!r}")
        row = {}
        for word, value in numbers.items():
            number = as_quantity(value)
            if number is None:
                raise ChemError(
                    f"{word!r} of {case} in question '{name}' is not an exact number or quantity: "
                    f"{value!r}"
                )
            if not isinstance(word, str) or not word.isidentifier() or iskeyword(word):
                raise ChemError(f"{word!r} in question '{name}' is not a name that a claim can use")
            if (read := normalize("NFKC", word)) != word:
                raise ChemError(
                    f"{word!r} in question '{name}' cannot be used in a claim, as Python reads it "
                    f"as {read!r}; write that instead"
                )
            row[word] = number
        first = first or row
        if row.keys() != first.keys() or not row:
            raise ChemError(f"{case} in question '{name}' has other numbers than the first case")
        for word, number in row.items():
            if number.dimension != first[word].dimension:
                raise ChemError(
                    f"{word!r} of {case} in question '{name}' has another unit than the first case"
                )
        table[case] = row
    return table
