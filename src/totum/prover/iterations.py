"""The proof step for claims that hold for every natural number from some point on."""

from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction
from types import CodeType
from typing import Any, Protocol

from totum.errors import ChemError
from totum.prover.polynomials import ONE, Monomial, add


class _Runtime(Protocol):
    """The small interface iteration proofs need from the shared number prover."""

    @property
    def given(self) -> list[Any]: ...

    @property
    def plain_dimension(self) -> object: ...

    def new_number(self, value: object, word: str) -> Any: ...

    def listed(self, values: object, word: str, what: str) -> list[object]: ...

    def is_claim(self, value: object) -> bool: ...

    def as_claims(self, values: Sequence[object], word: str) -> list[Any]: ...

    def mentions(self, formula: Any, numbers: set[int]) -> bool: ...

    def is_defined(self, formula: Any) -> bool: ...

    def all_names_in(self, *polynomials: Any) -> Sequence[Any]: ...

    def written_out(self, polynomial: Any) -> Any: ...

    def with_dimension(self, polynomial: Any, like: Any) -> Any: ...

    def has_a_case(self, example: list[Any]) -> bool: ...

    def help_from(self, using: Sequence[object], caller: CodeType) -> Sequence[Any]: ...

    def prove_claim(self, claim: object, hints: Sequence[Any]) -> Any: ...

    def not_shown(self, claim: Any) -> ChemError: ...

    def assume_each_n(self, claims: Sequence[Any], caller: CodeType) -> None: ...

    def keep_each_n(
        self,
        given: Sequence[Any],
        claim: Any,
        proof: Any,
        each: Sequence[Any],
        large: Sequence[Any],
        changing: set[int],
        grows: int,
    ) -> None: ...


def for_each_n(
    count: object,
    claim: object,
    each: Sequence[object],
    large: Sequence[object],
    varying: Sequence[object],
    using: Sequence[object],
    example: Sequence[object],
    *,
    runtime: _Runtime,
    caller: CodeType,
) -> bool:
    """Prove a claim from its per-index premise and a sufficiently large index."""
    grown = runtime.new_number(count, "count")
    if grown.dimension != runtime.plain_dimension:
        raise ChemError(f"{grown.text} counts, so make it without a unit")
    others = [
        runtime.new_number(one, "varying") for one in runtime.listed(varying, "varying", "unknowns")
    ]
    changing = {grown.number, *(name.number for name in others)}
    if not runtime.is_claim(claim):
        raise ChemError(f"for_each_n takes a comparison of unknowns, such as x > 0, not {claim!r}")
    each_n, large_n = runtime.as_claims(each, "each"), runtime.as_claims(large, "large")
    if not each_n:
        raise ChemError("say what is true for each n, as in each=[x <= c]")
    if not large_n:
        raise ChemError("say how large it has to be, as in large=[n * a - b >= 0]")
    rest = runtime.given[:]
    for one in (claim, *rest):
        if runtime.mentions(one.of, changing):
            raise ChemError(
                f"'{one}' is about a number that changes with n. The claim, and what is given, "
                "have to be about numbers that are the same for each n"
            )
    _large_from_some_n(runtime, grown, large_n, rest, changing)
    before = len(runtime.given)
    try:
        runtime.given.extend(each_n)
        _require_values(runtime, each_n)
        if not runtime.has_a_case(runtime.as_claims(example, "example")):
            raise ChemError(
                "no case was found in which what is given and each of `each` are true, so there "
                "may be no row. If there is one, name it with example=[x == 2, ...]"
            )
        runtime.given.extend(large_n)
        _require_values(runtime, large_n)
        proof = runtime.prove_claim(claim, runtime.help_from(using, caller))
        if not proof:
            raise runtime.not_shown(claim)
    finally:
        del runtime.given[before:]
    runtime.assume_each_n(each_n, caller)
    runtime.keep_each_n(rest, claim, proof, each_n, large_n, changing, grown.number)
    return True


def _require_values(runtime: _Runtime, claims: Sequence[Any]) -> None:
    for claim in claims:
        if not runtime.is_defined(claim.of):
            raise ChemError(f"'{claim}' may divide by zero, so give what rules that out")


def _large_from_some_n(
    runtime: _Runtime, grown: Any, large: Sequence[Any], given: Sequence[Any], changing: set[int]
) -> None:
    """Each claim of `large` is true from some n on: first degree, with a sign given."""
    for claim in large:
        if claim.kind not in (">", ">="):
            raise ChemError(f"`large` takes claims with >= or >, and not '{claim}'")
        value = claim.of
        names = runtime.all_names_in(value.top)
        if value.below or any(
            name.square is not None
            or name.inverse is not None
            or name.least is not None
            or name.exp is not None
            or name.log is not None
            for name in names
        ):
            raise ChemError(f"'{claim}' has to be sums and products of unknowns, with no division")
        slope: dict[Monomial, Fraction] = {}
        rest: dict[Monomial, Fraction] = {}
        for monomial, number in value.top.items():
            powers = dict(monomial)
            power = powers.pop(grown.number, 0)
            if power > 1:
                raise ChemError(
                    f"'{claim}' has to be of the first degree in {grown.text}, as in n * a + b"
                )
            (slope if power else rest)[tuple(sorted(powers.items()))] = number
        if any(name.number in changing for name in runtime.all_names_in(slope, rest)):
            raise ChemError(f"'{claim}' is about what changes with n, apart from {grown.text}")
        constant_sign = set(slope) <= {ONE} and slope.get(ONE, Fraction(0)) > 0
        if not constant_sign and not any(
            one.kind == ">"
            and not one.of.below
            and not runtime.written_out(add(one.of.top, slope, -1))
            for one in given
        ):
            need = runtime.with_dimension(slope, value)
            raise ChemError(
                f"what multiplies {grown.text} in '{claim}' has to be given above 0, or there may "
                f"be no {grown.text} that is large enough: give '{need} > 0'"
            )
