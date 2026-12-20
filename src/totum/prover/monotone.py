"""Bigger term by term: this side is larger part by part, so the whole is larger.

A claim `a * c <= b * c` is true if `a <= b` and `c >= 0`, and `a + c <= b + d` is true if `a <= b`
and `c <= d`. The same goes for powers, for roots, and for quotients with parts above zero. Lean's
`gcongr` finds these steps. Here the search for proofs does not, as it adds up facts that are given,
each times a product of names, and `(b + a) * (b - a)` is neither.

This module reads how the two sides of a claim were written, and from that makes smaller claims:
one for each pair of terms, factors, or powers, and one for each sign that is needed. Each of them
is shown by the search as any claim is, and then given to whoever shows the large claim. So nothing
that is found here is trusted. Each step is a claim with a proof of its own, which `certificates.py`
checks as it checks a claim that `using` shows first. A guess about shape that is wrong only means
that the claim is refused as it was, and a little later.
"""

import contextlib
from dataclasses import dataclass
from fractions import Fraction

from totum.errors import ChemError
from totum.prover.core.state import _PLAIN, _now
from totum.prover.core.claims import Claim
from totum.prover.proofs import Proof, Sum
from totum.prover.core.unknowns import Unknown, _formula, _key
from totum.prover.core.arithmetic import _written_out
from totum.prover.polynomials import ONE, Polynomial

_STEPS = 80
"""The most claims that one search tries to show. A wrong guess should not run for long."""
_SMALL = 12
"""The most terms in a part for which the quick search is tried before the shape is read."""
_LONG = 2
"""The most long searches that may fail for one claim. A failing one is the slowest kind."""
_DEEP = 12
"""The most that shapes inside shapes are followed."""
_POWER = 12
"""The highest power that is written out as a product, one factor at a time."""

_Factor = tuple[bool, Unknown]
"""A formula, and whether it is one over that, as in a product of quotients."""


def term_by_term(claim: Claim, hints: list[Polynomial] | None = None) -> Proof | None:
    """Show smaller claims that a large one rests on, give them, and prove the large one from them.

    The proof is the one that adds up a single fact, which is the claim as the last part showed it.
    The search is not asked again: with all that was given, it may be too wide to find that fact.
    """
    if claim.sides is None or claim.kind not in (">", ">="):
        return None
    big, small = claim.sides
    search = _Search(claim.kind == ">", hints or [])
    with contextlib.suppress(ChemError, RecursionError):
        search.le(small, big, 0)  # What was shown before an error stays, and it is true.
    goal = _written_out(claim.of.top)
    for one in reversed(_now.given):
        if one.shown_by is None or _written_out(one.of.top) != goal:
            continue
        if one.kind == claim.kind or (one.kind == ">" and claim.kind == ">="):
            [fact] = one.facts()
            whole = Sum(goal, claim.kind == ">", [(Fraction(1), (fact,), ())])
            return Proof(claim, tuple(_now.given), False, (whole,))
    return None


def _number(one: Unknown) -> Fraction | None:
    """The number that it is, if it is one without a unit."""
    if one.below or one.dimension != _PLAIN or not set(one.top) <= {ONE}:
        return None
    return one.top.get(ONE, Fraction(0))


def _constant(value: Fraction) -> Unknown:
    made = _formula(value)
    if made is None:  # pragma: no cover - a fraction is always a number
        raise ChemError(f"{value} is not a number")
    return made


def _terms(one: Unknown) -> list[tuple[int, Unknown]]:
    """What it is the sum of, each with a sign. A zero is no term."""
    shape = one.shape
    if shape is not None and shape[0] == "+":
        return [*_terms(_unknown(shape[1])), *_terms(_unknown(shape[2]))]
    if shape is not None and shape[0] == "neg":
        return [(-sign, term) for sign, term in _terms(_unknown(shape[1]))]
    return [(1, one)] if one.top else []


def _unknown(part: object) -> Unknown:
    if not isinstance(part, Unknown):  # pragma: no cover - shapes hold formulas
        raise ChemError("a shape holds formulas")
    return part


def _flat(one: Unknown) -> tuple[Fraction, list[_Factor]]:
    """A number, and the formulas that multiply it, each of which may be one over something."""
    number = _number(one)
    if number is not None:
        return number, []
    shape = one.shape
    if shape is None:
        return Fraction(1), [(False, one)]
    kind = shape[0]
    if kind == "*":
        a, b = _flat(_unknown(shape[1])), _flat(_unknown(shape[2]))
        return a[0] * b[0], [*a[1], *b[1]]
    if kind == "^" and isinstance(shape[2], int) and 0 <= shape[2] <= _POWER:
        size, factors = _flat(_unknown(shape[1]))
        return size ** shape[2], factors * shape[2]
    if kind == "inv":
        size, factors = _flat(_unknown(shape[1]))
        if size:
            return 1 / size, [(not inverse, base) for inverse, base in factors]
    if kind == "neg":
        size, factors = _flat(_unknown(shape[1]))
        return -size, factors
    return Fraction(1), [(False, one)]


@dataclass(frozen=True)
class _Found:
    """A step that worked: the claim that says it once given, or none if it needs none.

    It is an object of its own, as a `Claim` is not a truth value: asking one asks for its proof.
    """

    claim: Claim | None = None


_Got = _Found | None
"""What a step gives: that it worked, or `None`."""


def _facts(*got: _Got) -> list[Claim]:
    """The claims among what was found."""
    return [one.claim for one in got if one is not None and one.claim is not None]


class _Search:
    """One search for the smaller claims that a claim rests on."""

    def __init__(self, strict: bool, hints: list[Polynomial]) -> None:
        self.strict = strict
        self.hints = hints
        self.tries = 0
        self.failed_long = 0
        self.known: dict[tuple[_Key, bool], Claim] = {}

    # --- What can be shown outright. ---

    def same(self, a: Unknown, b: Unknown) -> bool:
        """Whether the two are the same formula, whatever way they were written."""
        if a.dimension != b.dimension:
            return False
        try:
            return not _written_out((a - b).top)
        except ChemError:
            return False

    def shown(self, claim: Claim, because: list[Claim] | None, quickly: bool) -> Claim | None:
        """Show a claim, and give it if it is so. The claim given is the one to use after.

        With `because`, only those claims are given while it is shown, which makes a long search
        short. A proof from some of what is given is a proof from all of it. Where the claim
        divides, a division may need what else is given, and so all of it stays.
        """
        self.tries += 1
        if self.tries > _STEPS or (not quickly and self.failed_long >= _LONG):
            return None
        before = _now.given[:]
        if because is not None and not claim.of.below:
            _now.given[:] = because
        try:
            proof = claim.proof(self.hints, quickly=quickly)
        except ChemError:
            return None
        finally:
            _now.given[:] = before
        if proof is None:
            self.failed_long += not quickly
            return None
        for one in before:
            if _is_the_same(claim, one):
                return one
        shown = claim.once_shown(proof)
        _now.given.append(shown)
        return shown

    def at_most(
        self,
        small: Unknown,
        big: Unknown,
        strict: bool = False,
        because: list[Claim] | None = None,
        quickly: bool = True,
    ) -> _Got:
        """Show `small <= big` outright, or `<` if `strict`."""
        try:
            claim = big > small if strict else big >= small
        except ChemError:
            return None
        if not isinstance(claim, Claim):  # pragma: no cover - a comparison is a claim
            return None
        top = _key(_written_out(claim.of.top))
        if (top, strict) in self.known:
            return _Found(self.known[top, strict])  # Only successes are kept.
        found = self.shown(claim, because, quickly)
        if found is None:
            return None
        self.known[top, strict] = found
        return _Found(found)

    def le(self, small: Unknown, big: Unknown, depth: int) -> _Got:
        """Show `small <= big` from its terms, and give what was shown on the way.

        The claim itself was tried before, with all that is given. A part is tried first if it is
        small, and last if it is large, as a search that fails is slowest on a large one.
        """
        if self.same(small, big):
            return _Found()
        if self.strict and depth == 0:
            found = self.at_most(small, big, True)
            if found is not None:
                return found
        large = depth == 0 or len(_written_out((big - small).top)) > _SMALL
        if not large:
            found = self.at_most(small, big)
            if found is not None:
                return found
        found = self.parts(small, big, depth) if depth <= _DEEP and self.tries <= _STEPS else None
        if found is None and large and depth > 0:
            found = self.at_most(small, big)
        return found

    def parts(self, small: Unknown, big: Unknown, depth: int) -> _Got:
        """Show `small <= big` from the way that the two were written."""
        if not small.top:
            return self.at_least_zero(big, depth + 1)
        if len(_terms(small)) > 1 or len(_terms(big)) > 1:
            return self.sums(small, big, depth + 1)
        one, other = small.shape, big.shape
        if one and other and one[0] == other[0] == "inv":
            return self.quotient(small, big, _unknown(one[1]), _unknown(other[1]), depth + 1)
        if one and other and one[0] == other[0] == "sqrt":
            return self.root(small, big, _unknown(one[1]), _unknown(other[1]), depth + 1)
        return self.products(small, big, depth + 1)

    # --- Sums. ---

    def sums(self, small: Unknown, big: Unknown, depth: int) -> _Got:
        """`a + c <= b + d` from `a <= b` and `c <= d`, and a minus sign turns a pair round."""
        low, high = _terms(small), _terms(big)
        for sign, one in list(low):
            for other in list(high):
                if other[0] == sign and self.same(one, other[1]):
                    low.remove((sign, one))
                    high.remove(other)
                    break
        if not low and not high:
            return _Found()
        zero = Unknown({}, {}, small.dimension, True, None, True)
        while len(low) < len(high):
            low.append((1, zero))
        while len(high) < len(low):
            high.append((1, zero))
        if (
            len(low) == len(high) == 1
            and low[0][0] == high[0][0] == 1
            and low[0][1] is small
            and high[0][1] is big
        ):
            return None  # Nothing is smaller than what was asked.
        pairs = self.paired(low, high)
        if pairs is None:
            return None
        found: list[Claim] = []
        for sign, a, b in pairs:
            got = self.le(a, b, depth) if sign > 0 else self.le(b, a, depth)
            if got is None:
                return None
            found += _facts(got)
        return self.at_most(small, big, because=found)

    def paired(
        self, low: list[tuple[int, Unknown]], high: list[tuple[int, Unknown]]
    ) -> list[tuple[int, Unknown, Unknown]] | None:
        """Each term below with one above of its sign and unit. First those of the same shape."""
        left = list(high)
        pairs: list[tuple[int, Unknown, Unknown]] = []
        for sign, one in low:
            mate = next(
                (
                    other
                    for other in left
                    if other[0] == sign
                    and other[1].dimension == one.dimension
                    and _kind(other[1]) == _kind(one)
                ),
                None,
            )
            if mate is None:
                mate = next(
                    (o for o in left if o[0] == sign and o[1].dimension == one.dimension), None
                )
            if mate is None:
                return None
            left.remove(mate)
            pairs.append((sign, one, mate[1]))
        return pairs

    # --- Products, powers, and quotients. ---

    def products(self, small: Unknown, big: Unknown, depth: int) -> _Got:
        """`a * c <= b * d` from `a <= b`, `c <= d`, and signs, one factor at a time."""
        little, many = _flat(small), _flat(big)
        if little[0] <= 0 or many[0] <= 0:
            return None
        low, high = list(little[1]), list(many[1])
        shared: list[_Factor] = []
        for factor in list(low):
            mate = next((o for o in high if o[0] == factor[0] and self.same(o[1], factor[1])), None)
            if mate is not None:
                low.remove(factor)
                high.remove(mate)
                shared.append(factor)
        scale = [little[0], many[0]]
        if scale[0] == scale[1]:
            scale = [Fraction(1), Fraction(1)]
        low, high = self.with_number(low, scale[0]), self.with_number(high, scale[1])
        if not shared and len(low) == 1 and len(high) == 1:
            return None  # Nothing is smaller than what was asked.
        pairs = self.matched(low, high)
        if pairs is None:
            return None
        ordered = [(_node(f), _node(f)) for f in shared] + pairs
        before: tuple[Unknown, Unknown] | None = None
        last: _Got = None
        for a, b in ordered:
            if before is None:
                last = _Found() if self.same(a, b) else self.le(a, b, depth)
                if last is None:
                    return None
                before = (a, b)
                continue
            last = self.step(before, last, (a, b), depth)
            if last is None:
                return None
            before = (before[0] * a, before[1] * b)
        return self.at_most(small, big, because=_facts(last))

    def with_number(self, factors: list[_Factor], number: Fraction) -> list[_Factor]:
        """The factors, with a number multiplied into the first one that is not a quotient."""
        if number == 1:
            return factors
        for place, (inverse, base) in enumerate(factors):
            if not inverse:
                return [*factors[:place], (False, _constant(number) * base), *factors[place + 1 :]]
        return [*factors, (False, _constant(number))]

    def matched(
        self, low: list[_Factor], high: list[_Factor]
    ) -> list[tuple[Unknown, Unknown]] | None:
        """Each factor below with one above, of the same unit and the same kind. Ones fill gaps."""
        pairs: list[tuple[Unknown, Unknown]] = []
        left = list(high)
        for factor in low:
            mate = next(
                (o for o in left if o[0] == factor[0] and o[1].dimension == factor[1].dimension),
                None,
            )
            if mate is None:
                if factor[0] or factor[1].dimension != _PLAIN:
                    return None
                pairs.append((_node(factor), _constant(Fraction(1))))
                continue
            left.remove(mate)
            pairs.append((_node(factor), _node(mate)))
        for factor in left:
            if factor[0] or factor[1].dimension != _PLAIN:
                return None
            pairs.append((_constant(Fraction(1)), _node(factor)))
        return pairs

    def step(
        self,
        before: tuple[Unknown, Unknown],
        earlier: _Got,
        pair: tuple[Unknown, Unknown],
        depth: int,
    ) -> _Got:
        """`P a <= Q b` from `P <= Q` and `a <= b`. Which signs it needs depends on the way."""
        (p, q), (a, b) = before, pair
        got = _Found() if self.same(a, b) else self.le(a, b, depth)
        if got is None:
            return None
        have = _facts(earlier, got)
        goal = (p * a, q * b)
        for first, second in ((a, q), (b, p)):
            signs = [self.at_least_zero(first, depth), self.at_least_zero(second, depth)]
            if None not in signs:
                found = self.at_most(*goal, because=[*have, *_facts(*signs)], quickly=False)
                if found is not None:
                    return found
        return None

    def quotient(
        self, small: Unknown, big: Unknown, below: Unknown, above: Unknown, depth: int
    ) -> _Got:
        """`1 / a <= 1 / b` from `b <= a` and `b > 0`."""
        order = self.le(above, below, depth)
        sign = self.at_least_zero(above, depth, True) if order is not None else None
        if order is None or sign is None:
            return None
        return self.at_most(small, big, because=_facts(order, sign))

    def root(self, small: Unknown, big: Unknown, under: Unknown, over: Unknown, depth: int) -> _Got:
        """`sqrt(a) <= sqrt(b)` from `a <= b`."""
        order = self.le(under, over, depth)
        if order is None:
            return None
        return self.at_most(small, big, because=_facts(order))

    # --- Signs. ---

    def at_least_zero(self, one: Unknown, depth: int, strict: bool = False) -> _Got:
        """Show that it is not below zero, or above it if `strict`, from its parts."""
        if not one.top:
            return None if strict else _Found()
        zero = Unknown({}, {}, one.dimension, True, None, True)
        large = len(_written_out(one.top)) > _SMALL
        if not large:
            found = self.at_most(zero, one, strict)
            if found is not None:
                return found
        if depth > _DEEP or self.tries > _STEPS:
            return None
        found = self.signs_of_parts(one, zero, depth, strict)
        if found is None and large:
            found = self.at_most(zero, one, strict)
        return found

    def signs_of_parts(self, one: Unknown, zero: Unknown, depth: int, strict: bool) -> _Got:
        """Show the sign of a formula from the signs of its terms, or of its factors."""
        terms = _terms(one)
        if len(terms) > 1:
            signs = [self.signed(sign, term, depth + 1, strict) for sign, term in terms]
            if None in signs:
                return None
            return self.at_most(zero, one, strict, because=_facts(*signs))
        size, factors = _flat(one)
        if size <= 0 or not factors or (len(factors) == 1 and factors[0][1] is one):
            return None
        product: Unknown | None = None
        last: _Got = None
        for factor in factors:
            node = _node(factor)
            got = self.at_least_zero(node, depth + 1, strict)
            if got is None:
                return None
            if product is None:
                product, last = node, got
                continue
            product = product * node
            last = self.at_most(
                Unknown({}, {}, product.dimension, True, None, True),
                product,
                strict,
                because=_facts(last, got),
                quickly=False,
            )
            if last is None:
                return None
        return self.at_most(zero, one, strict, because=_facts(last))

    def signed(self, sign: int, term: Unknown, depth: int, strict: bool) -> _Got:
        """That a term, or minus it, is not below zero."""
        if sign > 0:
            return self.at_least_zero(term, depth, strict)
        return self.at_least_zero(-term, depth, strict)


_Key = frozenset[tuple[tuple[tuple[int, int], ...], Fraction]]


def _kind(one: Unknown) -> str:
    """The way a formula was written, for putting like with like."""
    if one.shape is None:
        return "atom"
    _, factors = _flat(one)
    return f"{one.shape[0]}{len(factors)}"


def _node(factor: _Factor) -> Unknown:
    """The formula that a factor stands for."""
    inverse, base = factor
    return 1 / base if inverse else base


def _is_the_same(claim: Claim, other: Claim) -> bool:
    """Whether the other claim already says all that this one does."""
    here, there = _written_out(claim.of.top), _written_out(other.of.top)
    if here != there or claim.of.dimension != other.of.dimension:
        return False
    return other.kind == claim.kind or (other.kind == ">" and claim.kind == ">=")
