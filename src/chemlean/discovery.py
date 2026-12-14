"""Looking for what never changes in a motion, for what only rises, and for why something lasts.

`lasts` shows that something true at the start stays true, but has to be told why. That is mostly a
quantity that is kept, such as an energy, or one that only rises, such as a distance while the speed
is above zero. These look for both.

**How.** Multiply the parts of a motion together in every way, up to so many factors. A sum of such
products can only mean something if they have one unit, so each unit is looked at by itself. The
rate of a sum is the sum of the rates. So which sums have the rate 0 is a question about linear
equations, and which have a rate that adds up from things not below 0 is one about linear programs.
Both are answered in whole fractions.

**Nothing found is trusted.** The rate of each is worked out again before it is given back. For
`kept` it has to be 0 as a formula, so what is kept is kept wherever it has a value. For `rising`
the prover has to show that it is not below 0. And these give back data, which shows nothing until
`lasts` or `show` does. A search that errs finds less, and makes nothing false.
"""

import itertools
import random
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from fractions import Fraction

from chemlean.errors import ChemError
from chemlean.polynomials import ONE, Monomial, Polynomial, add, over, solve_nonnegative
from chemlean.prover import (
    _SIZES,
    Claim,
    Unknown,
    _a_case,
    _all_names_in,
    _as_claims,
    _Below,
    _Case,
    _dimension,
    _formula,
    _is_met,
    _is_not_zero,
    _is_plain_zero,
    _itself,
    _known,
    _mentions,
    _multiply,
    _names,
    _now,
    _pairs,
    _power,
    _rates,
    _replaced,
    _shown,
    _sign,
    _written_out,
)

_MOST = 3000
"""How many products are looked at. More take minutes, so the parts have to be named then."""
_COLUMNS = 600
"""How many products of facts one linear program may use."""
_TRIES = 150
"""How many cases are tried, for some that meet what is given."""
_ROUNDS = 3
"""How often `reasons` looks again, with what it found before taken for true."""


def kept(rates: object, made_of: Sequence[object] = (), factors: int = 4) -> list[Unknown]:
    """What never changes in a motion, of all sums of products of some parts.

        kept([(x, v), (v, -k * x)])  # [k x^2 + v^2]

    `rates` is as for `lasts`. `made_of` names the parts, such as `[v, G * M, 1 / r]`. Without it,
    they are the unknowns in the rates, the roots, and one over whatever is divided by. Each product
    has up to so many `factors`. What follows from others in the list is left out, such as
    the square of an energy, and so is what has no rate.

    It finds all that there are of these sums. There may be more that are made in another way, so
    an empty list does not show that nothing is kept. Each is kept wherever it has a value. Whether
    it keeps having one is for `lasts` to ask: y x / x says nothing once x is 0.
    """
    changing = _rates(rates)
    return _kept(changing, _parts(changing, made_of), factors)


def rising(
    rates: object,
    during: Sequence[object] = (),
    made_of: Sequence[object] = (),
    factors: int = 2,
) -> list[Unknown]:
    """What never falls in a motion while the claims in `during` are true, but is not `kept`.

        rising([(x, v), (v, -x - v)])  # [- v^2 - x^2], as rubbing takes the energy

    What never rises is in the list with the other sign. The parts are as for `kept`. It looks for a
    sum for each product, and not for every sum that there is.
    """
    changing = _rates(rates)
    parts = _parts(changing, made_of)
    never = _kept(changing, parts, factors)
    with _in_motion(changing):
        _use_all(_as_claims(during, "during"))
        return _rising(changing, parts, never, factors)


def reasons(
    rates: object,
    always: Sequence[object],
    start: Sequence[object],
    made_of: Sequence[object] = (),
    throughout: Sequence[object] = (),
    factors: int = 4,
) -> list[Claim]:
    """Why something lasts, as the claims that `lasts` needs in `never_falls`.

    `start` has a pair for each unknown that moves, with the name of what it is at the start. What
    is true then is given about those names:

        with given(x0**2 * k + v0**2 < k * a**2):
            return lasts(
                MOTION,
                always=[x**2 < a**2],
                never_falls=reasons(MOTION, always=[x**2 < a**2], start=[(x, x0), (v, v0)]),
            )

    It looks for what is `kept`, and for what is `rising` while `always` is true, and gives those
    that are needed. Print them to see why it is so. If they are not enough, it says what it found.
    """
    changing = _rates(rates)
    strict, nature = _as_claims(always, "always"), _as_claims(throughout, "throughout")
    if not strict or any(claim.kind != ">" for claim in strict):
        raise ChemError("`always` takes the claims with > or < that have to last")
    first = _pairs(start, "what they are at the start")
    if first.keys() != changing.keys():
        raise ChemError("`start` needs a pair for each unknown that has a rate, as in [(x, x0)]")
    for number, one in first.items():
        if one.dimension != _names[number].dimension and not _is_plain_zero(one):
            raise ChemError(f"the start of {_names[number].text} has another unit than it has")
    if any(_mentions(one, changing) for one in first.values()):
        raise ChemError("what something is at the start never changes, so it needs its own name")
    parts = _parts(changing, made_of)
    never = _kept(changing, parts, factors)
    with _in_motion(changing):
        fixed = _now.given[:]
        found: list[Claim] = []
        for _ in range(_ROUNDS):
            # What is known to rise can show that something else does.
            _now.given[:] = [*fixed, *strict]
            _use_all([*nature, *found])
            more = _rising(changing, parts, never, min(factors, 2))
            before = {str(claim) for claim in found}
            new = [c for c in (_since(one, first) for one in more) if str(c) not in before]
            found += new
            if not new:
                break
        found += [claim for one in never for claim in (_since(one, first), _since(-one, first))]
        needed = _needed(changing, strict, found, fixed, nature)
    if needed is None:
        what = "; ".join(str(claim) for claim in found) or "nothing"
        raise ChemError(
            f"cannot tell why '{strict[0]}' lasts. This was found to last: {what}. Name other "
            "parts with made_of=[...], or say more about the start"
        )
    return needed


# --- The parts of a motion, and their products. ---


@contextmanager
def _in_motion(changing: Mapping[int, Unknown]) -> Iterator[None]:
    """Take for true what is given and never changes, as `lasts` does."""
    before, moving = _now.given[:], _now.moving
    _now.given[:] = [claim for claim in before if not _mentions(claim.of, changing)]
    _now.moving = moving | changing.keys()
    try:
        yield
    finally:
        _now.given[:], _now.moving = before, moving


def _use_all(claims: Sequence[Claim]) -> list[Claim]:
    """Take these for true, where one may say why another has a value. Gives the rest."""
    waiting = list(claims)
    while waiting:
        left = [claim for claim in waiting if not _take(claim)]
        if len(left) == len(waiting):
            break
        waiting = left
    return waiting


def _take(claim: Claim) -> bool:
    if _has_value(claim.of):
        _now.given.append(claim)
        return True
    return False


def _has_value(formula: Unknown) -> bool:
    """Whether a quick search shows that it has a value. The prover looks for longer."""
    roots = [name for name in _all_names_in(formula.top, *_bases(formula))]
    return all(
        name.square is None or name.sure or _shown(name.square, False, quick=True) for name in roots
    ) and all(
        _shown(key.base, True, quick=True)
        or (not key.signed and _is_not_zero(key.base))
        or (key.signed and len(key.base) == 1 and _sign(key.base) > 0)  # Such as a root.
        for key in formula.below
    )


def _parts(changing: Mapping[int, Unknown], made_of: Sequence[object]) -> list[Unknown]:
    if made_of:
        parts = []
        for one in made_of:
            formula = _formula(one)
            if formula is None or not formula.top:
                raise ChemError(f"`made_of` takes formulas that are not 0, and not {one!r}")
            parts.append(formula)
        return parts
    names = list(changing)
    below: dict[_Below, Unknown] = {}
    for rate in changing.values():
        for key in rate.below:
            power = 1 if key.signed else 2  # What may be below zero is only divided by as a square.
            dimension = tuple(-power * d for d in _dimension(key.base))
            below.setdefault(key, Unknown({ONE: Fraction(1)}, {key: power}, dimension))
        names += [x for a in (rate.top, *(key.base for key in rate.below)) for m in a for x, _ in m]
    return [*(_itself(_names[x]) for x in dict.fromkeys(names)), *below.values()]


@dataclass(frozen=True)
class _Term:
    """A product of parts, with how many it has."""

    of: Unknown
    factors: int


def _terms(parts: Sequence[Unknown], factors: int) -> dict[tuple[int, ...], list[_Term]]:
    """All products of up to so many parts, for each unit. The shortest come first."""
    if type(factors) is not int or factors < 1:
        raise ChemError("`factors` is how many parts a product has at most, such as 4")
    if not parts:  # Without parts there is no product, however many factors are allowed.
        return {}
    many = 1
    for n in range(1, factors + 1):
        many = many * (len(parts) + n) // n
        if many > _MOST:  # It only grows, so there is no need to count on.
            raise ChemError(
                f"there are more than {_MOST} products of {len(parts)} parts, which is too many to "
                "look at; name fewer parts with made_of=[...], such as [v, G * M, 1 / r], or ask "
                "for fewer factors"
            )
    found: dict[tuple[int, ...], list[_Term]] = {}
    for n in range(1, factors + 1):
        for chosen in itertools.combinations_with_replacement(parts, n):
            product = chosen[0]
            for one in chosen[1:]:
                product = product * one
            found.setdefault(product.dimension, []).append(_Term(product, n))
    return found


# --- Equations between formulas. ---


def _on_one_line(formulas: Sequence[Unknown]) -> list[Polynomial]:
    """Formulas times the same thing above zero, so that none of them divides by anything."""
    below: dict[_Below, int] = {}
    for one in formulas:
        for key, power in one.below.items():
            below[key] = max(below.get(key, 0), power)
    found = []
    for one in formulas:
        top = one.top
        for key, power in below.items():
            top = _multiply(top, _power(key.base, power - one.below.get(key, 0)))
        found.append(_written_out(top))
    return found


def _dependences(columns: Sequence[Polynomial]) -> list[dict[int, Fraction]]:
    """For each column that the ones before it add up to: the numbers that make the sum 0."""
    pivots: dict[Monomial, tuple[Polynomial, dict[int, Fraction]]] = {}
    found = []
    for number, column in enumerate(columns):
        left, shares = column, {number: Fraction(1)}
        while left:
            largest = max(left)
            if largest not in pivots:
                pivots[largest] = (left, shares)
                break
            other, those = pivots[largest]
            scale = -left[largest] / other[largest]
            left = add(left, other, scale)
            for at, share in those.items():
                shares[at] = shares.get(at, Fraction(0)) + scale * share
        else:
            found.append({at: share for at, share in shares.items() if share})
    return found


def _new(terms: Sequence[Unknown], known: Sequence[Unknown]) -> list[Unknown]:
    """Those terms that are no sum of what is known and of the terms before them."""
    columns = _on_one_line([*known, *terms])
    old = {max(one) for one in _dependences(columns)}
    return [one for n, one in enumerate(terms, len(known)) if n not in old]


def _sum(shares: Mapping[int, Fraction], terms: Sequence[Unknown]) -> Unknown:
    """A sum of terms, with whole numbers that have no common factor."""
    numbers = list(shares.values())
    scale = Fraction(1)
    for one in numbers:
        scale *= (one * scale).denominator
    common = 0
    for one in numbers:
        common = _common(common, abs((one * scale).numerator))
    total = None
    for at, share in sorted(shares.items()):
        part = share * scale / common * terms[at]
        total = part if total is None else total + part
    assert total is not None
    return total


def _common(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a


# --- What is kept, and what rises. ---


def _made_from(
    known: Sequence[_Term], dimension: tuple[int, ...], factors: int
) -> Iterator[Unknown]:
    """Products of what is known not to change, that have a unit. One of them is 1."""
    if not any(dimension):
        yield Unknown({ONE: Fraction(1)}, {}, dimension)
    for n in range(1, factors + 1):
        for chosen in itertools.combinations_with_replacement(known, n):
            if sum(one.factors for one in chosen) <= factors:
                product = chosen[0].of
                for one in chosen[1:]:
                    product = product * one.of
                if product.dimension == dimension:
                    yield product


def _kept(changing: Mapping[int, Unknown], parts: Sequence[Unknown], factors: int) -> list[Unknown]:
    classes = _terms(parts, factors)
    if not classes:  # Nothing to add up, so nothing is kept.
        return []
    rates: dict[int, Unknown] = {}
    for dimension, terms in classes.items():
        for term in terms:
            rate = _change_if_any(term.of, changing)
            if rate is not None:
                rates[id(term.of)] = rate
        classes[dimension] = [term for term in terms if id(term.of) in rates]
    known = [_Term(one, 1) for one in parts if _is_zero(_change_if_any(one, changing))]
    found: list[Unknown] = []
    for most in range(1, factors + 1):
        for dimension, terms in classes.items():
            if not any(term.factors == most for term in terms):
                continue
            here = [term.of for term in terms if term.factors <= most]
            here = _new(here, list(_made_from(known, dimension, most)))
            if not here:
                continue
            for shares in _dependences(_on_one_line([rates[id(one)] for one in here])):
                one = _sum(shares, here)
                if one.top[min(one.top)] < 0:  # It is kept with either sign, so it starts with +.
                    one = -one
                if not _written_out(one.change(changing).top):
                    found.append(one)
                    known.append(_Term(one, most))
    return found


def _rising(
    changing: Mapping[int, Unknown],
    parts: Sequence[Unknown],
    never: Sequence[Unknown],
    factors: int,
) -> list[Unknown]:
    classes = _terms(parts, factors)
    rate_of = {id(one): _rate_if_any(one, changing) for one in parts}
    known = [_Term(one, 1) for one in parts if _is_zero(rate_of[id(one)])]
    cases = _some_cases([*parts, *changing.values()])
    found: list[Unknown] = []
    for dimension, terms in classes.items():
        same = [one for one in never if one.dimension == dimension]
        # Nothing new is said by what was found times a number that never changes.
        for one in found:
            rest = tuple(a - b for a, b in zip(dimension, one.dimension, strict=True))
            same += [one * other for other in _made_from(known, rest, factors - 1)]
        here = [term.of for term in terms if _rate_if_any(term.of, changing) is not None]
        here = _new(here, [*_made_from(known, dimension, factors), *same])
        if not here:
            continue
        rates = [one.change(changing) for one in here]
        single: set[int] = set()
        for at, rate in enumerate(rates):
            for sign in (1, -1):
                if _rises(sign * rate, cases):
                    found.append(sign * here[at])
                    single.add(at)
                    break
        lines = _on_one_line(rates)
        facts = _facts_for(lines)
        settled = set(single)
        for at, others in _partners(len(here)):
            for sign in (1, -1):
                shares = None if at in settled else _with_others(at, sign, others, lines, facts)
                if shares is None:
                    continue
                one = _sum(shares, here)
                if _rises(one.change(changing), cases):
                    settled |= shares.keys()
                    found.append(one)
    return found


def _partners(many: int) -> Iterator[tuple[int, list[int]]]:
    """Which others to look at with each. The shortest sums say the most, so pairs come first."""
    for at in range(many):
        yield from ((at, [other]) for other in range(many) if other != at)
    for at in range(many):
        yield at, [other for other in range(many) if other != at]


def _rate_if_any(one: Unknown, changing: Mapping[int, Unknown]) -> Unknown | None:
    """How fast something changes, if both that and itself surely have a value."""
    rate = _change_if_any(one, changing) if _has_value(one) else None
    return rate if rate is not None and _has_value(rate) else None


def _change_if_any(one: Unknown, changing: Mapping[int, Unknown]) -> Unknown | None:
    """The formula for how fast something changes. A root that may be zero has none."""
    try:
        return one.change(changing)
    except ChemError:
        return None


def _is_zero(rate: Unknown | None) -> bool:
    return rate is not None and _is_plain_zero(rate)


def _some_cases(formulas: Sequence[Unknown]) -> list[_Case]:
    """A few cases that meet all that is given, if one is found.

    A formula that is below zero in one of them is not worth a search for a proof, and a search that
    fails is what takes long. From the first case on, one number at a time is changed.
    """
    chance = random.Random(0)
    # Each formula is asked to be itself, so that its unknowns get a number too.
    first = _a_case([*_now.given, *(Claim(one - one, "==") for one in formulas)], 3000)
    if first is None:
        return []
    for name in _all_names_in(*(a for one in formulas for a in (one.top, *_bases(one)))):
        if name.square is None and name.inverse is None and name.least is None:
            first.setdefault(name.number, (name.above or 0) + chance.choice(_SIZES))
    if not first:  # There is only one case if nothing is unknown.
        return [first]
    cases = [first]
    for _ in range(_TRIES):
        case = dict(chance.choice(cases))
        number = chance.choice(list(case))
        low = None if number in _now.moving else _names[number].above
        size = chance.choice(_SIZES)
        case[number] = size * chance.choice((1, -1, 0)) if low is None else size + low
        if case not in cases and _is_met(_now.given, case):
            cases.append(case)
    return cases


def _bases(formula: Unknown) -> list[Polynomial]:
    return [key.base for key in formula.below]


def _rises(rate: Unknown, cases: Sequence[_Case]) -> bool:
    """Whether a rate is shown not to be below zero, after a look for a case in which it is."""
    claim = Claim(rate, ">=")
    top = Claim(-rate, ">")
    return not any(_is_met([top], case) for case in cases) and claim.holds(quickly=True)


def _facts_for(goals: Sequence[Polynomial]) -> list[Polynomial]:
    """Products of known facts and of squares, none below zero, that share terms with the goals."""
    known = [fact.of for fact in _known(*goals)]
    above = {
        next(iter(one))[0][0]
        for one in known
        if len(one) == 1 and next(iter(one.values())) > 0 and _is_one_name(next(iter(one)))
    }
    bases: list[Polynomial] = [{ONE: Fraction(1)}, *known]
    bases += [_multiply(a, b) for a, b in itertools.combinations_with_replacement(known, 2)]
    wanted = sorted({monomial for goal in goals for monomial in goal})
    found: dict[frozenset[tuple[Monomial, Fraction]], Polynomial] = {}
    for base in bases:
        for monomial, piece in itertools.product(wanted, base):
            rest = over(monomial, piece)
            if rest is None or any(n % 2 and x not in above for x, n in rest):
                continue
            column = _written_out(_multiply(base, {rest: Fraction(1)}))
            if column and len(found) < _COLUMNS:
                found.setdefault(frozenset(column.items()), column)
    for left, right in itertools.combinations(wanted, 2):
        # (a - b)^2 and (a + b)^2, for two terms that are squares.
        if all(n % 2 == 0 for _, n in (*left, *right)):
            half = [tuple((x, n // 2) for x, n in one) for one in (left, right)]
            for sign in (1, -1):
                root = {half[0]: Fraction(1), half[1]: Fraction(sign)}
                column = _written_out(_multiply(root, root))
                if len(found) < _COLUMNS:
                    found.setdefault(frozenset(column.items()), column)
    return list(found.values())


def _is_one_name(monomial: Monomial) -> bool:
    return len(monomial) == 1 and monomial[0][1] == 1


def _with_others(
    at: int,
    sign: int,
    others: Sequence[int],
    rates: Sequence[Polynomial],
    facts: Sequence[Polynomial],
) -> dict[int, Fraction] | None:
    """Numbers for some other rates, with which this one and they add up from facts."""
    columns = [*facts]
    for n in others:
        columns += [rates[n], add({}, rates[n], -1)]
    target = add({}, rates[at], sign)
    found = solve_nonnegative(columns, target, [False] * len(columns)) if target else None
    if found is None:
        return None
    shares = {at: Fraction(sign)}
    for n, (plus, minus) in zip(
        others, zip(found[len(facts) :: 2], found[len(facts) + 1 :: 2], strict=True), strict=True
    ):
        if plus != minus:
            shares[n] = minus - plus
    return shares


# --- Why something lasts. ---


def _since(one: Unknown, first: Mapping[int, Unknown]) -> Claim:
    """That something is at least what it was at the start."""
    return Claim(one - _replaced(one, first), ">=")


def _needed(
    changing: Mapping[int, Unknown],
    strict: Sequence[Claim],
    found: Sequence[Claim],
    fixed: Sequence[Claim],
    nature: Sequence[Claim],
) -> list[Claim] | None:
    """The fewest of the claims, as far as dropping one by one finds them, that are enough."""

    if not _last(strict, found, fixed, nature, quickly=True) and not _last(
        strict, found, fixed, nature, quickly=False
    ):
        return None
    needed = list(found)
    for claim in found:
        fewer = [one for one in needed if one is not claim]
        # One may only be there so that another is shown to rise.
        if _never_fall(changing, strict, fewer, fixed, nature) and _last(
            strict, fewer, fixed, nature, quickly=True
        ):
            needed = fewer
    return needed


def _never_fall(
    changing: Mapping[int, Unknown],
    strict: Sequence[Claim],
    some: Sequence[Claim],
    fixed: Sequence[Claim],
    nature: Sequence[Claim],
) -> bool:
    """Whether the first step of `lasts` goes through with these, in their order."""
    _now.given[:] = [*fixed, *strict]
    waiting = _use_all(nature)
    for claim in some:
        rate = _rate_if_any(claim.of, changing)
        if rate is None or not Claim(rate, ">=").holds(quickly=True):
            return False
        _now.given.append(claim)
        waiting = _use_all(waiting)
    return True


def _last(
    strict: Sequence[Claim],
    some: Sequence[Claim],
    fixed: Sequence[Claim],
    nature: Sequence[Claim],
    quickly: bool,
) -> bool:
    """Whether the second step of `lasts` goes through with these. It is `lasts` that shows it."""
    _now.given[:] = fixed
    just_true = [Claim(claim.of, ">=") for claim in strict]
    left = _use_all([*just_true, *some, *nature])
    if any(claim is one for claim in left for one in (*just_true, *some)):
        return False
    return all(claim.holds(quickly=quickly) for claim in strict)
