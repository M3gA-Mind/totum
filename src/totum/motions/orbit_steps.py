"""One step of following a motion from a box: the guess, the start, and the polynomials.

`_Motion` is what was asked. `_Guess` holds the same motion in the atoms of the checker, with the
size of its smallest unit. `_begin` puts the start in a tube, and `_step` and `_tried` choose a
step of time and write, for each number that changes, a polynomial in the time and the places of
the start, with a bound on what it leaves out. `orbits.py` chains the steps; `orbit_turns.py`
turns the box of errors between them.

Nothing here is trusted. `_check_reaches` in `certificates/` goes through every step again.
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from math import isqrt

from totum.certificates import Polynomial, Refused, Tube
from totum.certificates.tubes import _elementary_tube, _value
from totum.errors import ChemError
from totum.prover import (
    Claim,
    Shown,
    Unknown,
    _about_motion,
    _itself,
    _Name,
    _names,
)
from totum.prover.witness.paths import Stride, motion_unknowns

_Coefficient = dict[tuple[int, ...], int]
"""What stands before one power of time: a polynomial in the places within the box."""


@dataclass(frozen=True)
class _Motion:
    rates: dict[int, Unknown]
    start: list[Claim]
    given: list[Claim]
    within: Fraction
    digits: int
    bends: int
    steps: int

    def moving(self) -> list[Unknown]:
        """Each unknown that has a rate."""
        return [_itself(_names[number]) for number in self.rates]

    def still(self, claims: Sequence[Claim]) -> list[_Name]:
        """The unknowns without a rate. All of them are followed, so none of them may change."""
        formulas = [*self.rates.values(), *(c.of for c in (*self.start, *self.given, *claims))]
        return [one for one in motion_unknowns(formulas) if one.number not in self.rates]

    def shown(self, goal: Sequence[Claim], still: Sequence[_Name]) -> Shown:
        """What this is about to show, so far without its steps."""
        return _about_motion("reaches", self.rates, still, self.given, start=self.start, goal=goal)


@dataclass
class _Guess:
    """One motion in the atoms of the checker, with the size of its smallest unit."""

    motion: _Motion
    kinds: list[tuple[str, Polynomial]]
    gaps: list[Polynomial]
    """Sums of unknowns, such as x - y, each of which is numbered after all atoms."""
    changes: list[Polynomial]
    """How fast each atom changes, written with gaps."""
    of: list[Polynomial]
    """What each root is of, and what each one over something is over, written with gaps."""
    known: list[tuple[str, Polynomial]]
    """What is known of the start."""
    many: int = 0
    """How many unknowns start anywhere between two numbers."""
    bits: int = 0
    order: int = 0
    moving: frozenset[int] = frozenset()
    """Which atoms are unknowns that have a rate."""
    products: list[tuple[int, ...]] = field(default_factory=list)
    """All products of atoms that the rates need, each after the one that is shorter by one."""

    @property
    def one(self) -> int:
        """1, in the smallest unit."""
        return int(2**self.bits)

    @property
    def most(self) -> tuple[int, int, int]:
        """What is kept of a product, as `Tube.times` takes it."""
        return self.order, self.motion.bends, self.many

    @property
    def nothing(self) -> tuple[int, ...]:
        """No power of time, of any place, or of any error."""
        return (0,) * (1 + self.many + len(self.motion.rates))

    def beside(self, tubes: Sequence[Tube]) -> list[Tube]:
        """The tubes of all atoms, and after them that of each gap."""
        return [*tubes, *(_value(gap, tubes, self.most) for gap in self.gaps)]

    def degree(self, powers: tuple[int, ...]) -> int:
        """The degree of a term without time. Errors count so much that they stay alone."""
        return sum(powers[: self.many]) + self.motion.bends * sum(powers[self.many :])


def _spread(monomial: tuple[tuple[int, int], ...]) -> list[int]:
    return [atom for atom, power in monomial for _ in range(power)]


def _bounds(
    guess: _Guess, formulas: Sequence[Polynomial], tubes: Sequence[Tube]
) -> list[tuple[Fraction, Fraction]]:
    """Two numbers for each formula, rounded away from it to about what is known."""
    found = []
    for of in formulas:
        value = _value(of, tubes, guess.most)
        low = Fraction(value.least(), guess.one)
        high = Fraction(-Tube({}, 0, guess.one).plus(value, -1).least(), guess.one)
        unit = Fraction(1)
        while unit * 20 > high - low and unit > Fraction(1, guess.one):
            unit /= 10
        while unit * 200 < high - low:
            unit *= 10
        found.append(((low / unit).__floor__() * unit, (high / unit).__ceil__() * unit))
    return found


# --- The start. ---


def _begin(guess: _Guess, names: Sequence[str]) -> list[Tube]:
    """A tube for each atom that holds all that the start allows."""
    boxes: dict[int, tuple[Fraction, Fraction]] = {}
    equal: dict[int, list[Polynomial]] = {}
    for atom, (kind, _) in enumerate(guess.kinds):
        if kind == "unknown":
            low, high, equal[atom] = _between(atom, guess.known)
            if low is not None and high is not None:
                boxes[atom] = (low, high)
            elif not equal[atom]:
                raise ChemError(
                    f"nothing says between which numbers {names[atom]} starts; add both to "
                    "`start`, or to `with given(...):` if it never changes"
                )
    wide = [atom for atom, (low, high) in boxes.items() if low < high]
    guess.many = len(wide)
    sizes = [max(abs(low), abs(high)) for low, high in boxes.values()]
    least = min((size for size in sizes if size), default=Fraction(1))
    # What is small needs a small unit, and so does one over what is large.
    far = max(1 / min(least, Fraction(1)), *sizes, Fraction(1))
    guess.bits = 4 * guess.motion.digits + 24 + far.__ceil__().bit_length()
    tubes: dict[int, Tube] = {}
    waiting = list(range(len(guess.kinds)))
    while waiting:
        left = []
        for atom in waiting:
            kind, of = guess.kinds[atom]
            if atom in boxes:
                low, high = boxes[atom]
                terms = {guess.nothing: round((low + high) / 2 * guess.one)}
                if low < high:
                    place = wide.index(atom) + 1
                    powers = tuple(int(n == place) for n in range(len(guess.nothing)))
                    terms[powers] = ((high - low) / 2 * guess.one).__ceil__()
                exact = ((low + high) / 2 * guess.one).denominator == 1
                tubes[atom] = Tube(terms, 0 if exact else 1, guess.one)
                continue
            options = equal.get(atom, [of])
            ready = next((o for o in options if _all_atoms(o) <= tubes.keys()), None)
            if ready is None:
                left.append(atom)
                continue
            everything = _in_order(tubes, len(guess.kinds), guess)
            if kind != "unknown":
                ready, everything = guess.of[atom], guess.beside(everything)
            value = _value(ready, everything, guess.most)
            found = value if kind == "unknown" else _solve(guess, kind, value)
            if found is None:
                raise ChemError(
                    "a formula in `rates` or in the goal may have no value at the start; begin in "
                    "a smaller box"
                )
            tubes[atom] = found
        if len(left) == len(waiting):
            raise ChemError(f"nothing says where {names[left[0]] or 'a formula'} starts")
        waiting = left
    return _in_order(tubes, len(guess.kinds), guess)


def _in_order(tubes: Mapping[int, Tube], many: int, guess: _Guess) -> list[Tube]:
    nothing = Tube({guess.nothing: 0}, 0, guess.one)
    return [tubes.get(atom, nothing) for atom in range(many)]


def _all_atoms(a: Polynomial) -> set[int]:
    return {atom for monomial in a for atom, _ in monomial}


def _between(
    atom: int, known: Sequence[tuple[str, Polynomial]]
) -> tuple[Fraction | None, Fraction | None, list[Polynomial]]:
    """The two numbers that an unknown starts between, and the formulas that it is equal to."""
    low: list[Fraction] = []
    high: list[Fraction] = []
    equal: list[Polynomial] = []
    alone = ((atom, 1),)
    for kind, of in known:
        times = of.get(alone)
        if not times or kind == "!=":
            continue
        rest = {monomial: -number / times for monomial, number in of.items() if monomial != alone}
        if set(rest) <= {()}:
            number = rest.get((), Fraction(0))
            low += [number] if kind == "==" or times > 0 else []
            high += [number] if kind == "==" or times < 0 else []
        elif kind == "==" and atom not in _all_atoms(rest):
            equal.append(rest)
    return max(low, default=None), min(high, default=None), equal


def _solve(guess: _Guess, kind: str, of: Tube) -> Tube | None:
    """A tube for a derived atom over the argument tube.

    It gives nothing if there may be no such number.
    """
    one, most = guess.one, guess.most
    if kind in ("exp", "log"):
        try:
            return _elementary_tube(kind, of, most)
        except Refused:
            return None
    nothing = guess.nothing
    middle = of.terms.get(nothing, 0)
    unit, plain = Tube({nothing: one}, 0, one), Tube(of.terms, 0, one)
    if not middle or (kind == "root" and middle < 0):
        return None
    over = Tube(
        {nothing: one * one // (middle if kind == "inverse" else isqrt(middle * one))}, 0, one
    )
    for _ in range(guess.motion.bends.bit_length() + 1):
        if kind == "inverse":  # i + i (1 - i D)
            gap = unit.plus(over.times(plain, most), -1)
            over = over.plus(over.times(gap, most))
        else:  # For one over the root: i + i (1 - i^2 p) / 2
            gap = unit.plus(over.times(over, most).times(plain, most), -1)
            more = over.times(gap, most)
            over = over.plus(Tube({p: n // 2 for p, n in more.terms.items()}, 0, one))
        over = Tube(over.terms, 0, one)
    found = over if kind == "inverse" else Tube(over.times(plain, most).terms, 0, one)
    # How wide the tube has to be, as `_check_start` asks for it.
    if kind == "inverse":
        below = max(of.least(), Tube({}, 0, one).plus(of, -1).least())
        gap = found.times(of, most).plus(unit, -1)
    else:
        below = found.least()
        gap = found.times(found, most).plus(of, -1)
    if below <= 0 or (kind == "root" and of.least() < 0):
        return None
    return Tube(found.terms, (gap.size() + gap.off) * one // below + 1, one)


# --- One step. ---


def _step(guess: _Guess, tubes: Sequence[Tube], long: Fraction) -> Stride | None:
    """A step of at most some time, or nothing if none was found."""
    series = _series(guess, tubes, long)
    for _ in range(60):
        while not _is_short_enough(guess, series):
            long *= Fraction(3, 4)
            series = _shortened(series, Fraction(3, 4))
        step = _tried(guess, tubes, series, long)
        if step:
            return step
        long /= 2
        series = _shortened(series, Fraction(1, 2))
    return None


def _series(guess: _Guess, tubes: Sequence[Tube], long: Fraction) -> list[list[_Coefficient]]:
    """What stands before each power of time, for each atom, from the law of motion."""
    one = guess.one
    series = [[{powers[1:]: n for powers, n in tube.terms.items()}] for tube in tubes]
    products: dict[tuple[int, ...], list[_Coefficient]] = {
        (atom,): found for atom, found in enumerate(series)
    }
    apart: list[list[_Coefficient]] = [[_of_gap(gap, series, 0, one)] for gap in guess.gaps]
    products |= {(len(series) + at,): found for at, found in enumerate(apart)}
    for product in guess.products:
        products.setdefault(product, [])
    bends = guess.motion.bends

    def lowest_first(one: _Coefficient) -> list[tuple[int, tuple[int, ...], int]]:
        return sorted((guess.degree(powers), powers, number) for powers, number in one.items())

    sorted_by = [[lowest_first(one) for one in found] for found in [*series, *apart]]
    for power in range(guess.order):
        for product in guess.products:
            if len(product) > 1:
                some = products[product[:-1]]
                total: _Coefficient = {}
                for n in range(power + 1):
                    others = sorted_by[product[-1]][power - n]
                    for p, a in some[n].items():
                        left = bends - guess.degree(p)
                        for degree, q, b in others:
                            if degree > left:
                                break
                            powers = tuple(map(int.__add__, p, q, strict=True))
                            total[powers] = total.get(powers, 0) + a * b
                products[product].append({powers: n // one for powers, n in total.items()})
        for atom, change in enumerate(guess.changes):
            sums: dict[tuple[int, ...], Fraction] = {}
            for monomial, number in change.items():
                scale = number * long / (power + 1)
                if monomial:
                    for powers, n in products[tuple(_spread(monomial))][power].items():
                        sums[powers] = sums.get(powers, Fraction(0)) + scale * n
                elif not power:
                    nothing = guess.nothing[1:]
                    sums[nothing] = sums.get(nothing, Fraction(0)) + scale * one
            series[atom].append({powers: round(n) for powers, n in sums.items() if round(n)})
            sorted_by[atom].append(lowest_first(series[atom][-1]))
        for at, gap in enumerate(guess.gaps):
            apart[at].append(_of_gap(gap, series, power + 1, one))
            sorted_by[len(series) + at].append(lowest_first(apart[at][-1]))
    return series


def _of_gap(
    gap: Polynomial, series: list[list[_Coefficient]], power: int, one: int
) -> _Coefficient:
    """What stands before one power of time in a gap, which is a sum of unknowns."""
    total: dict[tuple[int, ...], Fraction] = {}
    for monomial, number in gap.items():
        if monomial:
            [(atom, _)] = monomial
            for powers, n in series[atom][power].items():
                total[powers] = total.get(powers, Fraction(0)) + number * n
        elif not power:
            nothing = (0,) * len(next(iter(series[0][0])))
            total[nothing] = total.get(nothing, Fraction(0)) + number * one
    return {powers: round(n) for powers, n in total.items()}


def _shortened(series: list[list[_Coefficient]], by: Fraction) -> list[list[_Coefficient]]:
    return [
        [{p: round(n * by**power) for p, n in one.items()} for power, one in enumerate(found)]
        for found in series
    ]


def _size(one: _Coefficient) -> int:
    return sum(map(abs, one.values()))


def _is_short_enough(guess: _Guess, series: list[list[_Coefficient]]) -> bool:
    """Whether what comes after the last power is likely to be small enough."""
    for found in series:
        whole = max(map(_size, found))
        last = max(_size(found[-1]), _size(found[-2]))
        if last * 10**guess.motion.digits > whole and last > 1:
            return False
    return True


def _tried(
    guess: _Guess, tubes: Sequence[Tube], series: list[list[_Coefficient]], long: Fraction
) -> Stride | None:
    """The step with these polynomials, if a width is found that no motion can leave.

    What the rate of each is off by depends on how wide all tubes are. So begin with no width, see
    how far off the rates are, take that as the next width, and go on until it no longer grows.
    """
    one = guess.one
    start = [
        Tube(
            {
                (power, *p): n
                for power, c in enumerate(found)
                for p, n in c.items()
                if n or not power
            }
            or {guess.nothing: 0},
            tube.off,
            one,
        )
        for found, tube in zip(series, tubes, strict=True)
    ]
    exact = guess.beside([Tube(tube.terms, 0, one) for tube in start])
    made: dict[tuple[int, ...], Tube] = {}
    off: dict[tuple[int, ...], int]
    rates = [{m: n * long for m, n in change.items()} for change in guess.changes]
    gaps = [
        _value(rate, exact, guess.most, made).plus(tube.slope(), -1)
        for rate, tube in zip(rates, start, strict=True)
    ]
    rests = [gap.size() + gap.off for gap in gaps]
    sizes = {product: tube.size() for product, tube in made.items()}
    sizes |= {(atom,): tube.size() for atom, tube in enumerate(exact)}
    grow = [2 * rest + 2 if rate else 0 for rest, rate in zip(rests, rates, strict=True)]
    for _ in range(40):
        off = {
            (atom,): tube.off + more
            for atom, (tube, more) in enumerate(zip(start, grow, strict=True))
        }
        for at, gap in enumerate(guess.gaps, start=len(start)):
            wide = sum((abs(n) * off[(m[0][0],)]).__ceil__() + 1 for m, n in gap.items() if m)
            off[(at,)] = exact[at].off + wide
        for product in guess.products:
            if len(product) > 1:
                rest, last = product[:-1], product[-1:]
                cross = off[rest] * sizes[last] + off[last] * (sizes[rest] + off[rest])
                off[product] = made[product].off + cross // one + 2
        needed = [
            rest
            + sum((abs(n) * off[tuple(_spread(m))]).__ceil__() + 1 for m, n in rate.items() if m)
            for rest, rate in zip(rests, rates, strict=True)
        ]
        fits = all(
            not rate or need < more for rate, need, more in zip(rates, needed, grow, strict=True)
        )
        if fits:
            stride = Stride(long, start, grow)
            logs = [guess.of[n] for n, (kind, _) in enumerate(guess.kinds) if kind == "log"]
            if logs:
                around = guess.beside(stride.tubes())
                if any(_value(of, around, guess.most).least() <= 0 for of in logs):
                    return None
            return stride
        grow = [
            max(more, need + need // 8 + 2) if rate else 0
            for rate, need, more in zip(rates, needed, grow, strict=True)
        ]
        if any(
            more > max(one, size)
            for more, size in zip(grow, (t.size() for t in exact[: len(grow)]), strict=True)
        ):
            return None
    return None
