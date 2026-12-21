"""The moment within a step at which a followed number is zero.

`_crossing` finds, for a polynomial that changes sign in a step, a tube for the moment of that
sign change and the shorter step that ends there. `orbits.py` uses it to stop at a moment at
which something has no value, such as a divisor reaching zero.

Nothing here is trusted: `_check_reaches` in `certificates/` checks each crossing again.
"""

from collections.abc import Sequence
from fractions import Fraction

from totum.certificates import Polynomial, Tube
from totum.certificates.tubes import _value
from totum.motions.orbit_steps import _Guess, _series, _tried
from totum.prover.witness.paths import Stride


def _crossing(
    guess: _Guess, tubes: Sequence[Tube], step: Stride, of: Polynomial
) -> tuple[Tube | None, Stride | None, bool]:
    """When a formula passes through zero in a step, from 0 to 1, for each place in the box.

    If only some of the motions have passed by its end, this gives a shorter step to go on with, so
    that all of them pass in the next. The last says whether it may be zero in this step at all.
    """
    one, most = guess.one, guess.most
    value = _value(of, step.tubes(), most)
    nothing = Tube({}, 0, one)
    side = 1 if value.at(0).least() > 0 else -1
    if nothing.plus(value.at(0), side).least() <= 0:
        return None, None, True  # It begins there, so wait until it has left.
    cells = 64
    passed = next(
        (
            n
            for n in range(1, cells + 1)
            if nothing.plus(_at(value, Fraction(n, cells)), side).least() <= 0
        ),
        None,
    )
    if passed is None:
        return None, None, False
    when = _moment(guess, value, side)
    if when:
        return when, None, True
    # Stop well before the first one passes, so that the next step has room on both sides.
    stop = (passed - 1) * 3 // 4
    if not stop:
        return None, None, True
    return None, _step_of(guess, tubes, step.time * Fraction(stop, cells)), True


def _moment(guess: _Guess, value: Tube, side: int) -> Tube | None:
    """The time at which something passes through zero, as a polynomial in the places."""
    one, most = guess.one, guess.most
    middle = [0] * (max(powers[0] for powers in value.terms) + 1)
    for powers, number in value.terms.items():
        if not any(powers[1:]):
            middle[powers[0]] = number

    def at_middle(time: int, slope: bool = False) -> int:
        total = 0
        for power in range(len(middle) - 1, int(slope) - 1, -1):
            total = total * time // one + middle[power] * (power if slope else 1)
        return total

    cells = [one * n // 64 for n in range(65)]
    late = next((time for time in cells if at_middle(time) * side <= 0), None)
    if not late:
        return None
    early = late - one // 64
    while late - early > 1:
        half = (early + late) // 2
        early, late = (half, late) if at_middle(half) * side > 0 else (early, half)
    slope = at_middle(late, slope=True)
    if slope * side >= 0:
        return None
    time = Tube({guess.nothing: late}, 0, one)
    for _ in range(2 * guess.motion.bends + 2):  # Each time, one more power of a place is right.
        gap = value.when(time, most)
        time = time.plus(Tube({p: -n * one // slope for p, n in gap.terms.items()}, 0, one))
    gap = value.when(time, most)
    off = 2 * (gap.size() + gap.off) * one // abs(slope) + 2
    for _ in range(8):
        when = Tube(time.terms, off, one)
        if min(when.least(), Tube({guess.nothing: one}, 0, one).plus(when, -1).least()) < 0:
            return None
        sooner, later = (value.when(_later(time, more), most) for more in (-off, off))
        room = value.off // 8  # The checker puts it in another order, and so rounds in another.
        if min(_on(sooner, side), _on(later, -side)) > room:
            return when
        off *= 2
    return None


def _on(value: Tube, side: int) -> int:
    """How far something is above zero at least, or below it if `side` is -1."""
    return Tube({}, 0, value.one).plus(value, side).least()


def _later(time: Tube, by: int) -> Tube:
    nothing = (0,) * len(next(iter(time.terms)))
    return time.plus(Tube({nothing: by}, 0, time.one))


def _step_of(guess: _Guess, tubes: Sequence[Tube], long: Fraction) -> Stride | None:
    """A step of just this time."""
    return _tried(guess, tubes, _series(guess, tubes, long), long)


def _at(value: Tube, time: Fraction) -> Tube:
    """What a tube is at one time within the step, nearly."""
    total: dict[tuple[int, ...], int] = {}
    for powers, number in value.terms.items():
        rest = (0, *powers[1:])
        total[rest] = total.get(rest, 0) + round(number * time ** powers[0])
    return Tube(total, value.off, value.one)
