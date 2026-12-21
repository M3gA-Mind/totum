"""The box of the errors of a followed motion, turned along the directions in which they grew.

If each number had its own bound, the box around them would have to grow with each turn of the
motion. `_turn` lays a second box, for the errors, along the directions in which they grew
most, as Lohner did it, with whole numbers only. `_directions` finds those directions.

Nothing here is trusted: `_check_reaches` in `certificates/` checks each turn again.
"""

from collections.abc import Sequence
from math import isqrt

from totum.certificates import Tube
from totum.certificates.tubes import _value
from totum.motions.orbit_steps import _Guess, _in_order, _solve

_FINE = 1 << 80


def _turn(
    guess: _Guess, old: Sequence[Tube], scale: Sequence[int]
) -> tuple[list[Tube], list[list[int]], bool] | None:
    """New tubes that hold the old ones, with all errors in a box that lies along them.

    See `_turned` in `certificates/` for why that is enough. `scale` has a usual size of each
    atom, so that metres and kilograms can be compared. It gives nothing if a root or something that
    is divided by has come too close to zero. With the tubes come the numbers for the checker, and
    whether an error was too wide for the box.

    **How wide the box is.** Let g be the gap of each atom that moves: what it is off from the part
    of its tube that has no error. A gap has a number g[p] for each old error p, and its `off`. A
    new error lies along a direction q. It is the sum of q g / s over the atoms, with their scales
    s, divided by its width w. The checker gets this as whole numbers C = q `one`^3 // (`_FINE` s
    w), in `back`. For the error to be from -1 to 1, it asks that

        the sum over p of |the sum of C g[p]|, and the sum of |C| `off`, are at most `one`^2 in all.

    Were nothing rounded, the left side would be S `one`^2 / (`_FINE` w), where S is the sum over p
    of |the sum of q g[p] `one` / s|, and the sum of |q| `off` `one` / s. So w = S / `_FINE` would
    do, which is how far the gaps go along q. Three things are rounded, each by less than 1:

    - Each q g[p] `one` // s in `sums`, down. So for each p, the true sum is less than `size` more
      than what was found.
    - Each |q| `off` `one` // s in `sums`, down. For that, 1 is added to it.
    - Each C, down. With numbers that are off by less than 1, the left side is off by less than
      the sizes of all gaps and their `off`, which is `missing`.

    So the left side is at most R `one`^2 / (`_FINE` w) + `missing`, where R is the sum of `sums`
    and `size` for each p. This is at most `one`^2 for w = R `one`^2 / (`_FINE` (`one`^2 -
    `missing`)), rounded up, and that is the width. The first two are not a unit together, as
    `_FINE` is large. The third is a share of the width, `missing` / `one`^2, which is how wide the
    errors are over `one`. With 12 digits `one` is 2^73 at least, so errors that add up to 1 make
    the box wider by one part in 2^73. So the box is a unit or two wider than the gaps along it, and
    how many steps there are does not matter.

    A width has 20 bits at least, so that `times` has some digits. What is rounded in `times`, and
    what the directions are off from a right angle, needs no room in the box. It is `missed`, which
    is found as the checker finds it, and is the `off` of the new tube.

    **Out of the box.** The numbers C are about `one`^2 over the gap. For a gap of more than
    `one`^2 they would be less than 1, so whole numbers cannot say them. An atom whose gap is more
    than `one`^2 / (2 `size`) is `outside`: its C are 0, no new error is in its tube, and its gap is
    the `off` of that. Its error then grows as fast as a bound without a direction does. The others
    keep their box, and their `missing` is at most half of `one`^2, so no width is more than twice
    what the gaps are along it. With 12 digits, such a gap is an error of about 10^21, as of a
    number that has grown from 1 to 10^32.
    """
    one, first = guess.one, 1 + guess.many
    moving = sorted(guess.moving)
    size = len(moving)
    plain = [{p: n for p, n in tube.terms.items() if not any(p[first:])} for tube in old]
    gaps = [
        Tube({p: n for p, n in old[atom].terms.items() if any(p[first:])}, old[atom].off, one)
        for atom in moving
    ]
    outside = [2 * size * (gap.size() + gap.off) > one * one for gap in gaps]
    inner = [Tube({}, 0, one) if out else gap for gap, out in zip(gaps, outside, strict=True)]
    missing = sum(gap.size() + gap.off for gap in inner)
    places = sorted({powers for gap in inner for powers in gap.terms})
    columns = [
        [gap.terms.get(p, 0) * _FINE // scale[a] for a, gap in zip(moving, inner, strict=True)]
        for p in places
    ]
    along = _directions(columns, size)
    # Each error is what is left along its direction, over the most that this can be.
    wide = []
    for row in along:
        sums = [
            abs(
                sum(
                    q * gap.terms.get(p, 0) * one // scale[a]
                    for q, a, gap in zip(row, moving, inner, strict=True)
                )
            )
            for p in places
        ]
        sums += [
            abs(q) * gap.off * one // scale[a] + 1
            for q, a, gap in zip(row, moving, inner, strict=True)
        ]
        most = (sum(sums) + len(places) * size) * one * one
        wide.append(max(-(-most // (_FINE * (one * one - missing))), 1 << 20))
    back = [
        [
            0 if out else q * one**3 // (_FINE * scale[a] * w)
            for q, a, out in zip(row, moving, outside, strict=True)
        ]
        for row, w in zip(along, wide, strict=True)
    ]
    times = [
        [
            0 if out else row[at] * w * scale[a] // (_FINE * one)
            for row, w in zip(along, wide, strict=True)
        ]
        for at, (a, out) in enumerate(zip(moving, outside, strict=True))
    ]
    tubes: dict[int, Tube] = {}
    for atom, (kind, _) in enumerate(guess.kinds):
        if kind != "unknown":
            continue
        tubes[atom] = Tube(plain[atom], old[atom].off, one)
        if atom in moving:
            at = moving.index(atom)
            errors = {
                tuple(int(n == first + e) for n in range(len(guess.nothing))): number
                for e, number in enumerate(times[at])
                if number
            }
            missed = 0
            for n, gap in enumerate(gaps):
                product = sum(b * row[n] for b, row in zip(times[at], back, strict=True))
                missed += abs(one * one * (at == n) - product) * (gap.size() + gap.off)
            tubes[atom] = Tube({**plain[atom], **errors}, -(-missed // (one * one)), one)
    for atom, (kind, _) in enumerate(guess.kinds):  # Each comes after those that it is made of.
        if kind != "unknown":
            beside = guess.beside(_in_order(tubes, len(guess.kinds), guess))
            value = _value(guess.of[atom], beside, guess.most)
            found = _solve(guess, kind, value)
            if found is None:
                return None
            tubes[atom] = found
    return _in_order(tubes, len(guess.kinds), guess), back, any(outside)


def _directions(columns: Sequence[Sequence[int]], size: int) -> list[list[int]]:
    """As many directions as there are unknowns, each at a right angle to the others.

    They come from the columns, as Gram and Schmidt did it. All have length 1, in units of 1 /
    `_FINE`. The next one is always from the column that has most left outside the directions before
    it. No column then reaches further along a direction than the one that it came from, so the box
    is at most as many times wider as there are columns. The longest column would not do: near a
    close pass most columns point nearly the same way. Little is left of the second longest, and the
    others may reach much further along that little than it does itself.
    """
    found: list[list[int]] = []
    left = [list(column) for column in columns]
    while left and len(found) < size:
        best = max(range(len(left)), key=lambda n: _square(left[n]))
        one = _apart_from(found, _of_length_one(left.pop(best)))
        if not any(one):
            break  # Nothing is left of any column.
        found.append(one)
        left = [_less(column, one) for column in left]
    for at in range(size):
        one = _apart_from(found, [_FINE * (n == at) for n in range(size)])
        if any(one) and len(found) < size:
            found.append(one)
    return found


def _apart_from(found: Sequence[Sequence[int]], one: list[int]) -> list[int]:
    """What is left of a direction at a right angle to others, with length 1, or zeros if nothing.

    Less than a millionth of it counts as nothing, as it may be all from what was rounded.
    """
    for _ in range(2):  # Once more for what was rounded.
        for other in found:
            one = _less(one, other)
    return _of_length_one(one) if _square(one) > _FINE * _FINE >> 40 else [0] * len(one)


def _less(one: Sequence[int], other: Sequence[int]) -> list[int]:
    """What is left of something without its share along a direction."""
    share = sum(x * y for x, y in zip(one, other, strict=True)) // _FINE
    return [x - share * y // _FINE for x, y in zip(one, other, strict=True)]


def _square(column: Sequence[int]) -> int:
    return sum(x * x for x in column)


def _of_length_one(column: Sequence[int]) -> list[int]:
    length = isqrt(_square(column))
    return [x * _FINE // length if length else 0 for x in column]
