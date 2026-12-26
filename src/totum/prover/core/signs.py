"""What each search for a sign answered while a part of a definition is built, so that each is made
once there.

`follow` builds the rates, the start and the time of a definition under `where`
(`motions.follows._built_where`). Each `1 / D` there asks the sign of D, and then, if none is
shown, that D is not zero. A rate divides by the same root in each of its parts, so the same search
ran again and again, each for seconds. Nothing that is given changes inside such a block, and the
same search gives the same answer, so the answer is kept (`_now.signs`), by all that the search
starts from: what is given, what moves, whether the bounds on pi are in, and the polynomial.

Only the answer is kept: a sign, or whether the polynomial is not zero. A proof is never kept, as it
cites the claims of the search that found it, and a later one is asked afresh. So this changes how
often a search is made, and nothing that is written.
"""

from collections.abc import Callable

from totum.prover.core.state import _now
from totum.prover.core.unknowns import _key
from totum.prover.polynomials import Polynomial


def _here(kind: str, a: Polynomial) -> tuple[object, ...] | None:
    """All that a search of this kind for `a` starts from now, or None outside a definition."""
    if _now.signs is None:
        return None
    given = tuple(
        (claim.kind, _key(claim.of.top), frozenset(claim.of.below.items())) for claim in _now.given
    )
    return (kind, given, _now.moving, _now.pi_bounds, _key(a))


def _remembered(kind: str, a: Polynomial, search: Callable[[Polynomial], int]) -> int:
    """What `search` answers for `a`: kept while a definition is built, and asked afresh else."""
    key = _here(kind, a)
    if key is None or _now.signs is None:
        return search(a)
    if key not in _now.signs:
        _now.signs[key] = search(a)
    return _now.signs[key]


def _found_no_sign(a: Polynomial) -> bool:
    """Whether a search for the sign of `a`, made with all as it is now, found none."""
    key = _here("sign", a)
    return key is not None and _now.signs is not None and _now.signs.get(key) == 0
