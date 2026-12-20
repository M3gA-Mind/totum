"""Pairing up atoms so that double bonds can be drawn between them.

`pair_up` gives every atom one neighbour as a partner, or `None` if that cannot be done.
"""

from collections import deque
from collections.abc import Mapping, Sequence


def pair_up(neighbours: Mapping[int, Sequence[int]]) -> dict[int, int] | None:
    """Give every atom one of its neighbours as a partner, or return `None` if none is possible.

    This is Edmonds' algorithm. It grows paths that alternate between bonds in and out of the
    pairing, and treats a ring with an odd number of atoms as if it were one atom.
    """
    partner: dict[int, int] = {}
    for start in neighbours:
        if start in partner:
            continue
        # Most atoms can simply take a free neighbour, which leaves little to search for.
        free = next((other for other in neighbours[start] if other not in partner), None)
        if free is not None:
            partner[start], partner[free] = free, start
        elif not _augment(neighbours, partner, start):
            return None
    return partner


def _augment(neighbours: Mapping[int, Sequence[int]], partner: dict[int, int], start: int) -> bool:
    """Find a partner for `start` by letting others change theirs."""
    parent: dict[int, int] = {}
    base = {atom: atom for atom in neighbours}
    outer, queue = {start}, deque([start])

    def meeting(a: int, b: int) -> int:
        """The first atom that the paths from `a` and `b` back to the start share."""
        seen = set()
        while True:
            a = base[a]
            seen.add(a)
            if a == start:
                break
            a = parent[partner[a]]
        # `a`'s side is on the list, so `b` climbs until it joins it: that atom is the blossom base.
        while base[b] not in seen:
            b = parent[partner[base[b]]]
        return base[b]

    def mark(atom: int, root: int, child: int, ring: set[int]) -> None:
        """Walk from `atom` up to the blossom's `root`, adding its atoms to `ring`.

        It also points each `parent` along the way back through `child`, so that an atom inside
        the blossom can later reach the start from either side.
        """
        while base[atom] != root:
            ring |= {base[atom], base[partner[atom]]}
            parent[atom], child = child, partner[atom]
            atom = parent[child]

    while queue:
        atom = queue.popleft()
        for other in neighbours[atom]:
            if base[atom] == base[other] or partner.get(atom) == other:
                continue
            if other == start or (other in partner and partner[other] in parent):
                root, ring = meeting(atom, other), set[int]()
                mark(atom, root, other, ring)
                mark(other, root, atom, ring)
                for i in neighbours:
                    # The whole blossom now acts as one atom, so the odd ring cannot trap us.
                    if base[i] in ring:
                        base[i] = root
                        if i not in outer:
                            outer.add(i)
                            queue.append(i)
            elif other not in parent:
                parent[other] = atom
                if other in partner:
                    outer.add(partner[other])
                    queue.append(partner[other])
                    continue
                # `other` is free: flip the pairing along the alternating path back to the start.
                end: int | None = other
                while end is not None:
                    before = parent[end]
                    following = partner.get(before)
                    partner[end], partner[before] = before, end
                    end = following
                return True
    return False
