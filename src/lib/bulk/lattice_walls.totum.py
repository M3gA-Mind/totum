"""Closed walls round a site of a square lattice, counted by going through them.

Many lattice models (the Ising model, percolation, and others) turn a question about one site into a
sum over the closed walls that go round it, each weighed by a factor for every step of its length.
Here the walls are the closed paths on the dual lattice, the lines between sites, that do not
meet themselves and go round a chosen site. This program counts them for each length by going
through every one. The count is exact, and it is held to a bound that is proved for all lengths in
the argument that uses it: at most L 3^(L-1) of length L, since one of the vertical edges crosses
the line from the site to the right at one of at most L/2 places, in one of two directions, and each
of the other L - 1 steps has at most 3 ways to go. It does not go through lengths above 10: the
number of paths to look at grows as 3 to the length.
"""

_counting = use("counting")

_MOST = 10


def count_walls(length):
    """How many walls of this length go round the middle site, by going through them all.

    The length is an even whole number from 4 to 10. A wall is a closed path on the dual lattice,
    with the sites at (0, 0), (2, 0), ... and the corners between them at odd numbers. It goes round
    the middle if it crosses the line from the middle to the right an odd number of times.
    Each wall is found from each of its vertical edges that cross that line, so the walls are kept
    as sets of edges, and counted once.
    """
    if length != int(length) or length % 2 or not 4 <= length <= _MOST:
        raise ChemError(
            f"the length must be an even whole number from 4 to {_MOST}: it is {length}"
        )

    found = set()
    for a in range(1, length, 2):
        start = (a, -1)
        _extend([start, (a, 1)], length, found)
    return len(found)


def _extend(path, length, found):
    """Take the next step of every way that a path from `path[0]` can go on, without crossing
    itself, and note each closed wall of this length that goes round the middle in `found`."""
    here, start = path[-1], path[0]
    if len(path) == length:
        # The last step has to be back to the start.
        if abs(here[0] - start[0]) + abs(here[1] - start[1]) == 2:
            edges = list(zip(path, [*path[1:], start], strict=True))
            crossings = sum(1 for p, q in edges if p[0] == q[0] > 0 and {p[1], q[1]} == {-1, 1})
            if crossings % 2:
                found.add(frozenset(frozenset(e) for e in edges))
        return
    for step in ((2, 0), (-2, 0), (0, 2), (0, -2)):
        there = (here[0] + step[0], here[1] + step[1])
        if there not in path:
            _extend([*path, there], length, found)


def most_walls(length):
    """The bound that the count is held to: L 3^(L-1) walls of length L."""
    _counting.no_truth_values(length=length)
    return length * 3 ** (length - 1)


# The walls of each length that there are, found by going through them.
_FOUND = {length: count_walls(length) for length in (4, 6, 8, 10)}


@theorem
def walls_round_a_site_are_counted_and_stay_under_the_bound():
    """There are 1, 4, 22, and 124 of length 4, 6, 8, and 10, and never more than L 3^(L-1).

    The first three are the unit square, the two shapes of domino times two places, and the
    shapes of three squares and the square of four. The tests count the shapes that the walls
    enclose, by another way, and get the same numbers.
    """
    return [_FOUND[n] for n in (4, 6, 8, 10)] == [1, 4, 22, 124] and all(
        _FOUND[n] <= most_walls(n) for n in _FOUND
    )


@theorem
def a_length_that_is_not_counted_is_refused():
    """An odd length has no wall, and a length over 10 is too many paths to go through."""
    try:
        count_walls(12)
    except ChemError as problem:
        return "from 4 to 10" in str(problem)
    return False
