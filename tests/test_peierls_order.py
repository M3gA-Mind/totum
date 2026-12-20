"""The Peierls floor of `peierls_order`: its count of walls, its refusals, and its proofs."""

import json
from pathlib import Path

import pytest

from totum import ChemError, certificates, exact, use
from totum.checking.checker import check
from totum.prover.witness.book import Book

LIBRARY = Path(__file__).parent.parent / "src/lib/bulk/peierls_order.totum.py"
NEIGHBOURS = ((1, 0), (-1, 0), (0, 1), (0, -1))


def _shapes_by_perimeter(largest_area: int) -> dict[int, int]:
    """Walls round a given site, by another way: fixed polyominoes without holes, by perimeter.

    A wall that goes round the middle bounds a shape of squares that has the middle in it. A shape
    of area n goes round the middle in n places. Nothing here is shared with the walk in the
    program.
    """
    shapes = {frozenset({(0, 0)})}
    counts: dict[int, int] = {}
    for area in range(1, largest_area + 1):
        for shape in shapes:
            if _has_no_hole(shape):
                perimeter = sum(
                    (x + dx, y + dy) not in shape for x, y in shape for dx, dy in NEIGHBOURS
                )
                counts[perimeter] = counts.get(perimeter, 0) + area
        grown = set()
        for shape in shapes:
            for x, y in shape:
                for dx, dy in NEIGHBOURS:
                    if (x + dx, y + dy) not in shape:
                        new = shape | {(x + dx, y + dy)}
                        low_x, low_y = min(a for a, _ in new), min(b for _, b in new)
                        grown.add(frozenset((a - low_x, b - low_y) for a, b in new))
        shapes = grown
    return counts


def _has_no_hole(shape: frozenset[tuple[int, int]]) -> bool:
    width, height = max(a for a, _ in shape) + 2, max(b for _, b in shape) + 2
    seen, todo = {(-1, -1)}, [(-1, -1)]
    while todo:
        x, y = todo.pop()
        for dx, dy in NEIGHBOURS:
            at = (x + dx, y + dy)
            if -1 <= at[0] <= width and -1 <= at[1] <= height and at not in shape | seen:
                seen.add(at)
                todo.append(at)
    return all(
        (x, y) in shape or (x, y) in seen
        for x in range(-1, width + 1)
        for y in range(-1, height + 1)
    )


def test_walls_round_the_middle_are_counted_as_the_shapes_they_enclose_are() -> None:
    by_shape = _shapes_by_perimeter(6)
    program = use("lattice_walls")
    for length in (4, 6, 8, 10):
        assert program.count_walls(length) == by_shape[length]


def test_the_sum_is_refused_where_it_does_not_converge() -> None:
    program = use("peierls_order")
    for u in (exact(0), exact("-1/10"), exact("1/3"), exact("1/2")):
        with pytest.raises(ChemError, match="must be above 0 and below 1/3: it is"):
            program.peierls_sum(u)


def test_the_floor_is_the_one_minus_twice_the_sum_and_falls_as_it_warms() -> None:
    program = use("peierls_order")
    values = [program.order_floor(exact(n) / 100) for n in (5, 10, 15, 20)]
    assert values == sorted(values, reverse=True)
    assert values[-1] > exact("3/10")


def test_the_sum_of_walls_and_the_floor_are_written_down_and_checked_again() -> None:
    """Two theorems of the program are about every case, and `certificates.py` takes both."""
    result = check(LIBRARY.read_text(encoding="utf-8"), str(LIBRARY))
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        book.add(one)
    data = json.loads(json.dumps(book.data()))
    assert [t["name"] for t in data["theorems"]] == [
        "the_sum_of_walls_for_any_length_stays_under_the_closed_form",
        "the_floor_is_above_three_tenths_for_every_u_up_to_one_fifth",
    ]
    assert not certificates.check(data).problems
