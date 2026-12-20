"""Tables of numbers with any number of indices, and quick sums of their products.

Many laws are sums over indices that two tables share. `sums` takes one in the notation that
Einstein made common: in "ik, kj -> ij" the index k is on the left only, so it is added up.

Entries are whole numbers of steps of 2^-56, and must stay below 2^7. One sum may need billions
of products, so a row of a table is packed into one long whole number, with 128 bits for each
entry. Multiplying that by a number multiplies the whole row at once. Each entry of a result is
rounded to the nearest step after adding up, so it is off by at most 2 steps, and by what the
tables were off.

Most entries for a symmetric molecule are zero, and its tables fall apart into blocks that have
nothing to do with each other. Each block is multiplied on its own, which gives the same numbers
sooner. Rounding down would lose the blocks: a product that should be zero, and is a hair below it,
would become -1.
"""

from array import array as _array
from functools import cache as _cache
from itertools import compress as _compress
from operator import itemgetter as _itemgetter

from totum.numbers.exactness import integer_product as _prod
from totum.numbers.exactness import integer_sumprod as _sumprod

# Exact matrices, to check the quick sums against.
_counting = use("counting")
_matrices = use("matrices")

# Entries are whole numbers of steps of 2^-56, and ONE is the number 1 in steps.
BITS = 56
ONE = 1 << BITS

# Each entry of a packed row takes 128 bits.
_SLOT = 128


def steps(x):
    """The nearest whole number of steps. This drops the bound on the error of `x`."""
    return round((x.value if isinstance(x, Quantity) else x) * ONE)


def nearest(x, bits):
    """A whole number over 2^bits, rounded to the nearest. It is off by at most half a step."""
    _counting.no_truth_values(bits=bits)
    return x + (1 << bits - 1) >> bits


class Table:
    """Numbers in a block with sides of these sizes, the last index moving fastest."""

    def __init__(self, sizes, entries):
        """Check that the entries fill a block of these sizes exactly."""
        self.sizes, self.entries = tuple(sizes), entries
        if len(entries) != _prod(self.sizes):
            raise ChemError(f"{len(entries)} entries do not fill a table of {self.sizes}")

    def _with(self, other, work):
        """Combine two tables of the same sizes entry by entry."""
        if self.sizes != other.sizes:
            raise ChemError(f"tables of {self.sizes} and {other.sizes} cannot be added")
        return Table(self.sizes, list(map(work, self.entries, other.entries, strict=True)))

    def __add__(self, other):
        """The sum, entry by entry."""
        return self._with(other, int.__add__)

    def __sub__(self, other):
        """The difference, entry by entry."""
        return self._with(other, int.__sub__)

    def __neg__(self):
        """Minus every entry."""
        return Table(self.sizes, list(map(int.__neg__, self.entries)))

    def times(self, whole):
        """Every entry times a whole number."""
        return Table(self.sizes, [whole * x for x in self.entries])

    def half(self):
        """Half of every entry, rounded down."""
        return Table(self.sizes, [x >> 1 for x in self.entries])

    def part(self, *ranges):
        """The entries with each index in the given slice, as a table of its own."""
        # The positions that each index keeps.
        kept = [range(size)[some] for size, some in zip(self.sizes, ranges, strict=True)]
        if any(some.step < 1 for some in kept):
            raise ChemError("a part of a table takes its entries from low to high")

        # Where the first entry kept lies, and how far
        # apart the kept ones are along each index.
        strides = _strides(self.sizes)
        base = sum(some.start * stride for some, stride in zip(kept, strides, strict=True))
        apart = [some.step * stride for some, stride in zip(kept, strides, strict=True)]
        sizes = [len(some) for some in kept]
        return Table(sizes, _picked(self.entries, base, sizes, apart))


def _strides(sizes):
    """How far apart neighbours are along each index."""
    return [_prod(sizes[k + 1 :]) for k in range(len(sizes))]


def _picked(entries, base, sizes, strides):
    """Entries in the order of new indices, each with a size and a stride in the old table."""
    # Every place where a run along the last index starts, then each run itself.
    places = [base]
    for size, stride in zip(sizes[:-1], strides[:-1], strict=True):
        places = [place + k * stride for place in places for k in range(size)]
    reach, stride = sizes[-1] * strides[-1], strides[-1]
    found = []
    for place in places:
        found += entries[place : place + reach : stride]
    return found


def _ordered(table, old, new):
    """The same entries with the indices in another order."""
    if old == new or not new:
        return table.entries

    # Read the old entries in the new order of
    # indices, each index keeping its old stride.
    strides = dict(zip(old, _strides(table.sizes), strict=True))
    sizes = dict(zip(old, table.sizes, strict=True))
    return _picked(table.entries, 0, [sizes[x] for x in new], [strides[x] for x in new])


@_cache
def _everywhere(bit, width, /):
    """This bit in every slot."""
    return int.from_bytes((1 << bit).to_bytes(_SLOT // 8, "little") * width, "little")


def _packed(rows, width):
    """Each row as one whole number: the sum of entry k times 2^(128 k)."""
    signs, size = _everywhere(63, width), width * _SLOT // 8

    # Two 64-bit halves for each slot, for all rows at once: the
    # entry goes in the low half, and the high one is zero.
    entries = []
    for row in rows:
        entries += row
    slots = _array("q", bytes(len(entries) * _SLOT // 8))
    slots[::2] = _array("q", entries)
    data = slots.tobytes()

    # Read without signs, a negative entry is too large by 2^64. Flipping its highest bit and
    # taking that bit off again puts this right.
    return [
        (int.from_bytes(data[k : k + size], "little") ^ signs) - signs
        for k in range(0, len(data), size)
    ]


def _unpacked(long, width):
    """The entries of such a number, after a product, in steps again."""
    size = width * _SLOT // 8

    # Half a step more in every slot, so that cutting off the rest rounds to the nearest.
    long += _everywhere(BITS - 1, width)

    # An entry below 2^7 is below 2^119 here. With 2^119 more, it is positive and leaves the
    # highest byte of its slot empty.
    raised = long + _everywhere(2 * BITS + 7, width)
    if raised < 0 or any(raised.to_bytes(size + 8, "little")[_SLOT // 8 - 1 :: _SLOT // 8]):
        raise ChemError("an entry of a product is 2^7 or more, which is too large for a table")

    # Drop the extra BITS that the product
    # added, and read the low half of each slot.
    data = memoryview((long >> BITS).to_bytes(size, "little", signed=True))
    return data.cast("q")[::2].tolist()


def _blocks(rows, width):
    """Groups of columns that no row joins: which columns each has, and which rows reach it.

    A row with entries in two groups makes them one. Outside of its group, a row is zero.
    """
    # One bit for each column in which a row has an entry.
    marks = [int.from_bytes(bytes(map(bool, row)), "big") for row in rows]
    groups = []

    # Each row joins every group it touches into one.
    for mark in marks:
        if mark:
            apart = []
            for group in groups:
                if group & mark:
                    mark |= group
                else:
                    apart.append(group)
            groups = [*apart, mark]
    return [(group.to_bytes(width, "big"), [bool(m & group) for m in marks]) for group in groups]


def _multiplied(left, right, shared, width):
    """The product of two matrices, whose rows have `shared` and `width` entries."""
    most = [max(map(abs, entries)) for entries in (left, right)]

    # Below this, no entry of the result can reach the next slot, where it would go unnoticed.
    if max(most) >= ONE << 7 or most[0] * most[1] * shared >= 1 << _SLOT - 1:
        raise ChemError("the entries of these tables are too large to multiply")
    if width == 1:
        # With one column, plain sums of products are quickest.
        return [
            nearest(_sumprod(left[k : k + shared], right), BITS)
            for k in range(0, len(left), shared)
        ]

    # Split the columns of the right table into blocks, and put the
    # columns of each row in the order of the blocks, once for all of them.
    rows = [right[k : k + width] for k in range(0, len(right), width)]
    groups, places = _blocks(rows, width), []
    for columns, _ in groups:
        places += _compress(range(width), columns)

    # One more place than needed, so that the getter always returns a tuple. It is not used.
    ordered = list(map(_itemgetter(*places, 0), rows)) if places else []

    # Pack the rows that reach each block, with the columns of that block only.
    blocks, start = [], 0
    for columns, reached in groups:
        size = sum(columns)
        some = (row[start : start + size] for row in _compress(ordered, reached))
        blocks.append((reached, _packed(some, size), size, [0] * size))
        start += size

    # Where each column is, once the blocks stand one after another with a zero at the end.
    where = [len(places)] * width
    for k, place in enumerate(places):
        where[place] = k
    in_order = None if places == list(range(width)) else _itemgetter(*where)
    found = []

    # Each row of the left table times the packed
    # rows of each block, all columns at once.
    for k in range(0, len(left), shared):
        row, made = left[k : k + shared], []
        for reached, packed, size, nothing in blocks:
            amounts = list(_compress(row, reached))

            # What is multiplied by zero adds nothing.
            long = _sumprod(filter(None, amounts), _compress(packed, amounts))
            made += _unpacked(long, size) if long else nothing
        found += in_order([*made, 0]) if in_order else made
    return found


def sums(rule, one, two=None):
    """Add up products of two tables, such as "ik, kj -> ij", or only reorder one: "ij -> ji"."""
    # Read the rule: the indices of each table, and those of the result.
    given, out = (side.replace(" ", "") for side in rule.split("->"))
    names = given.split(",")
    tables = [one] if two is None else [one, two]

    # Each letter must have one size wherever it appears.
    sizes = {}
    for letters, table in zip(names, tables, strict=True):
        if len(set(letters)) != len(letters) or len(letters) != len(table.sizes):
            raise ChemError(f"'{letters}' does not name the {len(table.sizes)} indices of a table")
        for letter, size in zip(letters, table.sizes, strict=True):
            if sizes.setdefault(letter, size) != size:
                raise ChemError(f"'{letter}' has two sizes in '{rule}': {sizes[letter]} and {size}")

    # The result keeps the letters named once; with
    # one table it only puts them in another order.
    once = "".join(names) if two is None else "".join(x for x in sizes if given.count(x) == 1)
    if sorted(once) != sorted(out):
        raise ChemError(f"'{rule}' must keep the indices that it names once, and no others")
    if two is None:
        return Table([sizes[x] for x in out], _ordered(one, names[0], out))
    free = [[x for x in letters if x in out] for letters in names]
    if _prod(sizes[x] for x in free[0]) > _prod(sizes[x] for x in free[1]):
        # A long row costs little more than a short one, so the longer ones are packed.
        (one, two), names, free = (two, one), names[::-1], free[::-1]

    # The shared indices go last in the left table and first in
    # the right, so that the sum is a product of two matrices.
    shared = [x for x in names[1] if x in names[0]]

    # In the order of the result where that is possible, which saves a reordering.
    free = [sorted(letters, key=out.index) for letters in free]
    left = _ordered(one, list(names[0]), free[0] + shared)
    right = _ordered(two, list(names[1]), shared + free[1])
    width = _prod(sizes[x] for x in free[1])
    made = free[0] + free[1]
    entries = _multiplied(left, right, _prod(sizes[x] for x in shared), width)
    table = Table([sizes[x] for x in made], entries)
    return Table([sizes[x] for x in out], _ordered(table, made, list(out)))


def dot(one, two):
    """The sum of the products of all entries, in steps."""
    return sum(map(int.__mul__, one.entries, two.entries, strict=True)) >> BITS


def _made_up(sizes, seed):
    """A table of numbers between -1 and 1 without any pattern."""
    entries, x = [], seed
    for _ in range(_prod(sizes)):
        # A simple generator of numbers that look random:
        # multiply, add, and keep the last 64 bits.
        x = (x * 6364136223846793005 + 1442695040888963407) % 2**64
        entries.append((x >> 7) - ONE if x >> 63 else x >> 8)
    return Table(sizes, entries)


@theorem
def packing_gives_the_same_sums():
    """The sums over k and m of a(i, k, m) b(m, j, k, n), one product at a time."""
    a, b = _made_up((3, 4, 5), 1), _made_up((5, 2, 4, 6), 2)

    # Each sum worked out one product at a time,
    # in the order of the result: n, i, j.
    slowly = [
        sum(
            a.entries[(i * 4 + k) * 5 + m] * b.entries[((m * 2 + j) * 4 + k) * 6 + n]
            for k in range(4)
            for m in range(5)
        )
        for n in range(6)
        for i in range(3)
        for j in range(2)
    ]
    found = sums("ikm, mjkn -> nij", a, b)
    return found.sizes == (6, 3, 2) and all(
        abs(x * ONE - y) <= 2 * ONE for x, y in zip(found.entries, slowly, strict=True)
    )


@theorem
def blocks_give_the_same_sums():
    """Half of the entries of b are zero, in two blocks that are mixed up. One column is empty."""
    a, b = _made_up((5, 6), 8), _made_up((6, 7), 9)

    # Keep the entries of b where k + j is even,
    # which makes two blocks, and empty column 3.
    kept = [
        b.entries[k * 7 + j] if (k + j) % 2 == 0 and j != 3 else 0
        for k in range(6)
        for j in range(7)
    ]
    slowly = [
        sum(a.entries[i * 6 + k] * kept[k * 7 + j] for k in range(6))
        for i in range(5)
        for j in range(7)
    ]
    rows = [kept[k : k + 7] for k in range(0, 42, 7)]
    found = sums("ik, kj -> ij", a, Table((6, 7), kept)).entries
    return len(_blocks(rows, 7)) == 2 and found == [nearest(x, BITS) for x in slowly]


@theorem
def with_two_indices_they_are_matrices():
    """The same product with the exact fractions of `matrices`."""
    a, b = _made_up((3, 4), 6), _made_up((4, 2), 7)

    # The same tables as exact fractions.
    grids = [
        _matrices.Matrix(
            [exact(x) / ONE for x in t.entries[k : k + t.sizes[1]]]
            for k in range(0, len(t.entries), t.sizes[1])
        )
        for t in (a, b)
    ]
    exactly = [x for row in (grids[0] @ grids[1]).rows for x in row]
    found = sums("ik, kj -> ij", a, b).entries
    return all(abs(exact(x) / ONE - y) * ONE <= 2 for x, y in zip(found, exactly, strict=True))


@theorem
def products_can_be_grouped_in_any_way():
    """(a b) c = a (b c), to the rounding."""
    a, b, c = _made_up((7, 8), 3), _made_up((8, 9), 4), _made_up((9, 5), 5)
    first = sums("ij, jk -> ik", sums("ij, jk -> ik", a, b), c)
    last = sums("ij, jk -> ik", a, sums("ij, jk -> ik", b, c))

    # The two ways round differ only by rounding, fewer than 100 steps.
    return max(map(abs, (first - last).entries)) < 100


@theorem
def large_entries_are_refused():
    """100 times 2 does not fit, with either sign, and is not silently cut off."""
    for size in (100, -100):
        many, two = Table((1, 1), [size * ONE]), Table((1, 2), [2 * ONE, 0])
        try:
            sums("ik, kj -> ij", many, two)
        except ChemError:
            continue
        return False
    return True
