"""Many qubits described by a short table instead of by every amplitude.

A state may be fixed by what surely comes out if products of Pauli matrices are measured, such as
"both alike" for a pair. One such check for each qubit is enough. Hadamard gates, quarter turns, and
controlled flips turn each check into another one, so a circuit of these can be followed for
hundreds of qubits (Gottesman, Knill). An eighth of a turn cannot, and that is where a
quantum computer may be faster than this.

A product of Pauli matrices is written as a word, such as "XZI" or "-YY", with one letter for each
qubit.
"""

from itertools import combinations as _combinations

_counting = use("counting")
_entanglement = use("entanglement")
_m = use("matrices")
_q = use("qubits")
_simulation = use("simulation")
_superposition = use("superposition")


class Pauli:
    """A product of Pauli matrices: i^power X^x Z^z, with one bit of x and z for each qubit.

    The bits of all qubits are kept in one whole number each, so that hundreds cost little.
    """

    def __init__(self, count, x, z, power=0):
        """Keep the bits, and the power of i below 4."""
        if not (
            (isinstance(count, int) and not isinstance(count, bool))
            and count > 0
            and x >> count == 0
            and z >> count == 0
        ):
            raise ChemError(
                f"x and z have one bit for each of the qubits, which {count} cannot fit"
            )
        self.count, self.x, self.z, self.power = count, x, z, power % 4

    def __matmul__(self, other):
        """The product. Moving a Z past an X on the same qubit reverses the sign."""
        if self.count != other.count:
            raise ChemError("these are about different numbers of qubits")

        # Each qubit where this one has a Z and the other an
        # X needs a Z moved past an X: a sign, i squared.
        passed = 2 * (self.z & other.x).bit_count()
        return Pauli(
            self.count, self.x ^ other.x, self.z ^ other.z, self.power + other.power + passed
        )

    def commutes_with(self, other):
        """Whether both can be measured together. Two of them commute, or else the sign turns."""
        if self.count != other.count:
            raise ChemError("these are about different numbers of qubits")

        # Two products commute if they clash, an X
        # against a Z, on an even number of qubits.
        return not ((self.x & other.z).bit_count() + (self.z & other.x).bit_count()) % 2

    @property
    def word(self):
        """The product in letters, such as "-XIZ"."""
        both = self.x & self.z  # Y is i X Z, so each Y takes one power of i.
        sign = (self.power - both.bit_count()) % 4
        letters = "".join(
            "IXZY"[(self.x >> k & 1) + 2 * (self.z >> k & 1)] for k in range(self.count)
        )
        return ("", "i", "-", "-i")[sign] + letters

    @property
    def weight(self):
        """How many qubits it touches."""
        return (self.x | self.z).bit_count()

    @property
    def is_real(self):
        """Whether it can be measured: it equals its own dagger, so its sign is 1 or -1."""
        return not (self.power - (self.x & self.z).bit_count()) % 2


def pauli(word):
    """Read a product of Pauli matrices, such as "XZI" or "-YY". The first letter is qubit 0."""
    letters = word.removeprefix("-") if isinstance(word, str) else ""
    if not letters or not set(letters) <= set("IXYZ"):
        raise ChemError(
            f"write a product with the letters I, X, Y, and Z, as in '-XZI', not {word!r}"
        )

    # A Y is i X Z, so it sets both bits and adds
    # one power of i. A leading minus adds two.
    x = sum(1 << k for k, letter in enumerate(letters) if letter in "XY")
    z = sum(1 << k for k, letter in enumerate(letters) if letter in "ZY")
    return Pauli(len(letters), x, z, letters.count("Y") + 2 * word.startswith("-"))


def single(letter, place, count):
    """One Pauli matrix on one of so many qubits."""
    _counting.no_truth_values(place=place, count=count)
    if letter not in ("I", "X", "Y", "Z"):
        raise ChemError(f"one Pauli matrix is one of the letters I, X, Y, and Z, not {letter!r}")
    if place not in range(count):
        raise ChemError(f"there is no qubit {place} among {count}")
    return pauli("I" * place + letter + "I" * (count - place - 1))


def start(count):
    """The checks of so many qubits that are all 0: Z is surely 1 on each."""
    _counting.no_truth_values(count=count)
    if count < 1:
        raise ChemError("a table is about at least one qubit")
    return tuple(single("Z", k, count) for k in range(count))


def apply(table, name, *places):
    """The checks after a gate: 'hadamard', 'quarter', 'flip', 'sign_flip', or 'controlled_not'.

    What was surely the result of a check P is afterwards that of G P G-dagger.
    """
    if not table:
        raise ChemError("a table is about at least one qubit")
    for place in places:
        _counting.no_truth_values(place=place)
    count_ = table[0].count
    if not all(place in range(count_) for place in places) or len(set(places)) != len(places):
        raise ChemError(f"gate '{name}' cannot act on qubits {places}, of {count_}")
    if name not in _CHANGES:
        known = ", ".join(_CHANGES)
        raise ChemError(f"a table can follow {known}, and not '{name}'; use `qubits` for others")
    needed = 2 if name == "controlled_not" else 1
    if len(places) != needed:
        raise ChemError(
            f"gate '{name}' acts on {needed} qubit{'s' * (needed > 1)}, not {len(places)}"
        )
    return tuple(_CHANGES[name](check, *places) for check in table)


def _hadamard(check, q):
    """The check after a Hadamard on qubit q, which trades X and Z there."""
    x, z = check.x >> q & 1, check.z >> q & 1
    swapped = (x ^ z) << q

    # X Z becomes Z X, which is -X Z.
    return Pauli(check.count, check.x ^ swapped, check.z ^ swapped, check.power + 2 * x * z)


def _quarter(check, q):
    """The check after a quarter turn (S) on qubit q."""
    x = check.x >> q & 1  # X becomes Y = i X Z, and Z stays.
    return Pauli(check.count, check.x, check.z ^ x << q, check.power + x)


def _flip(check, q):
    """The check after a flip (X) on qubit q: a Z there reverses its sign."""
    return Pauli(check.count, check.x, check.z, check.power + 2 * (check.z >> q & 1))


def _sign_flip(check, q):
    """The check after a sign flip (Z) on qubit q: an X there flips its sign."""
    return Pauli(check.count, check.x, check.z, check.power + 2 * (check.x >> q & 1))


def _controlled_not(check, control, target):
    """The check after a controlled flip: an X
    spreads from the control to the target, a Z back.
    """
    x = check.x ^ (check.x >> control & 1) << target
    z = check.z ^ (check.z >> target & 1) << control
    return Pauli(check.count, x, z, check.power)


_CHANGES = {
    "hadamard": _hadamard,
    "quarter": _quarter,
    "flip": _flip,
    "sign_flip": _sign_flip,
    "controlled_not": _controlled_not,
}


def run(table, *steps):
    """The checks after a circuit, given as steps such as ("hadamard", 0)."""
    for name, *places in steps:
        table = apply(table, name, *places)
    return table


def are_independent(checks):
    """Whether none of these checks is the product of others, apart from its sign."""
    # Each check as one row of bits, its x and z side by
    # side. Gaussian elimination over bits: a row that
    # cancels to nothing was a product of the others.
    left = [check.x | check.z << check.count for check in checks]
    while left:
        row = left.pop()
        if not row:
            return False
        lowest = row & -row
        left = [other ^ row if other & lowest else other for other in left]
    return True


def _fixes_a_state(table, count):
    """Whether the checks are as many as qubits, do not clash, and do not repeat each other."""
    return (
        len(table) == count
        and all(check.count == count and check.is_real for check in table)
        and all(a.commutes_with(b) for a, b in _combinations(table, 2))
        and are_independent(table)
    )


def _must_fix_a_state(table, count):
    """Refuse checks that are not as many as qubits, that clash, or that repeat each other."""
    if not _fixes_a_state(table, count):
        raise ChemError(
            f"these checks do not fix a state of {count} qubit(s): it takes {count} that commute, "
            "none of which follows from the others"
        )


def product_of(checks, wanted):
    """The product of some of these checks that has the letters of `wanted`, or None.

    Its sign may differ. The checks must commute with each other, so their order does not matter.
    """
    # Gaussian elimination again, first on the X bits and then
    # on the Z bits. Each check that the wanted product needs is
    # multiplied in, until no bit is missing, or none can be.
    left = Pauli(wanted.count, 0, 0)
    rows = list(checks)
    missing_x, missing_z = wanted.x, wanted.z
    for part in ("x", "z"):
        for k in range(wanted.count):
            bit = 1 << k
            row = next((r for r in rows if getattr(r, part) & bit), None)
            if row is None:
                continue
            rows = [r @ row if getattr(r, part) & bit else r for r in rows if r is not row]
            if (missing_x if part == "x" else missing_z) & bit:
                left = left @ row
                missing_x, missing_z = missing_x ^ row.x, missing_z ^ row.z
    return None if missing_x or missing_z else left


def measure(table, check):
    """Measure a product: for each result, 1 or -1, its chance and the checks that hold after it."""
    if not isinstance(check, Pauli):
        raise ChemError(f"{check!r} is not a product of Pauli matrices: read it with `pauli` first")
    if not check.is_real:
        raise ChemError(f"{check.word} cannot be measured: its results would not be real")
    against = [k for k, one in enumerate(table) if not one.commutes_with(check)]
    _must_fix_a_state(table, check.count)

    # A product that commutes with every check has a sure result: it is
    # one of their products, and their signs say whether it is 1 or -1.
    if not against:
        found = product_of(table, check)
        return {1 if found.power == check.power else -1: (exact(1), table)}

    # Otherwise each result is equally likely. The first check that clashes
    # is replaced by the measured product, with the sign found, and the
    # other clashing ones are multiplied by it so that they commute with it.
    first = table[against[0]]
    after = [one @ first if k in against else one for k, one in enumerate(table)]
    results = {}
    for result in (1, -1):
        after[against[0]] = Pauli(check.count, check.x, check.z, check.power + 1 - result)
        results[result] = exact("1/2"), tuple(after)
    return results


def chances(table, *places):
    """The chance of each outcome of measuring these qubits, one after another."""
    found = {(): (exact(1), table)}

    # Measure Z on each qubit in turn: -1 means the
    # qubit is 1. The chances along each path multiply.
    for place in places:
        found = {
            (*bits, int(result < 0)): (chance * next_, after)
            for bits, (chance, now) in found.items()
            for result, (next_, after) in measure(now, single("Z", place, now[0].count)).items()
        }
    return {bits: chance for bits, (chance, _) in found.items()}


def done_to(state, check):
    """A product of Pauli matrices applied to a full state, as `qubits` writes it."""
    if check.count != _q.count(state):
        raise ChemError(
            f"a product for {check.count} qubits cannot act on a state of {_q.count(state)}"
        )
    found = {}
    for bits, size in state.items():
        # The Z part gives a minus sign for each 1 it meets, then the X part
        # flips its qubits, and the power of i turns the amplitude by quarters.
        signs = sum(bit for k, bit in enumerate(bits) if check.z >> k & 1)
        after = tuple(bit ^ (check.x >> k & 1) for k, bit in enumerate(bits))
        found[after] = size * turn(exact(check.power) / 4 + exact(signs) / 2)
    return found


def _a_table_that_fixes_a_state(table, state):
    """The checks are as many as the qubits, real, and commuting, and none follows from another."""
    return _fixes_a_state(table, _q.count(state))


@law(
    when=_a_table_that_fixes_a_state,
    source=(
        "Gottesman, Stabilizer Codes and Quantum Error Correction (1997), "
        "arXiv:quant-ph/9705052, and Aaronson and Gottesman (2004), "
        "doi:10.1103/PhysRevA.70.052328"
    ),
)
def describes(table, state):
    """Every check of the table surely gives 1 in this state.

    With a check for each qubit, none of which follows from the others, no other state passes.
    """
    return all(done_to(state, check) == state for check in table)


# The same gates, as `qubits` writes them,
# so that a full state can follow along.
_AS_GATES = {
    "hadamard": _q.hadamard,
    "quarter": _q.quarter,
    "flip": _q.flip,
    "sign_flip": _q.sign_flip,
    "controlled_not": _q.controlled_not,
}


def _any_circuit(dice, count, length):
    """A circuit of gates that a table can follow, at random."""
    steps = []
    for _ in range(length):
        name = tuple(_CHANGES)[dice.below(len(_CHANGES))]

        # A controlled flip needs a second qubit that is not the first.
        first = dice.below(count)
        other = (first + 1 + dice.below(count - 1)) % count
        steps.append((name, first, other) if name == "controlled_not" else (name, first))
    return steps


def _small_enough_to_write_out(count, steps):
    """There are at most 12 qubits, so that every amplitude can be written down."""
    return (isinstance(count, int) and not isinstance(count, bool)) and 1 <= count <= 12


def _write_out_every_amplitude(count, steps):
    """Run the circuit on the full state, and take the chance of its most likely outcome."""
    gates = [_AS_GATES[name](*places) for name, *places in steps]
    return max(_q.chances(_q.run(_q.start(count), *gates)).values())


# Dice with a fixed seed, so that the circuits tried are the same on every run.
_dice = _simulation.Dice(7)


@reduction(
    of=_write_out_every_amplitude,
    when=_small_enough_to_write_out,
    tried=[(6, _any_circuit(_dice, 6, 40)) for _ in range(6)],
    within=0,
)
def chance_of_each(count, steps):
    """The chance of every outcome that can happen at all, which is the same for each of them.

    Each check that has an X or a Y in it, and is not the product of others up to Z, halves it.
    """
    # Only the X bits of the checks can make an outcome uncertain.
    # Count how many of them are independent, by the same
    # elimination as in `are_independent`: each halves the chance.
    left, halved = [check.x for check in run(start(count), *steps)], 0
    while left:
        row = left.pop()
        if row:
            lowest = row & -row
            left = [other ^ row if other & lowest else other for other in left]
            halved += 1
    return exact(1) / 2**halved


@theorem
def the_letters_multiply_as_the_matrices_do():
    """Every product of two words of two letters, against the matrices themselves."""
    letters = {"I": _m.identity(2), **dict(zip("XYZ", _m.pauli, strict=True))}

    def matrix(word):
        """The matrix of a word of two letters,
        with its sign or power of i in front.
        """
        size = {"": 0, "i": 1 / 4, "-": 1 / 2, "-i": 3 / 4}[word[:-2]]
        return _m.together(letters[word[-2]], letters[word[-1]]) * turn(size)

    words = [a + b for a in "IXYZ" for b in "IXYZ"]
    return all(
        _m.same(matrix((pauli(a) @ pauli(b)).word), matrix(a) @ matrix(b))
        and pauli(a).commutes_with(pauli(b))
        == _m.same(matrix(a) @ matrix(b), matrix(b) @ matrix(a))
        for a in words
        for b in words
    )


@theorem
def a_table_says_the_same_as_the_full_state():
    """Ten circuits on five qubits at random, looked at after every one of their 30 gates."""
    dice = _simulation.Dice(11)
    for _ in range(10):
        table, state = start(5), _q.start(5)
        for name, *places in _any_circuit(dice, 5, 30):
            table, state = apply(table, name, *places), _q.run(state, _AS_GATES[name](*places))
            if not describes(table, state):
                return False
        if chances(table, *range(5)) != _q.chances(state):
            return False
    return True


@theorem
def a_table_that_fixes_no_state_describes_nothing():
    """Too few checks, a repeated one, or two that clash are refused, not told that they fail."""
    one = _q.start(2)
    return describes.applies(start(2), one) and not any(
        describes.applies(table, one)
        for table in ((), (pauli("ZI"),), (pauli("ZI"), pauli("ZI")), (pauli("ZI"), pauli("-ZI")))
    )


@theorem
def a_table_notices_the_wrong_state():
    """One gate too many is seen, also if it only reverses a sign."""
    pair = run(start(2), ("hadamard", 0), ("controlled_not", 0, 1))
    return (
        [check.word for check in pair] == ["XX", "ZZ"]
        and describes(pair, _entanglement.bell_states[0, 0])
        and not describes(pair, _entanglement.bell_states[1, 0])
        and not describes(pair, _q.run(_q.start(2), _q.eighth(0)))
    )


@theorem
def measuring_changes_the_checks():
    """Half of a pair is 0 or 1 by chance. After that the other half is sure to be the same."""
    pair = run(start(2), ("hadamard", 0), ("controlled_not", 0, 1))
    results = measure(pair, pauli("ZI"))
    return all(
        chance == 1 / 2 and list(measure(after, pauli("IZ"))) == [result]
        for result, (chance, after) in results.items()
    )


@theorem
def two_hundred_entangled_qubits_are_no_trouble():
    """The full state of any 200 qubits would have 10^60 amplitudes. The table has 200 words."""
    # A cat state of 200 qubits: a Hadamard and a chain of
    # controlled flips. Then a Hadamard on every qubit turns
    # it into a state where X on all becomes Z on all.
    count = 200
    table = run(
        start(count), ("hadamard", 0), *(("controlled_not", k, k + 1) for k in range(count - 1))
    )
    spread = run(table, *(("hadamard", k) for k in range(count)))
    everyone = pauli("X" * count)
    return (
        list(measure(table, everyone)) == [1]
        and chances(table, 0, 99, 199) == {(0, 0, 0): 1 / 2, (1, 1, 1): 1 / 2}
        and chance_of_each.formula(count, ()) == 1
        and list(measure(spread, pauli("Z" * count))) == [1]
    )


@theorem
def an_eighth_of_a_turn_leaves_the_table():
    """After it no product of Pauli matrices is sure any more, so there is nothing to write down."""
    state = _q.run(_q.start(1), _q.hadamard(0), _q.eighth(0))
    return not any(
        done_to(state, pauli(word)) == state for word in ("X", "Y", "Z", "-X", "-Y", "-Z")
    )


@theorem
def a_formula_for_small_circuits_is_not_claimed_for_large_ones():
    """Above 12 qubits the full state cannot be
    written out, so the formula is not checked there.

    Then `applies` says no, rather than trusting
    a formula beyond what was compared.
    """
    return not chance_of_each.applies(13, ())
