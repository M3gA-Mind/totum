"""States that are not fully known: mixtures, and parts of something larger.

A column of amplitudes is all there is to know about a system on its own. If chance has a hand in
how it was made, or if it shares a state with something else, no column will do. A matrix does
(the density matrix), and everything that a measurement can tell about the system follows from it.
"""

_m = use("matrices")
_superposition = use("superposition")

MOST_ROWS = 16
"""How large a matrix is checked for being a state: that of 4 qubits. Twice that takes 8 s."""


def pure(state):
    """The matrix of a state that is fully known, written as a column."""
    return state @ state.dagger


def mixture(*parts):
    """The matrix of a system that is in one of several states. Each part is (chance, column)."""
    total = sum(chance for chance, _ in parts)
    if not agrees(total, 1):
        raise ChemError(f"the chances of the parts add up to {total}, not 1")
    if any(chance < 0 for chance, _ in parts):
        raise ChemError("a part of a mixture cannot have a chance below zero")

    # Each part adds its own matrix, weighted by its chance.
    first, *rest = (pure(state) * chance for chance, state in parts)
    for other in rest:
        first = first + other
    must_be_state(first)
    return first


def _number(x):
    """The value of a trace that must be real."""
    return x.re if isinstance(x, Amplitude | Algebraic) else x


def sums_of_products(a):
    """The sum of the eigenvalues, then of the products of each two, each three, and so on.

    They follow from the traces of the powers of the matrix (Newton), so nothing has to be solved.
    """
    if a.shape[0] > MOST_ROWS:
        raise ChemError(
            f"this matrix has {a.shape[0]} rows, and at most {MOST_ROWS} can be checked for "
            "eigenvalues below zero; look at a smaller part of the system"
        )

    # The k-th sum comes from the traces of the first k powers, and the sums
    # before it.
    powers, found, now = [], [exact(1)], _m.identity(a.shape[0])
    for k in range(1, a.shape[0] + 1):
        now = now @ a
        powers.append(_number(now.trace))
        signed = ((-1) ** i * found[k - 1 - i] * powers[i] for i in range(k))
        found.append(sum(signed, exact(0)) / k)
    return found[1:]


def none_negative(a):
    """Whether no eigenvalue of an observable is below zero.

    That is so exactly if none of the sums of their products is (Descartes).
    """
    if not _m.observable(a):
        raise ChemError("only a matrix equal to its own dagger has real eigenvalues")
    return all(agrees(x, 0) or x > 0 for x in sums_of_products(a))


def _a_matrix(rho):
    """The argument is a matrix."""
    return isinstance(rho, _m.Matrix)


@law(
    when=_a_matrix,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §5.3, Density "
        "Matrices"
    ),
)
def is_state(rho):
    """The matrix of a state equals its own dagger, has trace 1, and gives no negative chance."""
    rows, columns = rho.shape
    return (
        rows == columns
        and _m.observable(rho)
        and agrees(_number(rho.trace), 1)
        and none_negative(rho)
    )


def must_be_state(rho):
    """Refuse a matrix that is not the state of anything."""
    if not is_state(rho):
        raise ChemError("this matrix is not a state; see `is_state` in `mixed_states`")


def average(a, rho):
    """The average result of measuring the observable `a`."""
    if not _m.observable(a):
        raise ChemError("only a matrix equal to its own dagger can be measured")
    return _number((a @ rho).trace)


def part(rho, sizes, keep):
    """What is left to know if only some parts of a system can be reached (the partial trace).

    `sizes` lists how many states each part has, in the order used by `together`, and `keep` the
    places of those that stay. The others may be lost, far away, or just not looked at.

    A matrix that came from `together` knows its parts, and sizes in another order are refused. One
    written by hand does not, so only the product of the sizes can be checked then.
    """
    if any(size < 1 or size % 1 for size in sizes):
        raise ChemError(f"each part has at least one state, unlike {sizes}")

    # Where one part ends and the next begins, counted in rows of the whole.
    total, cuts = 1, set()
    for size in sizes:
        total *= size
        cuts.add(total)
    cuts -= {1, total}
    if rho.shape != (total, total):
        raise ChemError(f"parts with {sizes} states need {total} rows, not {rho.shape[0]}")
    if len(set(keep)) != len(keep) or not set(keep) <= set(range(len(sizes))):
        raise ChemError(f"there are no parts {keep} among {len(sizes)}")

    for known in rho.cuts:
        _m.cuts_that_fit(known, cuts)

    def places(index):
        """The state of each part, for one row of the whole."""
        digits = []
        for size in reversed(sizes):
            digits.append(index % size)
            index //= size
        return tuple(reversed(digits))

    # Name each row of the whole by the states of its parts, and each row of
    # what is left by the states of the parts that are kept.
    names = [places(i) for i in range(total)]
    small = []
    for name in names:
        shown = tuple(name[k] for k in keep)
        if shown not in small:
            small.append(shown)
    small.sort()
    where = {name: k for k, name in enumerate(small)}
    table = [[turn(0) * 0] * len(small) for _ in small]

    # Add up the entries in which every lost part is in the same state for the
    # row and column.
    gone = [k for k in range(len(sizes)) if k not in keep]
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            if all(a[k] == b[k] for k in gone):
                row, column = where[tuple(a[k] for k in keep)], where[tuple(b[k] for k in keep)]
                table[row][column] = table[row][column] + rho.rows[i][j]
    return _m.Matrix(table, tuple(_cuts_left(known, sizes, keep) for known in rho.cuts))


def _cuts_left(known, sizes, keep):
    """Where the parts end in what is kept, in the order in which `keep` names them.

    One size may stand for several parts, so the cuts that were known inside it stay too.
    """
    left, kept = 1, set()
    for k in keep:
        before = 1
        for size in sizes[:k]:
            before *= size
        kept |= {left * cut // before for cut in known if before < cut < before * sizes[k]}
        left *= sizes[k]
        kept.add(left)
    return tuple(sorted(kept - {1, left}))


def purity(rho):
    """1 if everything is known about a system, and 1 / n if nothing is known of its n states."""
    return _number((rho @ rho).trace)


def _surprise(chance):
    """-p log2(p), for a chance that may touch zero within its bound."""

    def at(p):
        """-p log2(p), for a chance above zero."""
        return -p * log(p) / log(2)

    if chance.least > 0:
        return at(chance)
    if chance.most <= 0:
        return exact(0)

    # It rises from 0 up to p = 1/e, so for tiny chances it lies between 0 and its upper end.
    top = at(Quantity.bounded(exact(chance.most), (0,) * 7, exact(0)))
    return top / 2 * Quantity.bounded(exact(1), (0,) * 7, exact(1))


def spectrum(rho):
    """The chances of a mixture of states that no measurement confuses: its eigenvalues."""
    must_be_state(rho)

    # Every eigenvalue, also of a corner of the matrix, is from 0 to 1, so none is at an end.
    low, high = exact("-1/997"), exact("1009/1000")
    return [_m.eigenvalue(rho, k, low, high) for k in range(rho.shape[0])]


def entropy(rho):
    """How much is not known about a system, in bits (von Neumann)."""
    return sum(_surprise(chance) for chance in spectrum(rho))


def _entropies(whole, first, second):
    """The three entropies are not below zero."""
    return all(agrees(entropy, 0) or entropy > 0 for entropy in (whole, first, second))


@law(
    when=_entropies,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §5.3.3, Entropy "
        "(subadditivity)"
    ),
)
def whole_and_parts(whole, first, second):
    """The entropy of a whole is at most the sum of that of its two parts, and at least their gap.

    For anything classical it is at least as large as each part. Entangled states break that.
    """

    def at_most(x, y):
        """Whether x is below y, or equal to it within a millionth."""
        return agrees(x, y, within=exact("1e-6")) or x < y

    return at_most(whole, first + second) and at_most(abs(first - second), whole)


def from_arrow(x, y, z):
    """The state of one qubit, from the averages of the three Pauli matrices (its Bloch vector)."""
    # rho = (1 + x X + y Y + z Z) / 2, where X, Y and Z are the Pauli matrices.
    one = _m.identity(2) * turn(0)
    parts = (s * size for s, size in zip(_m.pauli, (x, y, z), strict=True))
    return (one + next(parts) + next(parts) + next(parts)) / 2


def arrow(rho):
    """The averages of the three Pauli matrices, which say all there is to say about a qubit."""
    return tuple(average(s, rho) for s in _m.pauli)


def _one_qubit(rho, sigma):
    """Both are states of one qubit."""
    return all(isinstance(x, _m.Matrix) and x.shape == (2, 2) and is_state(x) for x in (rho, sigma))


def fidelity(rho, sigma):
    """How alike two states are, from 0 for states that no measurement confuses to 1 for the
    same state (Uhlmann and Jozsa): (Tr sqrt(sqrt(rho) sigma sqrt(rho)))^2.

    If either state is fully known, this is Tr(rho sigma), the chance that the other passes a
    test for it. For one qubit, it is Tr(rho sigma) + sqrt(1 - Tr rho^2) sqrt(1 - Tr sigma^2)
    (Hubner; Liang et al., Rep. Prog. Phys. 82, 076001 (2019), eq. 2.9), as the matrix square
    root is not exact in general. Other mixed states are refused.
    """
    must_be_state(rho)
    must_be_state(sigma)
    overlap = _number((rho @ sigma).trace)
    if rho.shape == sigma.shape == (2, 2):
        return overlap + sqrt(1 - purity(rho)) * sqrt(1 - purity(sigma))
    if purity(rho) == 1 or purity(sigma) == 1:
        return overlap
    raise ChemError(
        "the fidelity of two mixed states is given here only for one qubit, or when one of "
        "them is fully known"
    )


def trace_distance(rho, sigma):
    """Half the sum of the sizes of the eigenvalues of rho - sigma: the most by which any test
    can tell the two states apart. For one qubit it is half the distance between their arrows.
    Larger states are refused."""
    if not _one_qubit(rho, sigma):
        raise ChemError("the trace distance is given here only for two states of one qubit")
    gaps = (a - b for a, b in zip(arrow(rho), arrow(sigma), strict=True))
    return sqrt(sum((gap**2 for gap in gaps), exact(0))) / 2


@law(
    when=_one_qubit,
    source=(
        "Fuchs and van de Graaf, Cryptographic distinguishability measures for quantum "
        "mechanical states, IEEE Trans. Inf. Theory 45, 1216 (1999), eq. 46, "
        "arXiv:quant-ph/9712042"
    ),
)
def fidelity_bounds_the_distance(rho, sigma):
    """The trace distance of two states lies between 1 - sqrt(F) and sqrt(1 - F), where F is
    their `fidelity`. Two states that are alike cannot be told apart well, and the reverse.

    It holds for states of any size; it is checked here for one qubit, where both can be
    computed without a matrix square root.
    The upper bound is reached by two states that are fully known.
    """
    alike, apart = fidelity(rho, sigma), trace_distance(rho, sigma)

    def at_most(x, y):
        """Whether x is below y, or equal to it within a millionth."""
        return agrees(x, y, within=exact("1e-6")) or x < y

    return at_most(1 - sqrt(alike), apart) and at_most(apart, sqrt(1 - alike))


# Spin up and down, as columns, and the two sideways states halfway between
# them.
_up, _down = _m.column(turn(0), 0), _m.column(0, turn(0))
_left, _right = (
    (_up + _down) * _m.root(1 / 2),
    (_up - _down) * _m.root(1 / 2),
)
_half = exact("1/2")

# Two spins that are always equal, as one column over both.
_pair = (_m.together(_up, _up) + _m.together(_down, _down)) * _m.root(1 / 2)


@theorem
def how_a_mixture_was_made_cannot_be_seen():
    """Half up and half down is the same state as half left and half right."""
    upright = mixture((_half, _up), (_half, _down))
    sideways = mixture((_half, _left), (_half, _right))
    return _m.same(upright, sideways) and purity(upright) == _half


@theorem
def a_mixture_is_not_a_superposition():
    """Both are found up half of the time. Only the superposition is always found left."""
    sideways = _m.pauli_x
    mixed, both = mixture((_half, _up), (_half, _down)), pure(_left)
    return (
        average(_m.pauli_z, mixed) == average(_m.pauli_z, both) == 0
        and average(sideways, mixed) == 0
        and average(sideways, both) == 1
    )


@theorem
def a_state_is_a_point_in_a_ball():
    """Points on the surface are known fully, the middle not at all, and outside is nothing."""
    # Arrows shorter than 1, exactly 1 long, and longer than 1.
    inside, surface, outside = (
        from_arrow(*(exact(x) for x in at))
        for at in (("1/3", "2/3", "1/3"), ("1/3", "2/3", "2/3"), ("1/3", "2/3", "1"))
    )
    return (
        is_state(inside)
        and purity(inside) < 1
        and is_state(surface)
        and purity(surface) == 1
        and not is_state(outside)
        and arrow(surface) == (1 / 3, 2 / 3, 2 / 3)
    )


@theorem
def not_every_matrix_is_a_state():
    """One has too much chance in all, one a negative chance, and one is no observable."""
    # The identity has trace 2. The pair 3/2 and -1/2 adds up to 1, but one is
    # below zero. The last is not its own dagger.
    lopsided = _m.Matrix([[_half, _half], [0, _half]])
    return not any(
        is_state(rho) for rho in (_m.identity(2), _m.diagonal(3 * _half, -_half), lopsided)
    )


@theorem
def the_whole_can_be_known_better_than_its_parts():
    """The pair has no entropy, and each half of it a whole bit. Nothing classical does that."""
    whole = pure(_pair)
    first, second = part(whole, (2, 2), (0,)), part(whole, (2, 2), (1,))
    nothing_known = _m.identity(2) / 2
    one = entropy(first)
    return (
        purity(whole) == 1
        and _m.same(first, nothing_known)
        and _m.same(second, nothing_known)
        and abs(one - 1) < exact("1e-9")
        and abs(entropy(whole)) < exact("1e-8")
        and whole_and_parts(entropy(whole), one, entropy(second))
        and not whole_and_parts(exact(0), exact(1), exact(0))
    )


@theorem
def parts_that_share_nothing_are_just_put_side_by_side():
    """Taking a part of such a whole gives back what was put in, for parts of different sizes."""
    # A qubit inside its ball, and a system of three states in a plain mixture.
    one = from_arrow(exact(0), exact("3/5"), exact("1/5"))
    three = _m.diagonal(exact("1/2"), exact("1/3"), exact("1/6"))
    whole = _m.together(one, three)
    return (
        _m.same(part(whole, (2, 3), (0,)), one)
        and _m.same(part(whole, (2, 3), (1,)), three)
        and is_state(whole)
        and abs(entropy(whole) - entropy(one) - entropy(three)) < exact("1e-8")
    )


@theorem
def turning_a_state_loses_nothing():
    """What happens to an isolated system keeps its entropy, as it keeps every eigenvalue."""
    rho = from_arrow(exact("1/2"), exact("1/3"), exact(0))

    # (Z + X) / root 2 is unitary: it turns the arrow, and keeps its length.
    turned = (_m.pauli_z + _m.pauli_x) * _m.root(1 / 2)
    after = turned @ rho @ turned.dagger
    return sums_of_products(after) == sums_of_products(rho) and not _m.same(after, rho)


@theorem
def the_matrix_gives_the_chances_of_superposition():
    """For a state that is fully known, the chance of an outcome is the entry on the diagonal."""
    # Chances 9/25 and 16/25, with phases that the diagonal does not show.
    state = {"a": turn(1 / 8) * exact("3/5"), "b": turn(1 / 3) * exact("4/5")}
    rho = pure(_superposition.as_column(state, ("a", "b")))
    chances = _superposition.chances(state)
    return rho.rows[0][0] == chances["a"] and rho.rows[1][1] == chances["b"] and is_state(rho)


@theorem
def only_a_matrix_can_be_a_state_and_entropies_are_not_below_zero():
    """A number, and an entropy below zero, are refused, and not found to fail."""
    return (
        is_state.applies(_m.identity(2) / 2)
        and not is_state.applies(exact(1))
        and whole_and_parts.applies(exact(1), exact(1), exact(0))
        and not whole_and_parts.applies(exact(-1), exact(1), exact(0))
    )


@theorem
def fidelity_is_the_chance_a_known_state_passes():
    """Up and down never pass for each other, up passes for sideways half of the time, and so
    does any fully known state for the state of which nothing is known."""
    up, down, right = pure(_up), pure(_down), pure(_right)
    nothing = mixture((_half, _up), (_half, _down))
    return (
        fidelity(up, down) == 0
        and fidelity(up, right) == _half
        and agrees(fidelity(right, nothing), _half)
        and agrees(fidelity(nothing, nothing), 1)
    )


@theorem
def fidelity_bounds_how_well_two_qubits_can_be_told_apart():
    """For up and sideways, F = 1/2 and D = sqrt(1/2), which reaches the upper bound. For two
    mixed states with arrows (1/3, 2/3, 1/3) and (0, 0, 1/2), D lies strictly between."""
    up, right = pure(_up), pure(_right)
    first = from_arrow(*(exact(x) for x in ("1/3", "2/3", "1/3")))
    second = from_arrow(exact(0), exact(0), _half)
    apart = trace_distance(first, second)
    alike = fidelity(first, second)
    return (
        agrees(trace_distance(up, right) ** 2, _half)
        and fidelity_bounds_the_distance(up, right)
        and fidelity_bounds_the_distance(first, second)
        and 1 - sqrt(alike) < apart < sqrt(1 - alike)
    )


@theorem
def the_bound_is_refused_beyond_one_qubit():
    """Two qubits, and a matrix that is no state, are outside the range."""
    two = pure(_pair)
    bad = from_arrow(exact(1), exact(1), exact(0))
    up = pure(_up)
    law = fidelity_bounds_the_distance
    return law.applies(up, up) and not (law.applies(two, two) or law.applies(bad, up))
