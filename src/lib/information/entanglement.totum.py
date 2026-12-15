"""Entanglement: when a whole is known, and its parts are not.

Two systems are entangled if their state is not made by preparing each on its own, with no more than
shared dice to decide how. If the whole is fully known, this shows in the parts: each is then a
mixture. If the whole is itself a mixture, it takes more to tell.

States of qubits are dictionaries, as in `qubits`, and mixtures are matrices, as in `mixed_states`.
"""

_counting = use("counting")
_m = use("matrices")
_mixed = use("mixed_states")
_q = use("qubits")
_superposition = use("superposition")
_half = exact("1/2")


def density(state):
    """The matrix of a state of qubits."""
    return seen_from(state, *range(_q.count(state)))


def seen_from(state, *places):
    """The state of these qubits for someone who cannot reach the others."""
    for place in places:
        _counting.no_truth_values(place=place)
    if len(set(places)) != len(places) or not set(places) <= set(range(_q.count(state))):
        raise ChemError(f"there is no part made of qubits {places}, of {_q.count(state)}")
    if not _superposition.state_is_complete(state):
        raise ChemError("the chances of this state do not add up to 1")

    # Sort the outcomes by what the unseen qubits show. For each, what
    # is left of the seen qubits is a state on its own. Someone who
    # cannot see the rest gets a mixture of them: their matrices add.
    names = _q.rows(len(places))
    table = {}
    for bits, x in state.items():
        rest = tuple(b for k, b in enumerate(bits) if k not in places)
        table.setdefault(rest, {})[tuple(bits[p] for p in places)] = x
    first, *others = (
        _mixed.pure(_superposition.as_column(branch, names)) for branch in table.values()
    )
    for other in others:
        first = first + other
    return first


def shared_bits(state, *places):
    """How entangled these qubits are with the rest, if the whole is known: from 0 to one each."""
    return _mixed.entropy(seen_from(state, *places))


@law
def stands_alone(state, *places):
    """In a state that is fully known, a part with a purity of 1 shares nothing with the rest."""
    return agrees(_mixed.purity(seen_from(state, *places)), 1)


def tangle(state, place):
    """How entangled one qubit is with all the others together: 0 if not at all, and 1 at most."""
    _counting.no_truth_values(place=place)
    return 2 * (1 - _mixed.purity(seen_from(state, place)))


def mirrored(rho):
    """The matrix of two qubits, with the rows and columns of the second one swapped.

    This is what time running backwards for only one of them would do.
    """
    rows = rho.rows
    if rho.shape != (4, 4):
        raise ChemError("this is for two qubits, so for a matrix of 4 rows")
    return _m.Matrix(
        [rows[2 * (i // 2) + j % 2][2 * (j // 2) + i % 2] for j in range(4)] for i in range(4)
    )


def are_entangled(rho):
    """Whether two qubits are entangled, also if their state is a mixture.

    Parts prepared on their own give another possible state when one of them is mirrored, and
    entangled ones do not (Peres). For two qubits that is the whole story (Horodecki).
    """
    _mixed.must_be_state(rho)
    return not _mixed.none_negative(mirrored(rho))


def pair_tangle(rho):
    """The same as `tangle` for two qubits in a mixture of at most two states (Wootters)."""
    _mixed.must_be_state(rho)

    # Wootters: multiply the matrix by its "spin-flipped" self, the
    # complex conjugate between two Pauli y matrices. With eigenvalues l1
    # and l2 of that product, the tangle is (sqrt(l1) - sqrt(l2)) squared,
    # which is l1 + l2 - 2 sqrt(l1 l2): the sum and the product of the
    # eigenvalues, read from `sums_of_products` without solving for them.
    both = _m.together(_m.pauli_y, _m.pauli_y)
    conjugate = rho.dagger.transpose
    once, twice, *rest = _mixed.sums_of_products(rho @ both @ conjugate @ both)
    if not all(agrees(x, 0) for x in rest):
        raise ChemError("this mixture has more than two states, which is not covered here")
    return once - 2 * _m.best_root(twice)


@law
def one_partner_at_a_time(whole, *pairs):
    """What a qubit shares with each other one adds up to at most what it shares with all.

    So a qubit that is fully entangled with one has nothing left for another (Coffman, Kundu, and
    Wootters). The case is the tangle with all the others, and then with each.
    """
    return agrees(sum(pairs), whole) or sum(pairs) < whole


def noisy_singlet(share):
    """The singlet with this share, and otherwise two qubits about which nothing is known."""
    # Mixing with the identity, divided by 4, adds
    # noise: each of the four outcomes equally likely.
    rho = density(singlet)
    return rho * share + _m.identity(4) * ((1 - share) / 4)


bell_states = {
    (a, b): _q.run(_q.basis(a, b), _q.hadamard(0), _q.controlled_not(0, 1))
    for a in (0, 1)
    for b in (0, 1)
}
"""The four states of two qubits that are as entangled as can be, by what they were made from."""

# Made from 1 and 1, the pair is (01 - 10) / sqrt(2):
# the singlet, whose two spins always disagree.
singlet = bell_states[1, 1]


def measure_bell(state, first, second):
    """Ask two qubits which of the four states they are in. They end up as the name of it."""
    # Undo the gates that made the pair. Each of the four states then
    # becomes the outcome it was made from, which a plain measurement reads.
    back = (_q.controlled_not(first, second), _q.hadamard(first))
    return _q.measure(_q.run(state, *back), first, second)


def cat(count):
    """All 0 and all 1 at once (Greenberger, Horne, and Zeilinger)."""
    # A Hadamard on the first qubit, then a chain of
    # controlled flips that copies it into all others.
    steps = (_q.controlled_not(k, k + 1) for k in range(count - 1))
    return _q.run(_q.start(count), _q.hadamard(0), *steps)


def lone_one(count):
    """A single 1 that could be at any of the qubits (Dur, Vidal, and Cirac call it W)."""
    _counting.no_truth_values(count=count)
    # Each outcome with a single 1 has the same amplitude,
    # 1/sqrt(count), so the chances add up to 1.
    size = _m.root(1 / count)
    return {tuple(int(j == k) for j in range(count)): size for k in range(count)}


@theorem
def a_pair_shares_one_whole_bit():
    """Each of the four states does. Qubits that were only put side by side share none."""
    # Two qubits each turned on their own, with
    # nothing done to both: they share nothing.
    apart = _q.run(_q.start(2), _q.hadamard(0), _q.turned(1, 1 / 3))
    return (
        all(abs(shared_bits(state, 0) - 1) < exact("1e-9") for state in bell_states.values())
        and all(tangle(state, 0) == 1 for state in bell_states.values())
        and stands_alone(apart, 0)
        and not stands_alone(singlet, 0)
    )


@theorem
def the_four_states_can_be_told_apart():
    """They share nothing, and measuring both qubits together names each for sure."""
    return all(
        {result: chance for result, (chance, _) in measure_bell(state, 0, 1).items()} == {name: 1}
        for name, state in bell_states.items()
    )


@theorem
def both_sides_share_the_same():
    """In a state that is fully known, a part is as uncertain as everything else put together."""
    # A state of three qubits, mixed up by a few gates chosen with no pattern.
    state = _q.run(_q.start(3), _q.turned(0, 1 / 3), _q.controlled_not(0, 1), _q.hadamard(2))
    state = _q.run(state, _q.controlled_not(1, 2), _q.eighth(2), _q.turned(1, 1 / 8, "x"))
    return all(
        _mixed.purity(seen_from(state, k))
        == _mixed.purity(seen_from(state, *(j for j in range(3) if j != k)))
        for k in range(3)
    )


@theorem
def seeing_a_part_is_the_partial_trace():
    """What one side sees, found by sorting outcomes,
    is the partial trace of the whole matrix.

    The partial trace is the usual way to forget
    a part of a system, so the two must agree.
    """
    state = cat(3)
    whole = density(state)
    return all(
        _m.same(seen_from(state, *keep), _mixed.part(whole, (2, 2, 2), keep))
        for keep in ((0,), (2,), (0, 2))
    )


@theorem
def losing_one_qubit_breaks_a_cat_but_not_a_lone_one():
    """What is left of the cat is as if a coin had picked all 0 or all 1."""
    return not are_entangled(seen_from(cat(3), 0, 1)) and are_entangled(
        seen_from(lone_one(3), 0, 1)
    )


@theorem
def entanglement_cannot_be_shared_freely():
    """The cat shares all of it among the three at once, and the lone one all of it in pairs."""

    def shares(state):
        """The tangle of qubit 0 with the other two,
        then with qubit 1 alone, then with 2 alone.
        """
        return tangle(state, 0), *(pair_tangle(seen_from(state, 0, k)) for k in (1, 2))

    return (
        shares(cat(3)) == (1, 0, 0)
        and shares(lone_one(3)) == (8 / 9, 4 / 9, 4 / 9)
        and one_partner_at_a_time(*shares(cat(3)))
        and one_partner_at_a_time(*shares(lone_one(3)))
        and not one_partner_at_a_time(1, 1, 1)
    )


@theorem
def noise_destroys_entanglement_below_a_third():
    """Such a mixture is entangled exactly if over a third of it is the singlet (Werner)."""
    # Just above a third the mixture is entangled;
    # at a third, or with no singlet, it is not.
    third, little = 1 / 3, exact("1/1000000")
    return (
        are_entangled(noisy_singlet(third + little))
        and not are_entangled(noisy_singlet(third))
        and not are_entangled(noisy_singlet(exact(0)))
        and are_entangled(noisy_singlet(exact(1)))
    )


@theorem
def two_that_never_met_can_be_entangled():
    """Take two pairs, and measure one of each together. The other two are then entangled.

    Whichever of the four results is found, they are left in the state of that name (swapping).
    """
    # Qubits 0 and 1 are one pair, and 2 and 3 another.
    # Measure 1 and 2 together, and look at 0 and 3.
    both = _q.beside(bell_states[0, 0], bell_states[0, 0])
    before = seen_from(both, 0, 3)
    results = measure_bell(both, 1, 2)
    return (
        not are_entangled(before)
        and len(results) == 4
        and all(
            chance == 1 / 4 and _m.same(seen_from(after, 0, 3), density(bell_states[result]))
            for result, (chance, after) in results.items()
        )
    )
