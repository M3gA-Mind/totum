"""Work fluctuations in a finite Markov chain in contact with one heat bath.

Give one row of positive rational Boltzmann weights for each choice of the
energies. The state set stays fixed. Start in the Gibbs distribution for
the initial weights. Each forward step first switches the energies at the
occupied state, then applies a transition reversible for the new weights.
The reverse experiment starts in the final Gibbs distribution and undoes
these operations in reverse order. States are even under time reversal.

The weights encode exp(-energy / (k T)), so their ratio at the occupied state
is exp(-work / (k T)). No evaluation of a logarithm or exponential is needed.
See Crooks, Physical Review E 60, 2721 (1999), doi:10.1103/PhysRevE.60.2721.
"""

from fractions import Fraction as _Fraction

_weight_i, _weight_j, _forward, _reverse = (
    unknown(name) for name in ("weight_i", "weight_j", "forward", "reverse")
)
_edge = (_weight_i, _weight_j, _forward, _reverse)


def _edge_range(weight_i, weight_j, forward, reverse):
    """Both weights are positive and both transition probabilities are in [0, 1]."""
    return weight_i > 0, weight_j > 0, forward >= 0, forward <= 1, reverse >= 0, reverse <= 1


@law(when=_edge_range, over=_edge, source="Crooks, Physical Review E 60, 2721 (1999)")
def detailed_balance(weight_i, weight_j, forward, reverse):
    """At equilibrium the probability moved along an edge equals that moved back."""
    return weight_i * forward == weight_j * reverse


def _protocol_range(weights, chains):
    """The rows have positive rational Boltzmann weights on one nonempty state set,
    with one detailed-balanced Markov step per switch at one bath temperature.
    """
    if not isinstance(weights, (list, tuple)) or not isinstance(chains, (list, tuple)):
        return False
    if not weights or len(weights) != len(chains) + 1:
        return False
    if any(not isinstance(row, (list, tuple)) for row in weights):
        return False
    size = len(weights[0])
    if not size or any(len(row) != size for row in weights):
        return False
    if any(
        isinstance(w, bool) or not isinstance(w, (int, _Fraction)) or w <= 0
        for row in weights
        for w in row
    ):
        return False
    if any(not isinstance(chain, MarkovChain) or chain.size != size for chain in chains):
        return False
    for row, chain in zip(weights[1:], chains, strict=True):
        p = chain.transition.rows
        if any(
            not detailed_balance(row[i], row[j], p[i][j], p[j][i])
            for i in range(size)
            for j in range(i + 1, size)
        ):
            return False
    return True


def _path_range(weights, chains, path):
    """The protocol is in the Jarzynski range, with one valid state index per weight row."""
    return (
        _protocol_range(weights, chains)
        and isinstance(path, (list, tuple))
        and len(path) == len(weights)
        and all(type(i) is int and 0 <= i < len(weights[0]) for i in path)
    )


def _expected_work_factor(weights, chains, initial_partition):
    """Sum forward probabilities times exp(-work / (k T)) by final state."""
    weighted = [w / initial_partition for w in weights[0]]
    size = len(weighted)
    for old, new, chain in zip(weights[:-1], weights[1:], chains, strict=True):
        p = chain.transition.rows
        switched = [weighted[i] * new[i] / old[i] for i in range(size)]
        weighted = [sum(switched[i] * p[i][j] for i in range(size)) for j in range(size)]
    return sum(weighted)


@law(
    when=_protocol_range,
    source="Jarzynski, Phys. Rev. Lett. 78, 2690 (1997), doi:10.1103/PhysRevLett.78.2690",
)
def jarzynski(weights, chains):
    """The forward mean of exp(-work / (k T)) equals the final over initial partition sum.

    The weighted initial mass is w_0(i) / Z_0. A switch multiplies it by
    w_next(i) / w_old(i). Each subsequent transition preserves w_next:
    detailed balance moves the weight across the edge and the outgoing
    row at each arrival state sums to one. Inductively the weighted mass
    at any state is its current weight divided by Z_0. Sum over all states.

    The accompanying certificates prove the arbitrary-length arithmetic
    invariants. A single law derivation over the variable-size protocol
    waits on extending indexed folds (#286) to nested, dependent ranges
    and letting the law declarations of #349 express those folds.
    """
    initial_partition = sum(weights[0])
    return _expected_work_factor(weights, chains, initial_partition) == (
        sum(weights[-1]) / initial_partition
    )


def _path_weights(weights, chains, path, initial_partition, final_partition):
    """Compute probability of each direction and the forward exponential work factor."""
    forward = weights[0][path[0]] / initial_partition
    reverse = weights[-1][path[-1]] / final_partition
    work_factor = 1
    for old, new, chain, i, j in zip(
        weights[:-1], weights[1:], chains, path[:-1], path[1:], strict=True
    ):
        p = chain.transition.rows
        forward *= p[i][j]
        reverse *= p[j][i]
        work_factor *= new[i] / old[i]
    return forward, reverse, work_factor


@law(
    when=_path_range,
    source="Crooks, Phys. Rev. E 60, 2721 (1999), doi:10.1103/PhysRevE.60.2721",
)
def crooks(weights, chains, path):
    """Forward path probability times exp(-work / (k T)) equals reverse path probability
    times the final over initial partition sum.

    Reversing the path negates its work. Paths with the same work can be
    added to recover the probability relation for work itself. The
    cross-multiplied form includes zero-probability paths.

    The path certificate proves telescoping for any number of switches.
    Binding that induction to a variable-size protocol in a law declaration
    waits on extending #349 beyond scalar polynomial laws.
    """
    initial_partition, final_partition = sum(weights[0]), sum(weights[-1])
    forward, reverse, work = _path_weights(
        weights, chains, path, initial_partition, final_partition
    )
    return forward * work * initial_partition == reverse * final_partition


_initial, _weight, _left, _right, _ratio = (
    unknown(name) for name in ("initial_weight", "weight", "left", "right", "work_factor")
)


@theorem
def weighted_paths_telescope():
    """At each switch and reversible transition, the path products telescope.

    Left accumulates the initial weight and each forward probability
    times its work factor. Right accumulates the reverse probabilities.
    """
    return repeats(
        [(_left, _left * _ratio * _forward), (_right, _right * _reverse), (_weight, _weight_j)],
        start=[(_left, _initial), (_right, 1), (_weight, _initial)],
        keeps=[_left == _right * _weight],
        new=[_ratio, _weight_i, _weight_j, _forward, _reverse],
        each=[_weight * _ratio == _weight_i, _weight_i * _forward == _weight_j * _reverse],
    )


_mass, _outgoing, _partition = (
    unknown(name) for name in ("weighted_incoming", "outgoing_probability", "initial_partition")
)


@theorem
def detailed_balance_preserves_switched_weights():
    """Accumulate any number of sources arriving at a fixed destination.

    The first per-source equality describes the exponential work tilt
    after the switch, before moving. The second is detailed balance.
    The accumulated mass equals the destination weight divided by the
    initial partition sum once the outgoing probabilities reach one.
    """
    source_mass = unknown("switched_source_mass")
    return repeats(
        [(_mass, _mass + source_mass * _forward), (_outgoing, _outgoing + _reverse)],
        start=[(_mass, 0), (_outgoing, 0)],
        keeps=[_partition * _mass == _weight_j * _outgoing],
        new=[source_mass, _weight_i, _forward, _reverse],
        each=[
            _partition * source_mass == _weight_i,
            _weight_i * _forward == _weight_j * _reverse,
        ],
    )


@theorem
def a_switch_replaces_the_old_boltzmann_weight():
    """Multiplying by the work factor replaces the weight at every fixed state."""
    before, after = unknown("before"), unknown("after")
    with given(_partition * before == _weight, _weight * _ratio == after):
        return show(_partition * before * _ratio == after)


@theorem
def summing_weighted_masses_gives_the_partition_ratio():
    """Any number of weighted masses sum to the final over initial partition sum."""
    total_weight = unknown("total_weight")
    one_mass, one_weight = unknown("one_mass"), unknown("one_weight")
    with given(_partition > 0):
        return repeats(
            [(_mass, _mass + one_mass), (total_weight, total_weight + one_weight)],
            start=[(_mass, 0), (total_weight, 0)],
            keeps=[_partition * _mass == total_weight],
            new=[one_mass, one_weight],
            each=[_partition * one_mass == one_weight],
        )


@theorem
def work_on_a_reversible_chain():
    """Two nontrivial switches preserve the work identities, including an absent path."""
    weights = ((1, 3), (2, 1), (1, 4))
    first = markov_chain(((exact("3/4"), exact("1/4")), (exact("1/2"), exact("1/2"))))
    second = markov_chain(((1, 0), (0, 1)))
    chains = (first, second)
    return (
        jarzynski(weights, chains)
        and _expected_work_factor(weights, chains, 4) == exact("5/4")
        and _path_weights(weights, chains, (0, 1, 1), 4, 5) == (exact("1/16"), exact("2/5"), 8)
        and crooks(weights, chains, (0, 1, 1))
        and crooks(weights, chains, (0, 1, 0))
        and not crooks.applies(weights, chains, (0, 1))
        and not jarzynski.applies(((1, 3), (1, 2), weights[-1]), chains)
        and not detailed_balance.applies(0, 1, 0, 0)
    )
