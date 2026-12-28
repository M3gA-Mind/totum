"""Limits on information from qubits, precision from probes, and influence along a spin chain.

The entropy laws compare a state or ensemble with its actual parts or measurement outcomes.
Phase information is for noiseless, parallel encoding of a phase in radians. The chain bound is
for two single-site observables in a finite open chain, with site spacing and hbar set to one.
Exact states and probabilities use numbers without error bounds or measurement marks.
"""

from totum.numbers.units import _provenance
from totum.numbers.units import as_quantity as _as_quantity

_m = use("matrices")
_mixed = use("mixed_states")
_measurement = use("measurement")
_probability = use("probability")

_PLAIN = (0,) * 7


def _exact_plain(value):
    """Whether an entry is an exact dimensionless number or amplitude."""
    if isinstance(value, Algebraic):
        return True
    if isinstance(value, Amplitude):
        return all(_exact_plain(part) for part in (value.re, value.im))
    number = _as_quantity(value)
    return (
        number is not None
        and number.dimension == _PLAIN
        and number.ball is None
        and not number.measured
    )


def _exact_matrix(matrix, size):
    """Whether an operator has the given shape and exact dimensionless entries."""
    return (
        isinstance(matrix, _m.Matrix)
        and matrix.shape == size
        and all(_exact_plain(x) for row in matrix.rows for x in row)
    )


def _chance(value):
    """A dimensionless probability known exactly."""
    if isinstance(value, Algebraic):
        return value.is_real and 0 <= value <= 1
    number = _as_quantity(value)
    return number is not None and _exact_plain(number) and 0 <= number <= 1


def _density(matrix, size):
    """Whether an exact matrix is a state of the given size."""
    return _exact_matrix(matrix, (size, size)) and _mixed.is_state(matrix)


def _real(value):
    """The real part of an entry which is known to be real."""
    return value.re if isinstance(value, Amplitude | Algebraic) else value


def _spectrum(rho, candidates=()):
    """Keep exact eigenvalues when possible, checking any proposed spectrum."""
    size = rho.shape[0]
    if all(_m.is_zero(x) for i, row in enumerate(rho.rows) for j, x in enumerate(row) if i != j):
        return [_real(rho.rows[i][i]) for i in range(size)]
    purity = _mixed.purity(rho)
    if purity == 1:
        return [1] + [0] * (size - 1)
    if size == 2:
        # The two eigenvalues sum to one and their squares sum to the purity.
        pair = [p for p in candidates if not _m.is_zero(p)]
        if (
            len(pair) == 2
            and all(_chance(p) for p in pair)
            and _exact_plain(purity)
            and sum(pair) == 1
            and sum(p**2 for p in pair) == purity
        ):
            return pair
        gap = _m.best_root(2 * purity - 1)
        return [(1 - gap) / 2, (1 + gap) / 2]
    return _mixed.spectrum(rho)


def _entropy_term(chance):
    """Bound -p log2(p), computing it exactly for powers of two."""
    number = _as_quantity(chance)
    if number.error == 0:
        value = number.value
        top, bottom = value.numerator, value.denominator
        if top == 1 and bottom & (bottom - 1) == 0:
            return number * (bottom.bit_length() - 1)
    if number.least > 0:
        return -number * log(number) / log(2)
    # Near zero -p log2(p) rises, including its continuous value at zero.
    upper = number.most
    if upper <= 0:
        return 0
    high = (-upper * log(upper) / log(2)).most if upper <= 1 / 4 else exact(1)
    # The full entropy term is at most one bit even away from the increasing interval.
    return _provenance(Quantity.bounded(high / 2, _PLAIN, high / 2), number)


def _entropy_sum(*terms):
    """Sum weighted entropies in bits, cancelling identical exact logarithms first."""
    grouped, bounded = {}, []
    for factor, chances in terms:
        if factor == 0:
            continue
        for chance in chances:
            if _m.is_zero(chance) or _m.is_zero(chance - 1):
                continue
            if isinstance(chance, Algebraic) or not _as_quantity(chance).error:
                grouped[chance] = grouped.get(chance, 0) + factor
            else:
                bounded.append(factor * _entropy_term(chance))
    for chance, factor in grouped.items():
        if factor != 0:
            bounded.append(factor * _entropy_term(chance))
    return sum(bounded)


def _qubit_letters(ensemble):
    """A nonempty list of exact qubit states, each with an exact chance; the chances sum to one."""
    return (
        isinstance(ensemble, list | tuple)
        and bool(ensemble)
        and all(
            isinstance(part, list | tuple)
            and len(part) == 2
            and _chance(part[0])
            and _density(part[1], 2)
            for part in ensemble
        )
        and sum(chance for chance, _ in ensemble) == 1
    )


def _is_qubit_ensemble_and_measurement(ensemble, ways):
    """A nonempty ensemble of exact qubit density matrices and a complete qubit measurement."""
    return (
        _qubit_letters(ensemble)
        and isinstance(ways, list | tuple)
        and bool(ways)
        and all(
            isinstance(way, _m.Matrix) and way.shape[1] == 2 and _exact_matrix(way, way.shape)
            for way in ways
        )
        and _measurement.results_are_complete(ways)
    )


def _holevo_gap(ensemble, ways):
    """Holevo information minus mutual information for the requested measurement."""
    first, *rest = (rho * chance for chance, rho in ensemble)
    for part in rest:
        first += part
    # I(X:Y) = H(Y) - sum_x p(x) H(Y|X=x); use the Born rule for all those outcomes.
    mean_chances = _measurement.chances(ways, first)
    entropy_weights = {first.rows: (1, first, mean_chances)}
    classical = [(-1, mean_chances)]
    for chance, rho in ensemble:
        if chance == 0:
            continue
        chances = _measurement.chances(ways, rho)
        weight, _, _ = entropy_weights.get(rho.rows, (0, rho, chances))
        entropy_weights[rho.rows] = weight - chance, rho, chances
        classical.append((chance, chances))
    quantum = (
        (weight, _spectrum(rho, chances))
        for weight, rho, chances in entropy_weights.values()
        if weight != 0
    )
    return _entropy_sum(*quantum, *classical)


def holevo_gap(ensemble, ways):
    """Holevo information minus the mutual information of a specified measurement, in bits."""
    if not holevo_bound.applies(ensemble, ways):
        raise ChemError("give an exact qubit ensemble and a complete qubit measurement")
    return _holevo_gap(ensemble, ways)


@law(
    when=_is_qubit_ensemble_and_measurement,
    source=(
        "Wilde, From Classical to Quantum Shannon Theory, arXiv:1106.1445 (v8, 2019), "
        "§12.6.5, Holevo Bound"
    ),
)
def holevo_bound(ensemble, ways):
    """Every measurement extracts at most S(sum_x p_x rho_x) - sum_x p_x S(rho_x) bits.

    A nonempty ensemble of exact qubit density matrices and a complete qubit measurement.
    Weights sum to one. Supply any finite POVM as Kraus matrices, one per recorded outcome.
    This bounds the maximum over all such measurements, without optimizing over them.

    Relative entropy decreases under the quantum-to-classical channel: apply it to each rho_x
    and the ensemble mean, then average with p_x. Singular states follow by continuity.
    See Ruskai (2002),
    https://arxiv.org/abs/quant-ph/0205064. The universal derivation waits on matrix logarithms
    and relative-entropy data processing in the prover (#321). The concrete comparison raises
    when the entropy enclosures cannot decide it.
    """
    return _holevo_gap(ensemble, ways) >= 0


_HOLEVO_CAPACITY = (
    "Holevo, The capacity of the quantum channel with general signal states, IEEE Trans. "
    "Inf. Theory 44 (1998) 269, doi:10.1109/18.651037, arXiv:quant-ph/9611023, Theorem, "
    "equation (5)"
)


def _holevo_information(ensemble):
    """H(sum_i p_i S_i) - sum_i p_i H(S_i) in bits, cancelling a letter equal to the mean."""
    first, *rest = (rho * chance for chance, rho in ensemble)
    for part in rest:
        first += part
    weights = {first.rows: (1, first)}
    for chance, rho in ensemble:
        if chance != 0:
            weight, _ = weights.get(rho.rows, (0, rho))
            weights[rho.rows] = weight - chance, rho
    return _entropy_sum(*((w, _spectrum(rho)) for w, rho in weights.values() if w != 0))


def holevo_information(ensemble):
    """The Holevo quantity H(sum_i p_i S_i) - sum_i p_i H(S_i) of qubit letters, in bits."""
    if not _qubit_letters(ensemble):
        raise ChemError(
            "give a nonempty list of (chance, exact qubit state) pairs whose chances sum to one"
        )
    return _holevo_information(ensemble)


@law(when=_qubit_letters, source=_HOLEVO_CAPACITY)
def holevo_schumacher_westmoreland(ensemble):
    """Letters sent with chances p_i carry H(sum_i p_i S_i) - sum_i p_i H(S_i) bits a use.

    A nonempty list of exact qubit states, each with an exact chance; the chances sum to one.
    Holevo's theorem (equation (5)) gives the capacity of a channel that sends letter i as the
    state S_i as C = max_p [H(sum_i p_i S_i) - sum_i p_i H(S_i)], over all priors p, with codes
    on long words of letters and any joint measurement at the receiver. Hausladen, Jozsa,
    Schumacher, Westmoreland and Wootters proved it for pure letters. So the Holevo quantity of
    every prior is a rate that can be reached, and none is above the capacity. Mixing letters
    cannot lower the entropy, and no qubit state has more than one bit of it, so every such rate
    lies from 0 to 1 bit, and a prior that reaches 1 bit gives the capacity. The check works
    that out for the given prior; it does not search for the best one.
    """
    return 0 <= _holevo_information(ensemble) <= 1


def _is_three_qubits(rho):
    """An exact density matrix of three qubits in A, B, C order."""
    return _density(rho, 8)


def _outer_qubits_are_independent_given_middle_bit(rho):
    """Check for independent outer states within each classical middle-qubit block."""
    blocks = ((0, 1, 4, 5), (2, 3, 6, 7))
    if any(not _m.is_zero(rho.rows[i][j]) for i in blocks[0] for j in blocks[1]):
        return False
    for indices in blocks:
        block = _m.Matrix([[rho.rows[i][j] for j in indices] for i in indices])
        a, c = (_mixed.part(block, (2, 2), (k,)) for k in (0, 1))
        # For an unnormalized product block, both sides carry the square of its weight.
        # The identity also covers zero-weight blocks.
        if not _m.same(block * _real(block.trace), _m.together(a, c)):
            return False
    return True


def _conditional_information(rho):
    """The strong-subadditivity gap from partial traces."""
    sizes = (2, 2, 2)
    ab, bc = (_mixed.part(rho, sizes, keep) for keep in ((0, 1), (1, 2)))
    a, c = (_mixed.part(rho, sizes, (k,)) for k in (0, 2))
    # If A or C is independent of the rest, the entropies cancel by tensor-product additivity.
    if _m.same(rho, _m.together(a, bc)) or _m.same(rho, _m.together(ab, c)):
        return 0
    # With a classical B, conditional information is the weighted mutual information
    # of the AC blocks. Each product block has zero mutual information.
    if _outer_qubits_are_independent_given_middle_bit(rho):
        return 0
    b = _mixed.part(rho, sizes, (1,))
    return _entropy_sum(
        (1, _spectrum(ab)), (1, _spectrum(bc)), (-1, _spectrum(b)), (-1, _spectrum(rho))
    )


def conditional_information(rho):
    """The mutual information between A and C conditioned on B, in bits."""
    if not strong_subadditivity.applies(rho):
        raise ChemError("give an exact density matrix of three qubits in A, B, C order")
    return _conditional_information(rho)


@law(when=_is_three_qubits, source="Lieb and Ruskai (1973), doi:10.1063/1.1666274")
def strong_subadditivity(rho):
    """S(AB) + S(BC) is at least S(B) + S(ABC).

    An exact density matrix of three qubits in A, B, C order. Taking a partial trace over C
    cannot increase the relative entropy of rho_ABC against rho_A tensor rho_BC. Subtracting
    the two relative entropies gives this inequality. Singular states follow by continuity.
    See Lieb and Ruskai (1973),
    https://doi.org/10.1063/1.1666274. The universal derivation waits on matrix logarithms and
    relative-entropy data processing in the prover (#321). The concrete comparison raises
    when the entropy enclosures cannot decide it. For a classical middle bit in the supplied
    basis, exact product states of AC conditioned on that bit give zero.
    """
    return _conditional_information(rho) >= 0


def _variance_information(variance):
    """Convert pure-state generator variance to Fisher information."""
    return 4 * variance


_phase_variance, _phase_fisher = unknown("phase_variance"), unknown("phase_fisher")
_bias_squared, _centered_second = unknown("bias_squared"), unknown("centered_second")


def _nonnegative_variance(variance, information):
    """The generator variance is nonnegative."""
    return variance >= 0


@law(
    when=_nonnegative_variance,
    over=(_phase_variance, _phase_fisher),
    source="Braunstein and Caves (1994), https://doi.org/10.1103/PhysRevLett.72.3439",
)
def _pure_unitary_fisher_information(variance, information):
    """The pure-state quantum Fisher information of a unitary phase is four times its variance.

    For a normalized state psi and Hermitian generator G, the phase derivative is i G psi.
    The squared norm of the derivative transverse to psi is <G^2> - <G>^2. Pure-state
    quantum Fisher information is four times that transverse squared norm.
    """
    return information == _variance_information(variance)


def _normalized_moments(bias_squared, centered_second, information):
    """The squared bias is nonnegative and at most the second moment about one half.
    That second moment is at most one quarter.
    """
    return bias_squared >= 0, bias_squared <= centered_second, centered_second <= 1 / 4


@law(
    when=_normalized_moments,
    over=(_bias_squared, _centered_second, _phase_fisher),
    from_=[(_pure_unitary_fisher_information, (_centered_second - _bias_squared, _phase_fisher))],
    example=[_bias_squared == 0, _centered_second == 1 / 4, _phase_fisher == 1],
)
def _normalized_phase_information_bound(bias_squared, centered_second, information):
    """A unit-width phase generator has quantum Fisher information at most one."""
    return information <= 1


_probe_count = unknown("probe_count")


@theorem
def independent_phase_information_adds_to_at_most_the_probe_count():
    """For every list length, the sum of pure-qubit Fisher contributions is at most the length."""

    def bound(index):
        """Add one Bernoulli variance contribution at each step."""
        chance = index.family("probability of one")
        return index.sum(_variance_information(chance * (1 - chance))) <= index.position

    return indexed(_probe_count, bound)


@theorem
def weighted_centered_second_moment_is_at_most_a_quarter():
    """The weighted second moment about one half is at most a quarter of the total weight."""
    outcome, probability = unknown("outcome"), unknown("probability")
    weight, moment = unknown("weight"), unknown("moment")
    return repeats(
        [(weight, weight + probability), (moment, moment + probability * (outcome - 1 / 2) ** 2)],
        start=[(weight, 0), (moment, 0)],
        keeps=[moment <= weight / 4],
        new=[outcome, probability],
        each=[outcome >= 0, outcome <= 1, probability >= 0],
        example=[weight == 0, moment == 0, outcome == 1 / 2, probability == 1],
    )


def _independent_probes(probes):
    """A nonempty list of exact probabilities for the 1 state of independent pure qubits."""
    return isinstance(probes, list | tuple) and bool(probes) and all(_chance(p) for p in probes)


def _phase_weights(count, weights):
    """A positive integer probe count and exact probabilities on weights from zero to that count."""
    return (
        type(count) is int
        and count > 0
        and isinstance(weights, dict)
        and bool(weights)
        and all(type(k) is int and 0 <= k <= count and _chance(p) for k, p in weights.items())
        and sum(weights.values()) == 1
    )


def product_phase_information(probes):
    """Quantum Fisher information for independent pure phase probes, per radian squared."""
    if not _independent_probes(probes):
        raise ChemError("give a nonempty list of exact probabilities for independent pure qubits")
    return sum(_variance_information(p * (1 - p)) for p in probes)


def pure_phase_information(count, weights):
    """Pure-state quantum Fisher information from the probabilities of each Hamming weight."""
    if not _phase_weights(count, weights):
        raise ChemError(
            "give a positive probe count and exact probabilities on its Hamming weights"
        )
    return _variance_information(_probability.variance(weights))


@law(
    when=_independent_probes,
    source=(
        "Giovannetti, Lloyd and Maccone, Quantum Metrology (2006), "
        "doi:10.1103/PhysRevLett.96.010401"
    ),
)
def standard_quantum_limit(probes):
    """Independent probes give at most N quantum Fisher information per radian squared.

    A nonempty list of exact probabilities for the 1 state of independent pure qubits.
    Each qubit receives diag(1, exp(i phase)) once. The generator counts the ones. Its
    variance adds for independent probes by the Born product rule. The certified unit-width
    bound applies with the second moment about one half equal to one quarter. Adding one
    bound per probe gives N. The indexed theorem certifies the summation for every N.
    For one locally unbiased estimate this gives standard deviation at least 1/sqrt(N),
    by the quantum Cramér-Rao inequality. Linking arbitrary-length law arguments to the
    indexed certificate and the Born product rule waits on #321.
    """
    return product_phase_information(probes) <= len(probes)


@law(
    when=_phase_weights,
    source=(
        "Giovannetti, Lloyd and Maccone, Quantum Metrology (2006), "
        "doi:10.1103/PhysRevLett.96.010401"
    ),
)
def heisenberg_limit(count, weights):
    """Pure-state probes give quantum Fisher information at most N squared per radian squared.

    A positive integer probe count and exact probabilities on weights from zero to that count.
    Each qubit receives diag(1, exp(i phase)) once. Its joint generator counts the ones.
    Under the Born rule the count divided by N takes values from zero to one. Its squared
    distance from one half is at most one quarter. The weight-sum theorem certifies the
    same bound for its average with weights summing to one. The variance is its second moment
    about one half less the squared bias. That variance is nonnegative.
    Apply the certified unit-width bound and restore N squared. For one locally unbiased
    estimate this gives standard deviation at least 1/N, by quantum Cramér-Rao.
    Linking the moment-sum certificate and the Born distribution within this law waits on #321.
    """
    return pure_phase_information(count, weights) <= count**2


def _plain_quantity(number):
    """A dimensionless number with an exact value or checked bounds."""
    value = _as_quantity(number)
    return value if value is not None and value.dimension == _PLAIN else None


def _nonnegative_plain(number):
    """Whether a number can be used as a dimensionless magnitude."""
    value = _plain_quantity(number)
    return value is not None and value.least >= 0


_PARIS = (
    "Cramer (1946) and Rao (1945), as stated by Paris, Quantum estimation for quantum"
    " technology, Int. J. Quantum Inf. 7, 125 (2009), arXiv:0804.2981, eqs. 1 and 2;"
    " Braunstein and Caves (1994), https://doi.org/10.1103/PhysRevLett.72.3439"
)


def _outcome_model(chances, slopes):
    """Exact chances above zero that add up to one, and as many exact slopes that add up to
    zero, as the slopes of chances that stay normalized must."""
    return (
        isinstance(chances, list | tuple)
        and isinstance(slopes, list | tuple)
        and len(chances) == len(slopes) > 0
        and all(_chance(p) and p > 0 for p in chances)
        and sum(chances) == 1
        and all(_exact_plain(d) is not None for d in slopes)
        and sum(slopes) == 0
    )


def fisher_information(chances, slopes):
    """F = sum of (dp/dtheta)^2 / p over the outcomes: what one measurement tells of theta.

    `chances` are the outcome probabilities p at theta and `slopes` their derivatives in theta.
    """
    if not _outcome_model(chances, slopes):
        raise ChemError(
            "give exact chances above zero that add up to one, and slopes that add up to zero"
        )
    return sum(d**2 / p for p, d in zip(chances, slopes, strict=True))


def _repeated_measurements(variance, measurements, information):
    """A whole number of measurements, at least one, and Fisher information above zero."""
    return (
        type(measurements) is int
        and measurements >= 1
        and _nonnegative_plain(information)
        and information > 0
    )


@law(when=_repeated_measurements, source=_PARIS)
def cramer_rao(variance, measurements, information):
    """An unbiased estimate of theta from M independent measurements, each with Fisher
    information F, has variance at least 1 / (M F).

    It holds for any estimator whose mean is theta near the true value, and for any outcome
    model whose chances are smooth in theta. It says nothing when F is zero, when theta cannot
    be told from the outcomes at all, or with no measurement.
    """
    return variance >= 1 / (measurements * information)


@theorem
def cauchy_schwarz_bounds_the_spread_by_the_information():
    """The step behind the bound, for three outcomes: for chances p_i > 0, any a_i and any d_i,
    (sum a_i d_i)^2 <= (sum p_i a_i^2)(sum d_i^2 / p_i).

    With a_i = t_i - theta for an estimate t and d_i = dp_i/dtheta, unbiasedness makes the left
    side one, the first factor is the variance, and the second is F: so variance >= 1 / F.
    """
    p1, p2, p3 = unknown("chance one"), unknown("chance two"), unknown("chance three")
    a1, a2, a3 = unknown("miss one"), unknown("miss two"), unknown("miss three")
    d1, d2, d3 = unknown("slope one"), unknown("slope two"), unknown("slope three")
    with given(p1 > 0, p2 > 0, p3 > 0):
        spread = p1 * a1**2 + p2 * a2**2 + p3 * a3**2
        information = d1**2 / p1 + d2**2 / p2 + d3**2 / p3
        return show((a1 * d1 + a2 * d2 + a3 * d3) ** 2 <= spread * information)


@theorem
def a_coin_s_frequency_meets_the_bound():
    """A coin that shows heads with chance theta has F = 1 / (theta (1 - theta)) for every
    0 < theta < 1, and the fraction of heads in M tosses, with variance theta (1 - theta) / M,
    meets the bound exactly. At theta = 1/4 and M = 100 that is 3/1600.
    """
    theta = unknown("chance of heads")
    with given(theta > 0, theta < 1):
        exact_for_every_coin = show(1 / theta + 1 / (1 - theta) == 1 / (theta * (1 - theta)))
    quarter = exact("1/4")
    information = fisher_information([quarter, 1 - quarter], [1, -1])
    frequency = quarter * (1 - quarter) / 100
    return (
        exact_for_every_coin
        and information == exact("16/3")
        and frequency == exact("3/1600")
        and cramer_rao(frequency, 100, information)
        and not cramer_rao(frequency / 2, 100, information)
        and cramer_rao.applies(frequency, 100, information)
        # With no measurement there is nothing to estimate from.
        and not cramer_rao.applies(frequency, 0, information)
        # A model whose chances do not move with theta tells nothing of it.
        and not cramer_rao.applies(
            frequency, 100, fisher_information([quarter, 1 - quarter], [0, 0])
        )
    )


def lieb_robinson_velocity(coupling):
    """The Lieb-Robinson velocity 6 e J, in sites per time unit, for bond norm at most J."""
    if not _nonnegative_plain(coupling):
        raise ChemError("give a nonnegative dimensionless upper bound on the bond norms")
    return 6 * exp(1) * coupling


def _open_chain_norms(commutator_norm, first_norm, second_norm, distance, coupling, time):
    """Nonnegative plain norms and coupling, a positive integer distance, and signed plain time."""
    return (
        type(distance) is int
        and distance > 0
        and all(_nonnegative_plain(x) for x in (commutator_norm, first_norm, second_norm, coupling))
        and _plain_quantity(time) is not None
    )


@law(
    when=_open_chain_norms,
    source=(
        "Lieb and Robinson (1972), doi:10.1007/BF01645779, and Bravyi, Hastings and "
        "Verstraete (2006), doi:10.1103/PhysRevLett.97.050401"
    ),
)
def lieb_robinson_bound(commutator_norm, first_norm, second_norm, distance, coupling, time):
    """The norm of [A(t), B] is at most 2 ||A|| ||B|| exp(6 e J |t| - distance).

    Nonnegative plain norms and coupling, a positive integer distance, and signed plain time.
    Supply operator norms for two single-site observables in any finite open chain and their
    evolved commutator. The Hamiltonian is a sum of time-independent nearest-neighbour bonds
    of operator norm at most J. Take site spacing and hbar to be one. Unitarity also gives
    the simpler bound 2 ||A|| ||B||.

    Iterating the Heisenberg commutator estimate gives a sum over overlapping bond sequences
    starting at A and reaching B. There are at most two first bonds and at most three choices
    at each later step, including the same bond. At least distance bonds are needed, so the
    normalized sum is at most sum_{n>=distance} (6 J |t|)^n/n!. Multiply each term by
    exp(n-distance) >= 1 and include all n >= 0 to obtain the stated velocity. See the
    path expansion in Nachtergaele, Sims, and Young, Eqs. (3.40)-(3.42),
    https://arxiv.org/abs/1810.02428.
    The universal derivation waits on checked operator norm estimates and iteration of
    operator evolution (#321, with finite-system evolution in #367).
    """
    if _m.is_zero(coupling) or _m.is_zero(time):
        return commutator_norm <= 0
    front = lieb_robinson_velocity(coupling) * abs(time) - distance
    # The product norm bound covers the inside of the cone and avoids a huge exponential.
    ceiling = 2 * first_norm * second_norm
    if front.most <= 0:
        ceiling *= exp(front)
    elif front.least < 0:
        # Cap the exponent at zero, preserving its enclosure when it crosses the cone.
        middle = front.least / 2
        capped = _provenance(Quantity.bounded(middle, _PLAIN, -middle), front)
        ceiling *= exp(capped)
    return commutator_norm <= ceiling


_HALF = exact("1/2")


@theorem
def two_distinguishable_states_can_send_one_bit():
    """An orthogonal alphabet achieves the bound when measured in its own basis."""
    ways = [_m.diagonal(1, 0), _m.diagonal(0, 1)]
    alphabet = [(_HALF, rho) for rho in ways]
    return (
        holevo_bound(alphabet, ways)
        and holevo_gap(alphabet, ways) == 0
        and holevo_gap(alphabet, [_m.identity(2)]) > 0
        and not holevo_bound.applies(alphabet, ways[:1])
    )


@theorem
def two_orthogonal_qubit_letters_reach_a_capacity_of_one_bit():
    """|0> and |1>, sent half the time each, carry 1 bit a use: the most a qubit can carry.

    The same state sent for both letters carries nothing, and |0> with |+> carries a rate
    strictly between: their mean has eigenvalues (2 ± sqrt(2)) / 4.
    """
    up, down = _m.diagonal(1, 0), _m.diagonal(0, 1)
    plus = _m.Matrix([[_HALF, _HALF], [_HALF, _HALF]])
    leaning = [(_HALF, up), (_HALF, plus)]
    return (
        holevo_schumacher_westmoreland([(_HALF, up), (_HALF, down)])
        and holevo_information([(_HALF, up), (_HALF, down)]) == 1
        and holevo_information([(_HALF, plus), (_HALF, plus)]) == 0
        and holevo_schumacher_westmoreland(leaning)
        and 0 < holevo_information(leaning) < 1
        and not holevo_schumacher_westmoreland.applies([(_HALF, up)])
    )


@theorem
def a_three_qubit_superposition_has_one_bit_of_conditional_information():
    """For GHZ the two pairs and middle each have one bit and the full state is pure."""
    ghz = _m.column(*[_m.root(_HALF) if k in (0, 7) else 0 for k in range(8)])
    state = _mixed.pure(ghz)
    return (
        strong_subadditivity(state)
        and conditional_information(state) == 1
        and strong_subadditivity(_m.identity(8) / 8)
        and not strong_subadditivity.applies(_m.identity(4) / 4)
    )


@theorem
def balanced_independent_and_ghz_probes_reach_their_respective_limits():
    """Four balanced probes give information 4 independently or 16 in a GHZ state."""
    independent, ghz = [_HALF] * 4, {0: _HALF, 4: _HALF}
    return (
        product_phase_information(independent) == 4
        and pure_phase_information(4, ghz) == 16
        and _pure_unitary_fisher_information(1 / 4, 1)
        and not _pure_unitary_fisher_information.applies(-1 / 4, 1)
        and _normalized_phase_information_bound(0, 1 / 4, 1)
        and not _normalized_phase_information_bound.applies(0, 1 / 2, 1)
        and standard_quantum_limit(independent)
        and heisenberg_limit(4, ghz)
        and not standard_quantum_limit.applies([])
        and not heisenberg_limit.applies(4, {5: 1})
    )


@theorem
def two_spins_in_a_chain_respect_the_commutator_bound():
    """For an XX bond, the evolved Z commutator obeys the bound before the front arrives."""
    x, _, z = _m.pauli
    one = _m.identity(2)
    h = _m.together(x, x)
    a, b = _m.together(z, one), _m.together(one, z)
    time = pi / 60
    angle = turn(1 / 120)
    # H^2 = I, so exp(-i t H) = cos(t) I - i sin(t) H.
    unitary = _m.identity(4) * angle.re - h * (turn(1 / 4) * angle.im)
    bracket = _m.commutator(unitary.dagger @ a @ unitary, b)
    norm = 2 * turn(1 / 60).im
    return (
        lieb_robinson_velocity(1) * time < 1
        and norm > 0
        and _m.same(bracket.dagger @ bracket, _m.identity(4) * norm**2)
        and lieb_robinson_bound(norm, 1, 1, 1, 1, time)
        and not lieb_robinson_bound.applies(0, 1, 1, 0, 1, 0)
    )


# How well a cell can know a concentration from the molecules that wander to it.

_BIALEK = (
    "Bialek and Setayeshgar, Physical limits to biochemical signaling, PNAS 102, 10040 (2005),"
    " doi:10.1073/pnas.0504321102, arXiv:physics/0301001, eqs. 1 and 35; after Berg and"
    " Purcell, Physics of chemoreception, Biophys. J. 20, 193 (1977),"
    " doi:10.1016/S0006-3495(77)85544-6"
)
_DIFFUSION, _LENGTH = quantity("1 m^2 s^-1"), quantity("1 m")
_CONCENTRATION, _TIME = quantity("1 m^-3"), quantity("1 s")


def _sensing(diffusion, radius, concentration, time):
    """Refuse a diffusion constant, size, concentration, or time that is not above zero."""
    for name, value, unit in (
        ("diffusion constant", diffusion, _DIFFUSION),
        ("radius", radius, _LENGTH),
        ("concentration", concentration, _CONCENTRATION),
        ("time", time, _TIME),
    ):
        if not value > 0 * unit:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def berg_purcell_floor(diffusion, radius, concentration, time):
    """The least relative error squared, (delta c / c)^2 = 1 / (pi D a c tau), of a concentration
    read by a sensor of size a in time tau, where the molecules diffuse with constant D."""
    _sensing(diffusion, radius, concentration, time)
    return 1 / (pi * diffusion * radius * concentration * time)


def _a_sensor_reading(error_squared, diffusion, radius, concentration, time):
    """The error squared is a number without units, not below zero, and the diffusion constant,
    the radius, the concentration, and the time are above zero."""
    return (
        _nonnegative_plain(error_squared)
        and diffusion > 0 * _DIFFUSION
        and radius > 0 * _LENGTH
        and concentration > 0 * _CONCENTRATION
        and time > 0 * _TIME
    )


@law(when=_a_sensor_reading, source=_BIALEK)
def berg_purcell_limit(error_squared, diffusion, radius, concentration, time):
    """No sensor of size a reads a concentration c in time tau to a relative error squared below
    1 / (pi D a c tau): the molecules arrive at random, and only so many fresh ones can come.

    Berg and Purcell's counting gives 1 / (D a c tau) with no pi. Bialek and Setayeshgar derive
    the bound with pi for a receptor that binds and lets go. It is about noise from arriving
    molecules alone. More receptors spread over a cell
    help less than in proportion, as they share the molecules that come near.
    """
    return error_squared >= berg_purcell_floor(diffusion, radius, concentration, time)


@theorem
def counting_molecules_is_a_cramer_rao_bound_pi_above_the_floor():
    """Berg and Purcell's count, as Cramer and Rao would count it: pi times the floor.

    A cell 1 um across, in molecules at 10^20 per m^3 that diffuse at 3 um^2/s, holds 100 of them
    on average, a Poisson number. Each look tells 100 about the relative concentration, as the
    information of a Poisson mean N about N times a factor is N. Fresh molecules come every
    a^2 / D = 1/3 s, so 10 s gives 30 looks, and Cramer and Rao give a relative error squared of
    1 / 3000: just 1 / (D a c tau), which is pi times the floor and so obeys it.
    """
    diffusion, radius = quantity("3e-12 m^2 s^-1"), quantity("1e-6 m")
    concentration, time = quantity("1e20 m^-3"), quantity("10 s")
    held = concentration * radius**3  # 100 molecules
    looks = time * diffusion / radius**2  # 30 fresh looks
    counted = 1 / (looks * held)
    return (
        held == 100
        and looks == 30
        and cramer_rao(counted, 30, 100)
        and not cramer_rao(counted / 2, 30, 100)
        and counted == 1 / (diffusion * radius * concentration * time)
        and agrees(counted, pi * berg_purcell_floor(diffusion, radius, concentration, time))
        and berg_purcell_limit(counted, diffusion, radius, concentration, time)
    )


@theorem
def a_gene_switch_in_e_coli_reads_its_regulator_to_a_tenth_in_thirty_seconds():
    """Bialek and Setayeshgar: 100 copies of a protein in a micron cubed, D = 3 um^2/s, and a site
    of 3 nm, so pi D a c is about 3 per second. In 30 seconds the error is a little above a
    tenth (their eq. 46 has the factor 0.1 at these numbers), and four times as long halves it.
    """
    diffusion, site = quantity("3e-12 m^2 s^-1"), quantity("3e-9 m")
    concentration = quantity("1e20 m^-3")
    floor = berg_purcell_floor(diffusion, site, concentration, quantity("30 s"))
    longer = berg_purcell_floor(diffusion, site, concentration, quantity("120 s"))
    return (
        exact("0.01") < floor < exact("0.0121")
        and agrees(longer, floor / 4)
        and not berg_purcell_limit(floor / 2, diffusion, site, concentration, quantity("30 s"))
        and not berg_purcell_limit.applies(floor, diffusion, site, concentration, quantity("0 s"))
    )
