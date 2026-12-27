from fractions import Fraction

import pytest

from totum import ChemError, certificates, exact, measured, quantity, source, use
from totum.checking.library import LIBRARY, check_once
from totum.prover.witness.book import Book

REFERENCE = source("test-information-reading", "Zero-error measurement")


def test_holevo_bound_accounts_for_the_actual_measurement() -> None:
    limits, matrices = use("limits"), use("matrices")
    half = exact("1/2")
    ensemble = [(half, matrices.diagonal(1, 0)), (half, matrices.diagonal(0, 1))]
    sharp = [matrices.diagonal(1, 0), matrices.diagonal(0, 1)]
    assert limits.holevo_gap(ensemble, sharp) == 0
    assert limits.holevo_gap(ensemble, [matrices.identity(2)]) > 0
    with pytest.raises(ChemError, match="complete qubit measurement"):
        limits.holevo_bound(ensemble, sharp[:1])


def test_holevo_information_is_a_rate_from_zero_to_one_bit() -> None:
    limits, matrices = use("limits"), use("matrices")
    half, quarter = exact("1/2"), exact("1/4")
    up, down = matrices.diagonal(1, 0), matrices.diagonal(0, 1)
    assert limits.holevo_information([(half, up), (half, down)]) == 1
    assert limits.holevo_information([(quarter, up), (1 - quarter, up)]) == 0
    tilted = [(quarter, up), (1 - quarter, matrices.Matrix([[half, half], [half, half]]))]
    assert limits.holevo_schumacher_westmoreland(tilted)
    assert 0 < limits.holevo_information(tilted) < 1
    assert not limits.holevo_schumacher_westmoreland.applies([(half, up), (quarter, down)])
    with pytest.raises(ChemError, match="chances sum to one"):
        limits.holevo_information([(half, up)])


def test_exact_state_and_phase_ranges_refuse_measurements_even_with_zero_error() -> None:
    limits, matrices = use("limits"), use("matrices")
    half = measured("0.5(0)", REFERENCE)
    ways = [matrices.diagonal(1, 0), matrices.diagonal(0, 1)]
    assert not limits.holevo_bound.applies([(half, ways[0]), (half, ways[1])], ways)
    assert not limits.strong_subadditivity.applies(matrices.diagonal(half, half, *([0] * 6)))
    assert not limits.standard_quantum_limit.applies([half])


def test_an_ensemble_of_identical_mixed_states_has_no_holevo_gap() -> None:
    limits, matrices = use("limits"), use("matrices")
    half, quarter = exact("1/2"), exact("1/4")
    state = matrices.Matrix([[half, quarter], [quarter, half]])
    ways = [matrices.diagonal(1, 0), matrices.diagonal(0, 1)]
    assert limits.holevo_gap([(half, state), (half, state)], ways) == 0
    assert limits.holevo_bound([(half, state), (half, state)], ways)


@pytest.mark.parametrize("algebraic_prior", [False, True])
def test_unequally_likely_orthogonal_letters_saturate_holevo_in_a_rotated_basis(
    algebraic_prior: bool,
) -> None:
    limits, matrices = use("limits"), use("matrices")
    half = exact("1/2")
    prior = matrices.root(half) if algebraic_prior else exact("1/4")
    up = matrices.Matrix([[half, half], [half, half]])
    down = matrices.identity(2) - up
    ensemble = [(prior, up), (1 - prior, down)]
    assert limits.holevo_gap(ensemble, [up, down]) == 0
    assert limits.holevo_bound(ensemble, [up, down])


def test_noncommuting_letters_have_a_strict_holevo_gap() -> None:
    limits, matrices = use("limits"), use("matrices")
    half = exact("1/2")
    sharp = [matrices.diagonal(1, 0), matrices.diagonal(0, 1)]
    ensemble = [(half, sharp[0]), (half, matrices.Matrix([[half, half], [half, half]]))]
    assert limits.holevo_bound(ensemble, sharp)
    # The average state has eigenvalues (2 ± sqrt(2)) / 4 and the output weights are 3/4, 1/4.
    assert exact("0.289") < limits.holevo_gap(ensemble, sharp) < exact("0.290")


def test_strong_subadditivity_computes_the_partitions_of_a_mixed_state() -> None:
    limits, matrices, mixed = use("limits"), use("matrices"), use("mixed_states")
    half = exact("1/2")
    ghz = mixed.pure(matrices.column(matrices.root(half), *([0] * 6), matrices.root(half)))
    state = (ghz + matrices.identity(8) / 8) / 2
    assert limits.strong_subadditivity(state)
    assert limits.conditional_information(state) > 0
    with pytest.raises(ChemError, match="density matrix of three qubits"):
        limits.strong_subadditivity(matrices.identity(8))


def test_independent_outer_qubit_gives_exactly_zero_conditional_information() -> None:
    limits, matrices, mixed = use("limits"), use("matrices"), use("mixed_states")
    half, quarter = exact("1/2"), exact("1/4")
    outer = matrices.Matrix([[half, quarter], [quarter, half]])
    pair = mixed.pure(matrices.column(matrices.root(half), 0, 0, matrices.root(half)))
    for state in (matrices.together(outer, pair), matrices.together(pair, outer)):
        assert limits.conditional_information(state) == 0
        assert limits.strong_subadditivity(state)


def test_outer_qubits_independent_given_the_middle_have_exactly_zero_information() -> None:
    limits, matrices = use("limits"), use("matrices")
    # Both outer qubits depend on B but A and C are independent within each B block.
    chances = [
        Fraction(1, 2)
        * (Fraction(1, 3) if a == b else Fraction(2, 3))
        * (Fraction(2, 5) if c == b else Fraction(3, 5))
        for a in range(2)
        for b in range(2)
        for c in range(2)
    ]
    state = matrices.diagonal(*chances)
    hadamard = (matrices.pauli_x + matrices.pauli_z) * matrices.root(Fraction(1, 2))
    rotate_outer = matrices.together(matrices.together(hadamard, matrices.identity(2)), hadamard)
    for rho in (state, rotate_outer @ state @ rotate_outer.dagger):
        assert limits.strong_subadditivity.applies(rho)
        assert limits.conditional_information(rho) == 0
        assert limits.strong_subadditivity(rho)


def test_classical_middle_does_not_remove_correlations_between_outer_qubits() -> None:
    limits, matrices = use("limits"), use("matrices")
    half = Fraction(1, 2)
    state = matrices.diagonal(half, 0, 0, 0, 0, half, 0, 0)
    assert limits.conditional_information(state) == 1
    assert limits.strong_subadditivity(state)


def test_quantum_phase_information_counts_independent_and_entangled_probes() -> None:
    limits = use("limits")
    half = exact("1/2")
    assert limits.product_phase_information([half] * 5) == 5
    assert limits.pure_phase_information(5, {0: half, 5: half}) == 25
    assert limits.standard_quantum_limit([0, half, 1])
    assert limits.heisenberg_limit(5, {0: half, 5: half})
    with pytest.raises(ChemError, match="weights from zero to that count"):
        limits.heisenberg_limit(5, {6: 1})


def test_phase_certificates_replay_the_named_premise_and_indexed_bound() -> None:
    result = check_once(LIBRARY / "information" / "limits.totum.py")
    assert result.ok, result.problems
    [derived] = [law for law in result.laws if law.standing == "derived"]
    book = Book()
    book.add_law(derived)
    by_name = {theorem.name: theorem for theorem in result.theorems}
    assert book.add(by_name["independent_phase_information_adds_to_at_most_the_probe_count"])
    assert book.add(by_name["weighted_centered_second_moment_is_at_most_a_quarter"])
    replayed = certificates.check(book.data())
    assert not replayed.problems
    assert replayed.laws == [
        ("_pure_unitary_fisher_information", "core"),
        ("_normalized_phase_information_bound", "derived"),
    ]


def test_lieb_robinson_bound_uses_site_distance_and_absolute_time() -> None:
    limits = use("limits")
    assert 16 < limits.lieb_robinson_velocity(1) < 17
    assert limits.lieb_robinson_bound(Fraction(1, 2), 1, 1, 5, 1, Fraction(1, 4))
    assert limits.lieb_robinson_bound(Fraction(1, 2), 1, 1, 5, 1, Fraction(-1, 4))
    assert not limits.lieb_robinson_bound(1, 1, 1, 5, 1, Fraction(1, 4))
    assert not limits.lieb_robinson_bound(1, 1, 1, 5, 1, 0)
    with pytest.raises(ChemError, match="positive integer distance"):
        limits.lieb_robinson_bound(0, 1, 1, 0, 1, 0)


def test_fisher_information_needs_a_normalized_outcome_model() -> None:
    limits = use("limits")
    half = exact("1/2")
    assert limits.fisher_information([half, half], [1, -1]) == 4
    with pytest.raises(ChemError, match="add up to one"):
        limits.fisher_information([half, half], [1, 0])
    with pytest.raises(ChemError, match="add up to one"):
        limits.fisher_information([half, exact("1/4")], [1, -1])
    with pytest.raises(ChemError, match="add up to one"):
        limits.fisher_information([1, 0], [0, 0])


def test_berg_purcell_refuses_a_reading_below_the_floor() -> None:
    limits = use("limits")
    reading = (quantity("3e-12 m^2 s^-1"), quantity("1e-6 m"), quantity("1e20 m^-3"))
    floor = limits.berg_purcell_floor(*reading, quantity("10 s"))
    # The floor carries the bound of pi, so a reading exactly at it cannot be told either way.
    assert limits.berg_purcell_limit(2 * floor, *reading, quantity("10 s"))
    assert not limits.berg_purcell_limit(floor / 2, *reading, quantity("10 s"))
    assert not limits.berg_purcell_limit.applies(floor, *reading, quantity("-1 s"))
    with pytest.raises(ChemError, match="radius must be above zero"):
        limits.berg_purcell_floor(reading[0], quantity("0 m"), reading[2], quantity("1 s"))
