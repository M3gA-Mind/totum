"""Exact finite Boolean transition graphs."""

import copy
from itertools import pairwise
from textwrap import dedent

import pytest

from totum import ChemError, certificates, check_state_certificate, finite_states
from totum.checking.checker import check
from totum.prover.witness.book import Book


def test_attractors_of_a_three_gene_boolean_network() -> None:
    states = [
        (False, False, False),
        (True, False, False),
        (True, True, False),
        (False, True, False),
    ]
    transitions = [
        (states[0], states[1]),
        (states[1], states[2]),
        (states[2], states[3]),
        (states[3], states[0]),
    ]
    network = finite_states(states, transitions, asynchronous=True)
    assert network.attractors() == ((states[0], states[1], states[2], states[3]),)
    assert network.reaches([states[0]], states[3])
    assert network.invariant({state: True for state in states})
    assert check_state_certificate(network.certificate([states[0]]))


def test_checker_refuses_a_missing_transition() -> None:
    network = finite_states([(False,), (True,)], [((False,), (True,))])
    forged = copy.deepcopy(network.certificate([(False,)]))
    forged["transitions"] = []
    assert not check_state_certificate(forged)


def test_rejects_asynchronous_transition_that_flips_two_genes() -> None:
    with pytest.raises(ChemError, match="at most one"):
        finite_states(
            [(False, False), (True, True)], [((False, False), (True, True))], asynchronous=True
        )


def test_written_graph_checks_reachability_nonreachability_invariance_and_attractors() -> None:
    result = check(
        dedent(
            """
            start, end, off = (False, False), (True, False), (True, True)
            graph = finite_states([start, end, off], [(start, end)], asynchronous=True)

            @theorem
            def from_the_start():
                return graph.reaches([start], end) and graph.never_reaches([start], off)

            @theorem
            def what_lasts():
                allowed = {start: True, end: True, off: True}
                return graph.invariant(allowed) and graph.has_attractors([[end], [off]])
            """
        )
    )
    assert result.ok, result.problems
    book = Book()
    assert all(book.add(theorem) for theorem in result.theorems)
    data = book.data()
    proof = certificates.check(data)
    assert not proof.problems
    assert proof.theorems[0][1][0][-1] == "10 can be reached from {00}"
    assert proof.theorems[1][1][1][-1] == "the attractors are {10}, {11}"
    data["statements"][0]["finite_claim"][1] = [True, True]
    assert "contradicts the reachable states" in certificates.check(data).problems[0]


def test_accepts_a_chain_longer_than_the_python_recursion_limit() -> None:
    states = [tuple(bit == "1" for bit in f"{index:011b}") for index in range(1100)]
    graph = finite_states(states, pairwise(states))
    assert graph.attractors() == ((states[-1],),)
    assert check_state_certificate(graph.certificate([states[0]]))
