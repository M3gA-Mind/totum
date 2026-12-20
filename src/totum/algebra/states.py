"""Finite transition systems with exact graph certificates.

States are tuples of booleans, and transitions are listed explicitly. This keeps the model finite
and makes the graph itself the definition of the system.
"""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from totum.certificates import check_state_certificate as check_state_certificate
from totum.errors import ChemError
from totum.checking.evidence import keep_shown
from totum.prover import Shown

MAX_STATES = 4096
"""The largest graph that the independent checker accepts."""


State = tuple[bool, ...]


@dataclass(frozen=True)
class FiniteStates:
    """A finite directed graph of Boolean states."""

    states: tuple[State, ...]
    transitions: tuple[tuple[State, State], ...]
    asynchronous: bool

    def certificate(self, starts: Iterable[State] = ()) -> dict[str, Any]:
        """Write the complete graph, its SCCs, and reachable states for independent checking."""
        starts = tuple(starts)
        reachable = _reachable(self.states, self.transitions, starts)
        components = _components(self.states, self.transitions)
        return {
            "states": [list(state) for state in self.states],
            "transitions": [[list(a), list(b)] for a, b in self.transitions],
            "starts": [list(state) for state in starts],
            "reachable": [list(state) for state in reachable],
            "components": [[list(state) for state in component] for component in components],
            "asynchronous": self.asynchronous,
        }

    def reaches(self, starts: Iterable[State], target: State) -> bool:
        """Whether a target can be reached from at least one listed start."""
        from_states = tuple(starts)
        self._check_query(from_states, target)
        holds = _state(target) in _reachable(self.states, self.transitions, from_states)
        return self._proved(holds, from_states, ["reachable", list(target)])

    def never_reaches(self, starts: Iterable[State], target: State) -> bool:
        """Whether no path from the listed starts reaches the target."""
        from_states = tuple(starts)
        self._check_query(from_states, target)
        holds = _state(target) not in _reachable(self.states, self.transitions, from_states)
        return self._proved(holds, from_states, ["unreachable", list(target)])

    def invariant(self, predicate: Mapping[State, bool]) -> bool:
        """Whether every state satisfies a Boolean predicate table."""
        allowed = [list(state) for state in self.states if predicate.get(state) is True]
        return self._proved(len(allowed) == len(self.states), self.states, ["invariant", allowed])

    def attractors(self) -> tuple[tuple[State, ...], ...]:
        """Return the terminal strongly connected components."""
        return tuple(
            component
            for component in _components(self.states, self.transitions)
            if not _outgoing_to_outside(component, self.transitions)
        )

    def has_attractors(self, expected: Iterable[Iterable[State]]) -> bool:
        """Whether the listed sets are exactly the terminal strongly connected components."""
        parts = tuple(frozenset(part) for part in expected)
        holds = set(parts) == {frozenset(part) for part in self.attractors()}
        return self._proved(
            holds and len(set(parts)) == len(parts),
            (),
            ["attractors", [[list(state) for state in sorted(part)] for part in parts]],
        )

    def _check_query(self, starts: tuple[State, ...], target: State) -> None:
        if not starts or len(set(starts)) != len(starts):
            raise ChemError("a reachability claim needs distinct starting states")
        if _state(target) not in self.states:
            raise ChemError("the target must be in the state table")

    def _proved(self, holds: bool, starts: tuple[State, ...], claim: list[Any]) -> bool:
        if holds:
            keep_shown(Shown("finite_states", (), finite_claim=(self.certificate(starts), claim)))
        return holds


def finite_states(
    states: Sequence[Sequence[bool]],
    transitions: Iterable[tuple[Sequence[bool], Sequence[bool]]],
    *,
    asynchronous: bool = False,
) -> FiniteStates:
    """Declare an explicit finite Boolean transition system and reject malformed graphs."""
    if type(asynchronous) is not bool:
        raise ChemError("asynchronous is True or False")
    normalized = tuple(_state(state) for state in states)
    if not normalized or len(normalized) > MAX_STATES or len(set(normalized)) != len(normalized):
        raise ChemError(f"a state table has 1 to {MAX_STATES} distinct states")
    width = len(normalized[0])
    if any(len(state) != width for state in normalized):
        raise ChemError("every state has the same number of Boolean values")
    known = set(normalized)
    edges = []
    for source, target in transitions:
        a, b = _state(source), _state(target)
        if a not in known or b not in known:
            raise ChemError("each transition starts and ends in the state table")
        if asynchronous and sum(left != right for left, right in zip(a, b, strict=True)) > 1:
            raise ChemError("an asynchronous transition changes at most one Boolean value")
        edges.append((a, b))
    if len(set(edges)) != len(edges):
        raise ChemError("a transition is listed only once")
    return FiniteStates(normalized, tuple(edges), asynchronous)


def _state(value: Sequence[bool]) -> State:
    if (
        not isinstance(value, list | tuple)
        or not 1 <= len(value) <= 64
        or any(type(bit) is not bool for bit in value)
    ):
        raise ChemError("a state has from one to 64 Boolean values")
    return tuple(value)


def _reachable(
    states: Sequence[State], edges: Sequence[tuple[State, State]], starts: Iterable[State]
) -> tuple[State, ...]:
    waiting = list(starts)
    seen = set(waiting)
    if not seen <= set(states):
        raise ChemError("each start is in the state table")
    adjacent: dict[State, set[State]] = {state: set() for state in states}
    for source, target in edges:
        adjacent[source].add(target)
    while waiting:
        next_ = adjacent[waiting.pop()] - seen
        seen.update(next_)
        waiting.extend(next_)
    return tuple(state for state in states if state in seen)


def _components(
    states: Sequence[State], edges: Sequence[tuple[State, State]]
) -> tuple[tuple[State, ...], ...]:
    forward: dict[State, list[State]] = {state: [] for state in states}
    reverse: dict[State, list[State]] = {state: [] for state in states}
    for a, b in edges:
        forward[a].append(b)
        reverse[b].append(a)

    # The vertices in reverse finishing order give one SCC at a time on the reversed graph.
    seen: set[State] = set()
    finished: list[State] = []
    for root in states:
        waiting = [(root, False)]
        while waiting:
            vertex, finishing = waiting.pop()
            if finishing:
                finished.append(vertex)
            elif vertex not in seen:
                seen.add(vertex)
                waiting.append((vertex, True))
                waiting.extend((next_, False) for next_ in forward[vertex])

    seen.clear()
    components = []
    for root in reversed(finished):
        if root in seen:
            continue
        part: set[State] = set()
        pending = [root]
        seen.add(root)
        while pending:
            vertex = pending.pop()
            part.add(vertex)
            for next_ in reverse[vertex]:
                if next_ not in seen:
                    pending.append(next_)
                    seen.add(next_)
        components.append(tuple(state for state in states if state in part))
    return tuple(components)


def _outgoing_to_outside(
    component: Sequence[State], edges: Sequence[tuple[State, State]]
) -> set[State]:
    """Every endpoint outside a component reached by an edge from inside it."""
    inside = set(component)
    return {target for source, target in edges if source in inside and target not in inside}
