---
description: Finite Boolean graphs, reachability, invariants, and terminal components.
---

# Finite state graphs

Use `finite_states` when every possible state and step can be listed. The checker can then
decide whether a target is reachable without following the system indefinitely.

```python totum
off, on = (False,), (True,)
switch = finite_states([off, on], [(off, on), (on, on)], asynchronous=True)


@theorem
def on_is_an_attractor():
    return switch.reaches([off], on) and switch.has_attractors([[on]])
```

Each state has from one to 64 Boolean coordinates. A graph has from one to 4,096 distinct
states with the same number of coordinates. The asynchronous option permits at most one
coordinate change per edge. The transition table defines the model.

- `graph.reaches(starts, target)` and `graph.never_reaches(starts, target)` check whether
  a path from the listed starts reaches a target. Each requires at least one starting state.
- `graph.invariant(predicate)` checks that the given Boolean table marks every state as true.
- `graph.attractors()` returns the terminal strongly connected components. In a strongly
  connected component each state can reach the others. In a terminal one every outgoing
  edge remains in that component.
- `graph.has_attractors(expected)` checks that the given groups are exactly the terminal
  components.

Passing claims inside a theorem can be written down with `--proofs`. The independent checker
follows the edges from the starts, checks that each component is connected in both directions,
and checks that the graph between components has no cycle. It then checks the claim against
those results. `check_state_certificate(data)` also reads a standalone graph record from
`graph.certificate(starts)`.
