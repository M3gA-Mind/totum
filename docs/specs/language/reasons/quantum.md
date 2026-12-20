---
description: Why each law of the quantum layer of the library has no narrower range.
---
# Laws with no narrower range: quantum

These laws declare with `@law(always=...)` why their claim holds throughout the model they describe. The reason is explanatory, not a proof. See [Laws with no narrower range](../laws.md#laws-with-no-narrower-range).

- `place_and_momentum_do_not_commute` (`ladder_states`): The product rule gives it for every wave with a slope, at every point.
- `slopes_push` (`ladder_states`): The product rule gives it for every potential and wave with a slope, at every point.
- `can_happen` (`open_systems`): Choi's theorem: a change is possible exactly if the state it makes of half a pair is a state, for every change.
- `elastic_pole_real` (`scattering`): The two equations are the parts of one equation that defines a pure elastic pole, so they hold at every detuning on it.
- `elastic_pole_imaginary` (`scattering`): The two equations are the parts of one equation that defines a pure elastic pole, so they hold at every detuning on it.
- `stationary` (`schrodinger`): The equation holds for every state of definite energy, in every potential that does not change in time, at every point where the wave has second slopes.
- `ends_at_walls` (`schrodinger`): A particle is never found inside a hard wall, so every wave is zero at every wall.
- `time_dependent_equation` (`schrodinger`): The equation holds for every state and every Hamiltonian, including one that varies with time.
- `probability_flows` (`schrodinger`): The continuity equation holds for every solution of the Schrödinger equation with a real potential, at every point where the wave has slopes.
- `half_angle` (`spin`): Born's rule gives this chance for a spin of one half, at every angle from its axis.
- `local_limit` (`spin`): Bell's bound holds for every local hidden-variable model of the four correlations. Quantum totals may break it, and the law is then false.
- `quantum_limit` (`spin`): Tsirelson's bound holds for every quantum state and every choice of the four measurements.
