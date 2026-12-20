# totum.algebra

Exact linear algebra and small finite systems, for the library and the prover. Entries are whole
numbers, `Fraction`, or formulas, never floats. Each module that gives a witness has a part in
`certificates.py` that checks it without importing this package.

## Modules

| Module | Purpose |
| --- | --- |
| `vectors.py` | `Vector` and `Matrix` as the scalar formulas they stand for: `dot`, `cross`, `det`, `transpose`. |
| `elimination.py` | Exact row reduction on those: `inverse`, `rank`, `null_space`, `left_kernel`, `rank_certificate`, `char_poly`. |
| `geometry.py` | Euclidean `point`, `distance_squared`, `cosine`, and checked lattice rotations. |
| `linear_programs.py` | Checks an optimum (point and dual weights) or infeasibility (a Farkas ray) of a rational linear program. |
| `box_roots.py` | `root_in`: one root of a polynomial system in a rational box, by a Krawczyk witness. Also reads polynomials for other modules. |
| `shells.py` | Radial shell potentials: certified poles, elastic cross sections, and clearance around a pole. |
| `spectral.py` | Exact ground energies of Hermitian matrices, and density uniqueness on an open chain. |
| `markov.py` | Finite Markov chains, absorption and hitting times, expectations, and finite-state projection bounds. |
| `states.py` | `finite_states`: explicit Boolean transition graphs, reachability, invariance, and attractors. |

## Reading order

1. `vectors.py`, then `elimination.py` and `geometry.py`.
2. `linear_programs.py`: the witnesses that `chemistry.networks` and `certificates.py` use.
3. `box_roots.py`, then `shells.py`: certified roots.
4. `spectral.py`, `markov.py`, `states.py`: finite systems.

## How it relates to the rest

- `certificates.py` re-checks: `rank_certificate` (`check_rank_certificate`), `root_in`
  (`check_krawczyk_certificate`), `crystallographic_restriction`, `finite_spectrum`,
  `finite_states`, `linear_program`, and Markov results (`check_markov_certificate`).
- A formula entry is an `Unknown` of `totum.prover`. A claim about a vector or a matrix becomes
  ordinary scalar claims, with the operands recorded when `certificates.py` needs them.
- `totum.motions` uses vectors, roots, and elimination for matrix exponentials, stability, Hopf
  bifurcations, and return maps. `totum.chemistry.networks` uses `linear_programs.py`.
- Specs: [`vectors.md`](../../../docs/specs/vectors.md), [`linear-programs.md`](../../../docs/specs/linear-programs.md),
  [`geometry.md`](../../../docs/specs/geometry.md), [`markov.md`](../../../docs/specs/markov.md),
  [`finite-states.md`](../../../docs/specs/finite-states.md).
