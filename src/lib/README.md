# The library

These programs state the laws of nature in the totum language. Each one has
`@theorem` functions that prove its claims against known values, and most also have `@law`
functions that say what they claim. The map of what the library covers, with each program's
range and the deeper theory it should agree with, is [`docs/specs/world.md`](../../docs/specs/world.md).

## Layers

The programs are sorted into folders, in the order of the map, from the most basic up.

| Layer | What it covers |
| --- | --- |
| [`foundations`](foundations/README.md) | Constants, calculus, probability, matrices, variational search, simulation, and special relativity. |
| [`statistics`](statistics/README.md) | Exact observations, finite hypotheses, and event counts. |
| [`particles`](particles/README.md) | The Standard Model, what particles may turn into, and the three forces. |
| [`quantum`](quantum/README.md) | Amplitudes, matter waves, the Schroedinger and Dirac equations, spin, and identical particles. |
| [`information`](information/README.md) | Qubits, gates and circuits, entanglement, and what no plan made in advance can explain. |
| [`nuclei`](nuclei/README.md) | Isotopes, binding, the force between nucleons, decay, fission, and fusion. |
| [`atoms`](atoms/README.md) | Hydrogen, electron shells, periodic trends, and atoms with several electrons. |
| [`chemistry`](chemistry/README.md) | Bonds, molecules, equilibrium, acids, titration curves, kinetics, and electrochemistry. |
| [`biochemistry`](biochemistry/README.md) | Metabolites, pathways such as glycolysis, their energy in ATP, and measured enzyme turnover. |
| [`genetics`](genetics/README.md) | DNA and proteins as molecules and as letters, how strands melt, the genetic code, and what a change of one base does. |
| [`cells`](cells/README.md) | Mathematical claims about hypothetical tumour cell populations. |
| [`life`](life/README.md) | Exact models of epidemics, population growth, predator and prey, and inheritance. |
| [`bulk`](bulk/README.md) | Gases, fluids, solids, phases, thermodynamics, statistical mechanics, convection, magnets, and polymers. |
| [`fields`](fields/README.md) | Electric and magnetic fields, circuits, light, optics, and lasers. |
| [`motion`](motion/README.md) | Newton's laws, orbits, oscillations, friction, least action, and relativistic energy. |
| [`astronomy`](astronomy/README.md) | The solar system, tides, planets of other stars, stars and their insides, how they burn, their light, how far away they are, white dwarfs, neutron stars, and gas that falls onto black holes. |
| [`cosmos`](cosmos/README.md) | Curved spacetime, expansion, gravitational waves, and black holes. |
| [`earth`](earth/README.md) | Global mean planetary energy balance and idealized greenhouse layers. |

The folders are a way to find things, not a strict stack. A program may use programs from
any folder, and some folders use each other (for example `quantum` uses `hydrogen` from
`atoms`, and `atoms` uses `schrodinger` from `quantum`). What cannot happen is a cycle between
programs: `use` refuses one. Each layer's README lists the layers it uses.

## How `use` finds a program

`use("name")` looks for `name.totum.py`. It looks first in the folder of the program that
calls it, and then anywhere under `src/lib/`. So the name is the file name without
`.totum.py`, and you never write the folder: `use("gases")` finds `bulk/gases.totum.py`.

Because the folder is not part of the name, every file name in the library is unique.
A local program must not share a name with a library program. `use` refuses the call with an error
that says to rename the local program, so a file beside you can never silently replace a library
program. A library program that uses a sibling in its own folder is not a collision: both are the
same file.

`use` checks the program it finds, and fails with a list of its problems if there are any.

## How to check

```sh
uv run totum src/lib
```

Library programs print nothing and have no `@main`. They are used, not run.
