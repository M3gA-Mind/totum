# Separating the physics from the method and the machine

Part of the [physics review](README.md). The owner wants Totum programs compiled "as fast
as possible" to whatever hardware is there. The systems on this page are the evidence for how
that has been done in physics, and at what cost.

## Summary

- The successful pattern has three layers: **what** to compute (an equation, a weak form, a
  stencil), **how** to compute it (discretisation, schedule, data layout), and **where**
  (CPU, GPU, cluster). Halide named the split between algorithm and schedule
  ([Ragan-Kelley et al. 2013](https://doi.org/10.1145/2491956.2462176)); the Met Office's
  PSyKAl architecture calls it a separation between "natural science" and "computational
  science" code ([Adams et al. 2019](https://doi.org/10.1016/j.jpdc.2019.02.007)).
- Every one of them wins by **restricting the domain**: weak forms for finite elements,
  stencils on structured grids, kernels over one vertical column, tensor expressions on a
  lattice. None compiles "physics" in general.
- In all of them, the top layer is still a **numerical** statement, not a law. The user writes
  a discretisable equation and the tool picks loops. No system on this page carries a range
  of validity or a bound on error; correctness is checked by convergence tests and comparison
  with other codes.
- The speed claims are large and mostly the authors' own: Halide "up to 5x faster than
  hand-tuned C"; Taichi 4.55 times faster with a tenth of the code; Simit 4 to 20 times on
  GPUs. They compare against hand-written code chosen by the authors.

## The systems

| System | Year | The physics layer | The method and machine layers | Status |
| --- | --- | --- | --- | --- |
| Halide | 2012 | pure functions over pixels | a separate schedule; autotuner | v22.1.0, 2026-10-31 |
| UFL with FEniCSx | 2014 | weak forms in Python | FFCx form compiler, PETSc | UFL 2026.2.1, 2026-11-25; DOLFINx v0.11.0, 2026-06-10 |
| Firedrake | 2016 | UFL | TSFC kernels, PyOP2 parallel loops | release 2026-12-08 |
| FreeFEM | 2012 paper | its own language for weak forms | built-in FEM | v4.17, 2026-07-13 |
| Dedalus | 2020 paper | equations as strings | spectral tau method, banded matrices | v3.0.5, 2026-01-21 |
| Devito | repo 2016 | SymPy equations on grids | generated C, OpenMP, OpenACC, MPI | v4.8.23, 2026-08-07 |
| OpenSBLI | 2017 | equations in Python | OPS source-to-source to CUDA, OpenCL, MPI | v1.0.1, 2018-07-05; pushed 2026-10-12 |
| OpenFOAM | 1998 paper | C++ operators: `fvm::ddt(T)` | finite volume, chosen per term | tag version-14 |
| Kranc | 2006 | tensor equations in Mathematica | Cactus thorns in C or Fortran | tag ET_2026_05_v0 |
| NRPy | 2018 | tensor equations in SymPy | generated C, any finite-difference order | v2.2026.10, 2026-10-12 |
| PSyclone with LFRic | 2019 | Fortran algorithm and kernel layers | generated PSy layer: MPI, OpenMP, OpenACC | v3.4.0, 2026-11-19 |
| GT4Py | 2023 | stencils in Python | GridTools C++, CUDA | v1.2.7, 2026-12-10 |
| DaCe | 2019 | Python or C code | stateful dataflow multigraphs, graph rewriting | v2.0.0-beta2, 2026-11-16 |
| Taichi | 2019 | kernels as if on dense arrays | sparse data structures declared apart | v1.7.4, 2025-07-31; last push 2026-10-05 |
| NVIDIA Warp | repo 2022 | Python kernels | JIT to CUDA and CPU | v1.20.0, 2026-11-30 |
| Simit | 2016 | hypergraph plus global tensors | CPU and GPU | last push 2019-05-17; inactive |
| Ebb | 2016 | relations over geometric domains | CPU and GPU runtimes | last push 2016-07-30; inactive |
| Liszt | 2011 | mesh topology functions | clusters, SMPs, GPUs | no maintained repository found |
| QDP++ and Chroma | 2005 | lattice-wide expressions | expression templates, optimised Dslash | pushed 2026-12 |
| Grid | 2015 | lattice fields as C++ types | SIMD layout chosen per architecture | pushed 2026-10-21 |

Dates from GitHub on 2026-12-10 unless a paper is named.

## Halide: algorithm and schedule

Halide separates "the algorithm definition from its execution strategy": the algorithm says
what each pixel is, the schedule says when and where it is computed and stored. "These
choices can not change the meaning or results of the algorithm, but they are essential to the
performance" ([Halide PLDI 2013](https://people.csail.mit.edu/jrk/halide-pldi13.pdf)). An
autotuner searches the schedule space; the authors report "up to 5x faster than hand-tuned
C, intrinsics, and CUDA implementations". The paper won the 2023 Most Influential PLDI Paper
award, whose citation calls the separation "the main innovation" and notes use at Adobe,
Google and Qualcomm ([SIGPLAN](https://www.sigplan.org/Awards/PLDI/)).

The guarantee that a schedule cannot change the result is the part to copy. It holds because
Halide's algorithms are pure functions over integer domains. Where floating-point
reassociation enters, results can differ in the last bits; Totum's exact numbers would make
the guarantee literal.

## The finite element family: UFL, FEniCS, Firedrake, FreeFEM

UFL is "a domain-specific language for representing weak formulations of partial differential
equations", embedded in Python, that produces abstract syntax trees for other libraries to
compile ([Alnæs et al. 2014](https://doi.org/10.1145/2566630)). From the DOLFINx Poisson demo:

```python
u = ufl.TrialFunction(V)
v = ufl.TestFunction(V)
x = ufl.SpatialCoordinate(msh)
f = 10 * ufl.exp(-((x[0] - 0.5) ** 2 + (x[1] - 0.5) ** 2) / 0.02)
g = ufl.sin(5 * x[0])
a = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
L = ufl.inner(f, v) * ufl.dx + ufl.inner(g, v) * ufl.ds
```

Source: [DOLFINx Poisson demo](https://docs.fenicsproject.org/dolfinx/main/python/demos/demo_poisson.html).

UFL represents differential operators, tensor algebra and index notation symbolically, so a
form exists as an expression tree before any numbers do. The same form runs in FEniCSx and
in Firedrake, which adds a further split:
"PyOP2, to create a separation within the implementation layer between the local
discretization of mathematical operators and their parallel execution over the mesh"
([Rathgeber et al. 2016](https://doi.org/10.1145/2998441)). Two independent implementations of
one language is the strongest evidence on this page that the separation is real.

Where it stops: the user still chooses the function space (`("Lagrange", 1)`), the mesh, and
the solver options, and must derive the weak form by hand. UFL has no units: the McKeever
survey quotes a respondent whose PETSc and Firedrake stack "interact very poorly with UoM
libraries" ([McKeever et al. 2021](https://doi.org/10.1002/spe.2926)). FreeFEM takes the same
idea as a standalone language, "an integrated product with its own high level programming
language" ([Hecht 2012](https://doi.org/10.1515/jnum-2012-0013)).

## Equations as text or symbols: Dedalus, Devito, OpenSBLI, OpenFOAM

Dedalus "translates plain-text strings describing partial differential equations into
efficient solvers" with a generalised tau method ([Burns et al. 2020](https://doi.org/10.1103/physrevresearch.2.023068)):

```python
problem = d3.IVP([u], namespace=locals())
problem.add_equation("dt(u) - a*dx(dx(u)) - b*dx(dx(dx(u))) = - u*dx(u)")
```

Source: [Dedalus KdV-Burgers example](https://github.com/DedalusProject/dedalus/blob/master/examples/ivp_1d_kdv_burgers/kdv_burgers.py).
Linear terms go on the left, to be treated implicitly; the user makes that choice by where they
write each term. The method leaks into the statement.

Devito builds on SymPy and generates stencil code for CPUs, GPUs and clusters:
`eqn = Eq(f.dt, 0.5 * f.laplace)` then `Operator(Eq(f.forward, solve(eqn, f.forward)))`
([Devito README](https://github.com/devitocodes/devito)). OpenSBLI does the same for
compressible flow through the OPS library
([Jacobs et al. 2017](https://doi.org/10.1016/j.jocs.2016.11.001)).

OpenFOAM, from 1998, made C++ read like the equation, "as close as possible to conventional
mathematical notation for tensors and partial differential equations"
([Weller et al. 1998](https://pubs.aip.org/aip/cip/article/12/6/620/510187/A-tensorial-approach-to-computational-continuum)).
Its design is revealing: implicit and explicit discretisation are different namespaces,
`fvm` and `fvc`, so `solve(fvm::ddt(phi) == kappa*fvm::laplacian(phi))` and the same line with
`fvc::laplacian` are different methods for one equation
([Programmer's Guide](https://blogs.cuit.columbia.edu/zp2130/files/2018/05/ProgrammersGuide.pdf)).
The method is in the equation, by design. Every field also carries a `dimensionSet`, checked at
run time (see [units](units-and-dimensions.md)).

## Tensor equations to code: Kranc, NRPy, the Einstein Toolkit

Numerical relativity has the longest record of generating code from tensor equations. Kranc,
a Mathematica package, converts "(tensorial) systems of partial differential evolution
equations to parallelized C or Fortran code" as modules ("thorns") of the Cactus framework
([Husa et al. 2006](https://doi.org/10.1016/j.cpc.2006.02.002)); the Einstein Toolkit is
built on Cactus and Carpet ([Löffler et al. 2012](https://doi.org/10.1088/0264-9381/29/11/115001)).
NRPy+ moved the same idea to SymPy so that no licence is needed, writing "equations ... in
natural tensorial form" and generating C "at arbitrary finite difference order"
([Ruchlin et al. 2018](https://doi.org/10.1103/PhysRevD.97.064036)). Its authors validate
against two other codes and show near-exponential convergence of constraint violations as the
finite-difference order rises: a convergence test, not a proof, which is how this field
establishes correctness.

## Weather and climate: PSyKAl, PSyclone, GT4Py

PSyKAl splits a model into an Algorithm layer, Kernels that act on one column of cells, and a
generated Parallel System layer. Kernels carry metadata saying whether each field is read,
written, or incremented, which lets PSyclone derive the parallel code. The authors report that
LFRic ran in serial for months, then "in parallel (both MPI and OpenMP) on 220,000 cores ...
within two weeks of the full PSyclone functionality becoming available"
([Adams et al. 2019](https://doi.org/10.1016/j.jpdc.2019.02.007)). They also say their
performance results were "preliminary". GT4Py does the same in Python for Cartesian stencils,
with backends for C++ and CUDA ([GT4Py 2023](https://arxiv.org/abs/2311.08322)).

The lesson for Totum is the metadata: the compiler can only parallelise what the kernel
declares about its data access. A Totum law that declared what it reads and whether it is
pure would be the equivalent.

## Simulation languages from graphics: Taichi, Warp, Simit, Ebb, Liszt, DaCe

Taichi lets users "write computation code ... as if they are operating on a dense
multi-dimensional array", with sparse data structures declared separately; the authors report
"4.55× higher performance on average" with a tenth of the code of hand-optimised references
([Hu et al. 2019](https://doi.org/10.1145/3355089.3356506)). Its last release was July 2025.
Warp compiles Python kernels with `wp.kernel` and `wp.launch` to CUDA or CPU
([Warp README](https://github.com/NVIDIA/warp)), and is the most active of the group.

Simit let a program see a physical system both as a hypergraph and as global matrices, with
an assembly construct between them; it reports GPU speed-ups of 4 to 20 times over its own CPU
code ([Kjolstad et al. 2016](https://doi.org/10.1145/2866569)). Liszt compiled mesh-based PDE
solvers for clusters, SMPs and GPUs ([DeVito and Hanrahan](https://cs.stanford.edu/~zdevito/zdevito-scidac-liszt.pdf)),
and Ebb generalised it into three layers: simulation code, geometric domain libraries, and
runtimes ([Bernstein et al. 2016](https://doi.org/10.1145/2892632)). All three were research
prototypes whose repositories stopped within a few years. DaCe offers a data-centric
intermediate representation for "separating program definition from its optimization"
([Ben-Nun et al. 2019](https://doi.org/10.1145/3295500.3356173)).

## Lattice QCD: QDP++, Chroma, Grid

QDP++ models a quark field as a tower of templates,
`OLattice< PSpinVector< PColorVector< RComplex<REAL>, Nc >, Ns > >`, so that code written as
`z = a*x + y` runs over sites, spins and colours with no temporaries
([Edwards and Joo 2005](https://arxiv.org/abs/hep-lat/0409003)). The type carries the index
structure of the physics, and the order of the templates can be permuted for different
machines. Grid, in the same spirit, makes the SIMD vector a template parameter, so the same
matrix-vector code does 1, 4, 8, or 16 products at once; porting to a new SIMD architecture
takes "only about 300 lines of code" ([Boyle et al. 2015](https://arxiv.org/abs/1512.03487)).

## What Totum should take from this

1. **Keep the law apart from the method, and make the method a separate, optional layer.**
   Every successful system above separates them, and the ones that let the method leak into
   the statement (Dedalus's left-hand side, OpenFOAM's `fvm`/`fvc`) did so deliberately for
   control. Totum's laws are tests of concrete cases; a future `simulate` with rates should
   take the integration method as an argument, not bake it in.
2. **Restrict the domain before compiling it.** Speed came from narrow targets: stencils, weak
   forms, column kernels. If Totum compiles anything, start with one: reaction networks
   with rates are a natural candidate, and are covered by the reaction-networks topic.
3. **Copy Halide's guarantee, which exact arithmetic makes literal.** A schedule or backend
   must not change the answer. With exact numbers and bounded errors, Totum can test that
   claim directly: every backend must produce the same exact result, or a result whose bound
   contains the reference.
4. **Floats are compatible with bounds, but conflict with a rule.** Taylor models show that
   floating-point coefficients with directed rounding still give rigorous enclosures (see
   [validity and error](validity-and-error.md)). A fast backend for Totum's `Quantity`
   could do the same. This conflicts with the repository rule that "a float may only appear
   when printing" and would need an ADR.
5. **Declare data access, as PSyKAl kernels do.** A compiler can parallelise only what code
   promises. Laws that are pure functions of their case, which Totum's already are by
   convention, should say so in a way a tool can check.
6. **Do not build another stencil DSL.** Firedrake, Devito, GT4Py, and NRPy already exist,
   are maintained, and are in Python. If Totum needs PDEs, emitting UFL or SymPy for one of
   them is cheaper than competing with them, at the cost of a runtime dependency, which needs
   an ADR.

## Sources

- Ragan-Kelley, J. et al. Halide. PLDI 2013. https://doi.org/10.1145/2491956.2462176
- SIGPLAN Most Influential PLDI Paper Award, 2023. https://www.sigplan.org/Awards/PLDI/
- Alnæs, M. S. et al. Unified Form Language. ACM TOMS 40(2), 2014.
  https://doi.org/10.1145/2566630
- Rathgeber, F. et al. Firedrake. ACM TOMS 43(3), 2016. https://doi.org/10.1145/2998441
- DOLFINx Poisson demo. https://docs.fenicsproject.org/dolfinx/main/python/demos/demo_poisson.html
- Hecht, F. New development in FreeFem++. J. Numer. Math. 20 (2012).
  https://doi.org/10.1515/jnum-2012-0013
- Burns, K. J. et al. Dedalus. Phys. Rev. Research 2 (2020) 023068.
  https://doi.org/10.1103/physrevresearch.2.023068
- Devito repository. https://github.com/devitocodes/devito
- Jacobs, C. T., Jammy, S. P., Sandham, N. D. OpenSBLI. J. Comput. Sci. 18 (2017).
  https://doi.org/10.1016/j.jocs.2016.11.001
- Weller, H. G. et al. A tensorial approach to computational continuum mechanics using
  object-oriented techniques. Computers in Physics 12 (1998) 620.
- OpenFOAM Programmer's Guide 3.0.1.
  https://blogs.cuit.columbia.edu/zp2130/files/2018/05/ProgrammersGuide.pdf
- Husa, S., Hinder, I., Lechner, C. Kranc. CPC 174 (2006).
  https://doi.org/10.1016/j.cpc.2006.02.002
- Ruchlin, I., Etienne, Z. B., Baumgarte, T. W. SENR/NRPy+. PRD 97 (2018) 064036.
  https://doi.org/10.1103/PhysRevD.97.064036
- Löffler, F. et al. The Einstein Toolkit. CQG 29 (2012) 115001.
  https://doi.org/10.1088/0264-9381/29/11/115001
- Adams, S. V. et al. LFRic. JPDC 2019. https://doi.org/10.1016/j.jpdc.2019.02.007
- PSyclone, Introduction to PSyKAl.
  https://psyclone.readthedocs.io/en/latest/user%5Fguide/introduction%5Fto%5Fpsykal.html
- GT4Py: high performance stencils for weather and climate applications using Python.
  arXiv:2311.08322, 2023. https://arxiv.org/abs/2311.08322
- Ben-Nun, T. et al. Stateful dataflow multigraphs. SC19.
  https://doi.org/10.1145/3295500.3356173
- Hu, Y. et al. Taichi. ACM TOG 38(6), 2019. https://doi.org/10.1145/3355089.3356506
- NVIDIA Warp repository. https://github.com/NVIDIA/warp
- Kjolstad, F. et al. Simit. ACM TOG 35(2), 2016. https://doi.org/10.1145/2866569
- DeVito, Z. et al. Liszt. SC11. https://doi.org/10.1145/2063384.2063396
- Bernstein, G. et al. Ebb. ACM TOG 35(2), 2016. https://doi.org/10.1145/2892632
- Edwards, R. G., Joo, B. The Chroma software system for lattice QCD. Nucl. Phys. Proc.
  Suppl. 140 (2005) 832. https://doi.org/10.1016/j.nuclphysbps.2004.11.254
- Boyle, P. et al. Grid: a next generation data parallel C++ QCD library. 2015.
  https://arxiv.org/abs/1512.03487
- McKeever, S. et al. Unit of measurement libraries, their popularity and suitability, 2021.
  https://doi.org/10.1002/spe.2926
