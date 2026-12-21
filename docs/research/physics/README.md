# Physics as a language

Languages and notations for physics other than quantum computing: equation-based modelling,
PDE languages, simulation compilers, symbolic and particle physics, lattice QCD, units of
measure, and functional mechanics. Three longer pages go with this one:

- [`validity-and-error.md`](validity-and-error.md): who stated where a law holds before
  Totum's `@law(when=...)`, and how that went.
- [`units-and-dimensions.md`](units-and-dimensions.md): units in type systems and libraries.
- [`separating-physics-from-method.md`](separating-physics-from-method.md): how simulation
  languages keep the equation apart from the numerical method and the hardware.

## Conclusions

1. **Nobody has a universal physics language, and the ones that last are narrow.** Modelica
   covers lumped systems of differential-algebraic equations, UFL covers weak forms, FORM
   covers huge algebraic expressions, UFO covers Lagrangian particle models. Each became a
   standard by giving up the rest. Wolfram's `FormulaData` is the broadest catalogue of
   formulas, and it is a lookup table, not a language.
2. **Acausal equations are the right way to state physics.** Modelica's founders saw that
   "it is rare that a natural decomposition into subsystems" yields input-output blocks
   ([Elmqvist et al. 1998](https://modelica.org/papers/SCSC98Modelica.pdf)). Laws are
   relations, not assignments. Totum's laws, as predicates over a concrete case, are
   already relations.
3. **The statement must be separate from the method and the machine.** Halide's split of
   algorithm and schedule, Firedrake's split of weak form and parallel loop, and the Met
   Office's PSyKAl all deliver large speed-ups by restricting the domain first.
4. **Static checks that pay off are structural.** Modelica 3.0 checks that every component
   has as many equations as unknowns ([Olsson et al. 2008](https://modelica.org/events/conference2008/sessions/session1a3.pdf)).
   Modelica and bond graphs make conservation structural through flow variables and power
   bonds. Cadabra, xAct and QDP++ carry index structure. Kennedy's dimension types check
   units at compile time. Few systems check conservation as a theorem, and none we found
   checks causality or range of validity statically.
5. **Ranges of validity are not new; combining them with guaranteed error bounds is.**
   Compositional modelling stated operating conditions as syntax in 1991, Modelica has had
   warning and error levels of validity, and Geant4 stitches models by energy range. What we
   did not find is a range attached to each law, decided by numbers with guaranteed bounds,
   with each approximate law tied to a deeper one. Details and caveats are in
   [`validity-and-error.md`](validity-and-error.md).
6. **Ranges drift from code, and checks get switched off.** Modelica's gas library claimed
   200 K to 6000 K while one function went negative above about 1560 K; CoolProp and Cantera
   offer ways to turn range checks off or into warnings.
7. **Units are solved in theory and neglected in practice.** The theory dates from 1994; a
   survey of 38 unit libraries finds that most programmers never use one. The Mars Climate
   Orbiter was lost at an interface file, where in-program types would not have helped.
8. **Functional mechanics is the closest in spirit to Totum.** Sussman and Wisdom's
   scmutils writes Lagrangians as procedures and checks a proposed motion by computing its
   residual, much as Totum checks a case against a law.

## The systems at a glance

Maintenance evidence is from GitHub, checked on 2026-12-10: the latest release or tag, or the
last push when there are no releases. "Not checked" means we did not verify it.

| System | Year | Describes | Runs or compiles | Licence | Maintained | Link |
| --- | --- | --- | --- | --- | --- | --- |
| Simula | 1966 | discrete-event systems | ALGOL 60 extension, compiled | historical | no | [CACM](https://doi.org/10.1145/365813.365819) |
| Fortran | 1957 | numerical procedures | compiled | standard | yes; fpm pushed 2026-12-07 | [Backus 1957](https://doi.org/10.1145/1455567.1455599) |
| Bond graphs | 1959 to 1961 | energy exchange between ports | to DAEs; BondGraphTools in Python | Apache-2.0 (BGT) | BGT archived, last push 2022-03-30 | [Gawthrop and Bevan 2007](https://doi.org/10.1109/mcs.2007.338279) |
| Dymola language | 1978 | acausal equations, classes | symbolic manipulation, then C | commercial tool | tool sold by Dassault; release not checked | [Elmqvist 2014](https://2014.international.conference.modelica.org/proceedings/html/submissions/ECP1409617_Elmqvist.pdf) |
| gPROMS | 1994 | process models, discrete and continuous | equation-oriented solver | commercial | not checked | [Barton and Pantelides 1994](https://doi.org/10.1002/aic.690400608) |
| Modelica | 1997 | acausal multi-domain DAEs | index reduction, then C | spec CC-BY-SA-4.0; MSL BSD-3 | spec v3.7, 2026-05-19; MSL v4.1.0, 2025-05-23 | [spec](https://specification.modelica.org/) |
| Simscape | not checked | acausal physical networks | MATLAB toolchain | commercial | not checked | [docs](https://www.mathworks.com/help/simscape/lang/model-linear-resistor-in-simscape-language.html) |
| ModelingToolkit.jl | 2018 repo; 2021 paper | acausal DAEs, symbolic | Julia code generation | open source (GitHub reports no SPDX id) | v11.48.0 tag, pushed 2026-12-10 | [repo](https://github.com/SciML/ModelingToolkit.jl) |
| UFL, FEniCSx | 2014 | weak forms of PDEs | form compiler, PETSc | LGPL-3.0 | UFL 2026.2.1, 2026-11-25 | [paper](https://doi.org/10.1145/2566630) |
| Firedrake | 2016 | UFL forms | TSFC and PyOP2 | open source | release 2026-12-08 | [paper](https://doi.org/10.1145/2998441) |
| FreeFEM | 2012 paper | weak forms | own interpreter | open source | v4.17, 2026-07-13 | [repo](https://github.com/FreeFem/FreeFem-sources) |
| Dedalus | 2020 paper | PDEs as strings | spectral solvers | GPL-3.0 | v3.0.5, 2026-01-21 | [paper](https://doi.org/10.1103/physrevresearch.2.023068) |
| Devito | 2016 repo | finite-difference stencils | generated C, GPU | MIT | v4.8.23, 2026-08-07 | [repo](https://github.com/devitocodes/devito) |
| OpenSBLI | 2017 | compressible-flow equations | OPS backends | GPL-3.0 | v1.0.1, 2018-07-05; pushed 2026-10-12 | [paper](https://doi.org/10.1016/j.jocs.2016.11.001) |
| OpenFOAM | 1998 paper | finite-volume PDEs in C++ | C++ | GPL | tag version-14 | [paper](https://pubs.aip.org/aip/cip/article/12/6/620/510187/A-tensorial-approach-to-computational-continuum) |
| Kranc, Einstein Toolkit | 2006, 2012 | tensor PDEs for relativity | Cactus thorns | GPL-2.0 (Kranc) | tag ET_2026_05_v0 | [Kranc](https://doi.org/10.1016/j.cpc.2006.02.002) |
| NRPy | 2018 | tensor PDEs | generated C | open source | v2.2026.10, 2026-10-12 | [paper](https://doi.org/10.1103/PhysRevD.97.064036) |
| Halide | 2012 | image pipelines | algorithm plus schedule | open source | v22.1.0, 2026-10-31 | [PLDI 2013](https://doi.org/10.1145/2491956.2462176) |
| Taichi | 2019 | kernels on sparse fields | JIT to CPU and GPU | Apache-2.0 | v1.7.4, 2025-07-31 | [paper](https://doi.org/10.1145/3355089.3356506) |
| NVIDIA Warp | 2022 repo | Python simulation kernels | JIT to CUDA, CPU | Apache-2.0 | v1.20.0, 2026-11-30 | [repo](https://github.com/NVIDIA/warp) |
| Simit, Ebb, Liszt | 2016, 2016, 2011 | graphs and meshes | CPU and GPU | open source | inactive since 2019, 2016, and unknown | [Simit](https://doi.org/10.1145/2866569) |
| DaCe | 2019 | dataflow programs | graph rewriting | BSD-3-Clause | v2.0.0-beta2, 2026-11-16 | [paper](https://doi.org/10.1145/3295500.3356173) |
| PSyclone, LFRic | 2019 | weather kernels | generated parallel Fortran | BSD-3-Clause | v3.4.0, 2026-11-19 | [paper](https://doi.org/10.1016/j.jpdc.2019.02.007) |
| GT4Py | 2023 | weather stencils | C++, CUDA | BSD-3-Clause | v1.2.7, 2026-12-10 | [arXiv](https://arxiv.org/abs/2311.08322) |
| SCHOONSCHIP | about 1964 | algebra for field theory | CDC machine code | historical | no | [Strubbe 1974](https://doi.org/10.1145/1086837.1086845) |
| FORM | FORM 3: 2000 | huge symbolic expressions | own interpreter | GPL-3.0 | v5.0.2, 2026-09-18 | [FORM 5](https://arxiv.org/abs/2601.19982) |
| FeynRules and UFO | 2012, 2014; UFO 2.0 2023 | Lagrangians to Feynman rules | Mathematica to Python modules | open source | UFO 2.0 published 2023 | [UFO 2.0](https://doi.org/10.1140/epjc/s10052-023-11780-9) |
| FeynCalc | not checked | Feynman amplitudes | Mathematica | GPL-3.0 | Release-10_2_1, 2026-06-11 | [repo](https://github.com/FeynCalc/feyncalc) |
| MadGraph5_aMC@NLO | 2014 | collider processes from UFO | generated Fortran | open source | tag v3.8.1 | [paper](https://doi.org/10.1007/JHEP07(2014)079) |
| Cadabra2 | 2007; 2018 | tensor field theory | C++ core, Python | GPL-3.0 | pushed 2026-12-03 | [JOSS](https://doi.org/10.21105/joss.01118) |
| xAct | 2004 | abstract tensors | Mathematica | GPL | 1.3.0, 2025-12-29 | [xact.es](https://www.xact.es/) |
| Geant4 | not checked | particles through matter | C++ library | Geant4 licence | v11.5.0, 2026-12-04 | [repo](https://github.com/Geant4/geant4) |
| ROOT and Cling | not checked | analysis; C++ interpreter | Cling JIT | open source | v6-40-06 release, 2026-12-09 | [repo](https://github.com/root-project/root) |
| ADL and CutLang | 2018 | collider analysis cuts | interpreter on ROOT | open source | tag v2.16.0; pushed 2026-12-07 | [CPC 2018](https://doi.org/10.1016/j.cpc.2018.06.023) |
| QDP++, Chroma | 2005 | lattice QCD fields | C++ expression templates | open source | pushed 2026-12 | [paper](https://arxiv.org/abs/hep-lat/0409003) |
| Grid | 2015 | lattice QCD fields | C++11, SIMD | GPL-2.0 | pushed 2026-10-21 | [arXiv](https://arxiv.org/abs/1512.03487) |
| scmutils, Emmy | 2001 book; Emmy 2022 | Lagrangian mechanics | Scheme; Clojure | GPL-3.0 (Emmy) | Emmy v0.32.0, 2024-08-13; last push 2025-07-10 | [Emmy](https://github.com/mentat-collective/emmy) |
| COSY INFINITY | 2003 paper | beam physics, verified bounds | own language | not checked | not checked | [Makino and Berz](https://www.bmtdynamics.org/pub/papers/TMIJPAM03/TMIJPAM03.pdf) |
| Etalumis, pyprob | 2019 | inference over a simulator | PPX protocol to Sherpa | BSD-2-Clause (pyprob) | pyprob last push 2024-05-08 | [SC19](https://doi.org/10.1145/3295500.3356180) |
| Wolfram `FormulaData` | not checked | named formulas with units | Wolfram Language | commercial | yes | [docs](https://reference.wolfram.com/language/ref/FormulaData.html) |
| Units libraries | 1994 onwards | quantities and dimensions | various | various | see [units page](units-and-dimensions.md) | - |

The year of scmutils comes from the first edition of the book, which we did not verify; the
second edition is the one we read.

## The systems in depth

### Modelica, and the acausal tradition before it

Hilding Elmqvist designed Dymola in 1976 to 1978 after studying a 200-page drum-boiler report
in which equations were rearranged by hand into state-space form. His language allowed
"general equations, having a class concept for object oriented modeling (I was used to Simula
so that was natural)" ([Elmqvist 2014](https://2014.international.conference.modelica.org/proceedings/html/submissions/ECP1409617_Elmqvist.pdf)).
Pantelides's 1988 algorithm later solved the "index reduction" his compiler needed. In 1996
the designers of Dymola, Omola, NMF, Allan and others met to unify their languages, and
Modelica 1.0 followed in September 1997. Pantelides chose to continue with gPROMS instead
([same source](https://2014.international.conference.modelica.org/proceedings/html/submissions/ECP1409617_Elmqvist.pdf)).

The idea is that a component states equations, not assignments, and connections add
Kirchhoff-style equations: "flow" variables sum to zero at a node, "potential" variables are
equal. The standard library's resistor, abridged:

```modelica
model Resistor "Ideal linear electrical resistor"
  parameter SI.Resistance R(start=1) "Resistance at temperature T_ref";
  parameter SI.Temperature T_ref=300.15 "Reference temperature";
  parameter SI.LinearTemperatureCoefficient alpha=0 "Temperature coefficient";
  extends Modelica.Electrical.Analog.Interfaces.OnePort;
  extends Modelica.Electrical.Analog.Interfaces.ConditionalHeatPort(T=T_ref);
  SI.Resistance R_actual "Actual resistance = R*(1 + alpha*(T_heatPort - T_ref))";
equation
  assert((1 + alpha*(T_heatPort - T_ref)) >= Modelica.Constants.eps,
    "Temperature outside scope of model!");
  R_actual = R*(1 + alpha*(T_heatPort - T_ref));
  v = R_actual*i;
  LossPower = v*i;
end Resistor;
```

Source: [ModelicaStandardLibrary v4.1.0, Resistor.mo](https://github.com/modelica/ModelicaStandardLibrary/blob/v4.1.0/Modelica/Electrical/Analog/Basic/Resistor.mo)
(annotations and documentation removed).

**What it got right.** Equations in their natural form; reuse through inheritance; one
library across electrical, mechanical, thermal and fluid domains; a vendor-neutral
specification with several implementations, OpenModelica among them. Modelica 3.0 made every
model "locally balanced", with as many equations as unknowns at every level of the hierarchy,
so a library can be checked once and errors located precisely
([Olsson et al. 2008](https://modelica.org/events/conference2008/sessions/session1a3.pdf)).
Types such as `SI.Resistance` carry units, and `assert` with two levels states validity (see
[validity-and-error.md](validity-and-error.md)).

**Where it stopped.** Modelica describes lumped systems in time; fields in space need other
tools. Its semantics are large and defined in prose, and models behave differently across
tools. Validity is checked at run time, and the example above shows how a message can promise
more than its condition checks. Its numbers are floating point throughout.

**Simscape** writes the same kind of component with `nodes`, `branches` and `equations`
blocks and units in braces, `R = { 1, 'Ohm' }`, with `assert(R>0)` for parameter validation
([MathWorks](https://www.mathworks.com/help/simscape/lang/model-linear-resistor-in-simscape-language.html)).
**gPROMS** added discrete events to chemical process models
([Barton and Pantelides 1994](https://doi.org/10.1002/aic.690400608)). **Bond graphs**, from
Paynter at MIT around 1959 to 1961, connect energy ports by bonds that carry an effort and a
flow whose product is power, which makes "compliance with the first law of thermodynamics"
part of the notation ([Gawthrop and Bevan 2007](https://doi.org/10.1109/mcs.2007.338279)). Their
Python implementation, BondGraphTools, was applied to biochemistry to keep models consistent
"with conservation of mass, charge and energy"
([Cudmore et al. 2021](https://epje.epj.org/articles/epje/abs/2021/12/10189_2021_Article_152/10189_2021_Article_152.html)),
and its repository was archived in 2022.

### ModelingToolkit.jl

ModelingToolkit brings acausal modelling into Julia as a symbolic library. Its premise is
blunt: "users should not be trusted to write good code", so the system rewrites the model's
equations, performs index reduction and parallelisation, and generates code
([Ma et al. 2021](https://arxiv.org/abs/2103.05244)). Components are functions returning
systems, and `connect` adds the equations:

```julia
function Resistor(; name, R = 1.0)
    @named oneport = OnePort()
    @unpack v, i = oneport
    @parameters R = R # Sets the default resistance
    eqs = [v ~ i * R]
    extend(System(eqs, t, [], [R]; name), oneport)
end
```

Source: [MTK acausal components tutorial](https://docs.sciml.ai/ModelingToolkit/stable/tutorials/acausal_components/).

**What it got right.** Because it is a library inside a general language, a model is data that
other code can transform: the authors replace an 8,000-equation HVAC component with a learned
surrogate, reported as 590 times faster than Dymola "at 3% error" (author claim, one model).
Units are validated when a system is built, with messages naming the conflicting term.

**Where it stopped.** The surrogate's 3% holds over "the chosen input parameter space", and the
paper we read does not say the surrogate refuses inputs outside it. Unit checks require equal
units, not just equal dimensions, and parameter values reach the solver as plain numbers. The
API changes fast: the tutorial uses `mtkcompile`, a newer name than the paper's
`structural_simplify`.

### UFL and the PDE languages

UFL states weak forms of PDEs in Python, and the same form runs in FEniCSx and Firedrake. It
is the strongest evidence that a physics statement can be separated from its implementation,
because two independent compilers consume it. Dedalus, Devito, OpenSBLI, OpenFOAM, Kranc and
NRPy take the same route for spectral methods, stencils, finite volumes, and the Einstein
equations. All of them are treated in
[`separating-physics-from-method.md`](separating-physics-from-method.md). What none of them
does is state when the equation itself is valid, or bound the error of the solution; that
remains a matter of convergence tests run by the user.

### Units of measure

Covered in [`units-and-dimensions.md`](units-and-dimensions.md). In short: Kennedy's
dimension types (1994) are the theory; F#, GNAT Ada, Boost.Units, mp-units and uom check at
compile time; Pint, OpenFOAM, Frink and Totum check at run time. P3045, heading for C++29,
adds quantity kinds, so that hertz and becquerel, both `s^-1`, stay distinct. Totum's
`numbers/dimensions.py` defines both as `s^-1` today.

### Sussman and Wisdom: classical mechanics as programs

*Structure and Interpretation of Classical Mechanics* writes physics as procedures in Scheme,
using the scmutils library, to remove the ambiguity of traditional notation. A Lagrangian is
a procedure of a "local tuple" of time, coordinates and velocities, and Lagrange's equations
are a higher-order procedure:

```scheme
(define ((Lagrange-equations Lagrangian) q)
  (- (D (compose ((partial 2) Lagrangian) (Gamma q)))
     (compose ((partial 1) Lagrangian) (Gamma q))))
```

Source: [SICM, 2nd edition, section 1.5.2](https://mitp-content-server.mit.edu/books/content/sectbyfn/books_pres_0/9579/sicm_edition_2.zip/chapter001.html).

To check a proposed motion, apply this to it and read the residual. For a harmonic
oscillator and the guess `A cos(ωt + φ)`, the residual is `cos(ωt + φ) A (k − mω²)`, so the
guess is a solution exactly when `ω = √(k/m)` ([same source](https://mitp-content-server.mit.edu/books/content/sectbyfn/books_pres_0/9579/sicm_edition_2.zip/chapter001.html)).
Emmy reimplements scmutils in Clojure ([repo](https://github.com/mentat-collective/emmy)).

**What it got right.** Laws are functions, a claim about a motion is checked by computing,
and symbolic and numeric arguments flow through the same code. The book notes that its
`Lagrange-equations` is "valid for any generalized coordinate system": one procedure, any
coordinates. This is the closest prior work to Totum's "a law is a function that says
whether a concrete case obeys it" ([language spec](../../specs/language.md)).

**Where it stopped.** It is a teaching and research system: no units, no ranges of validity,
floating point for numerical work, and simplification that can be slow. Emmy's last release
was in August 2024.

### Particle physics: from SCHOONSCHIP to UFO

High-energy physics built the first domain-specific algebra systems, because Feynman diagram
calculations produce expressions too large for hand work. Veltman's SCHOONSCHIP, designed
about ten years before 1974, could "easily deal with expressions of the size of 10^4 to 10^5
terms" by being written almost entirely in machine code
([Strubbe 1974](https://doi.org/10.1145/1086837.1086845)). Vermaseren's FORM continues the
line; version 5 adds a Feynman diagram generator, arbitrary-precision floats, and FLINT for
polynomial arithmetic ([Davies et al. 2026](https://arxiv.org/abs/2601.19982)).

FeynRules takes a model as "a list of fields, parameters and a Lagrangian", derives the
Feynman rules, and writes them for several event generators
([FeynRules 2.0](https://doi.org/10.1016/j.cpc.2014.04.012)). Its output format, UFO, is the
idea worth copying: a model is "a standalone Python module", not a text file to be parsed, so
any generator can import it, and "in case the code has restrictions on the type of models, an
exception is raised and informs the user that the implementation cannot be reliably used"
([UFO 2.0](https://doi.org/10.1140/epjc/s10052-023-11780-9)). MadGraph5_aMC@NLO reads UFO
models and generates code for cross sections
([Alwall et al. 2014](https://doi.org/10.1007/JHEP07(2014)079)).

**What they got right.** One model definition, many consumers. The format outlived the tool
that created it: UFO now stands for "Universal Feynman Output" because SARAH and LanHEP also
write it. **Where they stop.** A UFO model says nothing about the energy scale up to which it
can be trusted; that is left to the physicist and the paper.

Cadabra and xAct are the field-theory algebra systems for tensors. Cadabra's tree algorithms
are aware of contracted indices and relabel them on substitution, "which ensures that no
algorithm can lead to inconsistent expressions" ([Peeters 2007](https://doi.org/10.1016/j.cpc.2007.01.003)).
xAct's xPerm canonicalises indices under permutation symmetries with the Butler-Portugal
algorithm ([Martín-García 2008](https://doi.org/10.1016/j.cpc.2008.05.009)). Index structure
is the static check this field relies on.

### Geant4, analysis languages, and probabilistic programming

Geant4 is not a language but a library whose central design is relevant: no single model
covers all energies, so a "physics list" combines models, each with a declared energy range,
and blends them where ranges overlap ([Geant4 guide](https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/UserActions/mandatoryActions.html)).
That is Totum's map of theories, in production for particle transport. Details are in
[`validity-and-error.md`](validity-and-error.md).

The Analysis Description Language, run by the CutLang interpreter on ROOT, writes a collider
analysis as plain text "independent of any computing framework", so that it can be preserved
and reproduced after the software that first ran it is gone
([Unel et al. 2021](https://www.frontiersin.org/journals/big-data/articles/10.3389/fdata.2021.659986/full)).
A cut from the first paper: `cmd "mLL [] 70 120 "` keeps a Z-boson candidate mass between
70 and 120 GeV ([Sekmen and Unel 2018](https://arxiv.org/abs/1801.05727)). Its numbers have
no units in the syntax.

Etalumis treated the Sherpa event generator, nearly a million lines of C++, as a probabilistic
program by intercepting its random number calls through a protocol, and inferred tau-lepton
decay details from detector data ([Baydin et al. 2019](https://doi.org/10.1145/3295500.3356180)).
The authors report the "largest-scale posterior inference in a Turing-complete PPL", with
about 25,000 latent variables. The lesson is that existing simulators can be wrapped rather
than rewritten; the cost was a 3D CNN-LSTM trained on 1,024 nodes.

### History: Simula, Fortran, Wolfram

Simula was a simulation language before it was the first object-oriented one: an extension
of ALGOL 60 "designed to provide a systems analyst with unified concepts which facilitate the
concise description of discrete event systems" ([Dahl and Nygaard 1966](https://doi.org/10.1145/365813.365819)).
Its classes and processes came from the need to describe things in the world, and Dymola
inherited the class concept from it. Nance's history covers over 30 simulation languages from
1955 to 1986 ([Nance 1993](https://doi.org/10.1145/154766.155368), abstract read).

Fortran's 1957 goal was "to enable the programmer to specify a numerical procedure using a
concise language like that of mathematics and obtain automatically from this specification
an efficient 704 program" ([Backus et al. 1957](https://doi.org/10.1145/1455567.1455599)). It
remains the language of LFRic, of the Fortran programs CamFort studied, and of much code that
these newer systems generate. Its success is a warning: what scientists adopted was speed and
familiar notation, not safety.

Wolfram Language comes closest to a universal physics vocabulary. `Quantity` follows NIST
units and distinguishes temperatures from temperature differences
([docs](https://reference.wolfram.com/language/ref/Quantity.html)), and `FormulaData` returns
named formulas with typed variables, such as `FormulaData["OhmsLaw", ...]`
([docs](https://reference.wolfram.com/language/ref/FormulaData.html)). It records each
formula's variables, dimensions and sources, but not where the formula holds. It is closed
source, and the catalogue is curated rather than checked.

## What Totum should take

Each item cites the evidence above. Syntax is a proposal, not an existing feature.

1. **Credit and extend the validity-range idea.** Say in the spec that laws with ranges go
   back to compositional modelling (1991) and are in Modelica, Geant4, Cantera and CoolProp.
   Then do what they do not: let an approximate law state its tolerance inside its range,
   checked against the deeper law it names, so that "0.8% too low" becomes part of the error
   bound. Sketch and caveats in [`validity-and-error.md`](validity-and-error.md).
2. **Never add a switch that turns range checks off.** CoolProp's
   `DONT_CHECK_PROPERTY_LIMITS` and Cantera's warn-and-extrapolate mode show the pressure. A
   user who needs an answer outside a range should use the deeper law, as
   `mechanics.kinetic_energy` already tells them to.
3. **Keep the map and the code from drifting.** Modelica's issue #1171 is a stated range that
   was wrong for one function. Test that every `when` docstring matches the "Holds when"
   column of [`world.md`](../../specs/world.md), or generate the column from the docstrings.
4. **Add a structural check like Modelica's balance rule.** When `simulate` gains rates, a
   reaction network can be checked statically for conservation: every reaction balanced,
   which Totum already enforces, plus a declared set of conserved quantities that the rate
   equations must preserve. That is the Totum analogue of flow variables and bond graphs.
5. **Separate kinds that share a dimension.** Follow P3045 for `Hz` and `Bq`, and for energy
   and torque. See [`units-and-dimensions.md`](units-and-dimensions.md).
6. **Make the library importable by other tools, as UFO is.** A Totum program is already
   a Python module. Write down the contract of what `use` returns (names, laws, ranges,
   theorems) so that another tool can read the library without running its checker, and
   raise a clear error when a consumer meets a construct it cannot handle, as UFO asks.
7. **Keep laws as relations, checked by residual or predicate.** SICM shows this scales from
   teaching to research. Totum should resist turning laws into solvers; a solver, like
   `solve` today, is a separate thing whose answer a law checks.
8. **Separate method and machine before compiling anything.** See
   [`separating-physics-from-method.md`](separating-physics-from-method.md). Halide's guarantee,
   that a schedule cannot change the result, is literal with exact numbers.

What not to copy:

- **Floating point with tolerances.** Every simulation system here uses floats and
  convergence tests. Totum's exact numbers and bounds are its difference; a fast backend
  must keep bounds sound, as Taylor models do, and any float inside the implementation
  conflicts with the rule that "a float may only appear when printing" and needs an ADR.
- **A grammar of its own.** FreeFEM, ADL and Dedalus's equation strings each need a parser
  and lose editor support. ADR 0005 already chose variables over strings for chemistry, the
  same choice UFL and UFO made by embedding in Python.
- **A catalogue without checks.** `FormulaData` holds many formulas but proves nothing about
  them. Totum's rule that each program proves theorems against known values is worth more
  than coverage.
- **Warnings as a validity level.** Modelica's `AssertionLevel.warning` lets a simulation run
  on outside the accurate range. It conflicts with Totum's "reject, do not guess" rule.

## Open questions

- **How should a range with a fuzzy edge be stated?** Geant4 blends across a band; Modelica
  has two thresholds; Tooby-Smith notes that "approximately" resists formalisation. Totum
  has one sharp predicate per law. Whether a stated tolerance can replace the sharp edge is
  untested.
- **Who chooses the model?** Compositional modelling and graphs of models chose the simplest
  adequate model automatically from a question. Totum leaves the choice to the programmer.
  Automatic choice needs comparable tolerances across laws, which no system we found has.
- **Can ranges be checked statically?** All the ranges we found are checked on concrete values
  at run time. A proof that a simulation stays inside the range of every law it uses would need
  bounds on whole trajectories, the problem Taylor models attack for ODEs.
- **How big an error bound is still useful?** ADR 0004 expects worst-case bounds to grow over
  long calculations. COSY's experience with the wrapping effect suggests they will, and the
  literature here offers no cheap cure.
- **Is quantity-kind safety worth its cost in Python?** P3045 is designed for compile-time
  checks in C++. The run-time cost and the false alarms in a dynamic language are unmeasured.
- **How much of physics is dimensionless in practice?** CamFort found a median of 42.8% of
  variables with non-trivial units. Totum's library may have a different profile; nobody
  has measured it.

## Sources

The three detailed pages each list their own sources. The sources used on this page:

- Dahl, O.-J., Nygaard, K. SIMULA: an ALGOL-based simulation language. CACM 9(9), 1966.
  https://doi.org/10.1145/365813.365819
- Nance, R. E. A history of discrete event simulation programming languages. HOPL-II, 1993
  (abstract read). https://doi.org/10.1145/154766.155368
- Backus, J. W. et al. The FORTRAN automatic coding system. WJCC 1957.
  https://doi.org/10.1145/1455567.1455599
- Elmqvist, H. Modelica evolution, from my perspective. Modelica Conference 2014.
  https://2014.international.conference.modelica.org/proceedings/html/submissions/ECP1409617_Elmqvist.pdf
- Elmqvist, H., Mattsson, S. E., Otter, M. Modelica, an international effort to design an
  object-oriented modeling language. SCSC 1998. https://modelica.org/papers/SCSC98Modelica.pdf
- Olsson, H., Otter, M., Mattsson, S. E., Elmqvist, H. Balanced models in Modelica 3.0 for
  increased model quality. Modelica Conference 2008.
  https://modelica.org/events/conference2008/sessions/session1a3.pdf
- Modelica Language Specification 3.7. https://specification.modelica.org/maint/3.7/MLS.pdf
- Modelica Standard Library v4.1.0. https://github.com/modelica/ModelicaStandardLibrary
- MathWorks Simscape language documentation.
  https://www.mathworks.com/help/simscape/lang/model-linear-resistor-in-simscape-language.html
- Barton, P. I., Pantelides, C. C. Modeling of combined discrete/continuous processes. AIChE
  Journal 40(6), 1994. https://doi.org/10.1002/aic.690400608
- Gawthrop, P. J., Bevan, G. Bond-graph modeling. IEEE Control Systems, 2007.
  https://doi.org/10.1109/mcs.2007.338279
- Cudmore, P. et al. Computer-aided modelling of complex physical systems with BondGraphTools.
  2019. https://arxiv.org/abs/1906.10799
- Cudmore, P. et al. Analysing and simulating energy-based models in biology using
  BondGraphTools. EPJ E, 2021.
- Ma, Y. et al. ModelingToolkit. arXiv:2103.05244, 2021. https://arxiv.org/abs/2103.05244
- ModelingToolkit documentation. https://docs.sciml.ai/ModelingToolkit/stable/
- Sussman, G. J., Wisdom, J. Structure and Interpretation of Classical Mechanics, 2nd ed.,
  MIT Press. https://mitp-content-server.mit.edu/books/content/sectbyfn/books_pres_0/9579/sicm_edition_2.zip/chapter001.html
- Emmy repository. https://github.com/mentat-collective/emmy
- Strubbe, H. J. Presentation of the SCHOONSCHIP system. SIGSAM Bulletin, 1974.
  https://doi.org/10.1145/1086837.1086845
- Vermaseren, J. A. M. New features of FORM. 2000. https://arxiv.org/abs/math-ph/0010025
- Kuipers, J. et al. FORM version 4.0. CPC 2013. https://doi.org/10.1016/j.cpc.2012.12.028
- Davies, J. E. et al. FORM version 5.0. 2026. https://arxiv.org/abs/2601.19982
- Degrande, C. et al. UFO, the Universal FeynRules Output. CPC 183 (2012) 1201.
  https://doi.org/10.1016/j.cpc.2012.01.022
- Alloul, A. et al. FeynRules 2.0. CPC 185 (2014) 2250. https://doi.org/10.1016/j.cpc.2014.04.012
- Darmé, L. et al. UFO 2.0. EPJ C 83 (2023) 631. https://doi.org/10.1140/epjc/s10052-023-11780-9
- Alwall, J. et al. MadGraph5_aMC@NLO. JHEP 07 (2014) 079. https://doi.org/10.1007/JHEP07(2014)079
- Peeters, K. A field-theory motivated approach to symbolic computer algebra. CPC 176 (2007).
  https://doi.org/10.1016/j.cpc.2007.01.003
- Peeters, K. Cadabra2. JOSS 2018. https://doi.org/10.21105/joss.01118
- Martín-García, J. M. xPerm. CPC 179 (2008) 597. https://doi.org/10.1016/j.cpc.2008.05.009
- xAct. https://www.xact.es/
- Geant4 documentation. https://geant4-userdoc.web.cern.ch/
- Sekmen, S., Unel, G. CutLang. CPC 233 (2018) 215. https://arxiv.org/abs/1801.05727
- Unel, G. et al. CutLang v2. Front. Big Data 4 (2021). https://doi.org/10.3389/fdata.2021.659986
- Baydin, A. G. et al. Etalumis. SC19. https://doi.org/10.1145/3295500.3356180
- Wolfram Language documentation: Quantity, FormulaData, QuantityVariable.
  https://reference.wolfram.com/language/ref/FormulaData.html
- Makino, K., Berz, M. Taylor models and other validated functional inclusion methods. 2003.
  https://www.bmtdynamics.org/pub/papers/TMIJPAM03/TMIJPAM03.pdf
