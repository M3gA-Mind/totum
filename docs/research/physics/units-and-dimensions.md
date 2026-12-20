# Units and dimensions in languages

Part of the [physics review](README.md). This page covers how languages and libraries check
units, what they check statically, and why so few people use them.

## Summary

- The theory has been settled since 1994. Andrew Kennedy showed that dimensions can be
  inferred like ML types, with a most general type, by unification over Abelian groups
  ([Kennedy 1994](https://doi.org/10.1007/3-540-57880-3_23)), and proved that well-typed
  programs have no dimension errors at run time
  ([thesis, 1996](https://doi.org/10.48456/tr-391)).
- Every serious system since then picks one of three places to check: the compiler (F#,
  GNAT Ada, Boost.Units, mp-units, uom), the run time (Pint, Unitful in dynamic code,
  OpenFOAM, Totum today), or a separate tool over existing code (CamFort for Fortran,
  `validate` in ModelingToolkit).
- Units are still rarely used. A survey of 38 libraries, chosen from about 3,700 search
  results, found unawareness, effort of learning, run-time cost, and friction with
  other libraries to be the reasons
  ([McKeever et al. 2021](https://doi.org/10.1002/spe.2926)).
- The units in use differ from the dimensions checked. Mature designs now separate
  *quantity kinds* that share a dimension, such as frequency and radioactive activity, or
  energy and torque ([P3045R10](https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2026/p3045r10.html)).
  Totum does not yet.
- The famous failure, the Mars Climate Orbiter, crossed a file boundary between two
  programs. A type system inside either program would not have caught it on its own.

## The systems

| System | Year | Where it checks | Notes | Maintained |
| --- | --- | --- | --- | --- |
| Kennedy's dimension types | 1994 | compile time, inferred | ML Kit extension; polymorphic dimensions | research |
| F# units of measure | language feature; Kennedy's 2008 ML workshop talk | compile time, erased | [docs](https://learn.microsoft.com/en-us/dotnet/fsharp/language-reference/units-of-measure) | yes, part of F# |
| GNAT `Dimension_System` | Ada 2012 aspects | compile time | at most 7 base dimensions, rational exponents ([GNAT RM](https://docs.adacore.com/gnat_rm-docs/html/gnat_rm/gnat_rm/implementation_defined_aspects.html)) | yes, GNAT |
| Boost.Units | Boost 1.36, 14 August 2008 ([release](https://www.boost.org/releases/1.36.0/)) | compile time, templates | "zero-overhead" claim | in Boost; last tag boost-1.93.0.beta1 |
| mp-units / P3045 | repo 2018 | compile time, C++20 | basis of the proposal for C++29 | v2.5.0, 2025-12-24; P3045R10, 2026-10-23 |
| uom (Rust) | repo 2016 | compile time | "type-safe zero-cost" ([repo](https://github.com/iliekturtles/uom)) | release v0.37.0, 2025-05-16; tag v0.38.0 |
| Pint (Python) | repo 2012 | run time | accepts `Fraction`; optional `uncertainties` | tag 0.26.2; pushed 2026-11-15 |
| Unitful.jl | - | compile time where types are concrete, else run time | Julia | v1.29.0, 2026-09-04 |
| Frink | - | run time | rationals and intervals built in ([frinklang.org](https://frinklang.org/)) | site live; release date not checked |
| OpenFOAM `dimensionSet` | 1998 paper | run time | 7 exponents on every field | yes; tag version-14 |
| Modelica `unit` | 1997 | tool-dependent | units are strings on variables | spec 3.7, 2026-05-19 |
| ModelingToolkit `validate` | repo 2018 | at system construction | needs equal units, not only equal dimensions | v11.48.0 |
| CamFort | repo 2013 | external tool over Fortran | units in comments, inferred | tag v1.2.0; pushed 2026-05-14 |
| QUDT, UCUM | QUDT from NASA; UCUM since 1998 | data, not code | vocabularies of units | QUDT 3.5.4, 2026-11-23; UCUM 2.2, 2024-06-17 |
| Lean dimensional analysis | 2025 | proof | dimensions as an Abelian group, Buckingham Pi | preprint ([arXiv 2509.13142](https://arxiv.org/abs/2509.13142)) |

A dash means the date was not checked. Dates of maintenance come from GitHub on 2026-12-10.

## Kennedy's dimension types

Kennedy extended ML so that `real` carries a dimension, possibly a variable one, and
inference finds the most general type. The step beyond ordinary unification is that
dimensions form an Abelian group, so `m s^-1 * s` must unify with `m`
([ESOP 1994](https://doi.org/10.1007/3-540-57880-3_23)). His thesis proved that
"well-dimensioned programs do not go wrong", and a parametricity result: a program's
behaviour does not depend on the units chosen
([UCAM-CL-TR-391](https://www.cl.cam.ac.uk/techreports/UCAM-CL-TR-391.pdf)).

The POPL 1997 paper draws consequences that matter to Totum
([Kennedy 1997](https://doi.org/10.1145/263699.263761), abstract read):

- The type of a function yields its scaling law for free, much as Wadler's theorems for free.
- Some types are inhabited only by trivial terms. A fully polymorphic square root cannot be
  written from the usual arithmetic, so `sqrt` must be a primitive that knows units.
  Totum's `sqrt`, which accepts "a quantity whose unit is a square", is that primitive.
- Dimensional invariance relates types to the Buckingham Pi theorem of dimensional analysis.

## F#, the one that shipped in a mainstream language

F# made Kennedy's design a language feature. Units are checked at compile time and erased,
so they cost nothing at run time and cannot be printed
([Microsoft docs](https://learn.microsoft.com/en-us/dotnet/fsharp/language-reference/units-of-measure)).
From the F# specification:

```fsharp
[<Measure>] type m          // base measure: meters
[<Measure>] type s          // base measure: seconds
[<Measure>] type sqm = m^2  // derived measure: square meters

let areaOfTriangle (baseLength:float<m>, height:float<m>) : float<sqm> =
    baseLength*height/2.0
```

Source: [F# language specification, chapter 9](https://fsharp.github.io/fslang-spec/units-of-measure/).
`let sqr (x:float<_>) = x * x` is inferred as `float<'u> -> float<'u ^ 2>`.

What it got right: inference, so most code needs no annotations; zero cost; integer powers
only, which keeps types canonical. Where it stopped: units are erased, so they cannot cross
a file or a network boundary, and conversion factors between units are ordinary values the
programmer writes, such as `2.54<cm/inch>`. A survey respondent said they adopted unit
checking only "when we switched to F#; being built in to the language" mattered
([McKeever et al. 2021](https://doi.org/10.1002/spe.2926)).

## Compile-time libraries: GNAT, Boost.Units, mp-units, uom

GNAT Ada attaches a `Dimension_System` aspect to a numeric type and a `Dimension` aspect to
each subtype; `Result := cm + kg` is rejected with "both operands for operation "+" must have
same dimensions" ([AdaCore](https://www.adacore.com/uploads/blog/dc.pdf)). AdaCore presents
it as evidence for airborne software certification
([learn.adacore.com](https://learn.adacore.com/booklets/adacore-technologies-for-airborne-software/chapters/analysis.html)).

Boost.Units treats dimensional analysis "as a generic compile-time metaprogramming problem"
with "no runtime execution cost"
([Boost](https://www.boost.org/library/latest/units/)). Its weak point is the one templates
always have: compile time and error messages. One survey respondent cited "Template
instantiation baggage", another that a Boost.Units quantity does not preserve the
plain-old-data properties their code needed ([McKeever et al.](https://doi.org/10.1002/spe.2926)).

mp-units is the most developed design and the basis of
[P3045](https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2026/p3045r10.html), the
proposal to put quantities in the C++ standard library. In March 2026 LEWG voted 27 to 0,
with 9 more in favour, to standardise the core, quantity kinds, and quantities of the same
kind; the target is C++29 (polls quoted in R10). Two ideas in it are new relative to Kennedy:

- **Quantity kinds.** Frequency, activity, and modulation rate share the dimension `s^-1`;
  energy and moment of force share `kg m^2 s^-2`. They should not be interchangeable.
  Width, height, and wavelength are distinct quantities of the kind length.
- **The affine space.** A point, such as 20 °C, and a difference, such as 20 K, are
  different types. R10 merged `quantity_point` into `quantity` with a `point` marker.

The proposal is still incomplete by its own account ("many chapters are still missing").

## Run-time libraries: Pint, Unitful, Frink, OpenFOAM

Pint attaches a unit registry to any numeric type, including `fractions.Fraction`, and can
pair with the `uncertainties` package ([Pint docs](https://pint.readthedocs.io/en/stable/getting/overview.html)).
Its documentation ends by quoting the Mars Climate Orbiter report. Checks happen when the
arithmetic runs, so a branch that never runs is never checked.

Frink is a calculator language that tracks units through every calculation and keeps exact
rationals and intervals: `10 feet 12 feet 8 feet -> gallons` answers `552960/77 (approx.
7181.298701298701)` ([frinklang.org](https://frinklang.org/)). It is the closest existing
tool to Totum's numbers: exact by default, units always on, intervals available.

OpenFOAM gives every field a `dimensionSet` of seven exponents and checks every tensor
operation at run time: `dimensionSet pressureDims(1, -1, -2, 0, 0, 0, 0);`
([Programmer's Guide](https://blogs.cuit.columbia.edu/zp2130/files/2018/05/ProgrammersGuide.pdf)).
This is the same representation Totum uses in `units.py`.

## Checking a model rather than a program

ModelingToolkit checks units when a system is constructed, and reports the conflicting term:

```text
ModelingToolkitBase.ValidationError(", in sum P(t) + (-E(t)) / τ, units
[1.0 m² kg s⁻³, 1.0e6 m² kg s⁻³] do not match.")
```

Source: [MTK, Model Validation and Units](https://docs.sciml.ai/ModelingToolkit/stable/basics/Validation/).
Two of its restrictions are instructive. It requires the units of all terms to be *equal*,
not merely of the same dimension, so `kJ` against `MW·ms` fails. And it refuses angular
degrees, "because trigonometric functions will treat plain numerical values as radians".
Parameter values are then passed to the solver as plain numbers, so the check covers the
equations, not the data fed in.

CamFort adds units to existing Fortran as comments, checks and infers them, and reports a
small set of "critical variables" to annotate. On 43 programs from a computational physics
textbook, the median saving in annotations was 82.4%; but the median share of variables that
ended up with a non-trivial unit was only 42.8%
([Orchard et al.](https://www.cl.cam.ac.uk/~acr31/pubs/orchard-fortranunits.pdf)). Much of
numerical code is dimensionless, which limits what unit checking can catch.

## Units as data: QUDT and UCUM

UCUM is a code system for exchanging units between machines, with semantics "based on
dimensional analysis" ([UCUM 2.2](https://ucum.org/ucum)). QUDT is an ontology of quantity
kinds, units, dimension vectors, and constants, first built for a NASA project, and it
distinguishes variants such as the mean solar day and the sidereal day
([QUDT overview](https://www.qudt.org/pages/QUDToverviewPage.html)). Neither checks a
program, but they are what lets units survive the boundary between programs.

## The Mars Climate Orbiter

The board found the root cause to be "the failure to use metric units in the coding of a
ground software file, 'Small Forces'". The output file was specified in newton-seconds but
held pound-force seconds, so the navigation software underestimated thruster effects by a
factor of 4.45, and the craft arrived about 170 km lower than planned
([MIB Phase I report, 1999](https://llis.nasa.gov/llis%5Flib/pdf/1009464main1%5F0641-mr.pdf)).

The lesson is narrower than it is usually told. The units were wrong in an interface file
between two teams' programs, and the specification of that file was "not followed". The
on-board software used metric units and was correct. A unit type system inside either
program would only have helped if the file itself carried units that the reader checked.
Units must travel with the data, not only with the variables.

## What Totum already does, and what to add

Totum checks dimensions at run time with seven integer exponents, rejects mixed kinds in
`+` and comparisons, and writes units as text because `N`, `C`, `K`, and `F` are also element
names ([ADR 0005](../../adr/0005-build-chemistry-from-variables.md)). That puts it with Pint
and OpenFOAM, plus exact numbers and error bounds, which only Frink also has.

Proposals, each tied to the evidence above:

1. **Quantity kinds for the collisions that matter in this library.** `numbers/dimensions.py` gives `Hz`
   and `Bq` the same definition, `s^-1`, and `J` and `N m` the same dimension. P3045 treats
   exactly these as distinct kinds. A kind tag on a quantity, checked like the dimension,
   would stop a decay rate being compared with a frequency. This is a change to the
   language and needs tests and a spec update.
2. **No Celsius until there is an affine design.** Totum has no `°C` today, which avoids
   the point-versus-difference trap. If it is added, follow P3045's split of points and
   deltas rather than treating `°C` as a scaled kelvin.
3. **Units in every exported result.** If Totum writes results for other tools, write the
   unit beside every number, preferably as a UCUM code. That is the Orbiter's lesson.
4. **Check the dimensions of a law once, when it is defined.** Kennedy's and F#'s strength is
   that dimensions are checked without running every branch. Python cannot infer them, but a
   checker could evaluate each law and its range with probe quantities of the declared
   dimensions and report a mismatch before any theorem runs. Label: proposal; the probe
   values must avoid branches that depend on magnitude.
5. **Do not copy erasure.** F# erases units for speed. Totum's error messages and
   printed results depend on units at run time, and its speed problem is elsewhere.

## Sources

- Kennedy, A. Dimension types. ESOP 1994, LNCS 788. https://doi.org/10.1007/3-540-57880-3_23
- Kennedy, A. Programming languages and dimensions. PhD thesis, 1996, UCAM-CL-TR-391.
  https://doi.org/10.48456/tr-391
- Kennedy, A. Relational parametricity and units of measure. POPL 1997 (abstract read).
  https://doi.org/10.1145/263699.263761
- Kennedy, A. Types for units-of-measure: theory and practice. CEFP 2009 (listing only).
  https://dlnext.acm.org/doi/10.5555/1939128.1939136
- F# language specification, chapter 9. https://fsharp.github.io/fslang-spec/units-of-measure/
- GNAT Reference Manual, aspects `Dimension` and `Dimension_System`.
  https://docs.adacore.com/gnat_rm-docs/html/gnat_rm/gnat_rm/implementation_defined_aspects.html
- Boost 1.36.0 release notes. https://www.boost.org/releases/1.36.0/
- Pusz, M. et al. P3045R10, Quantities and units library, 2026-10-23.
  https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2026/p3045r10.html
- mp-units repository. https://github.com/mpusz/mp-units
- uom repository. https://github.com/iliekturtles/uom
- Pint documentation. https://pint.readthedocs.io/en/stable/getting/overview.html
- Frink. https://frinklang.org/
- OpenFOAM Programmer's Guide 3.0.1.
  https://blogs.cuit.columbia.edu/zp2130/files/2018/05/ProgrammersGuide.pdf
- ModelingToolkit, Model Validation and Units.
  https://docs.sciml.ai/ModelingToolkit/stable/basics/Validation/
- Orchard, D., Rice, A., Oshmyan, O. Evolving Fortran types with inferred units-of-measure.
  https://www.cl.cam.ac.uk/~acr31/pubs/orchard-fortranunits.pdf
- McKeever, S., Bennich-Björkman, O., Salah, O.-A. Unit of measurement libraries, their
  popularity and suitability. Software: Practice and Experience, 2021.
  https://doi.org/10.1002/spe.2926
- Salah, O.-A., McKeever, S. Lack of adoption of units of measurement libraries. ICSE-SEIP
  2020. https://doi.org/10.1145/3377813.3381359
- Schadow, G., McDonald, C. J. UCUM, version 2.2. https://ucum.org/ucum
- QUDT. https://www.qudt.org/ and https://qudt.org/catalog/qudt-catalog.html
- Formalizing dimensional analysis using the Lean theorem prover, 2025.
  https://arxiv.org/abs/2509.13142
- Mars Climate Orbiter Mishap Investigation Board, Phase I report, 10 November 1999.
  https://llis.nasa.gov/llis%5Flib/pdf/1009464main1%5F0641-mr.pdf
