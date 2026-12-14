# Ranges of validity and error: who did it before

Part of the [physics review](README.md). Totum's distinctive claim is that a law states
where it holds, `@law(when=...)`, and that using it outside that range is an error, while
every inexact number carries a guaranteed bound
([language spec](../../specs/language.md), [ADR 0004](../../adr/0004-bound-the-error-of-inexact-numbers.md)).
This page asks honestly whether anyone did this before.

## The short answer

Yes, the core idea is at least 35 years old, and it is in production today.

- **As language syntax**, in AI research on physical modelling. Falkenhainer and Forbus's
  compositional modelling (1991) gave every model fragment explicit *assumptions* and
  *operating conditions*, read as the implication `I ∧ A ∧ O → R`, with laminar flow valid
  for a Reynolds number below 2300 as their example
  ([Falkenhainer and Forbus 1991](https://doi.org/10.1016/0004-3702(91)90109-W)). Addanki,
  Cremonini and Penberthy's graphs of models (1989 to 1991) checked such "consistency rules"
  during analysis and switched to another model when one failed
  ([IJCAI 1989](https://ijcai.org/proceedings/1989/0229.pdf)).
- **As a language feature**, in Modelica. `assert(condition, message, level)` exists, in the
  specification's own words, "to avoid evaluating a model outside its limits of validity",
  with a hard error level and a soft warning level
  ([Modelica 3.7, section 8.3.7](https://specification.modelica.org/maint/3.7/equations.html)).
  Every `Real` also carries `min` and `max`, enforced by an implicit `assert`.
- **As library practice**, wherever numerical models are fitted: Geant4's physics models
  declare energy ranges and are stitched together across them, Cantera's NASA polynomials
  carry minimum and maximum temperatures, and CoolProp refuses states outside its equations
  of state.
- **As a modelling discipline**, in the validity frames of Van Acker, Denil, Vangheluwe and
  others (2019 to 2024), which give a model an explicit, machine-usable range of validity,
  with Ohm's law over temperature as their running example
  ([Van Acker et al. 2019](https://doi.org/10.23919/springsim.2019.8732858)).

What we did not find, after the searches listed at the end, is a system that combines all
three of these: (1) the range is a named, documented predicate attached to a law that is
itself a checkable proposition; (2) the numbers that decide whether a case is in range carry
guaranteed error bounds, so the range check itself refuses to answer when the bounds
straddle the edge; and (3) each approximate law names a deeper law that it must agree with
inside its range, as the "Deeper theory" column of [`world.md`](../../specs/world.md) does.
Graphs of models comes closest to (3). The absence of a match in our search is not proof
that none exists.

So Totum should describe its idea as a combination of old parts, and should learn from
the ways those parts failed.

## Compositional modelling (1991)

Falkenhainer and Forbus defined a model fragment as a quadruple of individuals,
assumptions, operating conditions, and relations. Operating conditions are inequalities
such as `VCE > 0.7` for a transistor mode, or statements such as `steady-state`. Their
implementation had a `defModel` form; from the paper:

```lisp
(defModel (THERMAL-LIQUID ?CL)
  Individuals ((?cl :conditions (Contained-liquid ?cl)))
  Assumptions ((CONSIDER (thermal-properties ?cl)))
  Relations ((Qprop- (viscosity ?cl) (temperature ?cl :absolute))
             (not (greater-than (A (temperature ?cl :absolute))
                                (A (temperature (boil ?cl) :absolute))))))
```

Source: [Falkenhainer and Forbus 1991, p. 104](https://www.qrg.northwestern.edu/papers/Files/QRG_Dist_Files/QRG_1991/FalkenhainerForbus_1991_CompModeling.pdf)
(transcribed from the PDF; `A` reads the amount of a quantity).

They separated two things that Totum's `when` currently merges:

- **Simplifying assumptions**: what the model ignores, such as friction or viscosity. These
  are choices, written `CONSIDER(static-friction(tower-of-cards32))`.
- **Operating assumptions**: ranges on parameter values. These "focus simulation": "if
  simulation progresses outside the assumed operating range, then it can be halted and the
  reasons noted", and they can be "tied to approximations by indicating the range of
  parameter values for which they are valid", as with laminar flow and Re < 2300, or the
  pendulum's sin x ≈ x.

The point of their system was to *choose* the simplest adequate model automatically from a
question. Where it stopped: the fragments were qualitative or hand-written equations, the
ranges were fixed thresholds with no notion of how wrong a model is just inside them, and
the work stayed in AI research rather than becoming an engineering tool.

## Graphs of models (1989 to 1991)

Addanki and colleagues made models the nodes of a graph and assumption changes its edges,
such as from "no frictions" to "coulomb frictions". Consistency rules state what each
assumption requires: "The laminar flow assumption in fluid dynamics requires that the
Reynolds number of the flow remain below 2300. These constraints are represented as
consistency rules that are checked periodically throughout analysis." A violated rule is an
"internal conflict" that triggers a search for a better model
([IJCAI 1989](https://ijcai.org/proceedings/1989/0229.pdf);
[AIJ 1991](https://doi.org/10.1016/0004-3702(91)90110-6), abstract read).

This is the nearest precedent for Totum's map, where `mechanics` holds when slow and
`relativity` takes over. The authors named their own limit: humans weigh *orders of
magnitude* when deciding whether a change of model matters, and setting those thresholds was
"an open problem at this time". Weld's "Reasoning about model accuracy" took up the same
question ([Weld 1992](https://doi.org/10.1016/0004-3702(92)90029-w); we found only the
citation and did not read the paper).

## Modelica: two levels of validity, and how ranges drift

The Modelica specification shows the intended use with a fluid property model:

```modelica
assert(T > 250 and T < 400, "Medium model outside full accuracy range",
       AssertionLevel.warning);
assert(T > 200 and T < 500, "Medium model outside feasible region");
```

Source: [Modelica Language Specification 3.7, section 8.3.7](https://specification.modelica.org/maint/3.7/equations.html).

The inner range is where the model is accurate, and leaving it warns; the outer range is
where it is still usable, and leaving it aborts the evaluation. The specification also says
an `assert` "shall have no influence on the behavior of the model", and the predefined `Real`
type contains `assert(min <= value and value <= max, "Variable value out of limit")`
([MLS 3.7, section 4.9.1](https://specification.modelica.org/maint/3.7/MLS.pdf)). So a medium
can declare `Temperature(min=200, max=6000)`, which is what the standard library's NASA gas
models do, alongside an explicit assert naming the medium
([Modelica.Media source](https://github.com/modelica/ModelicaStandardLibrary/blob/fac5977433f51a04436dd556e90f944e120a5133/Modelica/Media/IdealGases/Common/package.mo)).

Two cases from the standard library show how this goes wrong in practice:

- **The range is stated for the package, but holds for less.** The documentation said the
  NASA gas data were valid from 200 K to 6000 K. A user found that dry air's viscosity and
  Prandtl number turned negative above about 1560 K; the viscosity fit was only valid from
  73 K to 373 K. The fix widened the fit to 123 K to 1273 K and used *linear extrapolation
  outside it*, accepting a small error rather than adding an assert
  ([MSL issue #1171](https://github.com/modelica/ModelicaStandardLibrary/issues/1171)).
  A range attached to a whole model hid a narrower range on one function.
- **The message claims more than the check.** The standard `Resistor` model asserts
  `(1 + alpha*(T_heatPort - T_ref)) >= Modelica.Constants.eps` with the message
  "Temperature outside scope of model!" ([Resistor.mo, v4.1.0](https://github.com/modelica/ModelicaStandardLibrary/blob/v4.1.0/Modelica/Electrical/Analog/Basic/Resistor.mo)).
  The check only stops the resistance going negative; the linear temperature law is not
  accurate up to that point.

Simscape has the same construct for parameters, `assert(R>0)` in a resistor's equations,
described as "parameter validation" ([MathWorks](https://www.mathworks.com/help/simscape/lang/model-linear-resistor-in-simscape-language.html)).

## Geant4: choosing between laws by range

Geant4 says it "can not offer a single modeling algorithm to cover the entire energy domain
from zero to the TeV scale"; its hadronic models "are valid only over finite energy ranges",
so a physics list combines them, and "every two adjacent models may have an overlap in their
validity range" ([Geant4 guide](https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/UserActions/mandatoryActions.html)).
Each model has `SetMinEnergy` and `SetMaxEnergy`, per element or material if needed
([physics processes](https://geant4.web.cern.ch/documentation/dev/bfad_html/ForApplicationDevelopers/TrackingAndPhysics/physicsProcess.html)).
From the default list, FTFP_BERT:

```cpp
auto ftfpn = new G4FTFPNeutronBuilder(QuasiElastic);
AddBuilder( ftfpn );
ftfpn->SetMinEnergy(minFTFP_neutron);
auto bertn = new G4BertiniNeutronBuilder;
bertn->SetMinEnergy(0.0);
bertn->SetMaxEnergy(maxBERT_neutron);
```

Source: [G4HadronPhysicsFTFP_BERT.cc, Geant4 10.6](https://ecce-eic.github.io/doxygen/dc/dd9/G4HadronPhysicsFTFP__BERT_8cc_source.html)
(excerpt; lines that only add the builder are omitted).

The Bertini cascade covers 0 to 6 GeV and the Fritiof model 3 GeV to 100 TeV. In the overlap,
"Bertini is invoked with a probability that decreases linearly from 1.0 to 0.0, and FTF is
invoked with the complementary probability"
([FTFP_BERT reference](https://geant4.web.cern.ch/documentation/dev/plg%5Fhtml/PhysicsListGuide/reference_PL/FTFP_BERT.html)).
Two lessons follow. Ranges are not a property of the law alone: Geant4 says "there are no
'defaults'", because the right model depends on the use. And the boundary between theories
is usually a band, not a line.

## Property libraries: Cantera and CoolProp

Cantera stores a valid temperature range with each NASA polynomial (`minTemp`, `maxTemp`)
and warns at load time if the low and high fits disagree at their join
([NasaPoly2.cpp](https://www.cantera.org/stable/cxx/d6/de1/NasaPoly2_8cpp_source.html)). Its
development branch adds a switch: if temperature limits are enforced, a state outside the
range raises "Temperature (...) outside valid range"; if not, it warns and extrapolates
([ThermoPhase.cpp](https://github.com/Cantera/cantera/blob/main/src/thermo/ThermoPhase.cpp)).
The header marks this "New in Cantera 4.0"; the latest release we found is v3.2.0 of
2025-11-18, so it is not yet released.

CoolProp throws errors such as "Temperature to QT_flash [...] must be in range", unless a
global option, `DONT_CHECK_PROPERTY_LIMITS`, turns the checks off
([FlashRoutines.cpp](https://coolprop.org/_static/doxygen/html/_flash_routines_8cpp_source.html)).
For the IAPWS-IF97 water backend, "Attempts to retrieve properties outside of these regions
will result in an 'Out of Range' error"
([CoolProp IF97](https://coolprop.org/fluid_properties/IF97.html)).

The pattern repeats: once a range is enforced, an escape hatch appears, because users need
answers just outside it. That is the pressure Totum will face.

## Validity frames (2019 to 2024)

Validity frames come from modelling and simulation engineering, building on Zeigler's
experimental frames of the 1980s. A validity frame "captures the set of contexts in which a
model ... is able to replace that system with respect to questions about a set of salient
properties of interest" ([Mittal et al. 2023](https://doi.org/10.1109/models-c59198.2023.00128)).
Validity there depends on three things: the experimental frame, a distance metric between
model and system, and a threshold on that distance. Their example: two resistor models,
checked against measurements at five temperatures, give inferred validity ranges of
31 to 144 °C for one model (M0) and 31 to 180 °C for the other (M1), with a 0.1 Ω
threshold. They also record an *invalidity* frame: cases where a model is known to fail
([Mittal et al.](https://doi.org/10.1109/models-c59198.2023.00128)). The later work builds
libraries of model variants linked by their frames
([Van Acker et al. 2024](https://doi.org/10.1177/00375497231205035), abstract read).

This is the clearest statement of something Totum leaves implicit: a range of validity
only means something relative to a question and a tolerance. Totum's
`energy_of_motion` docstring says the formula is "already 0.8% too low" at a tenth of the
speed of light; the range `_slow_body` encodes a tolerance that the code never states.

## Systems that do not record ranges

Wolfram's `FormulaData` holds named physics formulas with typed variables. Its listed
properties include classes, default values, external identifiers, and the dimensions of each
variable, but nothing about where a formula holds
([FormulaData docs](https://reference.wolfram.com/language/ref/FormulaData.html)). UFL,
Dedalus, Devito, and the other PDE languages state equations with no range; their validity is
the user's business. In Lean's PhysLean, an approximation becomes a hypothesis of a theorem,
such as setting a Lagrangian term to zero with `h : μ2 = 0`. Tooby-Smith notes the hard case:
physicists approximate both 800 and 1200 by 1000 but not 1200 by 800, a Sorites-style
vagueness that has no clean formal statement
([Tooby-Smith 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13322628/)).

## Error bounds: the other half

Totum's bounded quantities ([ADR 0004](../../adr/0004-bound-the-error-of-inexact-numbers.md))
have precedent in physics too.

- **Taylor models in COSY INFINITY.** Makino and Berz represent a result as a multivariate
  Taylor polynomial plus an interval remainder, built for beam physics. Their Taylor Model
  Enclosure Theorem holds even with floating-point coefficients, because rounding and
  truncation errors are absorbed into the remainder interval with directed rounding
  ([Makino and Berz 2003](https://www.bmtdynamics.org/pub/papers/TMIJPAM03/TMIJPAM03.pdf);
  [COSY paper](https://www.bmtdynamics.org/pub/papers/COSYCAP04/COSYCAP04.pdf)). They also
  integrate ODEs with verified bounds, and fight the "wrapping effect" that makes naive
  interval bounds grow over time steps. ADR 0004 predicts exactly that growth for Totum's
  worst-case bounds.
- **Frink** keeps exact rationals and intervals with units ([frinklang.org](https://frinklang.org/)).
- **Surrogates with stated error.** ModelingToolkit's authors report a learned surrogate of an
  8,000-equation HVAC model "within 3% error over the chosen input parameter space", 590 times
  faster than Dymola ([Ma et al. 2021](https://arxiv.org/abs/2103.05244), author claim). The
  error claim is valid only over the training inputs; from the paper we read, it is not clear
  that the surrogate refuses inputs outside them.

None of these ties the bound on a *number* to the range of a *law*. In every system above,
the approximation error of a law (Newton against Einstein, ideal gas against van der Waals)
stays in prose, while only arithmetic error is tracked.

## What this means for Totum

1. **Credit the precedent.** The spec and site should say that laws with operating
   conditions go back to compositional modelling and graphs of models, and that Modelica,
   Geant4, Cantera and CoolProp enforce ranges today.
2. **Keep the error, and keep it on uncertain edges.** Modelica and Cantera show that warnings
   get ignored and checks get switched off. Totum's "reject, do not guess" rule is the
   stricter choice and its ADR 0004 comparisons already refuse when bounds straddle an edge.
   Do not add a global switch like `DONT_CHECK_PROPERTY_LIMITS`.
3. **State the tolerance, then bound the approximation.** The validity-frame work shows a range
   is a tolerance in disguise. A next step that no system we found takes: let an approximate
   law declare how far it can be from its deeper law inside its range, and widen the result's
   error bound by that amount. A sketch, labelled as a proposal and not an existing feature:

   ```python
   # Proposal only. `within` is not part of the language.
   @law(when=_slow_body, within=relative("0.008"), deeper="relativity.kinetic_energy")
   def energy_of_motion(energy, mass_, speed):
       """The energy of motion is half the mass times the speed squared."""
       return agrees(energy, kinetic_energy(mass_, speed))
   ```

   A test would then check the claim against the deeper law at the edge of the range, as
   [`world.md`](../../specs/world.md) already asks each approximate theory to build on its
   deeper one. This turns the prose "0.8% too low" into a checked bound, which fits ADR 0004.
4. **Separate assumptions from ranges.** Falkenhainer and Forbus split what a model ignores
   from where its parameters may lie. Totum's `when` predicates mix them ("no side
   reactions" is an assumption no number can check; "below a tenth of c" is a range). Keep
   `when` for computable ranges, and record the rest as named assumptions in the docstring
   or a separate field, so that a reader can tell checked limits from trusted ones.
5. **Narrow ranges to functions, not programs.** Modelica's issue #1171 came from a range on a
   package that was wrong for one function. Totum attaches `when` to each law, which is
   right; the map's "Holds when" column should be generated from, or tested against, the
   `when` docstrings so that the two cannot drift.
6. **Plan for bands between theories.** Geant4 blends models across an overlap. Totum
   should not blend, which would be a guess, but where two laws both apply it can check that
   they agree within their stated tolerances. That is a theorem the library can prove.

## How we searched

We searched for validity ranges in modelling languages, AI qualitative physics, property
libraries, particle-physics simulation, model engineering, and theorem provers, and opened
the sources cited above. We did not search control-engineering contract languages
(assume-guarantee contracts), uncertainty-quantification frameworks, or the
compositional-modelling language CML that followed the 1991 paper; any of them may hold a
closer precedent.

## Sources

- Falkenhainer, B., Forbus, K. D. Compositional modeling: finding the right model for the
  job. Artificial Intelligence 51 (1991) 95-143. https://doi.org/10.1016/0004-3702(91)90109-W
- Addanki, S., Cremonini, R., Penberthy, J. S. Reasoning about assumptions in graphs of
  models. IJCAI 1989. https://ijcai.org/proceedings/1989/0229.pdf
- Addanki, S., Cremonini, R., Penberthy, J. S. Graphs of models. Artificial Intelligence 51
  (1991) 145-177 (abstract read). https://doi.org/10.1016/0004-3702(91)90110-6
- Weld, D. S. Reasoning about model accuracy. Artificial Intelligence 56 (1992) 255-300
  (not read). https://doi.org/10.1016/0004-3702(92)90029-w
- Modelica Language Specification 3.7, 2026-05-19.
  https://specification.modelica.org/maint/3.7/MLS.pdf
- Modelica Standard Library v4.1.0, `Resistor.mo` and `Media/IdealGases/Common`.
  https://github.com/modelica/ModelicaStandardLibrary
- MSL issue #1171, validity range of dynamic viscosity for ideal gases.
  https://github.com/modelica/ModelicaStandardLibrary/issues/1171
- MathWorks, Model linear resistor in Simscape language.
  https://www.mathworks.com/help/simscape/lang/model-linear-resistor-in-simscape-language.html
- Geant4 Book for Application Developers and Physics List Guide, 11.4.
  https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/
- Cantera source and API docs. https://github.com/Cantera/cantera and https://cantera.org/
- CoolProp source and docs. https://coolprop.org/
- Van Acker, B. et al. Valid (re-)use of models-of-the-physics in cyber-physical systems using
  validity frames. SpringSim 2019. https://doi.org/10.23919/springsim.2019.8732858
- Van Acker, B. et al. Validity frame supported digital twin design. ANNSIM 2021.
  https://doi.org/10.23919/annsim52504.2021.9552100
- Mittal, R. et al. Towards an ontological framework for validity frames. MODELS-C 2023.
  https://doi.org/10.1109/models-c59198.2023.00128
- Van Acker, B. et al. Validity frame-enabled model-based engineering processes. Simulation,
  2024 (abstract read). https://doi.org/10.1177/00375497231205035
- Wolfram Language, FormulaData. https://reference.wolfram.com/language/ref/FormulaData.html
- Tooby-Smith, J. A perspective on interactive theorem provers in physics. Advanced Science,
  2025. https://pmc.ncbi.nlm.nih.gov/articles/PMC13322628/
- Makino, K., Berz, M. Taylor models and other validated functional inclusion methods.
  IJPAM 4 (2003) 379-456. https://www.bmtdynamics.org/pub/papers/TMIJPAM03/TMIJPAM03.pdf
- Ma, Y. et al. ModelingToolkit: a composable graph transformation system for equation-based
  modeling. arXiv:2103.05244, 2021. https://arxiv.org/abs/2103.05244
