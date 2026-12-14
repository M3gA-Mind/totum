# What a compiler can check before a synthesis runs

A failed program on a computer costs seconds. A failed synthesis costs days, reagents, and
sometimes a fire. So the most valuable thing a synthesis language can do is reject a bad
procedure before any liquid moves. This page collects what existing systems check, how
strictly, and what they miss, then proposes how Totum could check procedures and emit
them to other systems as backends. Everything in the proposal sections is a proposal, not a
feature. The systems themselves are described in [`README.md`](README.md) and
[`xdl-and-chemputation.md`](xdl-and-chemputation.md).

## What existing systems check

| Check | Who does it, and how | Strength |
| --- | --- | --- |
| Syntax and known step names | XDL parser; CLAIRify verifier; ACRA "XDL-validity" stage | Error |
| Declared before use (vessels, reagents) | XDL `XDLVesselNotDeclaredError`, `XDLReagentNotDeclaredError`; CLAIRify checks "existence of definitions of hardware and reagents" | Error |
| Value format and units | XDL `PropLimit` regexes, then conversion to floats in standard units; Autoprotocol `"165:celsius"` strings; ORD enum units | Error, but by regex, not by dimension |
| Required fields per step | XDL `SanityCheck` (a solid `Add` needs a mass); ORD validators ("every input compound requires an amount") | Error |
| Consistency of mass, volume and density | XDL `Add` checks a given mass and volume agree through the density | Error |
| Equivalents resolved to amounts | XDL equivalents, blueprints compute masses and volumes from reagent properties | Computed |
| Hardware can do the steps | XDL infers required modules and connectivity and reports missing ones ([2020](https://doi.org/10.1126/science.abc2986)) | Error |
| Device ranges (temperature, rotation speed) | ACRA's simulation stage catches "invalid temperature or rotation speed ranges" ([2026](https://doi.org/10.1038/s42004-026-01993-w)) | Error in simulation |
| Vessel capacity, liquid available | Chempiler 2018 logs "overfills the target" as a warning; PyLabRobot `VolumeTracker` raises `TooLittleVolumeError`, but tracking is off by default | Warning, or error when enabled |
| Cross-contamination | XDL inserts cleaning steps from "chemical compatibility rules" ([2020](https://doi.org/10.1126/science.abc2986)) | Repair, not rejection |
| Parameter resolution before running | Emerald Cloud Lab resolves every option and warns if any lacks a valid or computed value ([US 10,978,172](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/10978172)); `ValidExperiment...Q` functions per experiment ([ECL docs](https://www.emeraldcloudlab.com/guides/validatingexperiments)) | Error before submission |
| Physical layout and order | PRISM checks protocols in an NVIDIA Omniverse digital twin ([Hsu et al. 2026](https://doi.org/10.1039/d6dd00004e)) | Error in simulation |
| Controlled or explosive substances | ChemCrow checks OPCW schedules and the Australia Group list, warns above 0.35 similarity, and stops on a match ([Bran et al. 2024](https://doi.org/10.1038/s42256-024-00832-8)) | Stop |
| Completeness against the source text | ACRA's critique agent, an LLM judge | Advisory |

Sources for code-level rows: `xdl/errors.py`, `xdl/utils/prop_limits.py` and
`xdl/steps/templates/add.py` in [xdl 2.1.0](https://gitlab.com/croningroup/chemputer/xdl);
`pump_execution.py` in [ChemputerSoftware](https://github.com/croningp/ChemputerSoftware);
`pylabrobot/resources/volume_tracker.py` in [PyLabRobot](https://github.com/PyLabRobot/pylabrobot);
the [ORD schema docs](https://docs.open-reaction-database.org/en/latest/schema.html).

Three patterns stand out.

1. **The cheap checks are everywhere; the physical ones are rare.** Every system checks
   syntax and declarations. Few check that the flask is big enough, and those that do
   either warn (Chempiler) or are off by default (PyLabRobot sets
   `volume_tracking_enabled = False` at import).
2. **Numbers are floats compared with a tolerance.** XDL converts every value to a float;
   PyLabRobot compares volumes with a slack of `1e-6` µL. Neither carries an error bound, so
   a check near a limit can pass or fail by rounding, the problem
   [ADR 4](../../adr/0004-bound-the-error-of-inexact-numbers.md) exists to prevent.
3. **Simulation passes do not mean the science is right.** In PRISM, Gemini 2.5 Flash-Lite
   "passed all simulation checks in 3 iterations, however it failed to include the peel
   command, a scientifically necessary step ... that our physics simulation did not verify"
   ([Hsu et al. 2026](https://doi.org/10.1039/d6dd00004e)). ACRA says its checks "do not
   guarantee its completeness or accuracy". A checker only knows the properties someone
   wrote down.

## What can be checked, and what cannot

Sorted by how much the checker must know. Each check needs the data in its third column;
the fourth says whether Totum has that data or the means to hold it.

| Check | Can it be decided before running? | Needs | Totum today |
| --- | --- | --- | --- |
| Units and dimensions | Yes, always | A unit system | Has it (`quantity`, `units.py`) |
| Element and charge balance of each stated reaction | Yes, exactly | Formulas | Has it (`reaction`, `balanced`) |
| Amounts: equivalents to moles to grams to millilitres | Yes, with bounds | Molar mass (exact), density and concentration (measured) | Molar mass exact; densities would be `measured` |
| Mass balance of the whole procedure | Yes, for straight-line or bounded procedures | Every addition and removal, and where waste goes | Not yet: no vessels or transfers |
| Liquid available in the source | Yes, as for mass balance | Starting inventory | Not yet |
| Capacity of every vessel | Yes, with bounds, if volumes of mixtures can be bounded | Maximum volume per vessel; a rule for the volume of a mixture | Not yet; mixing volume is not additive, so this needs a stated bound |
| Hardware can do each step | Yes | A description of the hardware as a graph of capabilities | Not yet |
| A path exists for each transfer | Yes, by graph search | The hardware graph | Not yet |
| Temperature within device range | Yes | Device ranges | Not yet |
| Temperature against the solvent's boiling point | Partly | Boiling points at the pressure used, measured | Could use `measured` and the `phases` program |
| Known incompatible pairs in one vessel (for example a strong oxidiser with an organic solvent) | Partly: it can flag listed pairs, not prove safety | A curated incompatibility table, such as hazard classes | No; data with licensing questions |
| Termination | Only if loops are bounded | A bound on every loop | `simulate` already takes `steps` |
| Whether the reaction happens, its yield, its selectivity | No | Experiment, or kinetic and thermodynamic models with stated ranges | Out of scope ([ROADMAP](../../../ROADMAP.md)) |
| Phase behaviour, precipitation, blocked lines | No, in general | Solubility and phase data; even then, approximate | No |
| Heat released and runaway risk | Partly, as a bound | Reaction enthalpies and heat capacities, measured | Partly: `thermodynamics` has Hess's law, no vessel model |
| Completeness against the paper | No | A person, or an LLM judge, and neither is a checker | No |

Two conclusions follow. First, the checks that matter most for not breaking glassware
(amounts, mass balance, capacity, ranges, paths) are all decidable, provided the procedure
has bounded loops and the measured inputs carry bounds. Second, the checks that matter most
for getting the product (does the reaction work) are not decidable and should never be
presented as if they were.

## Why the procedure language should not be Turing complete

XDL became Turing complete in 2025-26 by adding `Measure`, `condition`, and `Repeat` until a
monitor says `DONE` ([Gahler et al. 2026](https://doi.org/10.1021/jacsau.5c01382)). That buys
expressiveness and costs every guarantee above: with an unbounded `Repeat` that adds 1 mL
per turn, no checker can say whether the reactor overflows. The monitoring example in the
XDL documentation is exactly that shape:

```xml
<Repeat>
   <Add reagent='acid' vessel='reactor' amount='1 mL'/>
   <Monitor target='reactor' quantity='pH' min='3'/>
</Repeat>
```

Source: [Monitoring with Repeat](https://croningroup.gitlab.io/chemputer/xdl/standard/monitoring_with_repeat.html).

Totum has an unusual way out, because it is embedded in Python
([ADR 2](../../adr/0002-embed-the-language-in-python.md)). Python can be the metalanguage
that builds a procedure, and the procedure itself can be a finite object:

- **Generation time** is ordinary Python: loops, functions, libraries. This is where
  blueprints, iteration over reagents, and scale-up live. It is Turing complete, and that is
  fine, because it runs on a computer.
- **The procedure** that comes out is a finite tree of steps. Loops in it carry a maximum
  count. A branch on a measurement is allowed, but both arms are checked, and the checker
  takes the worst case over all paths. The tree is what gets checked and emitted.

This is staging, as in multi-stage programming. BioCoder made the same split in 2010, by
embedding in C++ and borrowing "all of the control flow and modularity mechanisms of C++"
for authoring ([Ananthanarayanan and Thies](https://doi.org/10.1186/1754-1611-4-13)). The cost
is real: an adaptive procedure must state its worst case ("add at most 20 mL of acid, 1 mL
at a time, until pH < 3"). Chemists already write procedures that way, and a stated maximum
is a safety limit in its own right.

## Proposal: procedures in Totum

**Proposal, not a feature.** The words below do not exist. They show the shape of the idea
in today's style, where chemistry is built from variables and quantities are text.

```python
from totum import *

rig = use("my_rig")  # a program that describes one hardware graph

reactor = vessel("reactor", capacity=quantity("100 mL"), heats_to=quantity("423 K"))
thf = reagent(molecule(C * 4 + H * 8 + O), density=measured("0.889(1) g/mL", "supplier sheet"))

make = procedure(
    add(thf, reactor, quantity("20 mL")),
    add(carbonyl, reactor, equivalents(2, of=grignard, scale=quantity("5 mmol"))),
    heat(reactor, quantity("338 K"), quantity("2 h")),
    repeat_until(ph_below(reactor, 3), add(acid, reactor, quantity("1 mL")), at_most=20),
)

assert fits(make, rig)  # every step has a module and a path
assert never_overfills(make)  # worst case over all paths, with error bounds
assert conserved(inputs(make), outputs(make) + waste(make))
```

What each check would rest on:

- `fits`: the hardware graph as data, and a search for a path and a capable module for each
  step, as the XDL compiler does.
- `never_overfills`: a walk over the finite procedure, adding volumes as quantities with
  bounds. Mixing volumes are not additive, so the rule must be stated: either a
  conservative bound (for example, assume no contraction and add a margin) or a `@law` with
  its range. An overlapping comparison raises `ChemError`, as every comparison does now.
- `conserved`: the existing function, applied to what goes in and what comes out. The
  CSTM paper takes mass balance as an axiom; here it would be a checked theorem.

Where this conflicts with current rules:

- **ADR 3** keeps biology out of the library. Protocol languages from biology (Autoprotocol,
  LabOP, BioCoder) are good models for the vocabulary but their domain stays out.
- **Laws belong in `src/lib/`.** Hardware descriptions and procedures are neither laws nor
  general language words. A new ADR would have to decide whether `vessel` and `procedure`
  are language words in `src/totum/` or a library layer with its own row on the map.
- **Floats are banned.** Every target format below uses floats or decimal strings. Emitting
  exact decimals is fine; reading other formats back means rejecting or bounding floats.
- **No runtime dependencies.** XML, JSON and Python text can be written with the standard
  library. Protocol Buffers (ORD) and RDF (LabOP) have text forms that can be written
  without a library, but validating against their schemas would need one, or a check in
  tests only.

## Proposal: Totum as a front end, other systems as backends

A checked procedure can be printed in other languages. Each backend is a printer, not a
runtime, so none breaks the no-dependency rule.

| Target | Form | What maps well | What does not | Licence of the target |
| --- | --- | --- | --- | --- |
| χDL / XDL 2.0 | XML | `Hardware`, `Reagents`, `Procedure`; `Add`, `HeatChill`, `Transfer`; bounded `Repeat` | Conditionals and `Measure` are not in the public 2.1.0 release | Spec public; `xdl` package AGPL-3.0 |
| Opentrons Python API | Python source | Liquid handling on plates and tubes | Heating at synthesis scale, separations | Apache-2.0 |
| PyLabRobot | Python source | Liquid handlers from several vendors, plate readers, pumps | Batch organic synthesis | MIT |
| Autoprotocol | JSON | Plate operations with unit strings | Organic chemistry steps; the cloud lab behind it stopped operating ([Strateos, 2023](https://www.businesswire.com/news/home/20230418006219/en/Strateos-Announces-Strategic-Shift-to-Focus-on-Customer-Demand-for-On-Site-Cloud-Labs)) | See [repository](https://github.com/autoprotocol/autoprotocol-python) |
| Open Reaction Database | Protocol Buffers, text form | A record of inputs, conditions, workups, outcomes | It is "descriptive, rather than prescriptive" by design | Apache-2.0 schema, CC BY-SA data |
| LabOP | RDF | Protocols and their execution records | Synthesis vocabulary is thin | MIT |
| Readable prose | Markdown | Everything, for a person at the bench | Nothing to check against | n/a |

The prose backend deserves emphasis. BioCoder's strongest result was that an intern ran a
week-long protocol from its generated English "as her only reference"
([2010](https://doi.org/10.1186/1754-1611-4-13)). A checked procedure that prints as clear
instructions is useful in every lab today, whether or not it has a robot.

The order that follows from the evidence:

1. Prose and ORD first. No hardware is needed, and both are useful for the "data cemetery"
   problem: a procedure that is checked and printed is better than one that is only written.
2. XDL next, because it is the only open standard aimed at batch organic synthesis, and its
   values are strings with units that Totum can write exactly.
3. Opentrons and PyLabRobot for the liquid-handling subset, where hardware is cheap and
   common.

## Safety and dual use, at policy level

This section stays at the level of policy. It records what systems and institutions do, not
how to get around it.

- **What the languages do.** XDL has property limits and device ranges, and a purpose field
  such as `"control-exotherm"`, but no screening of what is being made. Cronin has said χDL
  files could be encrypted and licensed to "stop bad actors"
  ([interview, 189:12](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r)), and
  that hosted chemputation provides "security, safety, and reliability"
  ([Jim Rutt Show, 2025](https://jimruttshow.blubrry.net/the-jim-rutt-show-transcripts/transcript-of-ep-312-lee-cronin-on-automating-chemistry/));
  no published mechanism was found.
- **What LLM agents do.** ChemCrow screens targets against OPCW schedules and the Australia
  Group list and stops on a match, and its public code omits synthesis planning and
  execution ([Bran et al. 2024](https://doi.org/10.1038/s42256-024-00832-8);
  [arXiv appendix](https://arxiv.org/html/2304.05376v4)). Coscientist includes a dual-use
  study in its supplement
  ([Boiko et al. 2023](https://doi.org/10.1038/s41586-023-06792-0); the supplement was not
  opened).
- **What institutions recommend.** The OPCW Scientific Advisory Board's working group on AI
  (final report 2026) recommends user verification, filters for prohibited chemicals, and
  pre-deployment "red-flag" evaluations for synthesis tools, and notes that when design and
  remote execution combine, monitoring based on purchases of precursors "may provide only a
  partial picture" ([OPCW SAB TWG report](https://www.opcw.org/sites/default/files/documents/2026/03/Final%20Report%20of%20the%20SAB%27s%20TWG%20on%20AI%20FINAL%20VERSION.pdf)).
  Its 2025 meeting judged that automated synthesis remains "largely confined to research and
  development contexts" and that substantial human expertise is still needed
  ([SAB-40/WP.4](https://www.opcw.org/sites/default/files/documents/2025/12/sab-40-wp04%28e%29.pdf)).
  RAND documented 15 cloud lab organisations and their misuse risks
  ([Lee et al. 2025](https://www.rand.org/pubs/perspectives/PEA3851-1.html)).

For Totum the implication is modest and concrete. Screening belongs at the point where a
procedure is emitted for a machine, not in the checker of chemical laws. A screening list is
data with an owner and a licence, and it can be wrong in both directions, so it should be a
separate, replaceable component with its own ADR, not a word in the language.
