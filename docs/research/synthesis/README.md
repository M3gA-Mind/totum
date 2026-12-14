# Making matter: executable chemistry and lab automation

Languages for describing how to make something, and for running that description on a
machine. Lee Cronin's Chemputer and χDL (XDL) are the centre of the story, so they get their
own page, [`xdl-and-chemputation.md`](xdl-and-chemputation.md). What a compiler can check
before a synthesis runs, and how Totum could print procedures for other systems, is in
[`static-checks.md`](static-checks.md).

## Summary

- **The core idea works, at a modest scale.** A procedure written as abstract steps (`Add`,
  `HeatChill`, `Separate`) plus a graph of the hardware can be compiled to robot actions.
  The Cronin group has run hundreds of such procedures since 2019, and one study moved the
  same χDL between Glasgow and Vancouver and onto Opentrons robots
  ([Rauschen et al. 2024](https://doi.org/10.1038/s44160-023-00473-6)). Most validated
  procedures still needed "process development" first
  ([Rohrbach et al. 2022](https://doi.org/10.1126/science.abo0058)).
- **Independent reproduction is thin.** Nearly every χDL result has a Cronin-group author.
  One other group is known to have published with a Chemputer. The open `xdl` package has
  had no tagged release since 2.1.0 on 2023-05-17; newer features are "available to
  collaborators upon request", and the company Chemify calls its version proprietary.
- **"Turing complete" is true and beside the point.** XDL gained conditionals and a
  `Measure` step in 2025-26 and simulated a 3-state busy beaver with coloured vials
  ([Gahler et al. 2026](https://doi.org/10.1021/jacsau.5c01382)). That is a property of the
  control language, not of chemistry. It also makes checking harder: no checker can decide
  "never overfills a flask" for every program in a Turing-complete language. The interview
  claim that Turing completeness makes it "formally verifiable" has the implication
  backwards.
- **The universality theorem assumes its conclusion.** The PNAS 2026 "Chemical Synthesis
  Turing Machine" defines its target set as molecules reachable by chemputation and proves
  reachability "by the definition of C"
  ([Cronin, Pagel and Sharma](https://doi.org/10.1073/pnas.2511080123)). Its useful parts
  are four primitives (add or remove matter, add or remove energy), mass balance as an
  invariant, and an error budget for long syntheses.
- **Static checks are shallow everywhere.** Every system checks syntax, declarations, and
  unit formats. Few check that a vessel is big enough or that the liquid exists; the 2018
  Chempiler only warned, and PyLabRobot's volume tracker is off by default. All of them
  use floats without error bounds.
- **Planners and LLMs are front ends, not compilers.** Retrosynthesis tools (AiZynthFinder,
  ASKCOS, Synthia) propose routes; reading tools (SynthReader, paragraph2actions) and LLM
  agents (CLAIRify, Coscientist, ChemCrow, ACRA) write procedures. All of them depend on a
  verifier downstream, and the best published verifiers still miss steps.
- **For Totum:** keep the procedure that gets checked finite and bounded, and use
  Python only to generate it; check amounts, mass balance, capacity and paths exactly or
  with bounds; and treat XDL, Opentrons, PyLabRobot, ORD and plain prose as printers, not
  dependencies. Details in [What Totum should take](#what-totum-should-take).

## The systems compared

"Maintained" is judged from the last release or commit, checked 2026-12-10.

| System | Year | Describes | Runs or compiles how | Licence or access | Maintained? | Link |
| --- | --- | --- | --- | --- | --- | --- |
| ChASM and Chempiler | 2018 | Pump and valve moves on a Chemputer | Interpreted against a GraphML rig | BSD-3-Clause | No: last push 2022-07 | [repo](https://github.com/croningp/ChemputerSoftware) |
| χDL / XDL | 2020 | Batch synthesis steps on abstract vessels | Compiled with a hardware graph to unit operations | Spec public; `xdl` AGPL-3.0; newer code on request | Public code frozen: tag 2.1.0, 2023-05-17 | [docs](https://croningroup.gitlab.io/chemputer/xdl/) |
| Chemify platform | 2022 | χDL plus route planning | Runs in Chemify's facilities | Proprietary | Yes: funding 2026-09 | [news](https://www.chemify.io/news) |
| Autoprotocol | 2014 (approx.) | Plate-based biology operations | JSON run by Transcriptic/Strateos cloud labs | Open spec; Python library | No: last release v10.3.0, 2023-04-25; cloud lab stopped 2023 | [autoprotocol.org](http://autoprotocol.org/) |
| BioCoder | 2010 | Molecular biology protocols | C++ library; prints English steps | Free download | No: 2010 research project | [paper](https://doi.org/10.1186/1754-1611-4-13) |
| Aquarium and Krill | 2021 (paper) | Lab workflows run by people | Ruby DSL renders instructions on tablets | MIT | Low: last commit 2024-02-22, last release v2.9.0 2021 | [repo](https://github.com/aquariumbio/aquarium) |
| Antha | 2014 (approx.) | Biology protocols with physical types | Go-based language compiled to liquid handlers | Was open source; now archived | No: archived | [archive](https://github.com/Synthace-archive/antha-releases) |
| Emerald Cloud Lab SLL | 2016 (patent filing) | Experiments as functions | Mathematica-based; run in ECL's lab | Proprietary service | Yes | [docs](https://www.emeraldcloudlab.com/documentation/functions/) |
| Opentrons Protocol API | 2017 (approx.) | Liquid handling on Opentrons robots | Python; simulator and robot | Apache-2.0 | Yes: PyPI 10.1.0, 2026-10-15; commits daily | [repo](https://github.com/Opentrons/opentrons) |
| PyLabRobot | 2023 (paper) | Liquid handlers, pumps, readers from many vendors | Python, async, hardware-agnostic backends | MIT | Yes: commit 2026-12-09 | [repo](https://github.com/PyLabRobot/pylabrobot) |
| LabOP (was PAML) | 2022 | Protocols and execution records | RDF; exports to Autoprotocol, Opentrons, paper | MIT | Low: last push 2024-10-07, release v1.0a2 2022 | [repo](https://github.com/Bioprotocols/labop) |
| SiLA 2 | 2019 (approx.) | Device commands and properties | gRPC over HTTP/2; Feature Definition Language | Open standard | Yes: Python `sila2` 0.14.0, 2025-12-01 | [sila-standard.com](https://sila-standard.com/standards/) |
| AnIML | 2004 (paper) | Analytical data | XML under ASTM E13.15 | Open | Unclear | [SiLA FAQ](https://sila-standard.com/faq/) |
| Open Reaction Database | 2021 | What was done in a reaction | Protocol Buffers schema and validators | Apache-2.0 schema; CC BY-SA data | Yes: schema v0.10.2, 2026-12-02 | [repo](https://github.com/open-reaction-database/ord-schema) |
| Pistoia UDM | 2017 (donated) | Reaction data exchange | XML schema | MIT | No: version 6.0 (2020); repo last push 2021-09 | [repo](https://github.com/PistoiaAlliance/UDM) |
| Reaction SPL | 2022 | Reactions and processes in an FDA label standard | XML; maps XDL steps to `processStep` | Public standard extension | Unclear | [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9189732/) |
| SynthReader | 2020 | Prose to XDL | 16,582 rule patterns | Within ChemIDE | Not separately | [Mehr et al.](https://doi.org/10.1126/science.abc2986) |
| paragraph2actions | 2020 | Prose to action sequences | Transformer model | MIT | No: last push 2023-10 | [repo](https://github.com/rxn4chemistry/paragraph2actions) |
| ChemOS / ChemOS 2.0 | 2018 / 2024 | Self-driving lab orchestration | Python; SiLA 2 devices | Code public, licence unclear | Low: ChemOS 2.0 last push 2024-04 | [ChemOS 2.0](https://doi.org/10.1016/j.matt.2024.04.022) |
| Bluesky | 2019 | Experiment plans and data documents | Python generators run by a RunEngine | BSD-3-Clause | Yes: v1.16.0, 2026-10-29 | [repo](https://github.com/bluesky/bluesky) |
| MADSci | 2025 (approx.) | Argonne self-driving lab workflows | Python services | See repo | Yes: v0.8.1, 2026-10-01 | [repo](https://github.com/AD-SDL/MADSci) |
| AiZynthFinder | 2020 | Retrosynthetic routes | MCTS over reaction templates | MIT | Yes: v4.4.1, 2025-12-09 | [repo](https://github.com/MolecularAI/aizynthfinder) |
| ASKCOS | 2016 | Routes, conditions, outcomes | Template and template-free models, MCTS and Retro* | Open source (v2 repo; legacy archived) | Yes: Acc. Chem. Res. 2025 | [paper](https://doi.org/10.1021/acs.accounts.5c00155) |
| Synthia (Chematica) | 2012 (approx.) | Routes from hand-coded rules | Expert rules and search | Commercial | Yes, as a product | [Klucznik et al.](https://doi.org/10.1016/j.chempr.2018.02.002) |
| CLAIRify | 2023 | Prose to XDL | LLM plus a rule-based verifier, iterated | MIT | Low: last push 2024-12 | [paper](https://doi.org/10.1007/s10514-023-10136-2) |
| Coscientist | 2023 | Experiments via web search, code and robots | GPT-4 planner writing Opentrons and SLL code | Code public, licence unclear | Low: last push 2025-08 | [paper](https://doi.org/10.1038/s41586-023-06792-0) |
| ChemCrow | 2023 | Chemistry tasks with expert tools | LLM agent; safety tools | MIT (public subset) | No: last release 2024-03 | [paper](https://doi.org/10.1038/s42256-024-00832-8) |
| ACRA | 2026 | Literature to χDL, checked and run | LLM agents with parser, judge and simulator | Paper | New | [paper](https://doi.org/10.1038/s42004-026-01993-w) |

Years marked "approx." could not be pinned to a first release. The Chematica paper by
Klucznik et al. was checked against Crossref but not opened.
"CRESS" from the brief could not be identified as a chemistry or lab automation language
after a search, so it is left out.

## Chemputer and χDL

The full account, with code, the theory papers, reproduction, Chemify and criticism, is in
[`xdl-and-chemputation.md`](xdl-and-chemputation.md). In brief:

- **Idea.** Batch synthesis reduces to a few unit operations on vessels. Write the
  procedure against abstract vessels; describe the rig as a graph; compile one onto the
  other. Cronin: "As long as I can solve the problem on the graph with these unit
  operations and you have the resources available, it compile, chem piles"
  ([Lex Fridman #269, 192:50](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r)).
- **Sample.** From the XDL documentation's iteration page:

  ```xml
  <Repeat my_reagent.role="solvent" rx_vessel.type="reactor">
     <Add reagent="my_reagent" vessel="rx_vessel"/>
  </Repeat>
  ```

  Source: [Iteration with Repeat](https://croningroup.gitlab.io/chemputer/xdl/standard/iteration_with_repeat.html).
- **Got right.** Separating the procedure from the rig. A stateful model of what is in each
  vessel. Steps that expand into trees of hardware operations, with cleaning inserted
  automatically. Relative amounts (`2 eq`) resolved at compile time, so one blueprint makes
  three catalysts without editing numbers
  ([Šiaučiulis et al. 2024](https://doi.org/10.1038/s41467-024-54238-6)).
- **Stopped.** XML is verbose and its values are strings that become floats. The open code
  froze in 2023. Capacity checks are not in the public compiler. Monitoring loops are
  unbounded. Independent replication is limited to one co-authoring lab and one other group.

## Protocol languages from biology and cloud labs

These came first and solved the same problem for plates and pipettes. Totum should learn
from them even though biology is outside its library
([ADR 3](../../adr/0003-describe-the-physical-world.md)).

### BioCoder (2010)

A C++ library in which "protocols written in the language should not depend on the setup of
any given laboratory", and which prints the program back as English. Over 65 protocols were
written; an intern who had never done plant work ran the most complex, a week-long cloning
protocol, from the BioCoder output "as her only reference", with a result judged comparable
to earlier interns ([Ananthanarayanan and Thies](https://doi.org/10.1186/1754-1611-4-13)).
Automation was not demonstrated. **Lesson:** embed, borrow the host language's control flow,
and print the result for people. Totum already embeds in Python for the same reasons
([ADR 2](../../adr/0002-embed-the-language-in-python.md)).

### Autoprotocol (Transcriptic, then Strateos)

A JSON format for plate operations run in a remote robotic lab. The Python library builds it:

```python
p = Protocol()
plate = p.ref("test pcr plate", id=None, cont_type="96-pcr", discard=True)
p.seal(ref=plate, type="foil", mode="thermal", temperature="165:celsius", duration="1.5:seconds")
```

Source: [autoprotocol-python README](https://github.com/autoprotocol/autoprotocol-python).
Quantities are strings with units, which suits exact arithmetic. Strateos announced a move
away from operating its own cloud labs in April 2023
([press release](https://www.businesswire.com/news/home/20230418006219/en/Strateos-Announces-Strategic-Shift-to-Focus-on-Customer-Demand-for-On-Site-Cloud-Labs)),
and a PNAS news feature says it "folded"
([Adam 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11046582/)). **Lesson:** a language
tied to one company's lab dies with the lab.

### Aquarium and Krill

Aquarium runs protocols with people, not robots: Krill, a Ruby DSL, renders step-by-step
instructions on a tablet, computing volumes from concentrations, while a dataflow language
(AWL) wires protocols into workflows. At least eight groups ran their own servers
([Vrana et al. 2021](https://doi.org/10.1093/synbio/ysab006)). **Lesson:** a protocol
language is useful before any robot exists, if it computes the numbers and records what
happened.

### Antha and Emerald Cloud Lab's SLL

Antha embedded "physical entities ... in a type system alongside the more traditional
computational types" ([Sadowski 2016 abstract](https://biosynsys2016.sciencesconf.org/113342/113342.pdf)).
Its release repository is archived, and its Go package was last published in 2019.
Emerald Cloud Lab's Symbolic Lab Language, built on Mathematica, resolves every option of
an experiment before it runs and offers a `ValidExperiment...Q` function for each experiment type
([ECL guide](https://www.emeraldcloudlab.com/guides/validatingexperiments)). **Lesson:** "type
system for physical things" was a slogan; resolve-and-validate before submission is the part
that works.

### Opentrons and PyLabRobot

Plain Python libraries for liquid handlers. An Opentrons protocol:

```python
def run(protocol: protocol_api.ProtocolContext):
    tips = protocol.load_labware("opentrons_96_tiprack_300ul", 1)
    reservoir = protocol.load_labware("nest_12_reservoir_15ml", 2)
    plate = protocol.load_labware("nest_96_wellplate_200ul_flat", 3)
    left_pipette = protocol.load_instrument("p300_single_gen2", "left", tip_racks=[tips])
    left_pipette.transfer(100, reservoir["A1"], plate.wells())
```

Source: `api/docs/v2/example_protocols/dilution_tutorial.py` in
[Opentrons/opentrons](https://github.com/Opentrons/opentrons), shortened. Volumes are bare
numbers in µL. PyLabRobot is hardware-agnostic across vendors and has a `VolumeTracker` that
raises `TooLittleLiquidError` and `TooLittleVolumeError`, but tracking is disabled unless
switched on (`volume_tracking_enabled = False` in `pylabrobot/resources/volume_tracker.py`;
[Wierenga et al. 2023](https://doi.org/10.1016/j.device.2023.100111)). Both are what LLM
agents target most, because they are Python. **Lesson:** capacity checking is easy to
implement and easy to leave off.

### LabOP

Built "on a foundation of UML, Autoprotocol, Aquarium, SBOL RDF, and the Provenance
Ontology", LabOP stores protocols and records of their execution as linked data and exports
to paper, Autoprotocol or Opentrons ([Bartley et al. 2023](https://doi.org/10.1145/3604568)).
Activity has slowed since 2024. **Lesson:** keep the record of what happened next to the
plan; the ontology machinery is a heavy price for it.

## Device and data standards

- **SiLA 2** standardises how software talks to instruments: features made of commands and
  properties, described in an XML Feature Definition Language, over gRPC
  ([SiLA](https://sila-standard.com/standards/)). ChemOS 2.0 uses it for every device
  ([Sim et al. 2024](https://doi.org/10.1016/j.matt.2024.04.022)). It is below the level
  Totum works at; a backend would target a protocol language, which targets SiLA.
- **AnIML** is an XML format for analytical data developed under ASTM E13.15; SiLA
  recommends it for results ([SiLA FAQ](https://sila-standard.com/faq/)). Its formal
  standard status was not verified.
- **Open Reaction Database.** A Protocol Buffers schema with inputs, setup, conditions,
  notes, observations, workups, outcomes and provenance. It is "descriptive, rather than
  prescriptive": it records what was done, not instructions for a robot. Validators require,
  for example, an amount for every input and warn on percentages written as fractions
  ([Kearnes et al. 2021](https://doi.org/10.1021/jacs.1c09820);
  [schema docs](https://docs.open-reaction-database.org/en/latest/schema.html)). It is the
  natural archive for a Totum procedure's results.
- **UDM** (Pistoia Alliance), version 6.0 of 2020, MIT since 2021: a reaction-data exchange
  format with QUDT units and Allotrope vocabularies
  ([Pistoia](https://pistoiaalliance.org/project/unified-data-model/)). Industry exchange,
  not execution.

## Reading procedures from prose

- **SynthReader** (2020) turns prose into XDL with 16,582 patterns and a naive Bayes
  classifier for reagent names; the paper warns its output "cannot be blindly trusted"
  ([Mehr et al.](https://doi.org/10.1126/science.abc2986)).
- **paragraph2actions** (IBM RXN, 2020) is a transformer trained on text from patents
  (Pistachio data). It gets the whole
  action sequence exactly right for 60.8% of test sentences, and 90% right for 71.3%
  ([Vaucher et al.](https://doi.org/10.1038/s41467-020-17266-6)). Its output looks like
  `STIR for 10 minutes at 5 °C; FILTER keep filtrate; DRYSOLUTION over sodium sulfate.`
  ([README](https://github.com/rxn4chemistry/paragraph2actions)).

**Lesson:** extraction is about 60% exact per sentence. Anything read from prose has to go
through a checker and a person.

## Self-driving lab orchestration

ChemOS ([Roch et al. 2020](https://doi.org/10.1371/journal.pone.0229862)) and ChemOS 2.0
treat the lab as an operating system: planners propose experiments, a workflow manager
schedules them, SiLA 2 servers drive instruments. Bluesky, from the NSLS-II synchrotron,
writes plans as Python generators run by a `RunEngine` that emits schema-described documents
(start, descriptor, event, stop) for every run
([docs](https://nsls-ii.github.io/bluesky/documents.html);
[Allan et al. 2019](https://doi.org/10.1080/08940886.2019.1608121)). MADSci, from Argonne, is
the format PRISM targets ([Hsu et al. 2026](https://doi.org/10.1039/d6dd00004e)). These
solve scheduling, device control and data capture. None checks the chemistry. **Lesson:**
Bluesky's split between a plan (a generator of messages) and the engine that runs it is a
clean model for a Totum procedure: a value that can be inspected and checked before any
engine sees it.

## Retrosynthesis planners as compilers

A retrosynthesis planner compiles a target molecule into a route, as a compiler lowers a
program. The analogy holds for the search and breaks at the output: a route is a list of
reactions, not a procedure, and nothing in it is checked against hardware.

- **AiZynthFinder** runs a Monte Carlo tree search that applies reaction templates chosen by
  a neural network until all leaves are purchasable. The public USPTO model has about 45,500
  templates; it finds routes to purchasable starting materials for 71% of a ChEMBL set
  ([Genheden et al. 2020](https://doi.org/10.1186/s13321-020-00472-1);
  [AiZynthFinder 4.0](https://pmc.ncbi.nlm.nih.gov/articles/PMC11112899/)).
- **ASKCOS** combines four one-step models, MCTS and Retro* search, condition recommendation
  and outcome prediction, and "has assisted hundreds of ... chemists"
  ([Tu et al. 2025](https://doi.org/10.1021/acs.accounts.5c00155)).
- **Synthia** (formerly Chematica) uses "an extensive reaction rule database hand-encoded by
  expert synthetic chemists" and is commercial
  ([Blackshaw et al. 2025](https://pubs.acs.org/doi/10.1021/acs.jcim.5c00417)).
- **Reaction templates** are graph-rewrite rules, usually written as reaction SMARTS and
  extracted from data with RDChiral, which ASKCOS and AiZynthFinder both use. They are the
  closest thing chemistry has to a rewriting language for molecules; the
  [`reaction-networks/`](../reaction-networks/README.md) and
  [`molecules/`](../molecules/README.md) pages are the place to go deeper.

An OPCW working group heard a case study in which six such tools proposed routes to
scheduled precursors; of the routes tried in the lab, some worked and others failed "due to
a lack of reproducibility, low technical standards, or incorrect AI suggestions"
([SAB-40/WP.4](https://www.opcw.org/sites/default/files/documents/2025/12/sab-40-wp04%28e%29.pdf)).
That is a fair summary of planner reliability in general. Predicting which reactions happen
is out of scope for Totum ([ROADMAP](../../../ROADMAP.md)), so planners are inputs to
check, not features to build.

## LLM agents that write lab procedures

| System | What it writes | How it is checked | Result |
| --- | --- | --- | --- |
| CLAIRify (2023) | XDL from prose | Rule-based verifier: XML, allowed tags, required properties, declared hardware and reagents; errors fed back to the LLM | A plan for 97% of 108 procedures vs 85% for SynthReader; experts preferred it 75 times to 13 ([Yoshikawa et al.](https://doi.org/10.1007/s10514-023-10136-2)) |
| Coscientist (2023) | Opentrons Python and ECL SLL | Code run, errors fed back | Optimised Pd-catalysed couplings ([Boiko et al.](https://doi.org/10.1038/s41586-023-06792-0)) |
| ChemCrow (2023-24) | Plans and RoboRXN procedures | Tools, including safety checks | Mixed; public code excludes planning and execution ([Bran et al.](https://doi.org/10.1038/s42256-024-00832-8)) |
| ACRA (2026) | χDL from papers | Parser, LLM judge for missing steps, hardware simulation | 99.33% valid χDL, 94.67% passing all checks on 150 procedures; six syntheses run ([Pagel et al.](https://doi.org/10.1038/s42004-026-01993-w)) |
| AutoLabs (2026) | Liquid-handler files | Self-correction and tools for stoichiometry | F1 above 0.89 on hard tasks ([Panapitiya et al.](https://doi.org/10.1038/s41598-026-45593-z)) |
| PRISM (2026) | MADSci protocols | Digital twin in Omniverse | Weaker models passed simulation while omitting a needed step ([Hsu et al.](https://doi.org/10.1039/d6dd00004e)) |

CLAIRify's own description of its verifier is the key line: it "works as a syntax checker
and static analyzer", and "semantic understanding is beyond the ability of a rule-based
system". The trend from 2023 to 2026 is more checking stages, each catching what the last
missed. **Lesson:** the agent is only as safe as the checker behind it, so the checker is
the product. That is exactly Totum's position.

## What Totum should take

Each item points to its evidence. Syntax is a proposal, not a feature; see
[`static-checks.md`](static-checks.md) for a fuller sketch.

1. **Separate procedure from hardware, as XDL does.** A procedure names abstract vessels; a
   hardware description is a separate program; a check decides whether one fits the other.
   Evidence: the same rufinamide code ran on two differently wired rigs (2019), and the same
   χDL ran on four platforms (2024).
2. **Keep the checked procedure finite.** Let Python generate procedures (loops,
   blueprints, scaling); make the procedure itself a finite tree whose loops carry a maximum
   and whose branches are both checked. Evidence: XDL's unbounded `Repeat` and its Turing
   completeness put capacity beyond any static check; BioCoder borrowed C++ control flow in
   the same way. Do not copy "Turing complete" as a goal.
3. **Check what is decidable, exactly or with bounds.** Units, element balance, amounts from
   equivalents, mass balance across the whole procedure, liquid available, vessel capacity,
   device ranges, transfer paths. Evidence: every surveyed system does a subset, as floats,
   often as warnings. Totum's exact numbers and error bounds
   ([ADR 4](../../adr/0004-bound-the-error-of-inexact-numbers.md)) are a real advantage
   here, because a capacity check near the limit should refuse to answer rather than round.
4. **State the volume rule.** Mixing volumes are not additive. A capacity check must either
   assume a conservative bound or use a stated `@law` with its range. No surveyed system says
   which it does.
5. **Make mass balance a checked theorem, not an axiom.** The PNAS 2026 machine takes
   conservation of matter as an axiom. Totum already checks it for reactions
   (`conserved`); extending it to inputs, products and waste of a procedure is the natural
   next step.
6. **Print to other systems; depend on none.** XDL (values are unit strings, which Totum
   can write exactly), Opentrons and PyLabRobot (Python source), ORD (Protocol Buffers text
   format), and plain readable prose. Evidence: BioCoder's printed English was usable by a novice;
   Autoprotocol died with its lab. The XDL library is AGPL-3.0 and could not be a
   dependency anyway.
7. **Record what happened.** Bluesky's documents and LabOP's execution records show the
   value of keeping a trace next to the plan. A Totum procedure that ran should produce an
   ORD record.
8. **Put screening at the boundary.** Screening a target against controlled-substance lists
   belongs where a procedure is emitted for a machine, as a replaceable component, not in the
   checker of laws. Evidence: ChemCrow and the OPCW recommendations; see
   [`static-checks.md`](static-checks.md#safety-and-dual-use-at-policy-level).

What not to copy:

- **XML as the source language.** XDL needed ChemIDE so chemists did not have to write it.
  Totum's variables-not-strings design ([ADR 5](../../adr/0005-build-chemistry-from-variables.md))
  is the better starting point.
- **Floats for amounts.** XDL, Opentrons and PyLabRobot all use them.
- **Warnings for physical violations.** An overfilled flask is an error.
- **Universality claims.** Totum's library already says where each law holds; a
  procedure layer should say what it has checked and nothing more.

Conflicts with current rules: a procedure and hardware layer is not a law, so it fits
neither "laws belong in `src/lib/`" nor the bar for new language words without an ADR.
ADR 3 keeps biology out, which excludes the protocol languages' domain but not their
lessons. Emitting other formats needs no dependency; validating against their schemas
would.

## Open questions

- **Where does the layer live?** Is `vessel` a language word, or is hardware a library
  program with a row on the map? Neither fits the current rules cleanly.
- **How should mixing volumes be bounded?** A conservative rule is easy but may reject real
  procedures; a law of mixing needs data most solvents lack.
- **Can a procedure be checked against a reaction?** Totum can check that a reaction
  balances, and could check that a procedure's inputs and outputs balance. Linking the two,
  showing that the procedure carries out that reaction, needs a model of what happens in the
  flask, which nobody has.
- **What does a branch on a measurement mean for a theorem?** Checking both arms bounds
  the physical risk, but a theorem about the product then depends on which arm ran.
- **Is χDL still an open standard?** The public code froze in 2023 and the company version
  is proprietary. Targeting it may mean targeting a dialect nobody runs.
- **How much does abstraction cost in reproducibility?** Canty and Abolhasani argue that two
  implementations of `HeatChill` can give different chemistry
  ([2024](https://doi.org/10.1038/s44160-024-00649-8)). No study has measured it.
- **Who owns screening data?** Controlled-substance lists change and differ by country.

## Sources

Papers on the Chemputer and χDL (full text read unless noted):

- Steiner et al., "Organic synthesis in a modular robotic system driven by a chemical
  programming language", Science 363, eaav2211 (2019), [doi:10.1126/science.aav2211](https://doi.org/10.1126/science.aav2211)
- Mehr et al., "A universal system for digitization and automatic execution of the chemical
  synthesis literature", Science 370, 101 (2020), [doi:10.1126/science.abc2986](https://doi.org/10.1126/science.abc2986)
- Hammer et al., "Chemputation and the standardization of chemical informatics", JACS Au 1,
  1572 (2021), [doi:10.1021/jacsau.1c00303](https://doi.org/10.1021/jacsau.1c00303) (excerpt only)
- Rohrbach et al., "Digitization and validation of a chemical synthesis literature database
  in the ChemPU", Science 377, 172 (2022), [doi:10.1126/science.abo0058](https://doi.org/10.1126/science.abo0058)
- Rauschen et al., "Universal chemical programming language for robotic synthesis
  repeatability", Nat. Synth. 3, 488 (2024), [doi:10.1038/s44160-023-00473-6](https://doi.org/10.1038/s44160-023-00473-6) (abstract and back matter)
- Šiaučiulis et al., "Reaction blueprints and logical control flow for parallelized chiral
  synthesis in the Chemputer", Nat. Commun. (2024), [doi:10.1038/s41467-024-54238-6](https://doi.org/10.1038/s41467-024-54238-6)
- Gahler et al., "Achieving operational universality through a Turing complete Chemputer",
  JACS Au 6, 460 (2026), [doi:10.1021/jacsau.5c01382](https://doi.org/10.1021/jacsau.5c01382)
- Cronin, Pagel and Sharma, "Chemputer and chemputation: a universal chemical compound
  synthesis machine", PNAS 123, e2511080123 (2026), [doi:10.1073/pnas.2511080123](https://doi.org/10.1073/pnas.2511080123)
- Pagel, Jirásek and Cronin, "Verification and execution of the scientific literature via
  chemputation augmented by large language models", Commun. Chem. 9, 191 (2026),
  [doi:10.1038/s42004-026-01993-w](https://doi.org/10.1038/s42004-026-01993-w) (excerpts and peer review file)
- Canty and Abolhasani, "Reproducibility in automated chemistry laboratories using computer
  science abstractions", Nat. Synth. (2024), [doi:10.1038/s44160-024-00649-8](https://doi.org/10.1038/s44160-024-00649-8) (abstract)

Specifications and code:

- XDL documentation and standard, [croningroup.gitlab.io/chemputer/xdl](https://croningroup.gitlab.io/chemputer/xdl/); source at [gitlab.com/croningroup/chemputer/xdl](https://gitlab.com/croningroup/chemputer/xdl), tag 2.1.0
- ChemputerSoftware, [github.com/croningp/ChemputerSoftware](https://github.com/croningp/ChemputerSoftware)
- Autoprotocol, [autoprotocol.org](http://autoprotocol.org/) and [autoprotocol-python](https://github.com/autoprotocol/autoprotocol-python)
- Opentrons, [github.com/Opentrons/opentrons](https://github.com/Opentrons/opentrons); PyLabRobot, [github.com/PyLabRobot/pylabrobot](https://github.com/PyLabRobot/pylabrobot)
- LabOP, [github.com/Bioprotocols/labop](https://github.com/Bioprotocols/labop); Aquarium, [github.com/aquariumbio/aquarium](https://github.com/aquariumbio/aquarium)
- SiLA 2, [sila-standard.com](https://sila-standard.com/standards/); ORD schema, [docs.open-reaction-database.org](https://docs.open-reaction-database.org/en/latest/schema.html)
- paragraph2actions, [github.com/rxn4chemistry/paragraph2actions](https://github.com/rxn4chemistry/paragraph2actions); Bluesky, [github.com/bluesky/bluesky](https://github.com/bluesky/bluesky)

Other papers:

- Ananthanarayanan and Thies, "BioCoder", J. Biol. Eng. 4, 13 (2010), [doi:10.1186/1754-1611-4-13](https://doi.org/10.1186/1754-1611-4-13)
- Vrana et al., "Aquarium", Synth. Biol. 6, ysab006 (2021), [doi:10.1093/synbio/ysab006](https://doi.org/10.1093/synbio/ysab006)
- Bartley et al., "Building an open representation for biological protocols", ACM JETC 19 (2023), [doi:10.1145/3604568](https://doi.org/10.1145/3604568) (abstract)
- Wierenga et al., "PyLabRobot", Device 1, 100111 (2023), [doi:10.1016/j.device.2023.100111](https://doi.org/10.1016/j.device.2023.100111) (not opened; cited from the README and a reference list)
- Kearnes et al., "The Open Reaction Database", JACS 143, 18820 (2021), [doi:10.1021/jacs.1c09820](https://doi.org/10.1021/jacs.1c09820)
- Vaucher et al., "Automated extraction of chemical synthesis actions from experimental procedures", Nat. Commun. 11 (2020), [doi:10.1038/s41467-020-17266-6](https://doi.org/10.1038/s41467-020-17266-6)
- Roch et al., "ChemOS", PLoS ONE 15, e0229862 (2020), [doi:10.1371/journal.pone.0229862](https://doi.org/10.1371/journal.pone.0229862); Sim et al., "ChemOS 2.0", Matter (2024), [doi:10.1016/j.matt.2024.04.022](https://doi.org/10.1016/j.matt.2024.04.022)
- Allan et al., "Bluesky's ahead", Synchrotron Radiat. News 32 (2019), [doi:10.1080/08940886.2019.1608121](https://doi.org/10.1080/08940886.2019.1608121) (abstract)
- Genheden et al., "AiZynthFinder", J. Cheminform. 12, 70 (2020), [doi:10.1186/s13321-020-00472-1](https://doi.org/10.1186/s13321-020-00472-1); Saigiridharan et al., "AiZynthFinder 4.0", J. Cheminform. 16, 57 (2024), [PMC11112899](https://pmc.ncbi.nlm.nih.gov/articles/PMC11112899/)
- Tu et al., "ASKCOS: open-source, data-driven synthesis planning", Acc. Chem. Res. 58, 1764 (2025), [doi:10.1021/acs.accounts.5c00155](https://doi.org/10.1021/acs.accounts.5c00155) (abstract and arXiv [2501.01835](https://arxiv.org/abs/2501.01835))
- Yoshikawa et al., "Large language models for chemistry robotics", Auton. Robots (2023), [doi:10.1007/s10514-023-10136-2](https://doi.org/10.1007/s10514-023-10136-2)
- Boiko et al., "Autonomous chemical research with large language models", Nature 624, 570 (2023), [doi:10.1038/s41586-023-06792-0](https://doi.org/10.1038/s41586-023-06792-0) (excerpts)
- Bran et al., "Augmenting large language models with chemistry tools", Nat. Mach. Intell. (2024), [doi:10.1038/s42256-024-00832-8](https://doi.org/10.1038/s42256-024-00832-8)
- Panapitiya et al., "AutoLabs", Sci. Rep. (2026), [doi:10.1038/s41598-026-45593-z](https://doi.org/10.1038/s41598-026-45593-z) (abstract)
- Hsu et al., "PRISM", Digital Discovery (2026), [doi:10.1039/d6dd00004e](https://doi.org/10.1039/d6dd00004e) (excerpts)
- Schadow et al., "Reaction SPL", (2022), [PMC9189732](https://pmc.ncbi.nlm.nih.gov/articles/PMC9189732/) (excerpts)

Policy:

- OPCW SAB Temporary Working Group on AI, final report (2026), [PDF](https://www.opcw.org/sites/default/files/documents/2026/03/Final%20Report%20of%20the%20SAB%27s%20TWG%20on%20AI%20FINAL%20VERSION.pdf); SAB-40/WP.4 (2025), [PDF](https://www.opcw.org/sites/default/files/documents/2025/12/sab-40-wp04%28e%29.pdf)
- Lee et al., "Documenting cloud labs", RAND PE-A3851-1 (2025), [rand.org](https://www.rand.org/pubs/perspectives/PEA3851-1.html)

Interview, for attribution only: Lex Fridman Podcast #269 with Lee Cronin, transcript with
timestamps at [exa.ai](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r). The
[podcastshelf transcript](https://podcastshelf.com/en/podcasts/lex-fridman/lee-cronin/transcript)
was tried but its text ends near 2:09:00, before the relevant section.
