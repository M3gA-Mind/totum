# XDL, the Chemputer, and chemputation

This page covers Lee Cronin's programme in depth: the hardware, the language, the compiler,
the theory papers, the company, what others have reproduced, and the criticism. The summary
and the comparison with other systems are in [`README.md`](README.md). The design question
of what a compiler can check before a synthesis runs is in
[`static-checks.md`](static-checks.md).

## Timeline

| Year | Step | Source |
| --- | --- | --- |
| 2018-19 | First Chemputer. ChASM scripts run by the Chempiler on a GraphML hardware graph. Three drugs made | [Steiner et al., Science 2019](https://doi.org/10.1126/science.aav2211) |
| 2020 | XDL as a hardware-independent language, SynthReader to read prose, ChemIDE to edit, 12 literature procedures run | [Mehr et al., Science 2020](https://doi.org/10.1126/science.abc2986) |
| 2021 | Many reaction classes on one machine; standards paper | [Angelone et al., Nat. Chem. 2021](https://doi.org/10.1038/s41557-020-00596-9); [Hammer et al., JACS Au 2021](https://pubs.acs.org/doi/10.1021/jacsau.1c00303) |
| 2022 | Database of 103 χDL procedures, 53 validated on hardware | [Rohrbach et al., Science 2022](https://doi.org/10.1126/science.abo0058) |
| 2022-23 | XDL 2.0 and 2.1: parallel queues, blueprints, iteration, monitoring loops | [xdl repository](https://gitlab.com/croningroup/chemputer/xdl), tag `2.1.0`, 2023-05-17 |
| 2024 | Same χDL run on four platforms in two labs | [Rauschen et al., Nat. Synth. 2024](https://doi.org/10.1038/s44160-023-00473-6) |
| 2024 | Blueprints, queues and pattern-matched loops published with a chiral catalyst case study | [Šiaučiulis et al., Nat. Commun. 2024](https://doi.org/10.1038/s41467-024-54238-6) |
| 2024-26 | "Chemical Synthesis Turing Machine" and universality theory (arXiv 2024, PNAS 2026) | [Cronin, Pagel and Sharma, PNAS 2026](https://doi.org/10.1073/pnas.2511080123) |
| 2025-26 | Conditional execution and a `Measure` step; Turing completeness demonstrated with vials | [Gahler et al., JACS Au 2026](https://doi.org/10.1021/jacsau.5c01382) |
| 2026 | LLM agents translate literature to χDL and check it in simulation | [Pagel, Jirásek and Cronin, Commun. Chem. 2026](https://doi.org/10.1038/s42004-026-01993-w) |
| 2022-26 | Chemify spin-out, Chemifarm in Glasgow, about £110 million raised | see [Chemify](#chemify) below |

Only a search excerpt of the 2021 standards paper was read; its DOI was checked against
Crossref.

## The 2019 Chemputer

The first paper set the architecture that everything since has kept
([Steiner et al. 2019](https://doi.org/10.1126/science.aav2211); full text read from the
[author copy](https://www.chem.gla.ac.uk/cronin/images/pubs/387-Steiner-ScienceJan19.full.pdf)).

- **Hardware.** A "fluidic backbone" of syringe pumps and six-way valves connects modules:
  a reactor, a jacketed filter, a liquid-liquid separator with a conductivity sensor, and a
  rotary evaporator. The backbone moves liquid between any two modules and is flushed with
  solvent between steps.
- **Batch, not flow.** In the interview Cronin says others had digitised chemistry in flow,
  where "flow is continuous, and there are infinities everywhere", and that he chose batch
  ([Lex Fridman #269, about 181:00](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r)).
- **The graph.** The physical rig is described as a GraphML graph: nodes are modules,
  vessels and valves, edges are tubes. The Chempiler finds a path through the graph for
  each movement of liquid.
- **ChASM.** Procedures were written in a low-level "chemical assembly" language with
  `MOVE`, `HEAT`, `STIR` and similar statements. The released scripts
  ([ChemputerSoftware](https://github.com/croningp/ChemputerSoftware), BSD-3-Clause, last
  push 2022-07) include `nytol.chasm`, `rufinamide.chasm` and `sildenafil.chasm`.

A cleaning routine from that repository shows the level of the code:

```text
DEF clean_hose(volume_washing_hose, part_backbone_used){
    S MOVE(flask_ether, waste_reagents_1, 2, default_speed_fast, default_speed_fast);
    S MOVE(flask_water, part_backbone_used, volume_washing_hose, default_speed_fast, default_speed_slow);
    S MOVE(part_backbone_used, waste_reagents_1, 40); #dries backbone a bit
}
```

Source: `experiments/ChASM/nytol.chasm` in
[croningp/ChemputerSoftware](https://github.com/croningp/ChemputerSoftware), shortened.

The paper reports diphenhydramine hydrochloride in 58% over four steps (68% by hand),
rufinamide in 46% (38% by hand), and sildenafil in 44%, with run times of 77, 38 and 102
hours. The same rufinamide ChASM file ran on a second rig wired differently and gave 44%
([author copy](https://www.chem.gla.ac.uk/cronin/images/pubs/387-Steiner-ScienceJan19.full.pdf)).

In the interview Cronin lists the first three molecules as "Nitol, a sleeping drug,
ropinirole, anesthesia, and Viagra"
([182:13](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r)). The paper says
rufinamide, an anticonvulsant, not ropinirole. Quote the paper, not the interview.

### What the 2019 checker did about capacity

The Chempiler tracked the volume in each vessel and knew its maximum. When a `MOVE` would
overfill the target or withdraw more than the source held, it logged a warning and carried
on:

```python
if volume > (target_max_volume - target_volume):
    self.logger.warning(
        "Warning! MOVE instruction ({0}mL) overfills the target ({1}mL left)!".format(
            volume, (target_max_volume - target_volume)
        )
    )
```

Source: `platform_server/tools/module_execution/pump_execution.py` in
[ChemputerSoftware](https://github.com/croningp/ChemputerSoftware). So the information for
a capacity check existed from the start, but the check was a warning at run time, not an
error before it.

## XDL, the language

[Mehr et al. 2020](https://doi.org/10.1126/science.abc2986) (full text read) moved the
programming up a level. XDL ("kai-D-L", from χημία) is XML with three required sections:

- `Hardware`: abstract vessels, such as `reactor` or `filter`, not physical modules.
- `Reagents`: names and properties such as density, molecular weight, `solid`, and `role`.
- `Procedure`: steps such as `Add`, `Stir`, `HeatChill`, `Separate`, `Filter`,
  `Evaporate`, `Dry`.

The paper says 44 top-level steps were implemented by 2020. The published XDL 2.0 standard
lists 27 in its full step specification, grouped as liquid handling, stirring, temperature
control, inert gas, filtration, special and other
([full steps specification](https://croningroup.gitlab.io/chemputer/xdl/standard/full_steps_specification.html)),
and the library ships about 30 step templates (counted from `xdl/steps/templates/` in the
[repository](https://gitlab.com/croningroup/chemputer/xdl)).

A step is a name and properties. `Add` takes `vessel`, `reagent`, and one of `volume`,
`mass`, or `amount` (which accepts `g`, `mL`, `mmol` or `eq`), plus optional `dropwise`,
`time`, `stir`, `viscous` and a `purpose` from a fixed list such as `"neutralize"` or
`"dissolve"`
([spec](https://croningroup.gitlab.io/chemputer/xdl/standard/full_steps_specification.html)).

Three ideas in the 2020 paper matter most for Totum:

1. **A stateful model, not a list of actions.** The paper says XDL "is notable for also
   providing the necessary experimental context, a stateful model of hardware and
   associated chemicals at every point in time." That is what distinguishes it from a data
   format such as CML.
2. **Requirements are inferred from the procedure.** From the steps, the system derives the
   hardware it needs, "required hardware modules and their connectivity as well as any
   reagents and temperatures involved", and checks them against a template graph. "Any
   missing hardware modules or modules that do not meet the required specifications are
   reported."
3. **Steps expand into trees.** Each high-level step has "a decision tree that decides, on
   the basis of the parameters, which lower-level steps should be executed". The leaves are
   hardware operations. The compiler also inserts "implicit steps", chiefly cleaning the
   backbone, using "a series of chemical compatibility rules".

The paper also reported that SynthReader, a rule-based reader with 16,582 patterns, could
parse 523 of 559 *Organic Syntheses* procedures, and that about 60% of them need only the
six most basic modules. It is frank about its limits: "the output of any such algorithm
cannot be blindly trusted", and "the chemist is responsible for ensuring that the
experimental setup matches the hardware graph."

### The hardware graph

The graph is the chemputer's equivalent of a processor description. The documentation lists
the node classes and their valid ports: `ChemputerValve` (ports -1 to 5), `ChemputerPump`,
`ChemputerFlask` (whose `chemical` property says what it holds, or is empty for a buffer
flask), `ChemputerReactor`, `ChemputerSeparator` (`top`, `bottom`), `IKARV10` rotavap,
`ChemputerFilter`, vacuum sources, stirrers, hotplates, chillers, cartridges, and a
`ConductivitySensor` that may only sit next to the separator
([The Graph](https://croningroup.gitlab.io/chemputer/xdl/usage/the_graph.html)). Edges mean
flow of liquid, or for heaters and stirrers, which vessel they act on.

Cronin's own description: "the graph is equivalent to the ... processor firmware ... As
long as I can solve the problem on the graph with these unit operations and you have the
resources available, it compile, chem piles"
([191:33 to 192:50](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r)).

### Variables, loops, conditionals, blueprints

XDL grew structured programming in stages. Dates come from the repository's
[`NEWS.md`](https://gitlab.com/croningroup/chemputer/xdl/-/blob/master/NEWS.md), its tags,
and the papers.

- **Equivalents and parameters.** `amount="2 eq"` is resolved against a reference reagent
  and scale; `Parameter` elements carry typed values such as `type='time'`
  ([blueprints doc](https://croningroup.gitlab.io/chemputer/xdl/standard/xdl_blueprints.html)).
- **Counted loops.** `<Repeat repeats="3">` existed before XDL 1.0.
- **Pattern-matched loops (XDL 1.5).** `<Repeat my_reagent.solid="False">` runs its body
  once for each declared reagent that matches; several variables zip; nesting gives
  combinations ([Iteration with Repeat](https://croningroup.gitlab.io/chemputer/xdl/standard/iteration_with_repeat.html)).
- **Parallel queues (XDL 2.0).** A `queue` attribute puts steps in lanes. Steps in one lane
  run in order, lanes run concurrently, and only one step controls hardware at a time;
  hardware locks are acquired before each step ([`NEWS.md`](https://gitlab.com/croningroup/chemputer/xdl/-/blob/master/NEWS.md)).
- **Blueprints (XDL 2.0).** A `Blueprint` has its own `Hardware`, `Reagents`, `Parameters`
  and `Procedure`, and is called like a step with arguments. The paper calls them "a
  chemical analog to functions"
  ([Šiaučiulis et al. 2024](https://doi.org/10.1038/s41467-024-54238-6)).
- **Monitoring loops (beta).** A `Repeat` without a count runs until a monitor step reports
  `DONE`, for example adding acid until pH is below 3. Only temperature and pH were
  supported ([Monitoring with Repeat](https://croningroup.gitlab.io/chemputer/xdl/standard/monitoring_with_repeat.html)).
- **Conditionals (2025-26).** A `Measure` step stores a Boolean under its `step_id`; any
  step can carry `condition="C"`, including Boolean combinations of stored results
  ([Gahler et al. 2026](https://doi.org/10.1021/jacsau.5c01382)).

A blueprint from the documentation:

```xml
<Blueprint id='Grignard'>
  <Hardware> <Component id='reactor' type='reactor'/> </Hardware>
  <Parameters> <Parameter id='reaction_temp' type='temp'/> </Parameters>
  <Reagents> <Reagent id='grignard_reagent'/> <Reagent id='carbonyl'/> </Reagents>
  <Procedure>
    <Add reagent='carbonyl' vessel='reactor' amount='2 eq'/>
    <Add reagent='grignard_reagent' vessel='reactor' amount='1 eq' time='5 min'/>
    <HeatChill vessel='reactor' temp='reaction_temp' time='reaction_time' stir='true'/>
  </Procedure>
</Blueprint>
```

Source: [XDL Blueprints](https://croningroup.gitlab.io/chemputer/xdl/standard/xdl_blueprints.html),
shortened. The 2024 paper reports that, because blueprints use relative stoichiometry,
"no calculations or hard-coded reagent addition mass or volume parameters had to be changed
between the runs" for three catalysts made in 58%, 77% and 46% yield over three steps.

### The compiler

Compilation in the open `xdl` package has three parts, read from the source of tag `2.1.0`:

- **Parsing and property limits.** Each property has a `PropLimit`, a regular expression or
  an enum, such as "a positive number followed by volume units". Values are then
  "sanitised" by "converting values to floats in standard units"
  (`xdl/utils/prop_limits.py`, `xdl/utils/sanitisation.py`).
- **Sanity checks per step.** `Add` checks, for example, that a solid has a mass, that a
  liquid has a volume or amount, that `amount` units are one of `g`, `mol`,
  `equivalents`, `mL`, and that a mass and a volume given together agree through the
  density (`xdl/steps/templates/add.py`).
- **Errors that stop compilation.** `XDLVesselNotDeclaredError`,
  `XDLReagentNotDeclaredError`, `XDLNoParameterValue`, `XDLMismatchedBlueprintID` and
  others (`xdl/errors.py`).

The platform half, `ChemputerXDL`, maps vessels onto the graph and expands steps. It is not
in the public repository. JACS Au 2026 says "the active development version of the software
can be made available to collaborators upon request", with a reference version on
[Zenodo](https://doi.org/10.5281/zenodo.6534009). Nothing in the public `xdl` package
tracks the volume in a vessel against its capacity (a search for `max_volume` and
`current_volume` finds nothing). Capacity checks, if they exist now, live in the
platform code, which could not be inspected.

## The theory papers

### Turing completeness (JACS Au 2026)

[Gahler, Thomas, Lach and Cronin](https://doi.org/10.1021/jacsau.5c01382) (full text read on
[PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12848720/); arXiv
[2502.02872](https://arxiv.org/abs/2502.02872)) argue in two directions:

- A Turing machine can simulate XDL, because a computer can, through XDL's "simulation
  mode".
- XDL can simulate a Turing machine. They build one from three pumps, five valves, rows of
  vials and a camera. Liquid colour is the alphabet (orange, blue, green, empty), eight
  vials are the tape, and blueprints `ReadState`, `ReadTape` and `LookUpTable` run inside a
  `Repeat` that exits on `HALT`. They run a 3-state busy beaver (writing six 1s, showing
  Σ(3) ≥ 6) and a 3-bit binary adder (101 + 011 = 1000).

What this shows, and what it does not:

- **It shows** that XDL with `Measure`, `condition`, unbounded `Repeat`, and nested
  blueprints can express arbitrary control flow driven by sensor readings. That matters:
  a reaction can be quenched when a colour or temperature says so, rather than after a
  fixed time.
- **It does not show unbounded memory.** The tape is eight vials. The paper concedes that a
  physical machine is bounded and argues that vessels can be washed and reused. Reuse lets
  a fixed rig revisit cells; it does not add cells. Strictly, a fixed rig is a finite-state
  machine, like every physical computer. An outside reader makes the same point: "χDL has
  no way to request more storage (i.e. more vials), so each program is bounded by the rig
  it's written for" ([Raman, 2026 blog](https://vasuraman.substack.com/p/how-lab-science-actually-gets-done)).
- **It says nothing about chemistry.** The demonstration computes with coloured water.
  Turing completeness is a property of the control language; any general-purpose language
  already has it. PyLabRobot advertises "Turing-complete protocols that include feedback
  loops" simply because protocols are Python
  ([README](https://github.com/PyLabRobot/pylabrobot)). Whether a machine can make a given
  molecule is a different question, taken up by the PNAS paper.
- **It makes static checking harder, not easier.** The paper itself notes that XDL now
  inherits the halting problem. In the interview Cronin says the language is "gonna be a
  Turing complete language, actually, which is kind of cool, which means it's formally
  verifiable" ([183:00 to 183:44](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r)).
  The implication runs the other way. By Rice's theorem, no checker can decide a non-trivial
  property, such as "never overfills a flask", for every program in a Turing-complete
  language. Verification of such programs needs bounds, invariants, or proofs written by
  hand. The paper's answer, supervisory timeouts and thresholds, is run-time monitoring,
  which is useful but is not verification.

### Universality (PNAS 2026)

[Cronin, Pagel and Sharma](https://doi.org/10.1073/pnas.2511080123) (full text read on
[PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC13080024/); arXiv
[2408.09171](https://arxiv.org/abs/2408.09171), 2024) define a Chemical Synthesis Turing
Machine as an 8-tuple: states, a reagent alphabet, a process alphabet, a tape of vessels, a
transition function δ realised by four primitives (add matter, subtract matter, add
energy, subtract energy), and four halting states (known outcome, predicted outcome,
genuinely new transformation, failure). The "Universal Chemputation Principle" states that
every stable, isolable molecule that can be made in detectable amounts can be made by a
finite chemputation program on reconfigurable hardware, given dynamic error correction.

The useful parts:

- **Four primitives.** Their table writes liquid-liquid extraction as AM → AE → SM,
  crystallisation as AE → SE → SM, and distillation as AE → SM → SE → AM. This is a small, checkable
  instruction set below the level of `Add` and `Filter`.
- **Mass balance as an axiom.** "The implementation of the CSTM is designed such that it
  preserves mass balance ... When matter is subtracted, the contents are removed to another
  vessel and if waste, to the waste vessel." That is a checkable invariant, and the one
  Totum already enforces for reactions.
- **An error budget.** With a per-step error rate ε, the fraction of perfect copies after
  *a* steps is (1 − ε)^a, so the copies needed for detection grow exponentially with the
  assembly index. At ε = 5% that is 0.95^20, about 36%, after 20 steps (this page's arithmetic).
- **Evidence of scale.** 117 synthesis routes run on Chemputers were reclassified into the
  abstraction; the number of χDL steps grows roughly linearly with the number of reaction
  steps (the paper's worked examples have 13 and 18 χDL steps).

The weak parts:

- **The universality proof is close to circular.** The target set C is defined to contain
  molecules "accessible by chemputation", and Lemma 1, that a finite synthesis exists for
  each c in C, is proved "by the definition of C". The induction step assumes that for a
  compound of complexity k + 1 "there exists a precursor compound requiring k steps and a
  transformation function δ" that makes it. That assumes what most needs showing: that a
  known reaction exists for each disconnection.
- **Error correction is mostly future tense.** The paper describes dynamic error correction
  as something that "will operate", "will be further enhanced", "is envisaged". It cites one
  demonstration of inline sensors for optimisation
  ([Leonov et al., Nat. Commun. 2024](https://doi.org/10.1038/s41467-024-45444-3)).
- **The authors list the gaps themselves.** "The theoretical framework also assumes a
  comprehensive understanding of the chemical space and the ability to encode all possible
  reactions into the chemputer. However, the reality of chemical synthesis is more complex."

Read together, the two papers give a sound engineering point (control flow driven by sensors
is needed, and a small instruction set suffices to describe batch operations) inside a
framing that claims more than it proves.

## Reproduction: what others have run

| Claim | Evidence | Independent? |
| --- | --- | --- |
| The same ChASM runs on two rigs | Rufinamide 46% and 44% on two Glasgow rigs ([2019](https://doi.org/10.1126/science.aav2211)) | No, one group |
| Literature procedures run unmodified | 12 compounds, with a chemist checking the graph ([2020](https://doi.org/10.1126/science.abc2986)) | No |
| A χDL database is reliable | 53 of 103 procedures validated, often "after a period of process development"; one reaction repeated 10 times in 12 runs, 94% mean yield, two failures from wrong phase-boundary detection ([2022](https://doi.org/10.1126/science.abo0058)) | No |
| χDL transfers between labs | Glasgow and UBC Vancouver, Chemputer-type rigs, Opentrons and cobots, yields up to 90% per step, about 50 lines per reaction ([2024](https://doi.org/10.1038/s44160-023-00473-6)) | Partly: the Hein group at UBC ran it, but is a co-author; code is a ZIP with the paper and a Docker image "can be made available by request" |
| Another group built a Chemputer | A 2024 preprint says two groups have published with it, the Cronin group and the Emmerling group ([Jose et al., ChemRxiv 2024](https://doi.org/10.26434/chemrxiv-2024-990q0)); the Emmerling paper is [Karafiludis et al., CrystEngComm 2023](https://doi.org/10.1039/d3ce00386h) | Yes, but small. The Karafiludis paper was not opened; its DOI was checked against Crossref |
| Others write XDL | CLAIRify (Toronto) generates XDL for its own robot ([Yoshikawa et al. 2023](https://doi.org/10.1007/s10514-023-10136-2)) | Yes, for the language, not the hardware |

No independent group has reproduced the 2022 database runs, and no Chemify result can be
checked from outside.

## Chemify

Chemify was spun out of the University of Glasgow in 2022
([Scottish Enterprise, 2025-06-20](https://www.scottish-enterprise-mediacentre.com/news/chemify-launches-worlds-first-chemputation-facility)).

- **Money.** $43 million Series A in August 2023 and more than $50 million Series B in
  October 2025 ([C&EN](https://cen.acs.org/business/informatics/AI-drug-synthesizer-Chemify-raises/103/web/2025/10));
  £22 million in grants in September 2026, bringing the total to about £110 million
  ([Business Wire, 2026-09-16](https://www.businesswire.com/news/home/20260916311056/en/Chemify-Becomes-the-First-Chemistry-Hyperscaler-with-%C2%A322-Million-in-Grants-from-Scottish-Enterprise-and-the-UK-Government)).
- **Facility.** The first "Chemifarm" opened in Maryhill, Glasgow, in June 2025, a £12
  million, 21,500 ft² site; a second is due later in 2026 (same sources).
- **Product, as the company describes it.** A route planner called ASSEMBLER searches
  reaction classes "that the company says have already been validated and automated"; the
  resulting instructions are encoded in χDL and run on its robots
  ([Unite.AI, 2026-09-16](https://www.unite.ai/chemify-secures-22m-to-scale-ai-powered-chemistry-and-build-its-next-chemifarm/)).
  Cronin: "I can draw molecules into the software and press submit and the molecule gets
  made", at milligram to gram scale ([SCI, 2026-01-27](https://www.soci.org/news/2026/1/how-chemify-is-building-a-bridge-to-digital-chemistry)).
  These are company claims; no benchmark has been published.
- **Openness.** Trade press calls the Chemify language "proprietary"
  ([Citeline, 2026-04-20](https://insights.citeline.com/in-vivo/manufacturing/the-chemist-who-wants-to-reprogram-drug-discovery-X3XWVRMRM5GFRELO4J55RTUGDQ/),
  abstract only). The academic papers speak of "an open standard for the community". The
  public `xdl` package (AGPL-3.0) has had no tagged release since 2.1.0 on 2023-05-17; the
  newest features in the papers are available on request. In practice the open standard is
  frozen at 2023 and the live one is not public.

## Criticism

- **Abstraction is not reproducibility.** [Canty and Abolhasani, Nat. Synth. 2024](https://doi.org/10.1038/s44160-024-00649-8)
  (abstract and references read) argue that "improper implementation" of abstraction "is a
  technical debt taken against the reproducibility of experimental results", and that few
  lab languages use what computer science learned about substitutability and context. The
  concrete worry: two platforms both implement `HeatChill` and give different chemistry.
- **Prose gaps remain.** The 2022 paper says χDL "does not immediately solve the problem of
  missing information or ambiguity present in the original prose instructions". Most
  validated procedures needed process development first.
- **Hardware limits.** Blocked lines from unexpected precipitates and wrong phase
  detection are the reported failure modes
  ([2022](https://doi.org/10.1126/science.abo0058)). The 2026 LLM paper lists TLC as a common
  step the Chemputer cannot do, and says frontier open models up to 70B parameters
  "generated no valid XDL" ([Pagel et al. 2026](https://doi.org/10.1038/s42004-026-01993-w)).
- **Peer review of the LLM paper.** Reviewers asked for the work to be framed as "a (very
  thorough) proof of concept", noted a 67.5% classification accuracy, and called the
  supplied data "poorly organized"
  ([peer review file](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs42004-026-01993-w/MediaObjects/42004_2026_1993_MOESM1_ESM.pdf)).
- **Making is not the bottleneck.** Derek Lowe's 2012 response to the "print any drug"
  framing still applies: "making compounds has not been the rate-limiting step in
  discovering new drugs" ([In the Pipeline](https://www.science.org/content/blog-post/science-fiction-gets-upper-hand)).
  It predates XDL, so it is criticism of the vision, not the language.

## What the interview adds

Timestamps are minutes:seconds in the
[Exa transcript of Lex Fridman #269](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r)
(recorded early 2022). A separate page covers the interview; these are the points that bear
on the technical literature.

| Time | Claim | Status in the literature |
| --- | --- | --- |
| 172:35 | Chemputation is "building a state machine to make any molecule physically in the lab" | Formalised in PNAS 2026 |
| 177:58 to 179:20 | Four abstract stages: reaction, workup, separation, purification, "in cycles forever" | Became AM, SM, AE, SE in PNAS 2026 |
| 182:13 | First molecules "Nitol ... ropinirole ... Viagra" | Paper says rufinamide, not ropinirole |
| 183:00 | Turing complete "which means it's formally verifiable" | Wrong direction; see above |
| 186:45 | "15 chemputers in the lab"; Arbidol in six steps | Not checked; antiviral χDL files were published ([ChemputerAntiviralXDL](https://github.com/croningp/ChemputerAntiviralXDL), 2020) |
| 189:12 | "We can protect the ChiDL, so we can stop bad actors ... encrypt them ... give people license" | No published mechanism found |
| 189:48 | Chemists type "add A to B reflux" and "have a linter to check it" | ChemIDE and SynthReader, 2020 |
| 191:33 | Operators "add, heat, stir"; the graph is "the processor firmware"; it "chem piles" | 2020 paper and graph docs |
| 193:00 | The electronic lab notebook is "a data cemetery" | The motivating claim; not an empirical result |
