# Discovering laws, programs, and proofs

Part of [the competitor analysis](README.md). These programs look for a formula, a program, a proof, or
an experiment. We care about three things in each: how it proposes, how it rejects, and whether what it
found was new. Numbers are as of 2026-12-10. "Our reading" marks what we infer from source that we did
not run.

## In short

| Program | Proposes by | Rejects by | Found something new? |
| --- | --- | --- | --- |
| PySR | evolving formulas | fit and length | [relations for black holes](https://arxiv.org/abs/2310.19406), by its users; we found no outside check |
| AI Feynman | units, symmetry, then every short formula | fit | no: textbook formulas |
| SISSO | building features from measured ones | fit; refuses to add unlike units | yes: the [tolerance factor](https://www.science.org/doi/10.1126/sciadv.aav0693) |
| PySINDy | a list of terms that you choose | small numbers are dropped | none that we could confirm |
| AI Poincaré | a network for the conserved quantity | slope against the flow | no: known systems |
| AI-Newton | building concepts | a statistical test | no: [rediscovers mechanics](https://journals.aps.org/prresearch/abstract/10.1103/dvvc-4rsr) |
| FunSearch | a language model edits one function | a score | yes: [cap sets](https://www.nature.com/articles/s41586-023-06924-6) |
| AlphaEvolve | a language model edits programs | a score | yes: 4×4 matrices in 48 products |
| PyTheus | a network of all possible links, then pruning | a threshold | yes: [built](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.133.233601) |
| Urania | the same idea, for detectors | a simulator | [50 designs](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.15.021012), none built |
| Ramanujan Machine | trying short formulas | matching digits | yes, after some were relabelled |
| Graffiti | trying inequalities | every example, and tighter somewhere | yes: the best record here |
| AI Scientist | a language model | a language model | disputed |

## Formulas from data

**PySR** evolves trees of operations. It keeps the best formula for each length, so you see the trade
between short and exact. Wrong units only
[cost a penalty](https://github.com/astroautomata/SymbolicRegression.jl/blob/b9b011dc0df7f4f8841ed5a7e9a831cdb58f5347/src/LossFunctions.jl#L274-L283),
so a formula with wrong units can survive if it fits well enough (our reading). It is the tool to beat
for proposing. It has no notion of a range, and says nothing about where its formula stops holding.

**AI Feynman** does physics first. It reduces a problem by its units, then looks for symmetry, then tries
every short formula. That order is worth copying. Its solver for units
[rounds the exponents](https://github.com/SJ001/AI-Feynman/blob/a05bc4a5be23d6eb3e1d0b2f7eb1ab5b78a920ad/aifeynman/dimensionalAnalysis.py#L81-L82),
and ours would not have to.

**SISSO** builds many features from a few measured properties and keeps one or two. It
[refuses to add unlike units](https://github.com/rouyang2017/SISSO/blob/bc18cae50e1e204cd72b2a9dfd6832225b0d8ccc/src/FC.f90#L772-L773).
Its tolerance factor for perovskites is the best case in chemistry: 92% right by the authors' count.
Others found it good [within limits](https://pubs.rsc.org/dt/article/52/35/12461/805921/Investigation-on-the-predictive-power-of-tolerance),
and [70% right](https://arxiv.org/html/2602.21812) on a set rich in chalcogenides. So the formula was real,
and its range was not stated.

**PySINDy** finds which terms of a list belong in an equation of motion. Terms with small numbers
[are dropped](https://github.com/dynamicslab/pysindy/blob/c4421fcec275c8f4cc5c1e93bebb961b212067ae/pysindy/optimizers/stlsq.py#L134-L147).
A small number depends on the units, so another unit can give another law (our reading).

**AI Poincaré** looks for conserved quantities. It tests that the slope of the quantity is at a right
angle to the flow. It [tries ten points first](https://arxiv.org/html/2203.12610v2), and more only if
those pass. Totum could do this exactly, as `@rule` gives the flow.

**False conservation laws are easy.** On the equations of Lorenz, PySR
[gave expressions](https://arxiv.org/html/2603.20474) that hardly changed along a path, with a score of
0.00046. They hardly changed anywhere. So a conserved quantity must also differ between paths.

## Programs that write programs

**FunSearch** asks a language model to rewrite one function, scores it, and feeds back the best. Its cap
set can be checked by anyone. Its method for packing bins was
[disputed by others](https://arxiv.org/html/2510.27353v2), who compared it with simpler ones. The
published code [leaves out the sandbox](https://github.com/google-deepmind/funsearch/blob/cc53f274237d7ab05c19df939edbc1f9616a7c19/implementation/evaluator.py#L99-L100).

**AlphaEvolve** does the same with whole programs, and is closed. It multiplies 4×4 matrices with 48
products. Others then found a version [with plain fractions](https://arxiv.org/abs/2506.13242). Tao's
[report](https://terrytao.wordpress.com/2025/11/05/mathematical-exploration-and-discovery-at-scale/) is
the best account of what it is like to use: it finds the holes in the judge first, and does good work
when there are none left.

**OpenEvolve and ShinkaEvolve** are open versions. [One study](https://arxiv.org/html/2602.16805v2) let
plain sampling compete with ShinkaEvolve on nine problems. Sampling one after the other matched or beat it
on six. The authors conclude that the space being searched matters far more than the algorithm. That is
good news for us: a good language beats a clever search.

**Tolerances leak.** The example of OpenEvolve for packing circles
[allows an overlap of a millionth](https://github.com/algorithmicsuperintelligence/openevolve/blob/503d3ccdda2f0aaee0e861813ffe231906966048/examples/circle_packing/evaluator.py#L67-L77).
A search that is rewarded for larger circles has every reason to use that slack.

## Conjecture machines

**Graffiti** (1980s, Siemion Fajtlowicz) states inequalities about graphs. It keeps one if it is true on
every example *and* tighter than all the others on at least one. That second rule removes thousands of
true and useless statements. Its successor is open:
[the rule in code](https://github.com/RandyRDavila/TxGraffiti2/blob/e37126da53b84150d142a5d61202b61f78521fcc/src/txgraffiti/heuristics/fajtlowicz.py#L67-L95).

**The Ramanujan Machine** matches a constant with a continued fraction
[to ten digits, then to a hundred](https://github.com/RamanujanMachine/RamanujanMachine/blob/6f8198f578b961ff78c1e5fa61ee23c1f92813db/ramanujan/constants.py).
Digits are a fine filter and no proof. An outsider [proved many](https://arxiv.org/abs/2403.09729).

**LeanConjecturer** has a language model write statements in Lean. It made
[12,289, kept 3,776](https://arxiv.org/html/2506.22005), and says that the truth of those is undetermined.
It calls a statement novel if Lean's library cannot close it. That shows absence from one library.

**What small examples hide.** [One theorem](https://arxiv.org/html/2502.13139v2) says that the middle
levels of a connected graph with at most three links per atom lie within 1 of zero. It holds for every
such graph but one, which has 14 atoms. A search that stops at 12 would call it a law.

## Designers of experiments

**PyTheus** starts with every possible link between sources and detectors of light, then
[removes links while the result stays good](https://github.com/artificial-scientist-lab/PyTheus/blob/845af31f7eb158afe544fe8a982a309f746a66e8/pytheus/optimizer.py#L43-L72).
What remains is small enough for people to understand, and they often find the idea in it. One scheme was
built in Nanjing. We copy two things: start from everything and prune, and prefer answers that a person
can read.

**Urania** designs detectors of gravitational waves.
Its project page says that ["no discovered topology has been built"](https://caltechexperimentalgravity.github.io/projects/generative-optical-design/).

## Artificial scientists

These are language models that choose a question, run code, and write it up.

- **AI Scientist** (Sakana): [an outside test](https://doi.org/10.1145/3769733.3769747) found that 5 of 12
  experiments failed, and that known ideas were labelled new.
- **Google Co-Scientist** (closed): hypotheses compete in a tournament. Some were
  [tested on cells](https://www.nature.com/articles/s41586-026-10644-y).
- **Kosmos** (closed): its makers had [its statements checked](https://arxiv.org/html/2511.02824). Those
  that draw a conclusion were right 57.9% of the time; those that analyze data, 85.5%.
- **Plagiarism**: when 13 experts looked for the sources of 50 research documents from language models,
  they judged [24% of them](https://arxiv.org/abs/2502.16487) to be copied in substance. Asking "does this
  seem new?" is not a test.
- **Formulas of physics** are where they did best. Agents and people found
  [a formula for gluons](https://arxiv.org/abs/2602.12176), and
  [one for water waves](https://arxiv.org/abs/2610.00435). In the second study, only four of 18 runs found
  the known formula again. Most of the others had the right pieces for single regions, and
  ["fail to combine them or test their full domain"](https://arxiv.org/abs/2610.00435). That is
  the mistake that a required range prevents. We read both as abstracts.

## History

- **BACON** (around 1980) found Kepler's and Ohm's laws in data that its authors
  [had prepared with care](https://ijcai.org/proceedings/1981/26).
- **Meta-DENDRAL** (1976) published [rules for mass spectra](https://doi.org/10.1021/ja00436a017) in a
  journal of chemistry. Its authors called it the first paper of its kind,
  ["albeit of a routine kind"](https://stacks.stanford.edu/file/druid:pj337tr4694/pj337tr4694.pdf).

## Benchmarks that flatter

- **LLM-SRBench** [drops predictions that are not numbers](https://github.com/deep-symbolic-mathematics/llm-srbench/blob/6fdbe409b75ea749c0a93c69b6861637d804dec4/bench/pipelines.py#L12-L32)
  before it scores. A formula without an answer on the hard points is graded on the easy ones.
- **NewtonBench** [takes absolute values](https://github.com/HKUST-KnowComp/NewtonBench/blob/912a4ba5f4356ddd06acc16e44460ca30be4abc2/modules/common/evaluation.py#L102-L114),
  so that measure cannot see a wrong sign (our reading).
- **SciLaws-Bench** found that models
  ["generate better laws than they can reliably select"](https://arxiv.org/html/2609.01552v2).

## What Totum should take

1. **Reject for units, never charge for them.** Unlike units cannot be added, at any price.
2. **Freeze, then test.** Fix the formula first, then draw fresh cases, with some at the edge of its range.
3. **No answer is a failure.**
4. **Keep a conjecture only if it says more** than those already kept.
5. **Use an exact flow.** A conserved quantity has a rate of change of exactly zero, and differs between
   paths.
6. **Prune to what people can read.**
7. **Judge for others.** Read a formula from PySR or a language model, and answer with the case that breaks
   it. No program here does this.

What we leave: language models as judges, fit as proof, and building another evolver.
