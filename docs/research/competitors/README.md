# Competitors: programs that discover

Who else uses software to learn something new about the world, how they do it, and how often it turns
out to be new. Totum does not want to win on speed. It wants to find things: first by being
inventive, then by trying many ideas on many machines. This folder asks what that takes.

Companion files: [discovering laws](discovering-laws.md), [discovering chemistry](discovering-chemistry.md),
[creativity](creativity.md), [calculators](calculators.md), [directions](directions.md), which holds our
own options, and a catalogue of 348 programs in two parts: [those that search](catalogue.md) and
[those that calculate](catalogue-calculators.md). How Totum's own language compares is in the other
[research folders](../README.md).

## Summary

- **PySCF and Qiskit are not our competitors.** They work out the answer to a question that you bring.
  Our competitors look for the question: PySR, FunSearch, AlphaEvolve, PyTheus, Graffiti, RMG, GNoME,
  and the artificial scientists.
- **Ideas are cheap now. Knowing which ones are true and new is not.** Several of the
  best known claims of recent years were corrected on one of those two points. The table below has five.
- **Real discoveries had three things together:** a compact language that fits the subject, a judge that
  cannot be fooled, and a catalogue to be new against. Programs that lacked one ran dry or fooled
  themselves.
- **Totum has the judge and much of the language.** Its answers are exact or carry a bound, its
  formulas state their range, and a world can be run again with finer steps. It has no catalogue and
  almost no search.
- **Our best bet is to invent forces and rules in a `world()`** and collect motions unlike any known.
  Plain simulation found over 1,800 new orbits of three bodies that way. The
  [directions](directions.md) rank this against six others.
- **Build the record first**, which [is done](../../specs/records.md). Every candidate should keep its fate, with a reason that can be checked
  again, before anything is searched at scale.
- **What we could find has a limit.** A simulation contains only the physics that was written into it.
  So we can find unknown consequences of known laws. New laws of nature need data from outside.

## Who competes on what

| Kind | Examples | You bring | They bring | Compete? |
| --- | --- | --- | --- | --- |
| Calculators | PySCF, Psi4, QuTiP, Cantera | a question | a number | no; we [borrow](calculators.md) their checks |
| Formula finders | PySR, AI Feynman, SISSO, PySINDy | data | a short formula | yes |
| Program evolvers | FunSearch, AlphaEvolve, ShinkaEvolve | a score | a program with a high score | yes, as their judge |
| Conjecture machines | Graffiti, Ramanujan Machine, QuickSpec | examples | statements that may be true | yes, and the closest to us |
| Designers of experiments | PyTheus, Urania | a goal | a setup that reaches it | yes |
| Explorers of reactions | RMG, Chemoton, YARP | molecules | reactions, with computed barriers | not now; see below |
| Inventors of matter | GNoME, MatterGen, GDB, REINVENT | rules or examples | crystals and molecules | no; they need a laboratory |
| Artificial scientists | AI Scientist, Co-Scientist, Kosmos, Robin | a topic | hypotheses and papers | as users of Totum |

The last row matters most for scale. An agent that writes many hypotheses needs something that says no
to the false ones. A language model that judges its own ideas is not that.

## What was claimed, and what held

We checked each of these a second time in the source that is linked.

| Claimed | What happened |
| --- | --- |
| A-Lab made new materials in a robot laboratory | Critics wrote that ["no new materials have been discovered in that work"](https://doi.org/10.1103/prxenergy.3.011002). The journal's 2026 correction says they were ["new to the prediction platform, not necessarily new to science"](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872444/). |
| GPT-5 solved open problems of Erdős | They were solved already: ["only solutions in the literature were found"](https://techcrunch.com/2025/10/19/openais-embarrassing-math/). |
| Gemini worked through 700 open problems | [Its authors report](https://math.berkeley.edu/~fengt/Erdos.pdf) 13 marked open that it addressed, of which 9 were in the literature. Four seem new. Searching the literature was the "most arduous step". |
| MatterGen designed a new crystal, TaCr2O6 | [A later paper](https://pubs.rsc.org/mh/article/13/11/5672/1228702/Continued-challenges-in-high-throughput-materials) says that it is a phase first described in 1971, and that it was in the training data. |
| The Ramanujan Machine found new formulas | [A referee](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-021-03229-4/MediaObjects/41586_2021_3229_MOESM2_ESM.pdf) showed that some were special cases of one by Gauss, and the authors relabelled them. Others were new, and [were proved later](https://arxiv.org/abs/2403.09729). |

And these held:

| Found | By | Who confirmed it |
| --- | --- | --- |
| [13 new orbits](https://arxiv.org/abs/1303.0181) of three bodies, then [over 600 families](https://arxiv.org/abs/1705.00527), then [1,223 more](https://arxiv.org/abs/1709.04775) | plain simulation, and a label for each orbit | the first 11 families turned up again in the second search, by others |
| Conjectures that inspired ["about eighty papers"](https://www.uhd.edu/documents/academics/sciences/history.pdf), some by Erdős, Chung, and Lovász | Graffiti | mathematicians, by proof. The count is from the history of Graffiti itself |
| [Trinorbornane](https://doi.org/10.1039/c7cc06273g), a molecule that nobody had made | a list of all small molecules, from 2007 | another group, which made it in 2017 |
| [A way to entangle photons](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.133.233601) | PyTheus | a laboratory in Nanjing. An author of PyTheus took part |
| [A cap set of 512 points](https://www.nature.com/articles/s41586-023-06924-6) in eight dimensions | FunSearch | anyone, as it can be checked by counting |
| [Better tolerance factor](https://www.science.org/doi/10.1126/sciadv.aav0693) for perovskites | SISSO | [partly](https://pubs.rsc.org/dt/article/52/35/12461/805921/Investigation-on-the-predictive-power-of-tolerance): others found it good within limits |

The second table shares something. Each result is small, has an exact test, and was compared with a
list of what was known.

## Why claims fail

1. **The judge is attacked.** Terence Tao, who worked with AlphaEvolve, writes that it was
   ["extremely good at locating 'exploits'"](https://terrytao.wordpress.com/2025/11/05/mathematical-exploration-and-discovery-at-scale/)
   in the code that scores it. His advice was exact or interval arithmetic. Once the judge was sound, it
   did very well.
2. **The catalogue is too small.** "Not in my database" was reported as "new to science".
3. **A good fit is taken for a law.** In [a benchmark of 2026](https://arxiv.org/html/2609.01552v2),
   the better fit was also the more valid law in only 53.6% of the pairs that it compared, with a tie counted as half.
4. **The same thing is described in two ways.** An ordered version of a known disordered crystal is
   counted as new.
5. **Misses go unreported.** Without the number of tries, one success says little.

## Where Totum stands

| What discovery needs | Totum today |
| --- | --- |
| A judge that cannot be fooled by rounding | Yes. Whole numbers stay exact, and other numbers carry a bound on their error. |
| A judge that knows where a formula stops holding | Mostly. 178 laws in the library; many state their range, and a law outside its range raises an error. |
| Formulas held against what they replace | Some. 14 formulas are compared with a simulation. Their cases are picked by the author. |
| Things that move, under rules that we may change | Yes, with `world()` and `@rule`. It is slow: about a second for a thousand steps of three bodies. |
| A way to propose candidates | No. A program writes its own guesses, as [a small example](../../../examples/searching_graphs.totum.py) does. |
| A record of candidates, with those that failed | Yes, with `@question` and `record`, [since this study](../../specs/records.md). |
| A catalogue of what is known | No. The map of the world lists what the library covers, and not what science knows. |
| Data from outside | Very little, and only as numbers in programs, each with its source. |

A claim that we can defend is this: *Totum finds and certifies short formulas, conserved quantities,
and broken ranges inside stated physics.* We did not find a program that offers that. We cannot defend
"Totum discovers laws of nature".

## The strongest case against us

- **We get out what we put in.** Our simulations are laws that someone wrote down.
- **Chemistry needs a laboratory.** Every confirmed case in chemistry here was made by people.
- **We could be exact about the wrong part.** In chemistry the errors sit in energies, barriers, and
  missing molecules. An exact answer built on average bond energies can still be wrong, and
  [`strange_mixtures`](../../../examples/strange_mixtures.totum.py) proves three such cases about itself.
- **A skeptic needs only 50 lines.** Python has exact fractions, and a team can write its own judge.

The reply is narrow. A consequence of known laws can be new, as the orbits show. A judge that people
can trust is worth more if it is shared, and the cases above show what happens without one.

## What Totum should take

In order. These are proposals, and [directions](directions.md) gives the details.

1. **A record in which every candidate has a fate:** accepted, rejected for a reason that can be checked
   again, or undecided. **Done**, with points 2 and 4: see [records](../../specs/records.md).
2. **A rule of honesty.** Never print "new". A finding is *rediscovered*; or *not found in these
   sources on this date*; then *survived an attempt to break it*; then *confirmed by someone else*.
3. **A stricter `@reduction`** for formulas that a search proposes: a range is required, fresh cases are
   drawn after the formula is fixed, and a formula without an answer fails.
4. **Candidates as data.** A `.totum.py` program runs as Python, so a searched candidate must be a small
   expression and never code.
5. **One quick search with proofs at its end:** conjectures about molecules as graphs.
6. **The real bet:** invented forces, and motions unlike any known.

## Open questions

- Which catalogues may we copy, and which can only be asked one question at a time?
- Who is the someone else that confirms a finding? A second program is weaker than a second group.
- Is a formula interesting because it is short, surprising, or useful? The three disagree.
- Can a discovered quantity become a new word of the language? [No program here](creativity.md) has kept
  that going for long.

## How this was read

Six studies were made on 2026-12-10, about 70 programs in all, with source read at fixed commits where
it was open. The studies were done by language models under direction, and this matters given the topic.
So every entry in the two tables of claims was opened again and compared, apart from the cap set and the
perovskites, which rest on one reading. Many papers were read as abstracts only; the pages say so where a
claim leans on one. Some publishers
show their pages to people and not to scripts, so a few links could only be tested in part. No program
listed here was run. What we call a weakness in someone's code is our
reading of it, and not a tested fault.

## Sources

Each claim is linked where it is made. The sources used most:

- T. Tao, [Mathematical exploration and discovery at scale](https://terrytao.wordpress.com/2025/11/05/mathematical-exploration-and-discovery-at-scale/), 2025.
- J. Leeman and others, [Challenges in high-throughput inorganic materials prediction](https://doi.org/10.1103/prxenergy.3.011002), 2024.
- E. DeLaViña, [Some history of the development of Graffiti](https://www.uhd.edu/documents/academics/sciences/history.pdf).
- J. Lehman and K. Stanley, [Abandoning objectives](https://gwern.net/doc/reinforcement-learning/exploration/2011-lehman.pdf), 2011.
- D. Lenat and J. S. Brown, [Why AM and Eurisko appear to work](https://aaai.org/papers/00236-aaai83-059-why-am-and-eurisko-appear-to-work/), 1983.
