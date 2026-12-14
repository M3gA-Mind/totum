# How software invents, and how it fools itself

Part of [the competitor analysis](README.md). Creativity comes first for us, then scale. This page
collects what is known to make a program inventive, with the evidence for each, and how novelty is judged.

## In short

| What works | Evidence |
| --- | --- |
| Pick a strange result, then look for a way to get it | a robot covered 73% of what its droplets can do, against 22% with random recipes |
| Keep what is unlike everything seen, instead of what scores best | a hard maze was solved in 39 of 40 runs, against 3 of 40 |
| Keep a statement only if it is true *and* says more than the others | Graffiti, with about 80 papers by its own count |
| Build large ideas only from small ones that survived | QuickSpec |
| Mix several models, and give them odd constraints | ideas became almost as varied as those of people |
| Make very many | more ideas covered more of the space, without a limit up to 1,000 |
| Use a short language that fits the subject | AM worked because short Lisp is close to arithmetic |

## Look for results, and not for recipes

A laboratory in Glasgow let a robot mix four oils and watch the droplets move. Random recipes mostly gave dull
droplets. Then the robot [picked a random *behaviour*](https://pmc.ncbi.nlm.nih.gov/articles/PMC6994213/), such
as fast with many splits, and guessed a recipe for it from what it had seen. It covered 3.3 times more kinds of
behaviour. ([Its code](https://github.com/croningp/dropfactory_exploration/blob/fc9d20ab37ea777258c0c89b7208d9012c9b609e/explauto_tools/explauto_xp.py#L129-L138).)

The best finding was an accident. A repeat disagreed with the first run, and people asked why. The
temperature of the room had not been the same. So **a disagreement is a lead.** Totum can list its own: two routes to one number that differ by more
than their bounds.

## Look for the unlike

[Novelty search](https://gwern.net/doc/reinforcement-learning/exploration/2011-lehman.pdf) drops the goal. It
keeps whatever behaves unlike all it has kept so far. In a maze with dead ends, walking towards the goal failed
in 37 of 40 runs, and novelty found the way in 39. When the outer wall was removed, novelty
managed 5 of 100. There was endless room to be different in useless ways. So novelty needs walls, and ours are
the laws that a candidate must keep.

Programs such as [pyribs](https://github.com/icaros-usc/pyribs/blob/29fa9b0b85b6623f8e0384c910c6f5bfffcdaac0/ribs/archives/_proximity_archive.py#L475-L483)
keep the best of every *kind*.
[POET](https://github.com/uber-research/poet/blob/8669a17e6958f80cd547b2de61c51d4518c833d9/poet_distributed/poet_algo.py#L237-L241)
invents problems, and drops those that are too easy or too hard.

Orbits of three bodies show the same at its best. Each orbit has a label, which says in what order the bodies pass
between each other. Two orbits with different labels are different, without argument. That made it
possible to [count new ones](https://arxiv.org/abs/1705.00527). **A search needs such a label before it starts.**

## Keep what says more

Graffiti's rule is the cheapest good idea on this page. A statement must be true on every example, and
[tighter than all others on at least one](https://github.com/RandyRDavila/TxGraffiti2/blob/e37126da53b84150d142a5d61202b61f78521fcc/src/txgraffiti/graffiti3/heuristics/dalmatian.py#L100-L118).
[QuickSpec](https://github.com/nick8325/quickspec/blob/e01dca4cc976182ef43dc53ce1faf6e02282b0a2/src/QuickSpec/Internal/Explore.hs#L73-L91)
adds another: only terms that survived are used to build longer ones, and whatever follows from known equations is
dropped.

## Language is most of it

**AM** (1977) invented concepts in arithmetic, and then ran dry. Its author
[explained why](https://aaai.org/papers/00236-aaai83-059-why-am-and-eurisko-appear-to-work/): it changed small Lisp
programs at random, and short Lisp happens to be close to mathematics. **Eurisko** changed its own rules of
thumb the same way. Those were long, and changing them
["almost always produced useless"](https://aaai.org/papers/00236-aaai83-059-why-am-and-eurisko-appear-to-work/) ones.

Forty years later, [a study](https://arxiv.org/html/2602.16805v2) of language models that write programs found that
the search space "matters far more than the exact search algorithm".

So the words of Totum matter more than a clever search. A change to a law should make another sensible law. That
is true of `pushes(force)` with another force, and untrue of random edits to Python.

It also says what is hard. A discovered quantity should become a new word, so that the next search starts higher.
Margaret Boden calls that [transforming the space](https://doi.org/10.1016/s0004-3702%2898%2900055-1), which is more
than combining or exploring. None of the programs that we studied kept it going.

## Language models as a source of ideas

[Eight studies of product ideas](https://journals.sagepub.com/doi/10.1177/10591478261474243) by one group found
that ideas from models:

- were better on average than those of people, and more often among the best tenth
- were less new, and much more alike
- became almost as varied as those of people when several vendors were pooled, and when each prompt had its own
  persona or constraint
- covered more and more as their number grew from 100 to 1,000, close to what people covered

[Another study](https://arxiv.org/abs/2409.04109) had experts rate research ideas from a model as newer than those of
people. But [24% of 50 research documents](https://arxiv.org/abs/2502.16487) turned out to borrow heavily from
earlier work once experts looked for it. So models are good at proposing, if they are made to differ. They should
never judge whether something is new.

## How false novelty arises

| Cause | Case |
| --- | --- |
| Missing from one list | [Refactorable numbers](https://cs.uwaterloo.ca/journals/JIS/colton/joisol.html), the best invention of the program HR, had been published in 1990. Its author corrected this. |
| Literature found late | [Gemini and the Erdős problems](https://math.berkeley.edu/~fengt/Erdos.pdf): 63 answers were correct, 13 answered the question that was meant, 9 of those were in the literature. |
| One thing, two descriptions | [A-Lab](https://doi.org/10.1103/prxenergy.3.011002): ordered versions of disordered crystals. |
| Looks different | [ASAL](https://github.com/SakanaAI/asal/blob/677ba0ea4d3b3ca78273c9906c6e84d2b1481ce7/asal_metrics.py#L66-L79) keeps artificial life that looks unlike the rest to a model. Looks are not a law. |
| Chance | Try enough products of constants, and some come close to a simple number. We [tried](directions.md#7-coincidences-between-constants). |

## Other physics

People have changed the constants of nature in trusted models and learned something.
[About a quarter](https://arxiv.org/abs/0807.3697) of the values in one such study still allow stars. An old claim, that
slightly stronger nuclear forces would have burned all stars at once, was
[overturned](https://iopscience.iop.org/article/10.1088/1475-7516/2015/12/050) that way. These are real results, from
running known laws with other numbers. We read them as abstracts.

## What Totum should take

1. **A label first.** Say what makes two findings the same before searching.
2. **Walls.** Novelty counts only among candidates that keep the laws they must keep.
3. **Goals at random.** Pick an odd behaviour, and look for a world that shows it.
4. **True, and says more.**
5. **Many voices.** Use several models with odd constraints to propose, and none to judge.
6. **Two controls for each search, written down before it runs:** something known that it must find again, and a
   shuffled version in which it must find nothing. If a search cannot find what was hidden for it, its silence
   means nothing.
